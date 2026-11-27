"""
03_preprocess.py
================
TCGA-BRCA Preprocessing: Paired Subset Selection and Low-Expression Filtering
------------------------------------------------------------------------------
Purpose:
    1. Load the paired-sample manifest produced by 02_group_samples.py.
    2. Validate that every one of the 224 sample barcodes in the manifest
       exists in the expression matrix header.
    3. Stream the expression matrix and extract only the 224 paired-sample
       columns, keeping every gene row.
    4. Inspect the data to confirm the value format (RSEM expected counts).
    5. Apply a statistically-justified low-expression filter that is
       designed for RSEM expected counts in a paired tumor-normal study.
    6. Report the gene count before and after filtering, plus QC statistics.
    7. Export the filtered matrix and a preprocessing metadata CSV to
       results/. The original expression matrix is never modified.

Outputs:
    results/counts_filtered_224.pkl.gz    -- filtered count matrix as
                                             gzip-compressed pandas pickle
                                             (genes × 224 samples, float32)
    results/preprocessing_summary.csv     -- per-gene statistics and
                                             filter decisions
    results/preprocessing_report.txt      -- human-readable QC report

Why NOT Parquet / HDF5:
    pyarrow (required by pandas Parquet) is not installed in this
    environment. pandas pickle with gzip compression is a direct
    replacement: it stores the DataFrame with full dtype fidelity,
    requires no extra packages, decompresses on-the-fly during reading,
    and is readable by any subsequent pandas step.

    Loading the saved file:
        import pandas as pd
        counts = pd.read_pickle("results/counts_filtered_224.pkl.gz")

Memory strategy:
    The full 1212-sample matrix is streamed line-by-line; only the 224
    columns of interest are kept in memory per row.  Peak RAM is ~60 MB
    for the in-memory DataFrame (20531 genes × 224 samples × float32).
    No more than one line of the source file is held at any time during
    the streaming pass.

Why this filtering rule (edgeR filterByExpr rationale):
    See the detailed justification comment in STEP 5 below.

Author: UROP -- Intelligent Drug Compatibility Analysis System
"""

import csv
import gzip
import math
import pickle
import sys
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

WORKSPACE  = Path(r"c:\Intelligent drug compatability analysis")
MRNA_DIR   = (
    WORKSPACE
    / "mRNAseq"
    / "gdac.broadinstitute.org_BRCA.mRNAseq_Preprocess.Level_3.2016012800.0.0"
)
EXPR_FILE  = MRNA_DIR / "BRCA.uncv2.mRNAseq_raw_counts.txt"
MANIFEST   = WORKSPACE / "results" / "paired_sample_manifest.csv"
RESULTS    = WORKSPACE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

OUTPUT_MATRIX  = RESULTS / "counts_filtered_224.pkl.gz"
OUTPUT_SUMMARY = RESULTS / "preprocessing_summary.csv"
OUTPUT_REPORT  = RESULTS / "preprocessing_report.txt"

# ---------------------------------------------------------------------------
# Filtering constants (documented with rationale)
# ---------------------------------------------------------------------------

# Minimum expression threshold (in RSEM expected counts).
#   Rationale: edgeR/limma filterByExpr uses a CPM threshold of
#   10 / median_library_size * 1e6 to exclude genes that are too
#   lowly expressed to be reliably measured.  In TCGA BRCA data the
#   typical library size is ~30–50 million reads, giving a CPM
#   threshold of ~0.2–0.3.  In raw RSEM expected counts that
#   corresponds to approximately 10–20 counts per sample.  We use
#   a conservative but widely-cited threshold of 5 expected counts
#   (chosen to be slightly below the common CPM=0.5 equivalent)
#   because the values are RSEM expected counts, not raw read counts,
#   and RSEM expected counts are systematically lower than integer
#   counts due to multi-mapping distribution.
MIN_COUNT = 5

# Minimum number of samples that must meet the threshold.
#   Rationale: In a paired design with 112 tumor and 112 normal
#   samples, the SMALLER group has 112 members.  A gene that is
#   expressed in fewer than one full group cannot be reliably tested
#   for differential expression between the two conditions, because
#   the test requires expression in at least one group consistently.
#   This is the standard edgeR filterByExpr rule: apply the threshold
#   to at least n_small samples, where n_small = min(n_group).
#   The filter passes a gene if the threshold is met in AT LEAST
#   ONE group (not necessarily both), because a gene that is highly
#   expressed exclusively in tumors is biologically interesting.
MIN_SAMPLES = None   # filled in dynamically after loading the manifest

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def hr(ch: str = "─", w: int = 70) -> str:
    return ch * w


def read_manifest(path: Path) -> tuple[list[str], list[str], list[dict]]:
    """
    Read paired_sample_manifest.csv.
    Returns (tumor_barcodes, normal_barcodes, all_rows).
    """
    tumor_bc, normal_bc, rows = [], [], []
    with open(path, "r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            tumor_bc.append(row["tumor_barcode"])
            normal_bc.append(row["normal_barcode"])
            rows.append(row)
    return tumor_bc, normal_bc, rows


def read_expr_header(filepath: Path) -> list[str]:
    """Read only the first line and return all column names."""
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        line = fh.readline().rstrip("\n")
    return line.split("\t")


def sample_values_info(vals: list[float]) -> dict:
    """
    Compute quick statistics on a list of floats.
    Returns has_fractions, n_zero, min, max.
    """
    has_fractions = any(v != int(v) for v in vals if not math.isnan(v))
    n_zero        = sum(1 for v in vals if v == 0.0)
    vmin          = min(vals) if vals else float("nan")
    vmax          = max(vals) if vals else float("nan")
    return {
        "has_fractions": has_fractions,
        "n_zero":        n_zero,
        "vmin":          vmin,
        "vmax":          vmax,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    log_lines: list[str] = []

    def log(msg: str = "") -> None:
        print(msg)
        log_lines.append(msg)

    t_start = time.time()

    log(hr("═"))
    log("  TCGA-BRCA  Preprocessing: Subset Selection & Low-Expression Filtering")
    log("  src/03_preprocess.py")
    log(hr("═"))
    log(f"  Expression matrix  : {EXPR_FILE.name}")
    log(f"  Manifest           : {MANIFEST.name}")
    log(f"  Results directory  : {RESULTS}")
    log()

    # -----------------------------------------------------------------------
    # STEP 1 — Load and validate the paired-sample manifest
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 1: Load and validate paired-sample manifest")
    log(hr())

    if not MANIFEST.exists():
        log(f"  ERROR: Manifest not found: {MANIFEST}")
        sys.exit(1)

    tumor_barcodes, normal_barcodes, manifest_rows = read_manifest(MANIFEST)

    n_pairs   = len(manifest_rows)
    n_tumors  = len(tumor_barcodes)
    n_normals = len(normal_barcodes)
    n_samples = n_tumors + n_normals   # expected = 224

    # Verify no duplicates within the manifest
    all_manifest_barcodes = tumor_barcodes + normal_barcodes
    unique_manifest       = set(all_manifest_barcodes)

    dup_in_manifest = len(all_manifest_barcodes) - len(unique_manifest)
    if dup_in_manifest:
        log(f"  ERROR: {dup_in_manifest} duplicate barcodes in manifest. "
            f"Re-run 02_group_samples.py.")
        sys.exit(1)

    log(f"  Pairs in manifest  : {n_pairs}")
    log(f"  Tumor barcodes     : {n_tumors}")
    log(f"  Normal barcodes    : {n_normals}")
    log(f"  Total samples      : {n_samples}")
    log(f"  Unique barcodes    : {len(unique_manifest)}")
    log(f"  Duplicates in manifest : {dup_in_manifest}  ← must be 0")
    log()

    # -----------------------------------------------------------------------
    # STEP 2 — Validate that every manifest barcode exists in the matrix
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 2: Validate manifest barcodes against expression matrix header")
    log(hr())

    if not EXPR_FILE.exists():
        log(f"  ERROR: Expression file not found: {EXPR_FILE}")
        sys.exit(1)

    header_cols = read_expr_header(EXPR_FILE)
    # col 0 is the gene-ID column; sample barcodes start at col 1
    gene_id_col   = header_cols[0]
    matrix_barcodes = set(header_cols[1:])

    log(f"  Matrix header columns (total) : {len(header_cols)}")
    log(f"  Gene-ID column name            : '{gene_id_col}'")
    log(f"  Sample barcode columns         : {len(matrix_barcodes)}")
    log()

    # Check every manifest barcode
    missing_in_matrix = [bc for bc in all_manifest_barcodes
                         if bc not in matrix_barcodes]
    extra_in_manifest = missing_in_matrix  # same set, named for clarity

    if missing_in_matrix:
        log(f"  ERROR: {len(missing_in_matrix)} manifest barcodes are absent from "
            f"the matrix header:")
        for bc in missing_in_matrix[:10]:
            log(f"    {bc}")
        log("  Cannot continue — fix the manifest or the expression file.")
        sys.exit(1)

    log(f"  ✓ All {n_samples} manifest barcodes found in the matrix header.")
    log()

    # Build column-index lookup (position in the tab-separated line)
    col_pos = {col: i for i, col in enumerate(header_cols)}

    # Ordered column indices for the 224 samples (tumors first, then normals)
    # This guarantees the output matrix column order is deterministic.
    ordered_barcodes = tumor_barcodes + normal_barcodes
    ordered_col_idx  = [col_pos[bc] for bc in ordered_barcodes]

    # Indices split by group — used for per-group filtering
    tumor_col_pos_in_224  = list(range(n_tumors))           # positions 0..111
    normal_col_pos_in_224 = list(range(n_tumors, n_samples)) # positions 112..223

    # -----------------------------------------------------------------------
    # STEP 3 — Stream the expression matrix, extract 224-sample subset,
    #          and collect per-gene statistics in one pass
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 3: Stream expression matrix — extract 224-sample subset")
    log(hr())

    log(f"  Streaming {EXPR_FILE.name}  ({EXPR_FILE.stat().st_size / 1e6:.1f} MB)...")
    log(f"  Extracting columns for {n_samples} samples "
        f"({n_tumors} tumor + {n_normals} normal)...")
    log()

    # Storage: list of gene IDs and a parallel list of row value lists
    gene_ids:   list[str]        = []
    gene_vals:  list[list[float]] = []   # one inner list per gene, 224 floats

    # Per-gene statistics collected during streaming (avoid a second pass)
    # For the filter we need, per gene:
    #   - n_nonzero_tumor  : samples with value > 0 in tumor group
    #   - n_nonzero_normal : samples with value > 0 in normal group
    #   - n_above_thresh_tumor  : samples with value >= MIN_COUNT in tumor
    #   - n_above_thresh_normal : samples with value >= MIN_COUNT in normal
    #   - max_val          : global maximum (for QC reporting)
    #   - sum_val          : global sum (for QC)
    #   - has_negative     : any negative value (sanity check)
    #   - has_fraction     : any fractional value (format confirmation)

    per_gene_stats: list[dict] = []

    # Counters for the value-format audit (first 1000 genes)
    audit_total     = 0
    audit_fractional = 0
    audit_negative  = 0

    n_lines = 0
    with open(EXPR_FILE, "r", encoding="utf-8", errors="replace") as fh:
        fh.readline()   # skip header

        for raw_line in fh:
            n_lines += 1
            parts = raw_line.rstrip("\n").split("\t")

            gene_id = parts[0].strip()

            # Extract and convert the 224 values in one list comprehension
            vals_224 = [float(parts[ci]) for ci in ordered_col_idx]

            gene_ids.append(gene_id)
            gene_vals.append(vals_224)

            # ── Per-gene statistics ───────────────────────────────────────
            t_vals = [vals_224[i] for i in tumor_col_pos_in_224]
            n_vals = [vals_224[i] for i in normal_col_pos_in_224]

            n_nz_t  = sum(1 for v in t_vals if v > 0.0)
            n_nz_n  = sum(1 for v in n_vals if v > 0.0)
            n_ge5_t = sum(1 for v in t_vals if v >= MIN_COUNT)
            n_ge5_n = sum(1 for v in n_vals if v >= MIN_COUNT)
            gmax    = max(vals_224)
            gsum    = sum(vals_224)
            gneg    = any(v < 0 for v in vals_224)
            gfrac   = any(v != int(v) for v in vals_224)

            per_gene_stats.append({
                "gene_id":           gene_id,
                "n_nonzero_total":   n_nz_t + n_nz_n,
                "n_nonzero_tumor":   n_nz_t,
                "n_nonzero_normal":  n_nz_n,
                "n_above5_tumor":    n_ge5_t,
                "n_above5_normal":   n_ge5_n,
                "max_count":         round(gmax, 4),
                "sum_counts":        round(gsum, 2),
                "has_negative":      gneg,
                "has_fraction":      gfrac,
            })

            # Value-format audit (first 1000 genes)
            if n_lines <= 1000:
                for v in vals_224[:10]:  # sample 10 values per gene
                    audit_total += 1
                    if v != int(v):   audit_fractional += 1
                    if v < 0:         audit_negative   += 1

    n_genes_raw = n_lines
    log(f"  Gene rows read     : {n_genes_raw}")
    log(f"  Gene IDs collected : {len(gene_ids)}")

    # -----------------------------------------------------------------------
    # STEP 4 — Inspect expression value format
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 4: Expression value format inspection")
    log(hr())

    # Compute overall stats
    n_all_zero = sum(1 for s in per_gene_stats if s["n_nonzero_total"] == 0)
    n_has_frac = sum(1 for s in per_gene_stats if s["has_fraction"])
    n_has_neg  = sum(1 for s in per_gene_stats if s["has_negative"])
    max_global  = max(s["max_count"] for s in per_gene_stats)
    n_high_expr = sum(1 for s in per_gene_stats if s["max_count"] > 1000)

    log()
    log(f"  Value format audit (first 1000 genes, 10 values each = {audit_total} cells):")
    log(f"    Fractional values     : {audit_fractional}  "
        f"({100*audit_fractional/max(audit_total,1):.1f}%)")
    log(f"    Negative values       : {audit_negative}")
    log()
    log(f"  Whole-matrix diagnostics ({n_genes_raw} genes × 224 samples):")
    log(f"    Genes with all-zero values    : {n_all_zero}")
    log(f"    Genes with any fraction       : {n_has_frac}")
    log(f"    Genes with any negative value : {n_has_neg}")
    log(f"    Global maximum value          : {max_global:.2f}")
    log(f"    Genes with max > 1000 counts  : {n_high_expr}")
    log()

    if n_has_neg > 0:
        log(f"  ⚠  WARNING: {n_has_neg} genes have negative values. "
            "This is unexpected for RSEM expected counts. "
            "Inspect before proceeding.")
    else:
        log("  ✓ No negative values — consistent with RSEM expected counts.")

    if audit_fractional > 0:
        log(f"  ✓ Fractional values confirmed — data are RSEM expected counts,")
        log(f"    NOT integer read counts.  This distinction determines the")
        log(f"    appropriate DGE method (limma-voom preferred over raw-count")
        log(f"    DESeq2/edgeR without rounding).")
    else:
        log("  ✓ No fractional values detected in the audit sample.")

    # -----------------------------------------------------------------------
    # STEP 5 — Low-expression filtering
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 5: Low-expression filtering")
    log(hr())

    n_small_group = min(n_tumors, n_normals)   # = 112
    global MIN_SAMPLES
    MIN_SAMPLES = n_small_group

    log()
    log("  ── Filtering rule rationale ──────────────────────────────────────")
    log()
    log("  Data format: RSEM expected counts (fractional, non-negative)")
    log()
    log("  Study design: 112 matched tumor-normal pairs")
    log(f"    n_tumor  = {n_tumors}")
    log(f"    n_normal = {n_normals}")
    log(f"    n_small  = {n_small_group}  (= smaller group; used as threshold)")
    log()
    log("  Filtering rule applied:")
    log(f"    Keep a gene if, in AT LEAST ONE of the two groups (tumor or")
    log(f"    normal), at least {n_small_group} samples have a value >= {MIN_COUNT}.")
    log()
    log("  Why this rule:")
    log("    1. SOURCE: This mirrors the edgeR filterByExpr() criterion")
    log("       (Chen et al. 2016, F1000Research), which is the")
    log("       consensus standard for bulk RNA-seq pre-filtering.")
    log()
    log(f"    2. MIN_COUNT = {MIN_COUNT} (not 1 or 0):")
    log("       RSEM expected counts are fractional because multi-mapping")
    log("       reads are probabilistically distributed across isoforms.")
    log("       A value of 0.5 can arise from ambiguous alignment and does")
    log("       not indicate reliable expression.  A threshold of 5 expected")
    log("       counts corresponds approximately to CPM = 0.1–0.3 in a")
    log("       typical TCGA library (30–50 M aligned reads), which is")
    log("       below the conventional CPM = 0.5 edgeR default, giving a")
    log("       slightly more inclusive filter appropriate for RSEM data.")
    log()
    log(f"    3. MIN_SAMPLES = {n_small_group} (= smaller group size):")
    log("       Requiring expression in at least the full smaller group")
    log("       ensures the gene has sufficient non-zero observations in")
    log("       that group to estimate a mean and variance.  Using the")
    log("       smaller group (112) rather than total samples (224)")
    log("       avoids filtering out genes that are exclusively expressed")
    log("       in tumors (a class of biologically important genes).")
    log()
    log("    4. 'AT LEAST ONE GROUP' logic:")
    log("       A gene expressed in all 112 tumors but none of the normals")
    log("       is kept — it is highly relevant for DGE.  A gene expressed")
    log("       in 50 tumors and 50 normals (below threshold in both groups)")
    log("       is dropped, because there is insufficient power to test it")
    log("       reliably in a paired model.")
    log()
    log("    5. NO normalization before filtering:")
    log("       Filtering on raw RSEM expected counts avoids introducing")
    log("       normalization-dependent artifacts at the selection stage.")
    log("       Normalization (TMM or similar) happens inside the DGE")
    log("       model (limma-voom computes library-size weights internally).")
    log()
    log("  ─────────────────────────────────────────────────────────────────")
    log()

    # Apply the filter
    keep_flags:   list[bool] = []
    filter_reason: list[str] = []

    for s in per_gene_stats:
        tumor_pass  = s["n_above5_tumor"]  >= n_small_group
        normal_pass = s["n_above5_normal"] >= n_small_group

        if tumor_pass or normal_pass:
            keep_flags.append(True)
            reason = []
            if tumor_pass:  reason.append("tumor_pass")
            if normal_pass: reason.append("normal_pass")
            filter_reason.append("+".join(reason))
        else:
            keep_flags.append(False)
            filter_reason.append("filtered_out")

    n_kept    = sum(keep_flags)
    n_removed = len(keep_flags) - n_kept

    log(f"  Genes before filtering  : {n_genes_raw}")
    log(f"  Genes kept              : {n_kept}  "
        f"({100*n_kept/n_genes_raw:.1f}%)")
    log(f"  Genes removed           : {n_removed}  "
        f"({100*n_removed/n_genes_raw:.1f}%)")
    log()

    # Breakdown of removal reasons
    reason_counts: dict[str, int] = defaultdict(int)
    for flag, reason in zip(keep_flags, filter_reason):
        reason_counts[reason] += 1
    log("  Reason breakdown:")
    for reason, count in sorted(reason_counts.items(), key=lambda x: -x[1]):
        log(f"    {reason:<30} : {count:>6}")
    log()

    # -----------------------------------------------------------------------
    # STEP 6 — Check for duplicate gene identifiers before building matrix
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 6: Duplicate gene-identifier check")
    log(hr())

    id_counts: dict[str, int] = defaultdict(int)
    for gid in gene_ids:
        id_counts[gid] += 1
    dup_ids = {k: v for k, v in id_counts.items() if v > 1}

    log(f"  Unique gene identifiers : {len(id_counts)}")
    log(f"  Duplicate identifiers   : {len(dup_ids)}")
    if dup_ids:
        log("  ⚠  Duplicates found (showing first 10):")
        for gid, cnt in list(dup_ids.items())[:10]:
            log(f"    '{gid}'  appears {cnt} times")
        log("  Strategy: keep ALL occurrences (no data dropped); the DGE")
        log("  step must handle duplicates — typically by suffixing with _2.")
    else:
        log("  ✓ No duplicate gene identifiers.")

    # -----------------------------------------------------------------------
    # STEP 7 — Gene identifier format audit
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 7: Gene identifier format audit")
    log(hr())

    # Format: "Symbol|EntrezID" or "?|EntrezID"
    n_has_pipe      = sum(1 for g in gene_ids if "|" in g)
    n_unknown_sym   = sum(1 for g in gene_ids if g.startswith("?|"))
    n_clean_sym     = sum(1 for g in gene_ids if "|" in g and not g.startswith("?"))
    n_no_pipe       = sum(1 for g in gene_ids if "|" not in g)

    log(f"  Gene ID format (all {n_genes_raw} genes):")
    log(f"    Symbol|EntrezID (known symbol) : {n_clean_sym}")
    log(f"    ?|EntrezID (unknown symbol)    : {n_unknown_sym}")
    log(f"    No pipe separator              : {n_no_pipe}")
    log()

    # After filtering
    kept_ids     = [gid for gid, flag in zip(gene_ids, keep_flags) if flag]
    kept_unknown = sum(1 for g in kept_ids if g.startswith("?|"))
    kept_clean   = sum(1 for g in kept_ids if "|" in g and not g.startswith("?"))
    log(f"  After filtering ({n_kept} genes):")
    log(f"    Known symbol   : {kept_clean}")
    log(f"    Unknown symbol : {kept_unknown}")
    log(f"  NOTE: '?|EntrezID' genes have no HGNC gene symbol. They will")
    log(f"  remain in the matrix but should be excluded from pathway")
    log(f"  enrichment analysis and results tables.")

    # -----------------------------------------------------------------------
    # STEP 8 — Build the filtered DataFrame and export
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 8: Build filtered matrix and export")
    log(hr())

    log(f"  Building {n_kept} × {n_samples} filtered count matrix...")
    log(f"  Using float32 (halves RAM vs float64)...")
    t_build = time.time()

    # Collect filtered rows
    filtered_gene_ids: list[str]         = []
    filtered_rows:     list[list[float]] = []
    for gid, vals, flag in zip(gene_ids, gene_vals, keep_flags):
        if flag:
            filtered_gene_ids.append(gid)
            filtered_rows.append(vals)

    import numpy as np
    mat = np.array(filtered_rows, dtype=np.float32)   # (n_kept, 224)

    df = pd.DataFrame(
        mat,
        index=filtered_gene_ids,
        columns=ordered_barcodes,
    )
    df.index.name = "gene_id"

    log(f"  Matrix shape   : {df.shape}  (genes × samples)")
    log(f"  Memory usage   : {df.memory_usage(deep=True).sum() / 1e6:.1f} MB")
    log(f"  Build time     : {time.time() - t_build:.1f}s")
    log()

    # Verify no NaN in the output matrix (RSEM expected counts have none)
    n_nan = int(np.isnan(mat).sum())
    log(f"  NaN values in filtered matrix : {n_nan}  ← must be 0")
    if n_nan > 0:
        log("  ⚠  WARNING: NaN values present. Investigate before DGE.")

    # --- Save as gzip-compressed pandas pickle ---
    log(f"  Saving to {OUTPUT_MATRIX.name}  (gzip-compressed pickle)...")
    t_save = time.time()
    df.to_pickle(OUTPUT_MATRIX, compression="gzip")
    log(f"  Saved.  File size: {OUTPUT_MATRIX.stat().st_size / 1e6:.1f} MB")
    log(f"  Save time: {time.time() - t_save:.1f}s")
    log()
    log("  To load in subsequent scripts:")
    log("    import pandas as pd")
    log("    counts = pd.read_pickle('results/counts_filtered_224.pkl.gz')")
    log(f"    # shape: {df.shape}")

    # -----------------------------------------------------------------------
    # STEP 9 — Save per-gene preprocessing summary CSV
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 9: Export per-gene preprocessing summary")
    log(hr())

    for i, (s, flag, reason) in enumerate(
            zip(per_gene_stats, keep_flags, filter_reason)):
        s["filter_passed"]   = flag
        s["filter_reason"]   = reason
        s["pct_nonzero_tumor"]  = round(100 * s["n_nonzero_tumor"]  / n_tumors,  2)
        s["pct_nonzero_normal"] = round(100 * s["n_nonzero_normal"] / n_normals, 2)
        s["pct_above5_tumor"]   = round(100 * s["n_above5_tumor"]   / n_tumors,  2)
        s["pct_above5_normal"]  = round(100 * s["n_above5_normal"]  / n_normals, 2)

    fieldnames = list(per_gene_stats[0].keys())
    with open(OUTPUT_SUMMARY, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(per_gene_stats)

    log(f"  ✓ Per-gene summary  → {OUTPUT_SUMMARY.name}")
    log(f"    Rows: {len(per_gene_stats)}  (one per original gene)")

    # -----------------------------------------------------------------------
    # STEP 10 — Final summary and next-step guidance
    # -----------------------------------------------------------------------
    log()
    log(hr("═"))
    log("  FINAL SUMMARY")
    log(hr("═"))

    elapsed = time.time() - t_start

    log()
    log(f"  Input file          : {EXPR_FILE.name}")
    log(f"  Input dimensions    : {n_genes_raw} genes × {len(matrix_barcodes)} samples")
    log(f"  Paired manifest     : {n_pairs} pairs  ({n_samples} samples)")
    log()
    log(f"  ┌── Sample subset ───────────────────────────────────────────────")
    log(f"  │   Barcodes validated in matrix  : {n_samples} / {n_samples}")
    log(f"  │   Barcodes missing              : 0")
    log(f"  │   Subset dimensions (pre-filter): {n_genes_raw} genes × {n_samples} samples")
    log(f"  └────────────────────────────────────────────────────────────────")
    log()
    log(f"  ┌── Filtering results ───────────────────────────────────────────")
    log(f"  │   Rule: count >= {MIN_COUNT} in >= {MIN_SAMPLES} samples in at least 1 group")
    log(f"  │   Genes before filtering  : {n_genes_raw:>6}")
    log(f"  │   Genes after filtering   : {n_kept:>6}  ({100*n_kept/n_genes_raw:.1f}%)")
    log(f"  │   Genes removed           : {n_removed:>6}  ({100*n_removed/n_genes_raw:.1f}%)")
    log(f"  │     All-zero in all 224   :    {n_all_zero:>4}")
    log(f"  │     Below threshold       : {n_removed - n_all_zero:>6}")
    log(f"  └────────────────────────────────────────────────────────────────")
    log()
    log(f"  ┌── Output matrix ───────────────────────────────────────────────")
    log(f"  │   File     : {OUTPUT_MATRIX.name}")
    log(f"  │   Shape    : {n_kept} genes × {n_samples} samples")
    log(f"  │   Dtype    : float32")
    log(f"  │   NaN vals : {n_nan}")
    log(f"  │   Size     : {OUTPUT_MATRIX.stat().st_size / 1e6:.1f} MB  (compressed)")
    log(f"  │   Format   : gzip-compressed pandas pickle")
    log(f"  └────────────────────────────────────────────────────────────────")
    log()
    log(f"  ┌── Data-quality observations ───────────────────────────────────")
    log(f"  │   No duplicate barcodes in manifest  : True")
    log(f"  │   All 224 barcodes found in matrix   : True")
    log(f"  │   No duplicate gene IDs              : {len(dup_ids) == 0}")
    log(f"  │   No negative values in matrix       : {n_has_neg == 0}")
    log(f"  │   RSEM expected counts confirmed     : {audit_fractional > 0}")
    log(f"  │   No NaN in output matrix            : {n_nan == 0}")
    log(f"  └────────────────────────────────────────────────────────────────")
    log()
    log("  Recommended next step:")
    log("    Run src/04_dge_analysis.py to perform differential expression")
    log("    testing using:")
    log("      Input   : results/counts_filtered_224.pkl.gz")
    log("      Method  : limma-voom with paired design")
    log("      Design  : ~ patient + condition  (blocks on patient ID,")
    log("                 tests the condition effect: tumor vs normal)")
    log("      Requires: rpy2 (for R's limma) or PyDESeq2 (pure Python)")
    log()
    log(f"  Total elapsed time : {elapsed:.1f}s")
    log(hr("═"))

    # Save report
    OUTPUT_REPORT.write_text("\n".join(log_lines), encoding="utf-8")
    print(f"\n  ✓ Full report saved  → {OUTPUT_REPORT.name}")

    # Quick verification load
    print()
    print("  Verification: re-loading saved matrix to confirm integrity...")
    df_check = pd.read_pickle(OUTPUT_MATRIX)
    assert df_check.shape == (n_kept, n_samples), \
        f"Shape mismatch on reload: {df_check.shape}"
    assert list(df_check.columns[:3]) == ordered_barcodes[:3], \
        "Column order mismatch on reload"
    print(f"  ✓ Reload OK: shape={df_check.shape}, dtype={df_check.dtypes.iloc[0]}")
    print(f"  ✓ First 3 columns: {list(df_check.columns[:3])}")
    print(f"  ✓ First 3 gene IDs: {list(df_check.index[:3])}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    try:
        main()
    except AssertionError as e:
        print(f"\n  ASSERTION FAILED: {e}", file=sys.stderr)
        sys.exit(1)
    except KeyboardInterrupt:
        print("\n  Interrupted.")
        sys.exit(0)
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(1)

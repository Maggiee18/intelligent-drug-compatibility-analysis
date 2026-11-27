"""
01_inspect_mrna.py
==================
TCGA-BRCA mRNAseq Dataset Inspection Script
--------------------------------------------
Purpose:
    Inspect all 13 mRNAseq expression files without modifying them.
    Reports dimensions, data types, sample groups, paired patients,
    missing values, duplicate IDs, and cross-file consistency.

Outputs (written to results/inspection/):
    - inspection_summary.txt      : human-readable full report
    - file_inventory.csv          : per-file metadata table
    - sample_groups.csv           : per-sample barcode classification
    - paired_patients.csv         : patients with both tumor and normal
    - cross_file_consistency.csv  : sample overlap across key matrices

Usage:
    python src/01_inspect_mrna.py

Memory strategy:
    - Files are opened one at a time and closed before the next is opened.
    - Only the header row and a few data rows are read for large matrices.
    - Full column/row counts are obtained via efficient line-counting,
      not by loading the entire matrix into a DataFrame.
    - Peak RAM usage is well under 500 MB even for the largest files.

Author: UROP - Intelligent Drug Compatibility Analysis System
"""

import os
import csv
import sys
import re
from pathlib import Path
from collections import defaultdict

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

WORKSPACE = Path(r"c:\Intelligent drug compatability analysis")
MRNA_DIR  = (
    WORKSPACE
    / "mRNAseq"
    / "gdac.broadinstitute.org_BRCA.mRNAseq_Preprocess.Level_3.2016012800.0.0"
)
RESULTS_DIR = WORKSPACE / "results" / "inspection"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# File registry — known metadata for each of the 13 mRNAseq files
# ---------------------------------------------------------------------------

FILE_REGISTRY = [
    {
        "filename": "BRCA.mRNAseq_raw_counts.txt",
        "pipeline": "v1",
        "data_type": "raw_counts",
        "value_description": "Integer read counts per gene (RPKM pipeline)",
        "suitable_for_dge": "DESeq2 / edgeR / limma-voom (integer counts)",
        "note": "Older pipeline; fewer samples than UNCv2",
    },
    {
        "filename": "BRCA.mRNAseq_RPKM.txt",
        "pipeline": "v1",
        "data_type": "RPKM",
        "value_description": "Reads Per Kilobase per Million (RPKM) — normalised",
        "suitable_for_dge": "NOT directly suitable (pre-normalised)",
        "note": "Use only for exploratory visualisation",
    },
    {
        "filename": "BRCA.mRNAseq_RPKM_log2.txt",
        "pipeline": "v1",
        "data_type": "log2_RPKM",
        "value_description": "log2(RPKM+1) — log-transformed normalised expression",
        "suitable_for_dge": "limma-trend (pre-log data)",
        "note": "Contains negative values for low-expressed genes",
    },
    {
        "filename": "BRCA.mRNAseq_RPKM_Z_Score.txt",
        "pipeline": "v1",
        "data_type": "Z_score",
        "value_description": "Z-score of log2(RPKM) across samples",
        "suitable_for_dge": "NOT suitable (standardised; no mean/variance info)",
        "note": "For clustering only",
    },
    {
        "filename": "BRCA.mRNAseq_RPKM_log2_PARADIGM.txt",
        "pipeline": "v1",
        "data_type": "log2_RPKM_PARADIGM",
        "value_description": "log2(RPKM+1) filtered for PARADIGM pathway analysis",
        "suitable_for_dge": "NOT suitable (subset; pathway use only)",
        "note": "Subset of RPKM_log2",
    },
    {
        "filename": "BRCA.mRNAseq_median_length_normalized.txt",
        "pipeline": "v1",
        "data_type": "median_length_normalized",
        "value_description": "Counts divided by median gene length across samples",
        "suitable_for_dge": "NOT directly suitable (intermediate normalisation)",
        "note": "Do not use as raw counts for count-based methods",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_raw_counts.txt",
        "pipeline": "UNCv2",
        "data_type": "RSEM_expected_counts",
        "value_description": "RSEM expected counts (fractional — not true integers)",
        "suitable_for_dge": "limma-voom (preferred); DESeq2 after rounding",
        "note": "Largest sample set; best for DGE. Fractional due to RSEM multi-mapping",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_RSEM_all.txt",
        "pipeline": "UNCv2",
        "data_type": "RSEM_all",
        "value_description": "Full RSEM output (expected counts, TPM, FPKM per gene)",
        "suitable_for_dge": "Use TPM column only for exploratory analysis",
        "note": "Contains multiple value types; requires column parsing",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_RSEM_normalized_log2.txt",
        "pipeline": "UNCv2",
        "data_type": "RSEM_normalized_log2",
        "value_description": "log2(RSEM_normalized_count + 1); NA = zero expression",
        "suitable_for_dge": "limma-trend; heatmaps; PCA",
        "note": "NA values represent unexpressed genes; replace with 0 before analysis",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_RSEM_normalized_log2_PARADIGM.txt",
        "pipeline": "UNCv2",
        "data_type": "RSEM_normalized_log2_PARADIGM",
        "value_description": "RSEM log2 filtered for PARADIGM pathway analysis",
        "suitable_for_dge": "NOT suitable (subset; pathway use only)",
        "note": "Subset of RSEM_normalized_log2",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_RSEM_Z_Score.txt",
        "pipeline": "UNCv2",
        "data_type": "Z_score",
        "value_description": "Z-score of RSEM log2 normalised counts",
        "suitable_for_dge": "NOT suitable (standardised)",
        "note": "For clustering and visualisation only",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_scaled_estimate.txt",
        "pipeline": "UNCv2",
        "data_type": "RSEM_scaled_estimate",
        "value_description": "RSEM scaled estimate (proportional to TPM; very small floats ~1e-7)",
        "suitable_for_dge": "NOT suitable (proportional; not counts)",
        "note": "Can be multiplied by 1e6 to approximate TPM",
    },
    {
        "filename": "BRCA.uncv2.mRNAseq_geneid_transcriptid_mapping.txt",
        "pipeline": "UNCv2",
        "data_type": "annotation",
        "value_description": "Gene ID → UCSC transcript ID mapping",
        "suitable_for_dge": "Auxiliary annotation (not expression data)",
        "note": "Use for gene-level annotation lookup",
    },
]

# Files that are expression matrices (skip the annotation file for matrix checks)
MATRIX_FILES = [f for f in FILE_REGISTRY if f["data_type"] != "annotation"]

# The two primary candidates for DGE — we check cross-sample consistency here
PRIMARY_FILES = [
    "BRCA.uncv2.mRNAseq_raw_counts.txt",
    "BRCA.mRNAseq_raw_counts.txt",
    "BRCA.uncv2.mRNAseq_RSEM_normalized_log2.txt",
    "BRCA.mRNAseq_RPKM_log2.txt",
]

# ---------------------------------------------------------------------------
# TCGA barcode parsing
# ---------------------------------------------------------------------------

SAMPLE_TYPE_CODES = {
    "01": "Primary Solid Tumor",
    "02": "Recurrent Solid Tumor",
    "03": "Primary Blood Derived Cancer - Peripheral Blood",
    "05": "Additional - New Primary",
    "06": "Metastatic",
    "07": "Additional Metastatic",
    "10": "Blood Derived Normal",
    "11": "Solid Tissue Normal",
    "12": "Buccal Cell Normal",
    "13": "EBV Immortalized Normal",
    "14": "Bone Marrow Normal",
    "20": "Control Analyte",
    "40": "Recurrent Blood Derived Cancer - Peripheral Blood",
    "50": "Cell Lines",
    "60": "Primary Xenograft Tissue",
    "61": "Cell Line Derived Xenograft Tissue",
}


def parse_tcga_barcode(barcode: str) -> dict:
    """
    Parse a TCGA sample barcode into its constituent fields.

    TCGA barcode format:
        TCGA - TSS - Participant - Sample(2) Vial(1) - ...
        e.g.  TCGA - BH  - A0AY    - 01              A

    Returns a dict with keys:
        project, tss, participant, sample_code, sample_type_label,
        patient_id, is_tumor, is_normal, is_metastatic
    """
    parts = barcode.strip().split("-")
    result = {
        "barcode": barcode,
        "project":     parts[0] if len(parts) > 0 else "",
        "tss":         parts[1] if len(parts) > 1 else "",
        "participant": parts[2] if len(parts) > 2 else "",
        "sample_code": parts[3][:2] if len(parts) > 3 else "",
        "vial":        parts[3][2:] if len(parts) > 3 and len(parts[3]) > 2 else "",
        "patient_id":  "-".join(parts[:3]) if len(parts) >= 3 else barcode,
    }
    code = result["sample_code"]
    result["sample_type_label"] = SAMPLE_TYPE_CODES.get(code, f"Unknown ({code})")
    result["is_tumor"]      = (code == "01")
    result["is_normal"]     = (code == "11")
    result["is_metastatic"] = (code == "06")
    return result


def looks_like_barcode(value: str) -> bool:
    """Return True if value looks like a TCGA sample barcode."""
    return bool(re.match(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}", value))

# ---------------------------------------------------------------------------
# File-level inspection helpers (memory-efficient)
# ---------------------------------------------------------------------------

def count_lines(filepath: Path) -> int:
    """Count total lines in a file without loading it into memory."""
    count = 0
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        for _ in fh:
            count += 1
    return count


def read_header_and_sample_rows(filepath: Path, n_data_rows: int = 3) -> tuple:
    """
    Read only the header line and the first n_data_rows data lines.
    Returns (header_fields, data_rows_as_lists).
    Handles both tab-separated and the occasional space-separated header.
    """
    header_fields = []
    data_rows = []
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            line = line.rstrip("\n")
            if i == 0:
                header_fields = line.split("\t")
            elif 1 <= i <= n_data_rows:
                data_rows.append(line.split("\t"))
            else:
                break
    return header_fields, data_rows


def detect_value_stats(data_rows: list, skip_col: int = 1) -> dict:
    """
    Given a list of data rows (list of string lists), examine numeric values
    starting from column `skip_col` (skipping the row-identifier column).
    Returns stats: has_negatives, has_fractions, has_na, min_seen, max_seen,
                   all_integer, zero_count, total_checked.
    """
    has_negatives  = False
    has_fractions  = False
    has_na         = False
    min_seen       = float("inf")
    max_seen       = float("-inf")
    all_integer    = True
    zero_count     = 0
    total_checked  = 0

    for row in data_rows:
        for cell in row[skip_col:]:
            cell = cell.strip()
            if cell in ("", "NA", "NaN", "nan", "null", "NULL"):
                has_na = True
                continue
            try:
                val = float(cell)
            except ValueError:
                continue
            total_checked += 1
            if val < 0:
                has_negatives = True
            if val == 0:
                zero_count += 1
            if val != int(val):
                has_fractions = True
                all_integer = False
            if val < min_seen:
                min_seen = val
            if val > max_seen:
                max_seen = val

    return {
        "has_negatives": has_negatives,
        "has_fractions": has_fractions,
        "has_na": has_na,
        "min_seen": round(min_seen, 6) if min_seen != float("inf") else None,
        "max_seen": round(max_seen, 6) if max_seen != float("-inf") else None,
        "all_integer": all_integer,
        "zero_count": zero_count,
        "total_checked": total_checked,
    }


def scan_full_na_count(filepath: Path, skip_rows: int = 1) -> int:
    """
    Count total NA/missing cells in the file by streaming line-by-line.
    Skips the first `skip_rows` header lines.
    Returns total NA cell count.
    """
    na_tokens = {"NA", "NaN", "nan", "null", "NULL", ""}
    na_count = 0
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i < skip_rows:
                continue
            for cell in line.rstrip("\n").split("\t")[1:]:  # skip row-id column
                if cell.strip() in na_tokens:
                    na_count += 1
    return na_count


def extract_all_sample_barcodes(filepath: Path) -> list:
    """
    Read only the first line of a file and return all column names that
    look like TCGA barcodes.
    """
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    return [col for col in header[1:] if looks_like_barcode(col)]


def check_gene_id_duplicates(filepath: Path, skip_rows: int = 1) -> tuple:
    """
    Stream through a file and collect all row-identifier values (column 0).
    Returns (total_genes, duplicate_count, sample_duplicate_ids).
    """
    seen = {}
    row_count = 0
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i < skip_rows:
                continue
            row_id = line.split("\t")[0].strip()
            row_count += 1
            seen[row_id] = seen.get(row_id, 0) + 1

    duplicates = {k: v for k, v in seen.items() if v > 1}
    # Return at most 5 examples of duplicates
    sample_dups = dict(list(duplicates.items())[:5])
    return row_count, len(duplicates), sample_dups

# ---------------------------------------------------------------------------
# Cross-file sample consistency
# ---------------------------------------------------------------------------

def sample_set_overlap(sets_dict: dict) -> dict:
    """
    Given {filename: set_of_barcodes}, compute pairwise overlap statistics.
    Returns a summary dict.
    """
    names = list(sets_dict.keys())
    results = []
    for i, a in enumerate(names):
        for b in names[i+1:]:
            sa = sets_dict[a]
            sb = sets_dict[b]
            shared = len(sa & sb)
            only_a = len(sa - sb)
            only_b = len(sb - sa)
            results.append({
                "file_a": a,
                "file_b": b,
                "samples_in_a": len(sa),
                "samples_in_b": len(sb),
                "shared": shared,
                "only_in_a": only_a,
                "only_in_b": only_b,
            })
    return results

# ---------------------------------------------------------------------------
# Report writers
# ---------------------------------------------------------------------------

def write_csv(filepath: Path, rows: list, fieldnames: list = None):
    """Write a list of dicts to CSV.

    Collects the union of all keys across every row so that rows with
    different structures (e.g. annotation vs. matrix rows) are written
    safely with missing fields left blank.
    """
    if not rows:
        return
    if fieldnames is None:
        # Union of all keys, preserving insertion order
        seen = {}
        for row in rows:
            for k in row:
                seen[k] = None
        fieldnames = list(seen.keys())
    with open(filepath, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore",
                                restval="")
        writer.writeheader()
        writer.writerows(rows)


def hr(char: str = "─", width: int = 72) -> str:
    return char * width

# ---------------------------------------------------------------------------
# Main inspection routine
# ---------------------------------------------------------------------------

def main():
    log_lines = []   # accumulated text for the summary report

    def log(msg: str = ""):
        print(msg)
        log_lines.append(msg)

    log(hr("═"))
    log("  TCGA-BRCA mRNAseq Dataset Inspection Report")
    log("  UROP: Intelligent Drug Compatibility Analysis System")
    log(hr("═"))
    log(f"  Data directory : {MRNA_DIR}")
    log(f"  Results saved  : {RESULTS_DIR}")
    log()

    # -----------------------------------------------------------------------
    # SECTION 1 — File inventory: dimensions, data types, value characteristics
    # -----------------------------------------------------------------------
    log(hr())
    log("  SECTION 1: File Inventory")
    log(hr())

    inventory_rows = []   # for file_inventory.csv

    for entry in FILE_REGISTRY:
        fname = entry["filename"]
        fpath = MRNA_DIR / fname

        log()
        log(f"  ┌─ {fname}")

        if not fpath.exists():
            log(f"  │   ⚠  FILE NOT FOUND")
            log(f"  └{'─'*60}")
            inventory_rows.append({"filename": fname, "exists": False})
            continue

        # --- File size ---
        size_bytes = fpath.stat().st_size
        size_mb = size_bytes / (1024 ** 2)

        # --- Annotation file: special handling ---
        if entry["data_type"] == "annotation":
            line_count = count_lines(fpath)
            header, data_rows = read_header_and_sample_rows(fpath, n_data_rows=3)
            log(f"  │   Type        : {entry['data_type']}")
            log(f"  │   Size        : {size_mb:.2f} MB")
            log(f"  │   Rows        : {line_count - 1} gene entries (excl. header)")
            log(f"  │   Columns     : {len(header)}")
            log(f"  │   Note        : {entry['note']}")
            log(f"  └{'─'*60}")
            inventory_rows.append({
                "filename": fname,
                "exists": True,
                "pipeline": entry["pipeline"],
                "data_type": entry["data_type"],
                "size_mb": round(size_mb, 2),
                "n_genes": line_count - 1,
                "n_samples": len(header) - 1,
                "suitable_for_dge": entry["suitable_for_dge"],
                "has_negatives": "",
                "has_fractions": "",
                "has_na": "",
                "min_value": "",
                "max_value": "",
                "all_integer": "",
                "n_duplicate_gene_ids": "",
                "note": entry["note"],
            })
            continue

        # --- Count lines (= genes + 1 header) ---
        # For large files use the streaming counter
        total_lines = count_lines(fpath)
        n_genes_approx = total_lines - 1   # subtract header row

        # --- Read header + 5 data rows ---
        header, data_rows = read_header_and_sample_rows(fpath, n_data_rows=5)
        n_cols = len(header)
        # First column is the gene/row identifier; remainder are sample barcodes
        n_samples = n_cols - 1

        # --- Classify value type from the first few data rows ---
        vstats = detect_value_stats(data_rows, skip_col=1)

        # --- Count NA values (stream full file for RSEM log2 and Z-score files,
        #     which are known to have NAs; skip for others to save time) ---
        if entry["data_type"] in ("RSEM_normalized_log2",
                                   "RSEM_normalized_log2_PARADIGM",
                                   "Z_score",
                                   "log2_RPKM",
                                   "RSEM_Z_score"):
            log(f"  │   Scanning full file for NA values (streaming)…")
            na_count = scan_full_na_count(fpath, skip_rows=1)
        else:
            # For raw count files, NAs are not expected — just flag from sample rows
            na_count = "see sample rows" if vstats["has_na"] else 0

        # --- Gene-ID duplicate check (stream) ---
        n_genes, n_dup_genes, sample_dup_ids = check_gene_id_duplicates(fpath, skip_rows=1)

        # --- Sample barcode check ---
        sample_barcodes = [col for col in header[1:] if looks_like_barcode(col)]
        n_barcodes_valid = len(sample_barcodes)
        n_barcodes_invalid = n_samples - n_barcodes_valid

        # --- Log the findings ---
        log(f"  │   Pipeline    : {entry['pipeline']}")
        log(f"  │   Data type   : {entry['data_type']}")
        log(f"  │   Size        : {size_mb:.2f} MB  ({size_bytes:,} bytes)")
        log(f"  │   Dimensions  : {n_genes} genes  ×  {n_samples} samples")
        log(f"  │   Valid TCGA barcodes in header : {n_barcodes_valid}")
        if n_barcodes_invalid > 0:
            non_barcode = [c for c in header[1:] if not looks_like_barcode(c)]
            log(f"  │   Non-barcode columns           : {n_barcodes_invalid} → {non_barcode[:5]}")
        log(f"  │   Duplicate gene IDs : {n_dup_genes}")
        if sample_dup_ids:
            log(f"  │     Examples         : {list(sample_dup_ids.keys())}")
        log(f"  │   Values")
        log(f"  │     Has negative values  : {vstats['has_negatives']}")
        log(f"  │     Has fractional values: {vstats['has_fractions']}")
        log(f"  │     All values integer   : {vstats['all_integer']}")
        log(f"  │     Has NA / missing     : {vstats['has_na']}")
        log(f"  │     Full-file NA count   : {na_count}")
        log(f"  │     Min value (sample)   : {vstats['min_seen']}")
        log(f"  │     Max value (sample)   : {vstats['max_seen']}")
        log(f"  │   Suitable for DGE : {entry['suitable_for_dge']}")
        log(f"  │   Note             : {entry['note']}")

        # --- Print row-identifier samples ---
        log(f"  │   Gene ID format (first 3 rows):")
        for dr in data_rows[:3]:
            gene_id = dr[0] if dr else ""
            log(f"  │     {gene_id}")

        log(f"  └{'─'*60}")

        inventory_rows.append({
            "filename": fname,
            "exists": True,
            "pipeline": entry["pipeline"],
            "data_type": entry["data_type"],
            "size_mb": round(size_mb, 2),
            "n_genes": n_genes,
            "n_samples": n_samples,
            "n_valid_barcodes": n_barcodes_valid,
            "suitable_for_dge": entry["suitable_for_dge"],
            "has_negatives": vstats["has_negatives"],
            "has_fractions": vstats["has_fractions"],
            "has_na_in_sample": vstats["has_na"],
            "full_file_na_count": na_count,
            "min_value": vstats["min_seen"],
            "max_value": vstats["max_seen"],
            "all_integer": vstats["all_integer"],
            "n_duplicate_gene_ids": n_dup_genes,
            "note": entry["note"],
        })

    write_csv(RESULTS_DIR / "file_inventory.csv", inventory_rows)
    log()
    log(f"  → Saved: results/inspection/file_inventory.csv")

    # -----------------------------------------------------------------------
    # SECTION 2 — Sample group classification
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  SECTION 2: Sample Group Classification")
    log("  (Using BRCA.uncv2.mRNAseq_raw_counts.txt — largest sample set)")
    log(hr())

    primary_file = MRNA_DIR / "BRCA.uncv2.mRNAseq_raw_counts.txt"
    old_file     = MRNA_DIR / "BRCA.mRNAseq_raw_counts.txt"

    # --- Parse barcodes from the UNCv2 file ---
    barcodes_uncv2 = extract_all_sample_barcodes(primary_file)
    parsed_uncv2   = [parse_tcga_barcode(b) for b in barcodes_uncv2]

    # --- Count groups ---
    tumors      = [p for p in parsed_uncv2 if p["is_tumor"]]
    normals     = [p for p in parsed_uncv2 if p["is_normal"]]
    metastatic  = [p for p in parsed_uncv2 if p["is_metastatic"]]
    other       = [p for p in parsed_uncv2
                   if not p["is_tumor"] and not p["is_normal"] and not p["is_metastatic"]]

    log()
    log(f"  File: BRCA.uncv2.mRNAseq_raw_counts.txt")
    log(f"  Total sample columns : {len(parsed_uncv2)}")
    log(f"  Primary tumor  (-01) : {len(tumors)}")
    log(f"  Solid normal   (-11) : {len(normals)}")
    log(f"  Metastatic     (-06) : {len(metastatic)}")
    log(f"  Other                : {len(other)}")
    if other:
        other_codes = set(p["sample_code"] for p in other)
        log(f"    Other codes seen   : {sorted(other_codes)}")

    # --- Unique patients ---
    patient_ids_uncv2 = set(p["patient_id"] for p in parsed_uncv2)
    log(f"  Unique patients      : {len(patient_ids_uncv2)}")

    # --- Also parse the v1 raw counts file for comparison ---
    barcodes_v1 = extract_all_sample_barcodes(old_file)
    parsed_v1   = [parse_tcga_barcode(b) for b in barcodes_v1]
    tumors_v1   = [p for p in parsed_v1 if p["is_tumor"]]
    normals_v1  = [p for p in parsed_v1 if p["is_normal"]]
    patient_ids_v1 = set(p["patient_id"] for p in parsed_v1)

    log()
    log(f"  File: BRCA.mRNAseq_raw_counts.txt  (older pipeline, for comparison)")
    log(f"  Total sample columns : {len(parsed_v1)}")
    log(f"  Primary tumor  (-01) : {len(tumors_v1)}")
    log(f"  Solid normal   (-11) : {len(normals_v1)}")
    log(f"  Unique patients      : {len(patient_ids_v1)}")

    # --- Save full sample group table for UNCv2 ---
    sample_group_rows = []
    for p in parsed_uncv2:
        row = {
            "barcode":           p["barcode"],
            "patient_id":        p["patient_id"],
            "tss":               p["tss"],
            "participant":       p["participant"],
            "sample_code":       p["sample_code"],
            "sample_type":       p["sample_type_label"],
            "is_tumor":          p["is_tumor"],
            "is_normal":         p["is_normal"],
            "is_metastatic":     p["is_metastatic"],
            "source_file":       "BRCA.uncv2.mRNAseq_raw_counts.txt",
        }
        sample_group_rows.append(row)
    write_csv(RESULTS_DIR / "sample_groups.csv", sample_group_rows)
    log()
    log(f"  → Saved: results/inspection/sample_groups.csv")

    # -----------------------------------------------------------------------
    # SECTION 3 — Paired patient identification
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  SECTION 3: Paired Patient Identification")
    log("  (Patients with both primary tumor -01 and solid tissue normal -11)")
    log(hr())

    # Build patient → list of sample codes (from UNCv2)
    patient_to_samples = defaultdict(list)
    for p in parsed_uncv2:
        patient_to_samples[p["patient_id"]].append({
            "barcode":     p["barcode"],
            "sample_code": p["sample_code"],
            "sample_type": p["sample_type_label"],
            "is_tumor":    p["is_tumor"],
            "is_normal":   p["is_normal"],
        })

    paired_patients   = []
    tumor_only_count  = 0
    normal_only_count = 0
    multi_tumor       = 0   # patients with >1 tumor sample

    for pid, samples in patient_to_samples.items():
        has_tumor  = any(s["is_tumor"]  for s in samples)
        has_normal = any(s["is_normal"] for s in samples)
        n_tumors   = sum(1 for s in samples if s["is_tumor"])
        n_normals  = sum(1 for s in samples if s["is_normal"])

        if has_tumor and has_normal:
            tumor_barcodes  = [s["barcode"] for s in samples if s["is_tumor"]]
            normal_barcodes = [s["barcode"] for s in samples if s["is_normal"]]
            paired_patients.append({
                "patient_id":      pid,
                "n_tumor_samples": n_tumors,
                "n_normal_samples": n_normals,
                "tumor_barcodes":  "; ".join(tumor_barcodes),
                "normal_barcodes": "; ".join(normal_barcodes),
            })
        elif has_tumor and not has_normal:
            tumor_only_count += 1
        elif has_normal and not has_tumor:
            normal_only_count += 1

        if n_tumors > 1:
            multi_tumor += 1

    log()
    log(f"  Patients with tumor + normal (paired) : {len(paired_patients)}")
    log(f"  Patients with tumor only              : {tumor_only_count}")
    log(f"  Patients with normal only             : {normal_only_count}")
    log(f"  Patients with >1 tumor sample         : {multi_tumor}")
    log()
    log(f"  Sample of paired patients (first 10):")
    log(f"  {'Patient ID':<20}  {'Tumors':>6}  {'Normals':>7}")
    log(f"  {'-'*20}  {'-'*6}  {'-'*7}")
    for pp in paired_patients[:10]:
        log(f"  {pp['patient_id']:<20}  {pp['n_tumor_samples']:>6}  {pp['n_normal_samples']:>7}")

    write_csv(RESULTS_DIR / "paired_patients.csv", paired_patients)
    log()
    log(f"  → Saved: results/inspection/paired_patients.csv")

    # -----------------------------------------------------------------------
    # SECTION 4 — Cross-file sample consistency
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  SECTION 4: Cross-File Sample Consistency")
    log(f"  (Checking {len(PRIMARY_FILES)} primary candidate files)")
    log(hr())

    barcode_sets = {}
    for fname in PRIMARY_FILES:
        fpath = MRNA_DIR / fname
        if fpath.exists():
            bc = set(extract_all_sample_barcodes(fpath))
            barcode_sets[fname] = bc
            log(f"  {fname}")
            log(f"    Samples: {len(bc)}")

    overlap_rows = sample_set_overlap(barcode_sets)

    log()
    log(f"  Pairwise sample overlap between primary files:")
    log(f"  {'File A':<50}  {'File B':<50}  {'Shared':>6}  {'Only A':>6}  {'Only B':>6}")
    log(f"  {'-'*50}  {'-'*50}  {'-'*6}  {'-'*6}  {'-'*6}")
    for row in overlap_rows:
        fa = row["file_a"][:48]
        fb = row["file_b"][:48]
        log(f"  {fa:<50}  {fb:<50}  {row['shared']:>6}  {row['only_in_a']:>6}  {row['only_in_b']:>6}")

    write_csv(RESULTS_DIR / "cross_file_consistency.csv", overlap_rows)
    log()
    log(f"  → Saved: results/inspection/cross_file_consistency.csv")

    # -----------------------------------------------------------------------
    # SECTION 5 — Gene identifier inspection
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  SECTION 5: Gene Identifier Format Analysis")
    log("  (Using BRCA.uncv2.mRNAseq_raw_counts.txt)")
    log(hr())

    header_uncv2, data_rows_uncv2 = read_header_and_sample_rows(primary_file, n_data_rows=20)
    gene_ids = [row[0] for row in data_rows_uncv2 if row]

    # Classify gene ID formats
    pipe_format    = sum(1 for g in gene_ids if "|" in g and not g.startswith("?"))
    unknown_format = sum(1 for g in gene_ids if g.startswith("?"))
    clean_symbol   = sum(1 for g in gene_ids if "|" not in g and not g.startswith("?"))

    log()
    log(f"  Gene ID samples (first 20):")
    for g in gene_ids[:20]:
        parts = g.split("|")
        if len(parts) == 2:
            symbol, entrez = parts
            fmt = f"Symbol='{symbol}'  EntrezID='{entrez}'"
        else:
            fmt = g
        log(f"    {g:<35}  →  {fmt}")

    log()
    log(f"  Gene ID format summary (sample of 20 rows):")
    log(f"    Symbol|EntrezID format : {pipe_format}")
    log(f"    Unknown (?|ID) format  : {unknown_format}")
    log(f"    Plain symbol           : {clean_symbol}")
    log()
    log("  NOTE: Genes with '?' as symbol (e.g. '?|100130426') have no")
    log("  assigned gene symbol and should be filtered before DGE analysis.")

    # -----------------------------------------------------------------------
    # SECTION 6 — Data value samples (per candidate file)
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  SECTION 6: Representative Data Value Samples")
    log(hr())

    sample_files = [
        ("BRCA.uncv2.mRNAseq_raw_counts.txt",        "RSEM expected counts",    3),
        ("BRCA.mRNAseq_raw_counts.txt",               "Integer raw counts",      3),
        ("BRCA.uncv2.mRNAseq_RSEM_normalized_log2.txt","RSEM log2 normalised",   3),
        ("BRCA.mRNAseq_RPKM_log2.txt",                "RPKM log2",               3),
    ]

    for fname, label, n_rows in sample_files:
        fpath = MRNA_DIR / fname
        if not fpath.exists():
            continue
        hdr, drows = read_header_and_sample_rows(fpath, n_data_rows=n_rows)
        # Show first 5 sample columns only
        sample_cols = [c for c in hdr[1:6] if looks_like_barcode(c)]
        log()
        log(f"  {fname}  [{label}]")
        log(f"  {'Gene ID':<30}  " + "  ".join(f"{c[-7:]:<12}" for c in sample_cols))
        log(f"  {'-'*30}  " + "  ".join(f"{'-'*12}" for _ in sample_cols))
        for dr in drows[:n_rows]:
            gene_id = dr[0][:29] if dr else ""
            col_idx = [hdr.index(c) for c in sample_cols if c in hdr]
            vals = [dr[ci] if ci < len(dr) else "N/A" for ci in col_idx]
            log(f"  {gene_id:<30}  " + "  ".join(f"{v:<12}" for v in vals))

    # -----------------------------------------------------------------------
    # SECTION 7 — Summary and recommendations
    # -----------------------------------------------------------------------
    log()
    log(hr("═"))
    log("  SECTION 7: Summary and Recommendations")
    log(hr("═"))

    n_paired = len(paired_patients)
    n_tumors_uncv2  = len(tumors)
    n_normals_uncv2 = len(normals)
    n_meta_uncv2    = len(metastatic)

    log()
    log("  ┌─ Dataset Summary (BRCA.uncv2.mRNAseq_raw_counts.txt)")
    log(f"  │   Total samples     : {len(parsed_uncv2)}")
    log(f"  │   Primary tumors    : {n_tumors_uncv2}  (-01)")
    log(f"  │   Solid normals     : {n_normals_uncv2}  (-11)")
    log(f"  │   Metastatic        : {n_meta_uncv2}  (-06)")
    log(f"  │   Unique patients   : {len(patient_ids_uncv2)}")
    log(f"  │   Paired patients   : {n_paired}  (both tumor + normal)")
    log(f"  └{'─'*60}")
    log()
    log("  ┌─ Available Analysis Designs")
    log(f"  │   A. Unpaired  — all {n_tumors_uncv2} tumors vs all {n_normals_uncv2} normals")
    log(f"  │      Pros: maximum sample size; highest statistical power for")
    log(f"  │            detecting population-level differences")
    log(f"  │      Cons: inter-patient heterogeneity is a confounder")
    log(f"  │")
    log(f"  │   B. Paired  — {n_paired} matched tumor-normal pairs")
    log(f"  │      Pros: within-patient pairing removes inter-patient")
    log(f"  │            variability; stronger per-gene estimates")
    log(f"  │      Cons: smaller N; some normal tissue bias")
    log(f"  └{'─'*60}")
    log()
    log("  ┌─ Recommended Statistical Method")
    log("  │")
    log("  │   PRIMARY RECOMMENDATION: limma-voom (Python via rpy2 or R)")
    log("  │   ─────────────────────────────────────────────────────────")
    log("  │   Input file  : BRCA.uncv2.mRNAseq_raw_counts.txt")
    log("  │   Why voom?   :")
    log("  │     • RSEM expected counts are fractional; voom handles this")
    log("  │       natively without rounding loss")
    log("  │     • Supports both paired (blocking factor) and unpaired designs")
    log("  │     • Empirical Bayes shrinkage stabilises estimates for ~20K genes")
    log("  │     • Memory-efficient: no size constraints for 8 GB RAM")
    log("  │")
    log("  │   PURE-PYTHON ALTERNATIVE: PyDESeq2")
    log("  │   ─────────────────────────────────────────────────────────")
    log("  │   Input file  : BRCA.uncv2.mRNAseq_raw_counts.txt (rounded)")
    log("  │   Why?        :")
    log("  │     • No R dependency; runs entirely in Python")
    log("  │     • DESeq2-equivalent negative binomial model")
    log("  │     • Suitable for 8 GB RAM with chunked processing")
    log("  │")
    log("  │   AVOID:")
    log("  │     • Applying DESeq2/edgeR directly to fractional RSEM counts")
    log("  │       without rounding (violates model assumptions)")
    log("  │     • Using Z-score files for DGE (information about variance")
    log("  │       has been removed)")
    log("  └{'─'*60}")
    log()
    log("  ┌─ Next Steps")
    log("  │   1. Review results/inspection/sample_groups.csv to confirm")
    log("  │      the sample counts above")
    log("  │   2. Review results/inspection/paired_patients.csv to decide")
    log("  │      between paired and unpaired design")
    log("  │   3. Run src/02_group_samples.py to build the design matrix")
    log("  │      (sample metadata table used as input to the DGE method)")
    log("  │   4. Run src/03_preprocess.py to filter low-expressed genes")
    log("  │      and create the filtered count matrix (Parquet format)")
    log("  │   5. Run src/04_dge_analysis.py for differential expression")
    log("  └{'─'*60}")
    log()
    log(hr("═"))

    # -----------------------------------------------------------------------
    # Save full text report
    # -----------------------------------------------------------------------
    report_path = RESULTS_DIR / "inspection_summary.txt"
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(log_lines))
    print(f"\n  ✓ Full report saved: {report_path}")
    print(f"  ✓ CSV files saved in: {RESULTS_DIR}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\n  Interrupted by user.")
        sys.exit(0)
    except Exception as exc:
        import traceback
        print(f"\n  ERROR: {exc}")
        traceback.print_exc()
        sys.exit(1)

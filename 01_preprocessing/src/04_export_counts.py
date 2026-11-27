"""
04_export_counts.py
===================
Export Filtered Count Matrix to CSV
------------------------------------
Loads the gzip-compressed pickle produced by 03_preprocess.py and writes it
to a plain CSV file that R (limma-voom), PyDESeq2, or any other tool can read
without a Python dependency.

Input:
    results/counts_filtered_224.pkl.gz   -- 14080 genes × 224 samples, float32

Output:
    results/counts_filtered_224.csv      -- gene_id column + 224 sample columns
                                            one row per gene, no extra index column

Validation:
    The output CSV is read back and its shape, index (gene IDs), and column
    names are compared against the source DataFrame. The script exits with a
    non-zero status and a clear message if any check fails.

Usage:
    cd "c:\\Intelligent drug compatability analysis"
    python src/04_export_counts.py

Author: UROP -- Intelligent Drug Compatibility Analysis System
"""

import sys
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------------------
# Paths  (all relative to the project root where the script is run from)
# ---------------------------------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parent.parent   # .../Intelligent drug...
RESULTS      = PROJECT_ROOT / "results"

INPUT_PKL    = RESULTS / "counts_filtered_224.pkl.gz"
OUTPUT_CSV   = RESULTS / "counts_filtered_224.csv"

# Expected dimensions — fail fast if preprocessing output has changed
EXPECTED_GENES   = 14_080
EXPECTED_SAMPLES = 224


# ---------------------------------------------------------------------------
# Helper: print a clearly labelled section header
# ---------------------------------------------------------------------------

def section(title: str) -> None:
    bar = "─" * 60
    print(f"\n{bar}")
    print(f"  {title}")
    print(bar)


def abort(msg: str) -> None:
    """Print an error message and exit with status 1."""
    print(f"\n  ERROR: {msg}", file=sys.stderr)
    sys.exit(1)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:

    print("=" * 62)
    print("  04_export_counts.py  —  Export filtered matrix to CSV")
    print("=" * 62)

    # -----------------------------------------------------------------------
    # STEP 1: Guard — do not overwrite if the CSV already exists
    # -----------------------------------------------------------------------
    section("STEP 1: Pre-flight checks")

    if OUTPUT_CSV.exists():
        abort(
            f"Output file already exists and will not be overwritten:\n"
            f"    {OUTPUT_CSV}\n"
            f"  Delete or rename it manually before re-running this script."
        )
    print(f"  Input  : {INPUT_PKL}")
    print(f"  Output : {OUTPUT_CSV}  (does not yet exist — OK)")

    if not INPUT_PKL.exists():
        abort(
            f"Input file not found:\n    {INPUT_PKL}\n"
            "  Run src/03_preprocess.py first."
        )
    print(f"  Input file size : {INPUT_PKL.stat().st_size / 1e6:.1f} MB")

    # -----------------------------------------------------------------------
    # STEP 2: Load the filtered matrix
    # -----------------------------------------------------------------------
    section("STEP 2: Load counts_filtered_224.pkl.gz")

    print("  Loading…")
    counts: pd.DataFrame = pd.read_pickle(INPUT_PKL)

    n_genes, n_samples = counts.shape
    print(f"  Shape        : {n_genes} genes × {n_samples} samples")
    print(f"  Dtype        : {counts.dtypes.iloc[0]}")
    print(f"  Index name   : {counts.index.name!r}")
    print(f"  NaN values   : {counts.isna().sum().sum()}")

    # -----------------------------------------------------------------------
    # STEP 3: Validate shape matches expected dimensions
    # -----------------------------------------------------------------------
    section("STEP 3: Validate input dimensions")

    if n_genes != EXPECTED_GENES:
        abort(
            f"Gene count mismatch.\n"
            f"  Expected : {EXPECTED_GENES}\n"
            f"  Actual   : {n_genes}\n"
            "  Re-run 03_preprocess.py to regenerate the input file."
        )
    if n_samples != EXPECTED_SAMPLES:
        abort(
            f"Sample count mismatch.\n"
            f"  Expected : {EXPECTED_SAMPLES}\n"
            f"  Actual   : {n_samples}"
        )
    print(f"  ✓ Genes   : {n_genes}  (expected {EXPECTED_GENES})")
    print(f"  ✓ Samples : {n_samples}  (expected {EXPECTED_SAMPLES})")

    # -----------------------------------------------------------------------
    # STEP 4: Inspect identifiers
    # -----------------------------------------------------------------------
    section("STEP 4: Gene IDs and sample column names")

    first_5_genes = list(counts.index[:5])
    first_5_cols  = list(counts.columns[:5])
    last_3_cols   = list(counts.columns[-3:])

    # Verify every column ends with a two-digit TCGA sample-type code
    bad_cols = [c for c in counts.columns if not c[-2:].isdigit()]
    dup_cols  = counts.columns[counts.columns.duplicated()].tolist()
    dup_genes = counts.index[counts.index.duplicated()].tolist()

    print(f"  First 5 gene IDs      : {first_5_genes}")
    print(f"  First 5 sample columns: {first_5_cols}")
    print(f"  Last 3 sample columns : {last_3_cols}")
    print(f"  Malformed column names: {len(bad_cols)}")
    print(f"  Duplicate columns     : {len(dup_cols)}")
    print(f"  Duplicate gene IDs    : {len(dup_genes)}")

    if bad_cols:
        print(f"  ⚠  Malformed columns (first 5): {bad_cols[:5]}")
    if dup_cols:
        abort(f"Duplicate sample columns found: {dup_cols[:5]}")
    if dup_genes:
        abort(f"Duplicate gene IDs found: {dup_genes[:5]}")

    # Verify column grouping: first 112 should be -01 (tumor), last 112 -11 (normal)
    tumor_codes  = set(c[-2:] for c in counts.columns[:112])
    normal_codes = set(c[-2:] for c in counts.columns[112:])
    print(f"  Sample codes — first 112 cols : {tumor_codes}   (expected: {{'01'}})")
    print(f"  Sample codes — last  112 cols : {normal_codes}  (expected: {{'11'}})")

    if tumor_codes != {"01"}:
        print("  ⚠  WARNING: First 112 columns are not all primary tumor (-01).")
    else:
        print("  ✓ First 112 columns are all primary tumor (-01)")

    if normal_codes != {"11"}:
        print("  ⚠  WARNING: Last 112 columns are not all solid tissue normal (-11).")
    else:
        print("  ✓ Last 112 columns are all solid tissue normal (-11)")

    # -----------------------------------------------------------------------
    # STEP 5: Write CSV
    # -----------------------------------------------------------------------
    section("STEP 5: Write CSV")

    # index=True writes the gene_id index as the first column,
    # giving the column the name stored in counts.index.name ("gene_id").
    # index_label is not needed because the name is already set.
    print(f"  Writing {n_genes} rows × {n_samples + 1} columns "
          f"(gene_id + {n_samples} samples)…")

    counts.to_csv(OUTPUT_CSV, index=True)

    csv_size_mb = OUTPUT_CSV.stat().st_size / 1e6
    print(f"  ✓ Written: {OUTPUT_CSV}")
    print(f"  File size: {csv_size_mb:.1f} MB")

    # -----------------------------------------------------------------------
    # STEP 6: Read-back validation
    # -----------------------------------------------------------------------
    section("STEP 6: Read-back validation")

    print("  Re-reading CSV to validate round-trip integrity…")

    check = pd.read_csv(OUTPUT_CSV, index_col=0)   # col 0 = gene_id

    check_genes, check_samples = check.shape

    errors: list[str] = []

    # Shape
    if check_genes != n_genes:
        errors.append(
            f"Row count mismatch: wrote {n_genes}, read back {check_genes}"
        )
    if check_samples != n_samples:
        errors.append(
            f"Column count mismatch: wrote {n_samples}, read back {check_samples}"
        )

    # Index name
    if check.index.name != counts.index.name:
        errors.append(
            f"Index name mismatch: wrote {counts.index.name!r}, "
            f"read back {check.index.name!r}"
        )

    # Gene IDs (first and last 5)
    if list(check.index[:5]) != list(counts.index[:5]):
        errors.append(
            f"First 5 gene IDs differ.\n"
            f"  Wrote   : {list(counts.index[:5])}\n"
            f"  Read    : {list(check.index[:5])}"
        )
    if list(check.index[-5:]) != list(counts.index[-5:]):
        errors.append(
            f"Last 5 gene IDs differ.\n"
            f"  Wrote   : {list(counts.index[-5:])}\n"
            f"  Read    : {list(check.index[-5:])}"
        )

    # Column names (first and last 5)
    if list(check.columns[:5]) != list(counts.columns[:5]):
        errors.append(
            f"First 5 column names differ.\n"
            f"  Wrote   : {list(counts.columns[:5])}\n"
            f"  Read    : {list(check.columns[:5])}"
        )
    if list(check.columns[-5:]) != list(counts.columns[-5:]):
        errors.append(
            f"Last 5 column names differ.\n"
            f"  Wrote   : {list(counts.columns[-5:])}\n"
            f"  Read    : {list(check.columns[-5:])}"
        )

    if errors:
        # Remove the corrupt output so it is not mistakenly used
        OUTPUT_CSV.unlink(missing_ok=True)
        abort(
            "Read-back validation FAILED. Output CSV deleted.\n  "
            + "\n  ".join(errors)
        )

    print(f"  ✓ Shape matches         : {check.shape}")
    print(f"  ✓ Index name matches    : {check.index.name!r}")
    print(f"  ✓ First 5 gene IDs match")
    print(f"  ✓ Last 5 gene IDs match")
    print(f"  ✓ First 5 columns match")
    print(f"  ✓ Last 5 columns match")

    # -----------------------------------------------------------------------
    # Summary
    # -----------------------------------------------------------------------
    print("\n" + "=" * 62)
    print("  EXPORT COMPLETE")
    print("=" * 62)
    print(f"\n  Input  (pickle) : {INPUT_PKL.name}")
    print(f"  Output (CSV)    : {OUTPUT_CSV.name}")
    print(f"  Dimensions      : {n_genes} genes × {n_samples} samples")
    print(f"  First column    : gene_id  (index)")
    print(f"  CSV file size   : {csv_size_mb:.1f} MB")
    print()
    print("  First 5 gene IDs:")
    for g in first_5_genes:
        print(f"    {g}")
    print()
    print("  First 5 sample columns:")
    for c in first_5_cols:
        print(f"    {c}")
    print()
    print("  This CSV is ready for use in R (limma-voom) or PyDESeq2.")
    print("  Load in R:")
    print("    counts <- read.csv('results/counts_filtered_224.csv',")
    print("                       row.names = 1, check.names = FALSE)")
    print("  Load in Python:")
    print("    import pandas as pd")
    print("    counts = pd.read_csv('results/counts_filtered_224.csv',")
    print("                         index_col=0)")
    print()


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    try:
        main()
    except SystemExit:
        raise
    except KeyboardInterrupt:
        print("\n  Interrupted.")
        sys.exit(0)
    except Exception:
        import traceback
        traceback.print_exc()
        sys.exit(1)

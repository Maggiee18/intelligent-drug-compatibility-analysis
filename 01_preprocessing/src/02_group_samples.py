"""
02_group_samples.py
===================
TCGA-BRCA Paired Tumor-Normal Sample Manifest Builder
------------------------------------------------------
Purpose:
    Read sample identifiers directly from the expression matrix header,
    parse every TCGA barcode independently (no reliance on prior inspection
    counts), classify samples by tissue type, match primary tumor (-01) to
    solid tissue normal (-11) for the same patient, and export a validated
    paired-sample manifest ready for use as a DGE design matrix.

Approach:
    Pairing is based on the patient identifier (first 12 characters of the
    TCGA barcode, i.e. TCGA-TSS-Participant), NOT on a simple string prefix.
    Sample-type codes are verified explicitly; a pair is only accepted when
    it contains exactly one code-01 and one code-11 sample from the same
    patient.  All edge-cases (duplicates, metastatic samples, ambiguous
    patients) are detected and reported separately.

Outputs (written to results/):
    paired_sample_manifest.csv   -- one row per pair; used as design matrix
    grouping_summary.txt         -- human-readable counts and QC report
    sample_classification.csv    -- all 1212 samples with their labels

No original data files are modified.
No packages beyond the Python standard library are required.

Usage:
    python src/02_group_samples.py

Memory:
    Only the first line of the 97 MB expression matrix is read (the header).
    Total RAM < 10 MB.

Author: UROP - Intelligent Drug Compatibility Analysis System
"""

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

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
RESULTS    = WORKSPACE / "results"
RESULTS.mkdir(parents=True, exist_ok=True)

MANIFEST_PATH      = RESULTS / "paired_sample_manifest.csv"
SUMMARY_PATH       = RESULTS / "grouping_summary.txt"
CLASSIF_PATH       = RESULTS / "sample_classification.csv"

# ---------------------------------------------------------------------------
# TCGA barcode constants
# ---------------------------------------------------------------------------

# The TCGA barcode has the structure:
#   TCGA - {TSS:2} - {Participant:4} - {SampleCode:2}{Vial:1} - ...
# Patient ID  = "TCGA-TSS-Participant"  (first 3 hyphen-separated fields)
# Sample code = first two characters of the 4th hyphen-separated field

SAMPLE_TYPE_MAP = {
    "01": "Primary Solid Tumor",
    "02": "Recurrent Solid Tumor",
    "03": "Primary Blood Derived Cancer - PB",
    "05": "Additional - New Primary",
    "06": "Metastatic",
    "07": "Additional Metastatic",
    "10": "Blood Derived Normal",
    "11": "Solid Tissue Normal",
    "12": "Buccal Cell Normal",
    "14": "Bone Marrow Normal",
    "20": "Control Analyte",
    "40": "Recurrent Blood Derived Cancer - PB",
    "50": "Cell Lines",
    "60": "Primary Xenograft Tissue",
    "61": "Cell Line Derived Xenograft Tissue",
}

# Codes we actively classify; anything else goes into "other"
CODE_TUMOR      = "01"
CODE_NORMAL     = "11"
CODE_METASTATIC = "06"

# Regex that a valid TCGA barcode must match (minimum required fields)
BARCODE_PATTERN = re.compile(
    r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(\d{2})[A-Z]?", re.IGNORECASE
)

# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def parse_barcode(barcode: str) -> dict | None:
    """
    Parse a single TCGA barcode into structured fields.

    Returns a dict with keys:
        barcode, patient_id, tss, participant, sample_code,
        sample_type_label, is_tumor, is_normal, is_metastatic, vial
    Returns None if the barcode does not match the expected pattern.

    Importantly, this function reads the sample_code from the actual
    barcode string rather than assuming any mapping by position.
    """
    barcode = barcode.strip()
    m = BARCODE_PATTERN.match(barcode)
    if m is None:
        return None

    parts = barcode.split("-")
    # Guard: need at least 4 fields
    if len(parts) < 4:
        return None

    # The 4th field is "{2-digit code}{vial letter}" e.g. "01A", "11B", "06"
    field4      = parts[3]
    sample_code = field4[:2]
    vial        = field4[2:] if len(field4) > 2 else ""

    # Validate that sample_code is exactly two digits
    if not sample_code.isdigit():
        return None

    patient_id = "-".join(parts[:3])  # TCGA-TSS-Participant

    return {
        "barcode":          barcode,
        "patient_id":       patient_id,
        "tss":              parts[1],
        "participant":      parts[2],
        "sample_code":      sample_code,
        "vial":             vial,
        "sample_type_label": SAMPLE_TYPE_MAP.get(sample_code, f"Unknown ({sample_code})"),
        "is_tumor":         sample_code == CODE_TUMOR,
        "is_normal":        sample_code == CODE_NORMAL,
        "is_metastatic":    sample_code == CODE_METASTATIC,
    }


def read_header_barcodes(filepath: Path) -> list[str]:
    """
    Read only the first line of the expression matrix and return
    every column name that parses as a valid TCGA barcode.
    The first column is the gene-ID column and is always skipped.
    """
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline().rstrip("\n")

    all_cols    = header_line.split("\t")
    # Skip column 0 (gene identifier), validate the rest
    barcodes    = []
    non_barcode = []
    for col in all_cols[1:]:
        if BARCODE_PATTERN.match(col):
            barcodes.append(col)
        else:
            non_barcode.append(col)

    return barcodes, non_barcode


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write a list of dicts to a CSV file; union of all keys as header."""
    if not rows:
        path.write_text("(empty)\n", encoding="utf-8")
        return
    # Union of all keys (insertion-ordered)
    fieldnames = list(dict.fromkeys(k for row in rows for k in row))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore",
                                restval="")
        writer.writeheader()
        writer.writerows(rows)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    log_lines: list[str] = []

    def log(msg: str = "") -> None:
        print(msg)
        log_lines.append(msg)

    def hr(char: str = "─", w: int = 70) -> str:
        return char * w

    log(hr("═"))
    log("  TCGA-BRCA  Paired Sample Manifest Builder")
    log("  src/02_group_samples.py")
    log(hr("═"))
    log(f"  Expression matrix : {EXPR_FILE.name}")
    log(f"  Results directory : {RESULTS}")
    log()

    # -----------------------------------------------------------------------
    # STEP 1 — Read and validate barcodes from the expression matrix header
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 1: Read barcodes from expression matrix header")
    log(hr())

    if not EXPR_FILE.exists():
        log(f"  ERROR: Expression file not found: {EXPR_FILE}")
        sys.exit(1)

    barcodes, non_barcodes = read_header_barcodes(EXPR_FILE)

    log(f"  Total columns parsed (excl. gene-ID column) : {len(barcodes) + len(non_barcodes)}")
    log(f"  Valid TCGA barcodes                         : {len(barcodes)}")
    if non_barcodes:
        log(f"  ⚠  Non-barcode columns ({len(non_barcodes)}) — will be ignored:")
        for nb in non_barcodes[:10]:
            log(f"      {nb}")
        if len(non_barcodes) > 10:
            log(f"      ... and {len(non_barcodes) - 10} more")
    log()

    # -----------------------------------------------------------------------
    # STEP 2 — Parse every barcode and check for duplicates
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 2: Parse barcodes and check for duplicate identifiers")
    log(hr())

    parsed_samples: list[dict] = []
    parse_failures: list[str]  = []
    seen_barcodes:  dict       = {}   # barcode -> index in parsed_samples

    for bc in barcodes:
        parsed = parse_barcode(bc)
        if parsed is None:
            parse_failures.append(bc)
            continue
        if bc in seen_barcodes:
            # Flag as duplicate but still record it
            parsed["is_duplicate"] = True
        else:
            parsed["is_duplicate"] = False
            seen_barcodes[bc] = len(parsed_samples)
        parsed_samples.append(parsed)

    log(f"  Successfully parsed  : {len(parsed_samples)} barcodes")
    log(f"  Parse failures       : {len(parse_failures)}")
    if parse_failures:
        log("  Failed barcodes:")
        for f in parse_failures[:5]:
            log(f"    {f}")

    dup_barcodes = [s["barcode"] for s in parsed_samples if s["is_duplicate"]]
    log(f"  Duplicate barcodes   : {len(dup_barcodes)}")
    if dup_barcodes:
        log("  ⚠  Duplicates found — these samples will be excluded from pairing:")
        for d in dup_barcodes[:10]:
            log(f"    {d}")
    log()

    # Remove duplicates from further analysis (keep only first occurrence)
    clean_samples = [s for s in parsed_samples if not s["is_duplicate"]]
    log(f"  Samples after removing duplicates : {len(clean_samples)}")

    # -----------------------------------------------------------------------
    # STEP 3 — Classify by sample type code
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 3: Classify samples by TCGA sample-type code")
    log(hr())

    # Separate by code — do NOT use the is_tumor/is_normal flags alone;
    # verify explicitly that the code matches what we expect.
    tumors_by_patient:  dict[str, list[dict]] = defaultdict(list)  # patient_id -> [samples]
    normals_by_patient: dict[str, list[dict]] = defaultdict(list)
    other_samples:      list[dict]            = []

    # Tally all codes seen
    code_counts: dict[str, int] = defaultdict(int)

    for s in clean_samples:
        code_counts[s["sample_code"]] += 1
        if s["sample_code"] == CODE_TUMOR:
            # Extra guard: confirm flag consistency
            assert s["is_tumor"],  f"Flag mismatch for tumor sample {s['barcode']}"
            tumors_by_patient[s["patient_id"]].append(s)
        elif s["sample_code"] == CODE_NORMAL:
            assert s["is_normal"], f"Flag mismatch for normal sample {s['barcode']}"
            normals_by_patient[s["patient_id"]].append(s)
        else:
            other_samples.append(s)

    log()
    log(f"  Sample-type code breakdown:")
    for code in sorted(code_counts):
        label = SAMPLE_TYPE_MAP.get(code, f"Unknown ({code})")
        log(f"    Code {code}  ({label:<40}) : {code_counts[code]:>4}")
    log()
    log(f"  Total primary tumor samples    (-01) : {sum(len(v) for v in tumors_by_patient.values())}")
    log(f"  Total solid normal samples     (-11) : {sum(len(v) for v in normals_by_patient.values())}")
    log(f"  Total other-type samples             : {len(other_samples)}")
    log(f"  Unique patients with tumor(s)        : {len(tumors_by_patient)}")
    log(f"  Unique patients with normal(s)       : {len(normals_by_patient)}")

    # -----------------------------------------------------------------------
    # STEP 4 — Detect within-type multiplicity (sanity check)
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 4: Check for patients with multiple tumor or normal samples")
    log(hr())

    multi_tumor_patients  = {pid: samples for pid, samples in tumors_by_patient.items()
                             if len(samples) > 1}
    multi_normal_patients = {pid: samples for pid, samples in normals_by_patient.items()
                             if len(samples) > 1}

    log(f"  Patients with >1 primary tumor  : {len(multi_tumor_patients)}")
    if multi_tumor_patients:
        log("  ⚠  These patients have ambiguous tumor samples:")
        for pid, samples in list(multi_tumor_patients.items())[:10]:
            bcs = ", ".join(s["barcode"] for s in samples)
            log(f"    {pid}  →  {bcs}")

    log(f"  Patients with >1 solid normal   : {len(multi_normal_patients)}")
    if multi_normal_patients:
        log("  ⚠  These patients have ambiguous normal samples:")
        for pid, samples in list(multi_normal_patients.items())[:10]:
            bcs = ", ".join(s["barcode"] for s in samples)
            log(f"    {pid}  →  {bcs}")
    log()

    if not multi_tumor_patients and not multi_normal_patients:
        log("  ✓ No patients have multiple primary tumor or multiple normal samples.")
        log("  ✓ Each patient contributes at most one sample of each type.")
    log()

    # -----------------------------------------------------------------------
    # STEP 5 — Build validated pairs
    # -----------------------------------------------------------------------
    log(hr())
    log("  STEP 5: Build tumor-normal pairs")
    log(hr())

    valid_pairs:          list[dict] = []
    tumor_only_patients:  list[str]  = []   # patient IDs with tumor but no normal
    normal_only_patients: list[str]  = []   # (should be zero given TCGA BRCA data)
    ambiguous_patients:   list[str]  = []   # patients excluded due to multiplicity

    all_patient_ids = set(tumors_by_patient.keys()) | set(normals_by_patient.keys())

    for patient_id in sorted(all_patient_ids):
        has_tumor   = patient_id in tumors_by_patient
        has_normal  = patient_id in normals_by_patient
        is_ambiguous = (patient_id in multi_tumor_patients or
                        patient_id in multi_normal_patients)

        if is_ambiguous:
            # Do not form a pair; record for reporting
            ambiguous_patients.append(patient_id)
            continue

        if has_tumor and has_normal:
            tumor_sample  = tumors_by_patient[patient_id][0]   # exactly one
            normal_sample = normals_by_patient[patient_id][0]  # exactly one

            # ── Explicit pair-validity checks ──────────────────────────────
            # 1. Both barcodes must start with the same patient prefix
            assert tumor_sample["patient_id"] == patient_id, \
                f"Patient ID mismatch: {tumor_sample['patient_id']} vs {patient_id}"
            assert normal_sample["patient_id"] == patient_id, \
                f"Patient ID mismatch: {normal_sample['patient_id']} vs {patient_id}"

            # 2. Tumor barcode must carry sample code 01
            assert tumor_sample["sample_code"] == CODE_TUMOR, \
                f"Expected tumor code 01, got {tumor_sample['sample_code']} ({tumor_sample['barcode']})"

            # 3. Normal barcode must carry sample code 11
            assert normal_sample["sample_code"] == CODE_NORMAL, \
                f"Expected normal code 11, got {normal_sample['sample_code']} ({normal_sample['barcode']})"

            # 4. Tumor and normal barcodes must NOT be identical
            assert tumor_sample["barcode"] != normal_sample["barcode"], \
                f"Tumor and normal barcodes are identical: {tumor_sample['barcode']}"
            # ───────────────────────────────────────────────────────────────

            pair_record = {
                "pair_id":          f"pair_{len(valid_pairs) + 1:04d}",
                "patient_id":       patient_id,
                "tumor_barcode":    tumor_sample["barcode"],
                "normal_barcode":   normal_sample["barcode"],
                "tumor_code":       tumor_sample["sample_code"],
                "normal_code":      normal_sample["sample_code"],
                "tumor_type":       tumor_sample["sample_type_label"],
                "normal_type":      normal_sample["sample_type_label"],
                "tumor_vial":       tumor_sample["vial"],
                "normal_vial":      normal_sample["vial"],
                "condition_tumor":  "tumor",
                "condition_normal": "normal",
            }
            valid_pairs.append(pair_record)

        elif has_tumor and not has_normal:
            tumor_only_patients.append(patient_id)

        elif has_normal and not has_tumor:
            # Unexpected in a BRCA cohort; flag it explicitly
            normal_only_patients.append(patient_id)

    log()
    log(f"  Valid pairs formed               : {len(valid_pairs)}")
    log(f"  Tumor-only patients (unmatched)  : {len(tumor_only_patients)}")
    log(f"  Normal-only patients (unexpected): {len(normal_only_patients)}")
    log(f"  Patients excluded (ambiguous)    : {len(ambiguous_patients)}")

    if normal_only_patients:
        log()
        log("  ⚠  Normal-only patients (no tumor counterpart):")
        for p in normal_only_patients:
            log(f"    {p}")

    if ambiguous_patients:
        log()
        log("  ⚠  Ambiguous patients excluded from paired manifest:")
        for p in ambiguous_patients[:10]:
            log(f"    {p}")

    # -----------------------------------------------------------------------
    # STEP 6 — Validate pair sample-type codes once more (belt-and-suspenders)
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 6: Cross-validate all pairs")
    log(hr())

    validation_errors: list[str] = []
    for pair in valid_pairs:
        # Must have one and only one tumor, one and only one normal
        if pair["tumor_code"] != CODE_TUMOR:
            validation_errors.append(
                f"  {pair['pair_id']}: tumor barcode {pair['tumor_barcode']} "
                f"has unexpected code {pair['tumor_code']}"
            )
        if pair["normal_code"] != CODE_NORMAL:
            validation_errors.append(
                f"  {pair['pair_id']}: normal barcode {pair['normal_barcode']} "
                f"has unexpected code {pair['normal_code']}"
            )
        # Patient IDs embedded in both barcodes must match
        t_pat = "-".join(pair["tumor_barcode"].split("-")[:3])
        n_pat = "-".join(pair["normal_barcode"].split("-")[:3])
        if t_pat != n_pat:
            validation_errors.append(
                f"  {pair['pair_id']}: patient ID mismatch — "
                f"tumor={pair['tumor_barcode']}, normal={pair['normal_barcode']}"
            )

    if validation_errors:
        log(f"  ✗ {len(validation_errors)} validation errors found:")
        for e in validation_errors:
            log(e)
        sys.exit(1)
    else:
        log(f"  ✓ All {len(valid_pairs)} pairs passed cross-validation.")
        log(f"    Every pair has exactly one code-01 tumor and one code-11 normal")
        log(f"    from the same patient.")

    # -----------------------------------------------------------------------
    # STEP 7 — Build full sample classification table
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 7: Build full sample classification table")
    log(hr())

    # Mark each sample's pairing status
    paired_tumor_bcs  = {p["tumor_barcode"]  for p in valid_pairs}
    paired_normal_bcs = {p["normal_barcode"] for p in valid_pairs}

    classification_rows: list[dict] = []
    for s in clean_samples:
        bc = s["barcode"]
        if bc in paired_tumor_bcs:
            pairing_status = "paired_tumor"
        elif bc in paired_normal_bcs:
            pairing_status = "paired_normal"
        elif s["sample_code"] == CODE_TUMOR:
            pairing_status = "tumor_only_unmatched"
        elif s["sample_code"] == CODE_NORMAL:
            pairing_status = "normal_only_unmatched"
        else:
            pairing_status = "excluded_other_type"

        classification_rows.append({
            "barcode":          bc,
            "patient_id":       s["patient_id"],
            "sample_code":      s["sample_code"],
            "sample_type":      s["sample_type_label"],
            "is_tumor":         s["is_tumor"],
            "is_normal":        s["is_normal"],
            "is_metastatic":    s["is_metastatic"],
            "vial":             s["vial"],
            "pairing_status":   pairing_status,
        })

    log(f"  Total classified samples : {len(classification_rows)}")
    status_counts: dict[str, int] = defaultdict(int)
    for row in classification_rows:
        status_counts[row["pairing_status"]] += 1
    for status, count in sorted(status_counts.items(), key=lambda x: x[1], reverse=True):
        log(f"    {status:<30} : {count:>5}")

    # -----------------------------------------------------------------------
    # STEP 8 — Export results
    # -----------------------------------------------------------------------
    log()
    log(hr())
    log("  STEP 8: Export results")
    log(hr())

    # --- Paired manifest ---
    write_csv(MANIFEST_PATH, valid_pairs)
    log(f"  ✓ Paired sample manifest     → {MANIFEST_PATH.name}")
    log(f"    Rows: {len(valid_pairs)}  (one row per tumor-normal pair)")
    log(f"    Columns: pair_id, patient_id, tumor_barcode, normal_barcode,")
    log(f"             tumor_code, normal_code, tumor_type, normal_type,")
    log(f"             tumor_vial, normal_vial, condition_tumor, condition_normal")

    # --- Sample classification ---
    write_csv(CLASSIF_PATH, classification_rows)
    log(f"  ✓ Sample classification      → {CLASSIF_PATH.name}")
    log(f"    Rows: {len(classification_rows)}  (one row per sample)")

    # --- Summary text report ---
    log()
    log(hr("═"))
    log("  FINAL SUMMARY")
    log(hr("═"))
    log()
    log(f"  Expression matrix         : {EXPR_FILE.name}")
    log(f"  Total sample columns      : {len(barcodes) + len(non_barcodes)}")
    log(f"  Valid TCGA barcodes       : {len(barcodes)}")
    log(f"  Parse failures            : {len(parse_failures)}")
    log(f"  Duplicate barcodes        : {len(dup_barcodes)}")
    log(f"  Clean samples (post-dedup): {len(clean_samples)}")
    log()
    for code in sorted(code_counts):
        label = SAMPLE_TYPE_MAP.get(code, f"Unknown ({code})")
        log(f"  Code {code}  ({label:<40}) : {code_counts[code]:>5}")
    log()
    log(f"  Unique patients (all)        : {len(all_patient_ids)}")
    log(f"  Patients with tumor data     : {len(tumors_by_patient)}")
    log(f"  Patients with normal data    : {len(normals_by_patient)}")
    log()
    log(f"  ┌── Pairing outcome ──────────────────────────────────────────")
    log(f"  │  Valid tumor-normal pairs      : {len(valid_pairs)}")
    log(f"  │  Tumor-only (unmatched)        : {len(tumor_only_patients)}")
    log(f"  │  Normal-only (unexpected)      : {len(normal_only_patients)}")
    log(f"  │  Ambiguous (excluded)          : {len(ambiguous_patients)}")
    log(f"  └─────────────────────────────────────────────────────────────")
    log()
    log("  Data-quality observations:")
    log(f"    • No duplicate barcodes              : {len(dup_barcodes) == 0}")
    log(f"    • No parse failures                  : {len(parse_failures) == 0}")
    log(f"    • No multi-tumor patients            : {len(multi_tumor_patients) == 0}")
    log(f"    • No multi-normal patients           : {len(multi_normal_patients) == 0}")
    log(f"    • No normal-only patients            : {len(normal_only_patients) == 0}")
    log(f"    • All pairs validated successfully   : {len(validation_errors) == 0}")
    log()
    log("  Recommended next step:")
    log("    Run src/03_preprocess.py to:")
    log("    1. Load the paired-sample count matrix (1212 samples × 20531 genes)")
    log("    2. Subset to the 112 pairs (224 samples) in paired_sample_manifest.csv")
    log("    3. Filter low-expressed genes (genes unexpressed in >80% of samples)")
    log("    4. Export the filtered count matrix as Parquet for DGE input")
    log()
    log("  Design note for DGE:")
    log("    The manifest exports both paired barcodes per row.")
    log("    For limma-voom, you will create a design matrix with:")
    log("      - A 'condition' factor (tumor / normal)")
    log("      - A 'patient' blocking factor (pair_id or patient_id)")
    log("    This is equivalent to a paired t-test at the count-model level.")
    log(hr("═"))

    # Save summary
    SUMMARY_PATH.write_text("\n".join(log_lines), encoding="utf-8")
    print(f"\n  ✓ Summary report saved  → {SUMMARY_PATH.name}")

    # -----------------------------------------------------------------------
    # STEP 9 — Print a sample of the manifest for immediate inspection
    # -----------------------------------------------------------------------
    print()
    print("  Sample of paired_sample_manifest.csv (first 5 rows):")
    print(f"  {'pair_id':<12}  {'patient_id':<20}  {'tumor_barcode':<22}  {'normal_barcode':<23}")
    print(f"  {'-'*12}  {'-'*20}  {'-'*22}  {'-'*23}")
    for pair in valid_pairs[:5]:
        print(f"  {pair['pair_id']:<12}  {pair['patient_id']:<20}  "
              f"{pair['tumor_barcode']:<22}  {pair['normal_barcode']:<23}")
    print(f"  ... ({len(valid_pairs)} pairs total)")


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

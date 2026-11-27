# Step 5 – Independent Functional Validation

## Objective
Assess candidate target dependency using DepMap CRISPR data and
candidate compound response using PRISM breast cancer cell-line data.

## 1. DepMap CRISPR gene dependency
- Dataset: DepMap Public 26Q3.
- Breast lineage models: 123.
- Models with CRISPR data: 67.
- Candidate genes: 157.
- Successfully mapped genes: 156.
- MYC showed strong median dependency.
- MRPL28 and HSF1 showed moderate median dependency.
- Chronos scores are interpreted with more negative values indicating
  greater gene dependency. Thresholds are descriptive heuristics.

## 2. GDSC2 compound response
- The original 14-compound shortlist had no confirmed response overlap
  in the downloaded GDSC2 fitted-dose-response dataset.
- No unrelated compounds were substituted.

## 3. PRISM compound response
- Dataset: PRISM 24Q2 primary screen.
- Ten candidate compound records were matched to response columns.
- Breast cancer cell lines: 26.
- Non-missing cell-line response records: 260.
- Treatment concentration: 2.5 uM.
- UCN-01, represented by 7-hydroxystaurosporine, had the strongest
  negative median log-fold change.
- Aspirin showed a weaker negative median response.
- Most other compounds had median responses near or above zero.
- Acetaminophen was matched through paracetamol.
- UCN-01 and acetaminophen synonym matches require independent
  chemical identity verification.

## 4. Interpretation
DepMap CRISPR results represent gene-level dependency in cancer cell
lines. PRISM results represent compound-associated cell-line depletion.
These evidence types are complementary but are not interchangeable.

The PRISM measurements are single-dose primary-screen observations,
not IC50 estimates or dose-response curves. Differences in cell-line
response do not establish a molecular mechanism or clinical benefit.

## 5. Limitations
- One candidate gene, SPRR2B, was not mapped to a CRISPR gene column.
- GDSC2 did not provide response data for the original 14 compounds.
- PRISM name/synonym matches require chemical identity confirmation.
- Matched molecular alteration profiles were not available for the
  alteration-stratified sensitivity analysis.
- Cell-line findings are independent functional evidence, not direct
  validation in TCGA breast cancer patients.

## 6. Final conclusion
Step 5 provides independent cell-line evidence through DepMap gene
dependency and PRISM compound response. The findings support further
investigation of selected targets and compounds but do not establish
drug efficacy, clinical compatibility, or patient-level validation.

## Generated figures
- BRCA_Step5_DepMap_Target_Dependency_Top20.png
- BRCA_Step5_PRISM_Breast_Drug_Response_Heatmap.png

## Generated final tables
- BRCA_Step5_Final_Integrated_Evidence_Summary.csv
- BRCA_Step5_Final_PRISM_Compound_Findings.csv
- BRCA_Step5_Final_Output_File_Audit.csv
- BRCA_Step5_Final_Coverage_and_Limitations_Audit.csv

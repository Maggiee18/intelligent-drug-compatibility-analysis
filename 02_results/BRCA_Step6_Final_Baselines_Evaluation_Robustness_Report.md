# Step 6 – Baselines, Evaluation and Robustness

## 1. Objective
Compare expression-only, methylation-only, CNV-only, mutation-only, strict four-omics intersection, and integrated multi-omics prioritization. Evaluate ranking robustness and independent functional evidence without reusing drug evidence used during scoring.

## 2. Common comparison universe
- Common eligible universe: 1,115 genes with all four omics represented.
- Expression-only, methylation-only and CNV-only rankings use adjusted p-value ascending, with absolute logFC as a tie-breaker.
- Mutation-only ranking uses mutation frequency descending.
- Strict four-omics significant intersection: 157 genes, retained as an unranked selection.
- Integrated equal-weight score: mean of four within-universe modality percentile scores.
- Sensitivity weights: equal (0.25 each), expression emphasis (0.40/0.20/0.20/0.20), methylation emphasis (0.20/0.40/0.20/0.20), CNV emphasis (0.20/0.20/0.40/0.20), and mutation emphasis (0.20/0.20/0.20/0.40).

## 3. Weighting robustness
- Spearman correlations of alternative integrated rankings against equal weighting ranged from 0.9304 to 0.9362.
- Top-50 overlaps with equal weighting ranged from 41 to 44 genes.
- Top-50 Jaccard similarity ranged from 0.6949 to 0.7857.
- Rankings are reasonably stable under the tested weighting changes, although the exact top-50 membership is not invariant.

## 4. Held-out DepMap evaluation
- DepMap breast cancer CRISPR evidence was available for 156 genes in the common universe; 959 genes had no DepMap measurement.
- The strict four-omics selection contained 157 genes; 156 were evaluable (99.36% coverage) and one lacked DepMap evidence.
- Among the 156 evaluated genes, three had median Chronos scores <= -0.5 and one had a median score <= -1.
- Continuous Spearman associations with dependency strength (-median Chronos):
  - Expression: rho = -0.0558, p = 0.4889.
  - Methylation: rho = -0.1434, p = 0.0741.
  - CNV: rho = 0.0370, p = 0.6462.
  - Mutation: rho = -0.0051, p = 0.9495.
  - Integrated equal-weight: rho = -0.0854, p = 0.2894.
- None of these associations was statistically significant at the 0.05 level.
- In the evaluated subset, expression ranking retrieved the single strongly dependent gene (Chronos <= -1) in its top 10. CNV ranking retrieved one moderate-or-strong gene in its top 20 and two in its top 50. The integrated ranking retrieved none in its top 50.
- These top-K metrics are conditional on the DepMap-observed subset; they are not full-universe performance estimates.
- The small reference-positive set (three moderate-or-strong genes and one strong gene) makes precision and recall estimates unstable and exploratory.

## 5. Broader missingness-aware sensitivity analysis
- Broader dataset: 30,788 genes.
- Available modality counts: 14,879 genes with one modality; 9,260 with two; 5,534 with three; 1,115 with four.
- Modality score coverage: expression 6,515 (21.16%); methylation 4,290 (13.93%); CNV 27,882 (90.56%); mutation 15,774 (51.23%).
- Missing modality scores were not imputed as zero. The integrated score averages available modality scores and records the number of available modalities.
- Within the shared 1,115 genes, the broad and primary rankings had Spearman rho = 0.9979 and top-50 overlap = 49/50 (Jaccard = 0.9608).
- Broad scores are interpreted within evidence-availability tiers. Scores from genes with different numbers of available modalities are not directly comparable.
- Genes with one available modality are single-omics candidates, not equivalent to four-omics-supported candidates.

## 6. Interpretation and limitations
- The integrated molecular ranking is robust to the tested weighting schemes but was not significantly associated with held-out DepMap dependency.
- The current ranking should be described as a molecular prioritization framework, not as a validated predictor of CRISPR dependency or clinical drug response.
- DepMap CRISPR evidence is derived from cell lines and does not constitute direct validation in TCGA-BRCA patients.
- Missing DepMap evidence is unknown, not a negative result.
- Chronos thresholds of -0.5 and -1 are descriptive heuristics, not universal definitions of essentiality.
- The strict intersection is an unranked selection; no artificial ordering was assigned to it.
- Step 4 drug-level evidence was not reused as the Step 6 held-out reference. PRISM/GDSC compound-response evidence was not used to validate gene rankings.

## 7. Main outputs
- BRCA_Step6_Common1115_Method_Comparison.csv
- BRCA_Step6_Strict_Four_Omics_Unranked_Selection.csv
- BRCA_Step6_Weighting_Rank_Correlations.csv
- BRCA_Step6_Weighting_Top50_Overlap.csv
- BRCA_Step6_DepMap_Continuous_Association.csv
- BRCA_Step6_DepMap_TopK_Evaluation.csv
- BRCA_Step6_DepMap_Strict_Intersection_Evaluation.csv
- BRCA_Step6_DepMap_Strict_Intersection_Coverage.csv
- BRCA_Step6_Broader_Missingness_Aware_All_Genes.csv
- BRCA_Step6_Broader_Omics_Coverage_Distribution.csv
- BRCA_Step6_Broader_Modality_Coverage.csv
- BRCA_Step6_Broader_vs_Common1115_Rank_Comparison.csv
- BRCA_Step6_Broader_Tiered_Ranking.csv
- BRCA_Step6_Broader_Tiered_Top20.csv
- BRCA_Step6_Ranking_and_HeldOut_Validation.png

## 8. Conclusion
Step 6 establishes a reproducible comparison of single-omics and integrated rankings, assesses sensitivity to weighting, and evaluates the rankings against independent DepMap cell-line dependency evidence. The integrated ranking shows high robustness to weighting and strong agreement with the broader four-omics analysis, but no statistically significant association with DepMap dependency. These findings support its use for hypothesis-driven molecular prioritization, with functional and clinical validation still required.

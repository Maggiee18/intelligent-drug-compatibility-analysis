# Protocol: time split validation (written 2026-11-27, before running)

Question: trained only on targets known before the omics data were released (Jan 2016), does CoMAG-Net rank targets that first reached Phase 3 in breast cancer later?

Dates: for every drug at Phase 3, Phase 2/3 or approval in the label file, the earliest start date of a Phase 3 breast cancer trial listing that drug as an intervention in ClinicalTrials.gov (API v2, salt names removed). Drugs with no matching trial are undated.

Split:
- Old target: at least one dated drug with first Phase 3 start before 2016-01-01.
- New target: dated drugs only from 2016-01-01 on, and no undated drug.
- Targets that are neither (only undated drugs, or new dated plus undated) are excluded from evaluation.

Training: the coordinator (same 13 messages, logistic L2, C = 1, balanced, standardised) is fitted once on all genes with old targets as positives and every other gene as unlabelled (0). No cross fitting is needed because new labels are never used.

Evaluation: new targets as positives against all unlabelled genes; old and excluded targets removed from the evaluation set. Metrics: AUROC, coverage stratified AUROC, degree stratified AUROC, average precision. 1,000 paired bootstrap resamples (seed 11) of evaluation genes for CIs and p values versus CoMAG-Net.

Comparators (decided now): druggability alone, omics agents only (coordinator trained the same way without druggability and tumour expression), stage 1 score T, PNS, Borda count, TOPSIS, network degree, number of layers measured.

Caveat recorded in advance: Open Targets tractability is a current release; clinical fields are removed, but non clinical fields (e.g. structures) may still reflect work done after 2016.

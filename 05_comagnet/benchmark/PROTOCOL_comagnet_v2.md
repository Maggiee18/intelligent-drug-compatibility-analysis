# Pre-specified protocol: CoMAG-Net v2 (written after the diagnosis, before any v2 run)

Date: 27 Nov 2026. Benchmark, labels, universe, metrics and bootstrap are unchanged from PROTOCOL_agent_methods_v2.md. Every variant listed here is reported.

## Diagnosis that motivates v2 (from the v1 run)
* 154 of the 268 known targets (57 %) get T = 0 because none of their layers is both significant and directional. They tie with 21,351 other unnominated genes, which caps AUROC.
* Among the 9,685 nominated genes, T ranks targets only weakly (AUROC 0.585).
* The game treats inhibition and restoration alike, and has no notion of whether a protein can be drugged or is expressed in the tumour.

## CoMAG-Net v2 design
Agents (each sees only its own evidence):
1. E, M, C, U omics agents as in v1.
2. Druggability agent: Open Targets tractability, strict buckets only, clinical buckets excluded (as in v2 protocol).
3. Tumour expression agent: mean log2 CPM of the gene in the 112 tumour and normal samples (AveExpr from the recomputed expression analysis), percentile over measured genes; 0 when unmeasured. Rationale: a drug target must be expressed in the tissue.

Messages passed to the coordinator for each gene: the four omics scores, the inhibition and restoration support sums, the CoMAG-Net game outputs T_I, T_R and C_dir, network context H, disease relevance D, druggability and tumour expression.

Coordinator: L2 logistic regression (C = 1, class_weight balanced, standardised inputs), no tuning. Scored only out of fold: 5 fold stratified cross validation repeated 5 times (seeds 11 to 15), predictions averaged over repeats.

Sensitivity (reported, not primary): the same messages with a histogram gradient boosting coordinator (default settings, max_iter 200, seed 11).

Ablations (all reported): without druggability; without tumour expression; without the game outputs (T_I, T_R, C_dir); omics agents only.

Extra fairness check: AUROC within STRING degree bins (10 equal frequency bins plus degree 0), besides the coverage stratified AUROC.

Target: AUROC above 0.8. It is reported whether or not it is reached, together with what drives it.

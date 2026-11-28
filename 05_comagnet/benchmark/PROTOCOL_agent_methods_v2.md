# Pre-specified protocol: three further agent methods (written before any of them was run)

Date: 27 Nov 2026. Everything below is fixed before results are seen. Every method listed here is reported, whatever its result.

## Data, universe, labels, metrics (unchanged from the first benchmark)
* Universe: all 31,036 genes in evidence_long.csv. Unscored genes get 0.
* Labels: genes that are the mechanism target of a drug at Phase 3 or approval for breast cancer in Open Targets (MONDO_0007254); 268 in the universe.
* Metrics: AUROC, AUPRC, P@50, NDCG@50, Spearman rho with negative median Chronos (156 genes), and coverage stratified AUROC (AUROC within groups of equal layer coverage, weighted by labelled genes).
* Statistics: paired bootstrap over genes, 1,000 resamples, seed 11; 95 % percentile intervals; two sided bootstrap p against CoMAG-Net and against the named counterpart.

## Method 1: druggability agent (Open Targets tractability)
* Source: Open Targets Platform target tractability, retrieved once for every gene that maps to an Ensembl ID.
* Leakage rule: clinical buckets (Approved Drug, Advanced Clinical, Phase 1 Clinical) are never used, for any modality.
* Strict version (primary): structural and localisation evidence only. Small molecule: High-Quality Pocket, Med-Quality Pocket, Druggable Family. Antibody: UniProt loc high conf, GO CC high conf, UniProt loc med conf, UniProt SigP or TMHMM, GO CC med conf, Human Protein Atlas loc. Score = fraction of these buckets that are true, then midrank percentile over mapped genes.
* Ligand version (sensitivity): adds Structure with Ligand and High-Quality Ligand. Reported separately because ligands come partly from drug discovery programmes.
* Game: the agent joins CoMAG-Net as a fifth player. It supports the inhibition hypothesis only (drugs mostly inhibit), never restoration, and has no opposing evidence. Compatible pairs: E with C (as before), E with Druggability, C with Druggability. tau, beta, delta, mu unchanged; the cooperation term is divided by the number of pairs of five players (10). Exact enumeration of 32 subsets. Final score = max(T_I, T_R).

## Method 2: coordinator agent that learns agent trust (supervised, cross validated)
* Features: the four omics agent scores (0 when unmeasured), the inhibition and restoration support sums, H, and the strict druggability score. No coverage count, no missingness indicators, no STRING degree.
* Model: L2 logistic regression (C = 1, class_weight balanced), standardised features.
* Validation: 5 fold stratified cross validation over genes (seed 11); only out of fold predictions are scored.

## Method 3: degree corrected network agents
* Network consensus (DeGroot, stubbornness 0.5, 50 rounds) as before, then each gene's score is converted to a z score within its STRING degree bin (20 equal frequency bins of degree among connected genes; degree 0 genes form their own bin).

## What counts as an improvement
A method improves on CoMAG-Net only if both raw AUROC and coverage stratified AUROC are higher with p < 0.05. All other outcomes are reported as no improvement.

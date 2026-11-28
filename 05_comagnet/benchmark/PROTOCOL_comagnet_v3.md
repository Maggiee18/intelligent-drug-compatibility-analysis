# Pre-specified protocol: CoMAG-Net v3 (written before any v3 run)

Date: 27 Nov 2026. Same universe, labels, metrics, bootstrap and fairness checks (coverage and degree stratified AUROC) as v2. Every variant below is reported. Decision rule agreed with the user: if v3 is not better than v2, the paper is written on v2.

## New agents
1. External disease evidence agents (Open Targets Platform, breast cancer MONDO_0007254, association datatype scores): genetic_association, somatic_mutation, rna_expression, affected_pathway, animal_model. Each datatype is one agent; a gene without a score gets 0.
   Excluded to avoid leakage: known_drug, literature, and the overall association score (which contains both).
2. Protein class agent: Open Targets target class (ChEMBL protein classification), one indicator per top level class with at least 50 genes. Caveat fixed in advance: ChEMBL classes exist mostly for proteins with bioactivity data, so this agent may carry some study bias; v3 is therefore also reported without it.

## Models (all scored out of fold, 5 fold stratified CV repeated 5 times, seeds 11 to 15)
* v3, logistic coordinator: all v2 messages + external evidence agents + protein class agent. L2 logistic regression, C = 1, balanced, standardised.
* v3, gradient boosting coordinator: same messages, HistGradientBoostingClassifier(max_iter 200, class_weight balanced, random_state 11).
* Ablations: v3 without protein class; v3 without external evidence; external evidence agents alone (no TCGA omics, no druggability).

## Decision
v3 counts as better than v2 only if its AUROC is higher with bootstrap p < 0.05 and its coverage and degree stratified AUROCs are not lower. The primary v3 model is the logistic coordinator; the gradient boosting version is reported but not chosen after the fact.

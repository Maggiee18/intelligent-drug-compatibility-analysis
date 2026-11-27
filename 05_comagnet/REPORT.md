# CoMAG-Net gene extraction: run report

All numbers below are printed by the cells of this analysis or read from the CSV files named.

## Inputs and audit
* Expression: recomputed from `counts_filtered_224` (112 tumour–normal pairs) with TMM log-CPM and a paired empirical-Bayes moderated t. Against the 2,434 archived significant genes it reproduces log2FC with Pearson r = 0.99998 (largest difference 0.093) and every one stays at q < 0.05.
* Why recomputed: the archived limma table had 13,958 rows but its gene identifiers were row numbers; only 6,515 genes carried a symbol into the merged table.
* Mutation: the archived "all genes" mutation column came from the 977-patient cohort and listed only mutated genes. Here the 58 matched patients are used and unmutated genes are kept as measured zeros.
* Methylation: gene-level Δβ with no promoter annotation, so methylation scores disease relevance but cannot point a direction.

## Funnel (selection_funnel.csv)
| tier                                                                                     |   genes |
|:-----------------------------------------------------------------------------------------|--------:|
| 1 Initial gene universe (>=1 measured layer)                                             |   31036 |
| 2a Measured: expression (112 pairs)                                                      |   14073 |
| 2b Measured: methylation (90 pairs)                                                      |    4290 |
| 2c Measured: CNV (58 pairs)                                                              |   27882 |
| 2d Measured: mutation (58 patients, incl. measured zero)                                 |   18918 |
| 3a Shared by >=2 layers                                                                  |   18594 |
| 3b Shared by all 4 layers                                                                |    2334 |
| 4 Statistically significant alteration in >=1 tested layer (q<0.05 and effect threshold) |   11668 |
| 4b (mutation observed in >=1 of 58 patients; no test)                                    |    2084 |
| 5 Biologically interpretable: >=1 eligible directional observation                       |    9685 |
| 6a Nominated by the game (T>0)                                                           |    9685 |
| 6b Directionally unambiguous (C_dir>=0.2)                                                |    9424 |
| 6c FINAL: cooperative coalition of >=2 concordant layers, unambiguous direction          |     503 |

![Gene selection funnel](gene_selection_funnel.png)

## Baselines (baselines.csv)
DepMap Chronos is available here only for the 156 previously shortlisted genes.

| method                         |   DepMap_n |   spearman_vs_neg_chronos |     p |   top100_shared_with_CoMAG |   top100_in_previous_157 |   spearman_with_CoMAG_T |
|:-------------------------------|-----------:|--------------------------:|------:|---------------------------:|-------------------------:|------------------------:|
| CoMAG-Net (T)                  |        156 |                     0.01  | 0.899 |                        100 |                        2 |                   1     |
| Expression only                |        156 |                     0.048 | 0.553 |                          5 |                        7 |                   0.267 |
| Methylation only               |        156 |                    -0.148 | 0.066 |                          0 |                        7 |                   0.104 |
| CNV only                       |        156 |                     0.038 | 0.639 |                          1 |                        3 |                   0.59  |
| Mutation only                  |        156 |                     0.041 | 0.615 |                          1 |                        1 |                   0.126 |
| Draft mean of available scores |        156 |                    -0.041 | 0.611 |                          0 |                        0 |                   0.542 |
| Direction-aware sum            |        156 |                     0.014 | 0.857 |                         40 |                        4 |                   0.996 |
| Direction-aware sum + H        |        156 |                     0.014 | 0.863 |                         63 |                        4 |                   0.999 |
| Static full coalition          |        156 |                     0.01  | 0.899 |                        100 |                        2 |                   1     |

## Ablations and parameter sensitivity (ablation_sensitivity.csv)
| run                                            |   spearman_T |   top100_overlap |   top500_overlap |   n_inhibition |   n_restoration |   n_multi_member |
|:-----------------------------------------------|-------------:|-----------------:|-----------------:|---------------:|----------------:|-----------------:|
| default (tau .25, beta .30, delta .50, mu .15) |       1      |              100 |              500 |           3911 |            5513 |              503 |
| remove agent E                                 |       0.8464 |                5 |              105 |           3478 |            4108 |               63 |
| remove agent M                                 |       0.9999 |               91 |              499 |           3912 |            5513 |              503 |
| remove agent C                                 |       0.524  |                3 |              135 |            810 |            2284 |               54 |
| remove agent U                                 |       0.9742 |               91 |              386 |           3958 |            5260 |              388 |
| tau=0.15                                       |       1      |              100 |              500 |           3902 |            5507 |              503 |
| tau=0.35                                       |       1      |              100 |              500 |           3919 |            5521 |              503 |
| tau=0.0                                        |       1      |              100 |              500 |           3897 |            5498 |              503 |
| beta=0                                         |       1      |               65 |              499 |           3910 |            5513 |              503 |
| beta=0.15                                      |       1      |               90 |              499 |           3911 |            5513 |              503 |
| beta=0.6                                       |       1      |               98 |              499 |           3911 |            5513 |              503 |
| delta=0                                        |       0.9989 |               98 |              498 |           3898 |            5500 |              503 |
| delta=0.25                                     |       0.9997 |              100 |              499 |           3902 |            5509 |              503 |
| delta=1.0                                      |       0.9994 |              100 |              499 |           3930 |            5527 |              503 |
| mu=0                                           |       0.9973 |               71 |              499 |           3914 |            5514 |              503 |
| mu=0.05                                        |       0.9988 |               80 |              499 |           3913 |            5514 |              503 |
| mu=0.3                                         |       0.9982 |               90 |              498 |           3906 |            5510 |              503 |
| network rewired (degree-preserving, seed 7)    |       0.9996 |               86 |              499 |           3910 |            5513 |              503 |

In all 4,196 inhibition and 5,795 restoration hypotheses that had an eligible agent, the selected coalition equalled the full set of eligible agents. With these data and default parameters the coalition search therefore reproduces the static full coalition exactly.

## Decision sensitivity (sensitivity_decisions.csv)
| run                                            |   final_size |   shared_with_primary |   jaccard |   spearman_T |   top100_overlap |
|:-----------------------------------------------|-------------:|----------------------:|----------:|-------------:|-----------------:|
| primary                                        |          503 |                   503 |     1     |        1     |              100 |
| CNV |log2 ratio| >= 0.05                       |          944 |                   503 |     0.533 |        0.856 |               89 |
| CNV |log2 ratio| >= 0.2                        |          224 |                   224 |     0.445 |        0.781 |               86 |
| methylation hyper=loss, hypo=gain (gene level) |         1343 |                   501 |     0.372 |        0.936 |               44 |
| mutation frequency from 977 patients           |          503 |                   503 |     1     |        0.998 |               91 |

## Tests
`pytest tests`: 11 passed (worked example 0.3074 / 0.0131, C_dir 0.918, Shapley 0.1662 / 0.1412).
`run_pipeline.py` reproduces genes.csv (max |ΔT| < 1e-15) and the same 503 final genes.

# Intelligent Drug Compatibility Analysis

Multi omics drug repurposing for breast cancer. We take matched tumour and normal samples from TCGA BRCA, find genes that are clearly altered across four molecular layers (expression, DNA methylation, copy number and somatic mutation), and rank existing drugs that act on those genes using graded evidence.

UROP project, SRM University AP.
Team: Annepu Sai Meghana, Penugonda Devi Harshitha, Yedumbakula Lakshmi Maheswari.
Guide: Dr. Ashmita Dey, Assistant Professor.

## What is in this repository

| Folder | What it holds |
|---|---|
| `01_preprocessing/` | Python scripts that inspect, pair and filter the TCGA BRCA expression data (`src/`), and the recovered R command history of the original analysis (`R_history/`) |
| `02_results/` | Every result table and figure of the original pipeline: differential expression, methylation and CNV, mutation frequencies, the 157 and 91 candidate gene scores, enrichment (GO, KEGG, Reactome), Open Targets and ChEMBL drug evidence, the drug composite score D, DepMap validation and robustness checks |
| `03_multi_agent/` | The first multi agent version: each omics layer as an agent, seven consensus protocols, and communicating agents |
| `04_improvements/` | PRISM augmented drug scores, the direction aware DepMap analysis and permutation tests |
| `05_comagnet/` | CoMAG‑Net, the cooperative multi agent gene prioritisation built from our guide's methodology: stage 1 package (coalition game and Shapley explanations), stage 2 coordinator, agent baselines, tests, all outputs, run report and the full analysis notebook |
| `05_comagnet/benchmark/` | The leakage aware benchmark: labels, Open Targets inputs, every baseline result, the dated protocols written before each model was run, paired bootstrap tests, out of fold predictions, coordinator weights and the rejected leakage test model |
| `06_timesplit/` | Time split validation (trained on targets known before 2016, tested on the 28 that reached Phase 3 later) and the literature check of the top 10 new candidates |
| `07_paper_scientific_reports/` | The Scientific Reports manuscript: LaTeX source, supplementary file, figures, `make_figs.py` that redraws every figure from the result files, and both PDFs |
| `reports/` | Earlier IEEE paper draft, full project report, simple explanation guides, UROP report (docx and PDF, with build scripts) and the presentation slides |

## Pipeline at a glance

1. **Data**: TCGA BRCA, Broad Firehose release 2016_01_28. 112 expression pairs, 90 methylation pairs, 58 CNV pairs, 58 patients with mutation data.
2. **Per layer analysis**: paired limma style tests, overlap weighted CNV per gene, mutation frequency.
3. **Gene prioritisation**: percentile scores per layer, strict and missingness aware integration (157 candidates, 91 complete), then CoMAG‑Net.
4. **Enrichment**: GO, Reactome and KEGG with clusterProfiler and ReactomePA.
5. **Drug evidence**: Open Targets and ChEMBL 37; composite D = 0.50 T + 0.25 A + 0.25 V, scored only with complete evidence.
6. **Validation**: DepMap Chronos, PRISM and GDSC2, permutation tests.

## CoMAG‑Net results (as reported in the paper)

**Stage 1, direction aware coalition game** (`05_comagnet/comagnet/`)

* 31,036 measured genes → 9,685 with direction eligible evidence → **503 selected genes** (150 inhibition, 353 restoration), each supported by at least two concordant layers; 224 survive a stricter CNV threshold.
* Exact, closed form Shapley values explain every call. All 11 unit tests pass, including the worked example.

**Stage 2, learned coordinator** (`05_comagnet/comagnet_v2.py`)

* Adds a druggability agent and a tumour expression agent; a cross fitted logistic coordinator (5 folds × 5 seeds) learns how much to trust each message.
* Against 268 targets of Phase 3 or approved breast cancer drugs: **AUROC 0.861** (95% CI 0.844 to 0.875), **0.783** coverage stratified, **0.816** degree stratified, ahead of all eleven baselines (`05_comagnet/benchmark/benchmark_comagnet_v2.csv`).
* A higher scoring variant (0.895) was rejected by the pre specified leakage test because its gain came from ChEMBL protein classes (`benchmark_comagnet_v3.csv`).

**Time split validation** (`06_timesplit/`)

* Trained only on targets known before 2016, CoMAG‑Net ranked the 28 targets that first reached Phase 3 later with **AUROC 0.902**; druggability alone did as well (0.919), as reported in the paper.

Rerun it:

```bash
pip install pandas numpy scipy scikit-learn statsmodels networkx matplotlib pytest requests
cd 05_comagnet
python -m pytest -q tests                      # 11 tests
python run_pipeline.py --results ../02_results --out outputs   # stage 1
cd ../06_timesplit && python run_timesplit.py  # time split (dates already in drug_first_phase3_breast.csv)
cd ../07_paper_scientific_reports && python make_figs.py        # all paper figures
```

The stage 2 functions (`build_messages`, `coordinator_cv`) are called in `CoMAGNet_analysis_notebook.ipynb`; they reproduce AUROC 0.8605 on the 268 labels.

## Data not included

These files are too large for GitHub or belong to their providers. Download them from the original sources:

* Raw TCGA BRCA Firehose files (mRNA counts, methylation, CNV segments, MAF): https://gdac.broadinstitute.org/
* Raw ChEMBL activity pages and the full 69 target activity table (123 MB): https://www.ebi.ac.uk/chembl/
* DepMap 26Q3 CRISPR (Chronos) and PRISM 24Q2: https://depmap.org/portal/download/
* GDSC2: https://www.cancerrxgene.org/downloads

Some older scripts use absolute paths from the machine they ran on; change the path at the top of the script to your local copy.

## Note

All rankings are computational prioritisation for laboratory follow up. They are not evidence of clinical efficacy and not treatment advice.

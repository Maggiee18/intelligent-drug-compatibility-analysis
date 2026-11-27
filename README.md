# Intelligent Drug Compatibility Analysis

Multi omics drug repurposing for breast cancer. We take matched tumour and normal samples from TCGA BRCA, find genes that are clearly altered across four molecular layers (expression, DNA methylation, copy number and somatic mutation), and rank existing drugs that act on those genes using graded evidence.

UROP project, SRM University AP.
Team: Sai Meghana Annepu, Devi Harshitha Penugonda, Lakshmi Maheswari Yedumbakula.
Guide: Dr. Ashmita Dey, Assistant Professor.

## What is in this repository

| Folder | What it holds |
|---|---|
| `01_preprocessing/` | Python scripts that inspect, pair and filter the TCGA BRCA expression data (`src/`), and the recovered R command history of the original analysis (`R_history/`) |
| `02_results/` | Every result table and figure of the original pipeline: differential expression, methylation and CNV, mutation frequencies, the 157 and 91 candidate gene scores, enrichment (GO, KEGG, Reactome), Open Targets and ChEMBL drug evidence, the drug composite score D, DepMap validation and robustness checks |
| `03_multi_agent/` | The first multi agent version: each omics layer as an agent, seven consensus protocols, and communicating agents |
| `04_improvements/` | PRISM augmented drug scores, the direction aware DepMap analysis and permutation tests |
| `05_comagnet/` | CoMAG‑Net, the cooperative multi agent gene prioritisation built from our guide's methodology: package, tests, all outputs, run report and the full analysis notebook |
| `reports/` | IEEE paper (LaTeX source, figures, PDF), full project report, simple explanation guide, UROP report (docx and PDF, with build scripts) and the presentation slides |

## Pipeline at a glance

1. **Data**: TCGA BRCA, Broad Firehose release 2016_01_28. 112 expression pairs, 90 methylation pairs, 58 CNV pairs, 58 patients with mutation data.
2. **Per layer analysis**: paired limma style tests, overlap weighted CNV per gene, mutation frequency.
3. **Gene prioritisation**: percentile scores per layer, strict and missingness aware integration (157 candidates, 91 complete), then CoMAG‑Net.
4. **Enrichment**: GO, Reactome and KEGG with clusterProfiler and ReactomePA.
5. **Drug evidence**: Open Targets and ChEMBL 37; composite D = 0.50 T + 0.25 A + 0.25 V, scored only with complete evidence.
6. **Validation**: DepMap Chronos, PRISM and GDSC2, permutation tests.

## CoMAG‑Net results (05_comagnet)

* 31,036 measured genes → 9,685 with direction eligible evidence → **503 final genes** (150 inhibition, 353 restoration), each supported by at least two concordant layers.
* 224 of these survive a stricter CNV threshold (the robust core).
* All 11 unit tests pass, including the worked example in the methodology.
* Full details: `05_comagnet/REPORT.md`, `05_comagnet/final_candidates.csv`, and the step by step notebook `05_comagnet/CoMAGNet_analysis_notebook.ipynb`.

Rerun it:

```bash
pip install pandas numpy scipy statsmodels networkx pytest
cd 05_comagnet
python -m pytest -q tests
python run_pipeline.py --results ../02_results --out outputs
```

## Data not included

These files are too large for GitHub or belong to their providers. Download them from the original sources:

* Raw TCGA BRCA Firehose files (mRNA counts, methylation, CNV segments, MAF): https://gdac.broadinstitute.org/
* Raw ChEMBL activity pages and the full 69 target activity table (123 MB): https://www.ebi.ac.uk/chembl/
* DepMap 26Q3 CRISPR (Chronos) and PRISM 24Q2: https://depmap.org/portal/download/
* GDSC2: https://www.cancerrxgene.org/downloads

Some older scripts use absolute paths from the machine they ran on; change the path at the top of the script to your local copy.

## Note

All rankings are computational prioritisation for laboratory follow up. They are not evidence of clinical efficacy and not treatment advice.

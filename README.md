# Functional Modules of Congenital Heart Disease Transcription Factors

Analysis code for the study *"Functional Modules of Congenital Heart Disease
Transcription Factors Define Developmental Programs and Pharmacological
Vulnerabilities."*

This repository reproduces a Perturb-seq–driven analysis that (1) builds signed
transcriptional signatures for CHD-relevant transcription factors (TFs) from a
published CRISPRi Perturb-seq atlas of iPSC→cardiomyocyte differentiation,
(2) groups the TFs into functional modules, (3) characterises each module's
effect on developmental-stage marker programs and pathways, (4) validates the
modules in an independent prenatal human-heart single-cell dataset, and
(5) performs module-level LINCS/L1000 connectivity mapping to nominate
hypothesis-generating pharmacological probes.

> **Note on scope.** The drug-connectivity results are computational
> hypotheses, not therapeutic recommendations. See the manuscript Limitations.

## Repository layout

```
scripts/     ordered analysis steps (01–09) + figure scripts (fig01–fig09, figS1)
data/        input tables (derived inputs included; large raw inputs fetched — see below)
results/
  tables/    output CSVs produced by the analysis scripts
  figures/   publication figures (PNG)
```

## Data sources

This work reuses processed data released by the original Perturb-seq study:

- **Primary DE table** (`Figure5_filtered_df.csv`, ~40 MB) and related processed
  tables are hosted in the authors' repository
  [`Hon-lab/TFperturb_CM`](https://github.com/Hon-lab/TFperturb_CM). Download
  `Figure5/filtered_df.csv` and place it at `data/Figure5_filtered_df.csv`
  before running `scripts/01_signed_signatures.py`.
- **Derived inputs** built here and included in `data/`:
  `region2gene.csv` (perturbed genomic region → target gene/TF map) and
  `chd_gene_evidence.csv` (CHD gene de novo–variant / curated evidence).
- **External validation** (`scripts/08_external_validation.py`) queries the
  CZ CELLxGENE Census 2025-11-08 release directly, uses whole-transcriptome
  library sizes for CP10K normalization, and reports both all-cell and
  primary-data-only sensitivity results.
- **Connectivity mapping** uses the L1000CDS2 web API
  (`https://maayanlab.cloud/L1000CDS2`) with the fixed
  `cpcd-gse70138-v1.0` database. Script 06 can refresh and cache the per-TF
  responses; script 07 aggregates the committed connectivity table directly.

## Environment

Most scripts run in a standard scientific-Python environment
(`pandas`, `numpy`, `scipy`, `matplotlib`, `seaborn`, `networkx`). The external
validation step additionally needs `anndata` and `cellxgene-census` (see
`requirements.txt`). Tested with Python 3.11–3.13.

```bash
pip install -r requirements.txt
```

## Reproducing the analysis

Run the numbered scripts in order from the repository root:

```bash
python scripts/01_signed_signatures.py       # -> results/tables/tf_signatures.csv
python scripts/02_chd_tf_selection.py         # -> results/tables/chd_tf_list.csv
python scripts/03_functional_modules.py       # -> results/tables/tf_modules.csv
python scripts/04_stage_impact.py             # -> results/tables/module_stage_impact.csv
python scripts/05_module_connectivity.py      # -> results/tables/module_connectivity.csv
python scripts/06_connectivity_scores.py      # -> results/tables/connectivity_scores.csv
python scripts/07_drug_ranking.py             # -> results/tables/drug_candidates_ranked.csv
python scripts/08_external_validation.py      # -> results/tables/external_module_scores_by_celltype.csv
python scripts/09_bootstrap_stability.py      # -> results/tables/module_bootstrap_stability.csv
```

Figure scripts (`fig01`–`fig09`, `figS1`) read the tables in `results/tables/`
and write PNGs to `results/figures/`. Pre-computed outputs for all tables and
figures are already included so the repository is browsable without rerunning.

## Functional modules

| Module | Label | Members |
|---|---|---|
| **M1** | Cardiac-fate core | CHD7, TBX20, SMAD4, NKX2-5, HAND2, ISL1, KDM5B, TBX5, MEF2A, MEF2C |
| **M2** | Coactivator / signaling-patterning | EP300, CREBBP, CITED2, FOXH1, GATA6, PITX2, MEIS1, LZTR1, LZTS1, MYRF, ZNF425, SMAD2, SMAD6 |
| **M3** | Mesendoderm / TGF-β (provisional) | GATA4, SMAD3, EOMES |

## Citation

If you use this code, please cite the manuscript and the original Perturb-seq
data source (Hon & Munshi labs, UTSW; bioRxiv 2025.12.15.694070). Reference
metadata (PMIDs/DOIs) in the manuscript were retrieved from PubMed
(National Library of Medicine).

## License

Code is released under the MIT License (see `LICENSE`).

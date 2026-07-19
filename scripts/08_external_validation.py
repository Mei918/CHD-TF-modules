"""Validate TF modules in prenatal human heart using CELLxGENE Census."""

import json

import cellxgene_census
import numpy as np
import pandas as pd

CENSUS_VERSION = "2025-11-08"
STAGES = [f"{week}{'th' if 10 <= week <= 20 else 'th'} week post-fertilization stage" for week in range(8, 21)]
MODULES = {
    "M1": ["CHD7", "TBX20", "SMAD4", "NKX2-5", "HAND2", "ISL1", "KDM5B", "TBX5", "MEF2A", "MEF2C"],
    "M2": ["EP300", "CREBBP", "CITED2", "FOXH1", "GATA6", "PITX2", "MEIS1", "LZTR1", "LZTS1", "MYRF", "ZNF425", "SMAD2", "SMAD6"],
    "M3": ["GATA4", "SMAD3", "EOMES"],
}
GENES = sum(MODULES.values(), [])

obs_filter = (
    "tissue_general == 'heart' and development_stage in ["
    + ",".join(repr(stage) for stage in STAGES)
    + "]"
)
var_filter = "feature_name in [" + ",".join(repr(gene) for gene in GENES) + "]"

with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
    adata = cellxgene_census.get_anndata(
        census,
        organism="Homo sapiens",
        measurement_name="RNA",
        X_name="raw",
        obs_value_filter=obs_filter,
        obs_column_names=["cell_type", "development_stage", "dataset_id", "is_primary_data", "raw_sum"],
        var_value_filter=var_filter,
        var_column_names=["feature_name"],
    )

adata.var_names = adata.var["feature_name"].astype(str)
X = adata.X.tocsr().astype(float)
library_size = adata.obs["raw_sum"].to_numpy(float)
normalized = X.multiply((10_000.0 / library_size)[:, None]).tocsr()
normalized.data = np.log1p(normalized.data)

gene_position = {gene: i for i, gene in enumerate(adata.var_names)}
for module, genes in MODULES.items():
    positions = [gene_position[gene] for gene in genes]
    adata.obs[module] = np.asarray(normalized[:, positions].mean(axis=1)).ravel()


def summarize(obs, label):
    summary = obs.groupby("cell_type", observed=True).agg(
        n=("M1", "size"), M1=("M1", "mean"), M2=("M2", "mean"), M3=("M3", "mean")
    )
    summary = summary[summary["n"] >= 300].sort_values("n", ascending=False)
    summary.insert(0, "analysis_subset", label)
    return summary.reset_index()


all_cells = summarize(adata.obs, "all_cells")
primary_cells = summarize(adata.obs[adata.obs["is_primary_data"]], "primary_only")
combined = pd.concat([all_cells, primary_cells], ignore_index=True)
combined.to_csv("results/tables/external_module_scores_by_celltype.csv", index=False)

metadata = {
    "census_version": CENSUS_VERSION,
    "all_cells": int(adata.n_obs),
    "primary_cells": int(adata.obs["is_primary_data"].sum()),
    "non_primary_cells": int((~adata.obs["is_primary_data"]).sum()),
    "normalization": "log1p(raw_count / whole-transcriptome raw_sum * 10000)",
}
with open("results/tables/external_validation_metadata.json", "w") as handle:
    json.dump(metadata, handle, indent=2)
print(json.dumps(metadata, indent=2))

"""
Independent validation: module scores in prenatal human heart (CELLxGENE Census). Env: cxg.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: external_validation.csv
Environment: cxg

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import anndata as adx, numpy as np, pandas as pd, scipy.sparse as sp

ad = adx.read_h5ad('data/prenatal_heart_moduleTFs.h5ad')
ad.var_names = ad.var['feature_name'].astype(str)
X = ad.X
if sp.issparse(X): X = X.toarray()
X = np.asarray(X, dtype=float)
# CP10k + log1p
lib = X.sum(1, keepdims=True); lib[lib == 0] = 1
Xn = np.log1p(X / lib * 1e4)

Xndf = pd.DataFrame(Xn, columns=ad.var_names, index=ad.obs_names)

modules = {
    'M1: Cardiac-fate core': ['CHD7', 'TBX20', 'SMAD4', 'NKX2-5', 'HAND2', 'ISL1', 'KDM5B', 'TBX5', 'MEF2A', 'MEF2C'],
    'M2: Coactivator / signaling-patterning': ['EP300', 'CREBBP', 'CITED2', 'FOXH1', 'GATA6', 'PITX2', 'MEIS1', 'LZTR1', 'LZTS1', 'MYRF', 'ZNF425', 'SMAD2', 'SMAD6'],
    'M3: Mesendoderm / TGF-β': ['GATA4', 'SMAD3', 'EOMES'],
}

for m, g in modules.items():
    gg = [x for x in g if x in Xndf.columns]
    ad.obs[m + '_abs'] = Xndf[gg].mean(1).values

ct = ad.obs['cell_type'].astype(str)
vc = ct.value_counts(); keep = vc[vc >= 300].index
ad.obs['ct2'] = np.where(ct.isin(keep), ct, 'other')

cols_abs = [m + '_abs' for m in modules]
tab2 = ad.obs.groupby('ct2', observed=True)[cols_abs].mean()
tab2['n'] = ad.obs.groupby('ct2', observed=True).size()
tab2 = tab2[tab2.index != 'other']
# rename cols
tab2.columns = ['M1', 'M2', 'M3', 'n']
tab2.to_csv("results/tables/external_module_scores_by_celltype.csv")

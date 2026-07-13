"""
Cluster TFs into functional modules (M1/M2/M3) by signed-signature correlation.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: functional_modules.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

tf_sig = pd.read_csv('results/tables/tf_signatures.csv')
conn = pd.read_csv('results/tables/connectivity_scores.csv')
tf26 = sorted(conn['TF'].unique())

mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')
mat26 = mat.loc[[t for t in tf26 if t in mat.index]]

tfs = mat26.index.tolist()
n = len(tfs)
corr = np.full((n, n), np.nan)
MINOV = 15
for i in range(n):
    for j in range(n):
        a = mat26.iloc[i]; b = mat26.iloc[j]
        both = a.notna() & b.notna()
        if both.sum() >= MINOV:
            corr[i, j] = np.corrcoef(a[both], b[both])[0, 1]
corr = pd.DataFrame(corr, index=tfs, columns=tfs)
cf = corr.fillna(0.0); np.fill_diagonal(cf.values, 1.0)

D = 1 - cf.values
np.fill_diagonal(D, 0.0)
D = (D + D.T) / 2
cond = squareform(D, checks=False)
Z = linkage(cond, method='average')

lab4 = fcluster(Z, 4, criterion='maxclust')

smad2_i = tfs.index('SMAD2')
lab = lab4.copy()
dists = {m: D[smad2_i, lab4 == m].mean() for m in [1, 2, 3]}
nearest = min(dists, key=dists.get)
lab[smad2_i] = nearest

name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_df = pd.DataFrame({'TF': tfs, 'module_id': lab})
mod_df['module'] = mod_df['module_id'].map(name_map)
mod_df = mod_df.sort_values('module')
mod_df[['TF', 'module']].to_csv("results/tables/tf_modules.csv", index=False)

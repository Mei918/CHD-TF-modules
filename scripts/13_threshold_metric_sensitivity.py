"""13_threshold_metric_sensitivity.py
Repeat the Section 2.4 clustering over four minimum-shared-gene thresholds and two
similarity metrics. Writes results/tables/threshold_metric_sensitivity.csv (Table S27).

Inputs : results/tables/tf_signatures.csv, results/tables/tf_modules.csv
Usage  : python scripts/13_threshold_metric_sensitivity.py
"""
import re
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import adjusted_rand_score

S1 = pd.read_csv("results/tables/tf_signatures.csv")
MODS = pd.read_csv("results/tables/tf_modules.csv")

def module_code(label):
    """Module code of the published computational partition.

    SMAD2 is reported as unassigned in the paper, but the partition the adjusted
    Rand index is measured against is the computational one, in which SMAD2 sits
    in the module named by the deterministic tie-break. Its row in tf_modules.csv
    records both, e.g. 'Unassigned (tie-break placement in M2 ...)'.
    """
    if label.startswith("Unassigned"):
        m = re.search(r"placement in (M\d)", label)
        if m:
            return m.group(1)
    return label[:2]

PUB = {t: module_code(l) for t, l in zip(MODS.TF, MODS.module)}
# canonical TF order = order of first appearance in the signature table
TFS = [t for t in dict.fromkeys(S1.TF) if t in PUB]
SIG = {t: dict(zip(g.gene_names, g.log2fc))
       for t, g in S1.drop_duplicates(["TF", "gene_names"]).groupby("TF")}

def partition(min_shared=15, metric="pearson"):
    n = len(TFS); R = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a, b = SIG[TFS[i]], SIG[TFS[j]]
            sh = [g for g in a if g in b]
            if len(sh) >= min_shared:
                f = pearsonr if metric == "pearson" else spearmanr
                r = f([a[g] for g in sh], [b[g] for g in sh])[0]
                R[i, j] = R[j, i] = 0.0 if np.isnan(r) else r
    np.fill_diagonal(R, 1.0)
    D = 1 - R; np.fill_diagonal(D, 0); D = (D + D.T) / 2
    lab = fcluster(linkage(squareform(D, checks=False), method="average"), 4, criterion="maxclust")
    sizes = pd.Series(lab).value_counts()
    for c in [c for c in sizes.index if sizes[c] == 1]:          # merge singletons
        i = int(np.where(lab == c)[0][0])
        multi = sorted([k for k in sizes.index if sizes[k] > 1])
        lab[i] = multi[int(np.argmin([D[i, lab == k].mean() for k in multi]))]
    return lab, D

def to_module(lab):
    out = {c: pd.Series([PUB[TFS[i]] for i in range(len(TFS)) if lab[i] == c]).mode()[0]
           for c in set(lab)}
    return [out[c] for c in lab]

ref = [PUB[t] for t in TFS]
rows = []
for ms in (10, 15, 20, 30):
    for met in ("pearson", "spearman"):
        lab, _ = partition(ms, met); mod = to_module(lab)
        chg = [TFS[i] for i in range(len(TFS)) if mod[i] != ref[i]]
        nz = sum(1 for i in range(len(TFS)) for j in range(i + 1, len(TFS))
                 if len([g for g in SIG[TFS[i]] if g in SIG[TFS[j]]]) < ms)
        m1 = [TFS[i] for i in range(len(TFS)) if ref[i] == "M1"]
        rows.append(dict(min_shared_genes=ms, metric=met, pairs_set_to_zero=nz,
                         pct_zeroed=round(100 * nz / 325, 1),
                         ARI_vs_published=round(adjusted_rand_score(ref, lab), 3),
                         n_TFs_changing=len(chg), TFs_changing=";".join(chg) or "none",
                         M1_intact=all(mod[TFS.index(t)] == mod[TFS.index(m1[0])] for t in m1)))
pd.DataFrame(rows).to_csv("results/tables/threshold_metric_sensitivity.csv", index=False)
print("wrote results/tables/threshold_metric_sensitivity.csv")

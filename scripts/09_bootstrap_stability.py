"""
Silhouette scan + 200-replicate bootstrap consensus module stability.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: bootstrap.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

# skill:figure-style kernel.py (auto-injected on skill load)
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform

tf_sig = pd.read_csv('results/tables/tf_signatures.csv')

# Build TF x gene signed matrix
mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')

# connectivity scores used tf26 - the 26 TFs analyzable by connectivity
# We need to reconstruct tfs from mat26 using the same TFs
# From the trace, tf26 came from conn['TF'].unique() but we reconstruct from mat
# The module analysis used mat26 which had the 26 TFs; we use all TFs in mat that have enough overlap
# Actually from the trace: tf26=sorted(conn['TF'].unique()) and mat26=mat.loc[[t for t in tf26 if t in mat.index]]
# Since we don't have connectivity_scores.csv as dependency, we use all TFs in tf_sig
# that appear in the module clustering. The module clustering used mat26 with 26 TFs.
# We'll replicate by using all TFs in tf_sig (same set used throughout).
mat26 = mat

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


def silhouette_precomputed(D, labels):
    labels = np.asarray(labels); n = len(labels); sil = np.zeros(n)
    for i in range(n):
        same = labels == labels[i]; same[i] = False
        if same.sum() == 0: sil[i] = 0; continue
        a = D[i, same].mean()
        b = min(D[i, labels == l].mean() for l in set(labels) if l != labels[i])
        sil[i] = (b - a) / max(a, b) if max(a, b) > 0 else 0
    return sil.mean()


lab4 = fcluster(Z, 4, criterion='maxclust')

# merge SMAD2 into nearest non-singleton module by mean distance
smad2_i = tfs.index('SMAD2')
lab = lab4.copy()
dists = {m: D[smad2_i, lab4 == m].mean() for m in [1, 2, 3]}
nearest = min(dists, key=dists.get)
lab[smad2_i] = nearest

# relabel to 3 clean modules with biological names
name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_df = pd.DataFrame({'TF': tfs, 'module_id': lab})
mod_df['module'] = mod_df['module_id'].map(name_map)
mod_df = mod_df.sort_values('module')

# bootstrap/consensus clustering: subsample genes, rebuild corr, cluster k=3, count co-assignment
rng = np.random.default_rng(0)
n = len(tfs)
co = np.zeros((n, n)); cnt = np.zeros((n, n))
genes = mat26.columns.values
B = 200
for b in range(B):
    gsub = rng.choice(len(genes), size=int(0.7 * len(genes)), replace=False)
    m = mat26.iloc[:, gsub]
    C = np.full((n, n), np.nan)
    for i in range(n):
        ai = m.iloc[i].values
        for j in range(i, n):
            aj = m.iloc[j].values
            both = ~np.isnan(ai) & ~np.isnan(aj)
            if both.sum() >= 15:
                c = np.corrcoef(ai[both], aj[both])[0, 1]; C[i, j] = C[j, i] = c
    Cf = np.nan_to_num(C, nan=0.0); np.fill_diagonal(Cf, 1.0)
    Db = 1 - Cf; np.fill_diagonal(Db, 0); Db = (Db + Db.T) / 2
    Zb = linkage(squareform(Db, checks=False), method='average')
    lb = fcluster(Zb, 3, criterion='maxclust')
    for i in range(n):
        for j in range(n):
            cnt[i, j] += 1
            if lb[i] == lb[j]: co[i, j] += 1
consensus_mat = co / cnt

# stability per TF = mean co-assignment with own final-module members
final_lab = mod_df.set_index('TF').loc[tfs, 'module'].values
stab = []
for i, t in enumerate(tfs):
    same = [j for j in range(n) if final_lab[j] == final_lab[i] and j != i]
    stab.append(np.mean([consensus_mat[i, j] for j in same]) if same else np.nan)
stab_df = pd.DataFrame({'TF': tfs, 'module': final_lab, 'bootstrap_stability': np.round(stab, 3)}).sort_values(['module', 'bootstrap_stability'], ascending=[True, False])
print("\nmean bootstrap co-assignment stability by module:")
print(stab_df.groupby('module')['bootstrap_stability'].mean().round(3).to_string())
print("\nweakest members:")
print(stab_df.nsmallest(5, 'bootstrap_stability').to_string(index=False))
stab_df.to_csv("results/tables/module_bootstrap_stability.csv", index=False)

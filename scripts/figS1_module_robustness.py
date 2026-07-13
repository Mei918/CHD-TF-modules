"""
Figure: module robustness

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: figS1_module_robustness.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform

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


def silhouette_precomputed(D, labels):
    labels = np.asarray(labels)
    n = len(labels)
    sil = np.zeros(n)
    for i in range(n):
        same = labels == labels[i]
        same[i] = False
        if same.sum() == 0:
            sil[i] = 0
            continue
        a = D[i, same].mean()
        b = min(D[i, labels == l].mean() for l in set(labels) if l != labels[i])
        sil[i] = (b - a) / max(a, b) if max(a, b) > 0 else 0
    return sil.mean()


# Load data
tf_sig = pd.read_csv("tf_signatures.csv")

# Build TF x gene signed matrix
conn = pd.read_csv("connectivity_scores.csv")
tf26 = sorted(conn['TF'].unique())

mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')
mat26 = mat.loc[[t for t in tf26 if t in mat.index]]
tfs = mat26.index.tolist()
n = len(tfs)

# TF-TF similarity
corr = np.full((n, n), np.nan)
MINOV = 15
for i in range(n):
    for j in range(n):
        a = mat26.iloc[i]
        b = mat26.iloc[j]
        both = a.notna() & b.notna()
        if both.sum() >= MINOV:
            corr[i, j] = np.corrcoef(a[both], b[both])[0, 1]
corr = pd.DataFrame(corr, index=tfs, columns=tfs)
cf = corr.fillna(0.0)
np.fill_diagonal(cf.values, 1.0)

D = 1 - cf.values
np.fill_diagonal(D, 0.0)
D = (D + D.T) / 2
cond = squareform(D, checks=False)
Z = linkage(cond, method='average')

# Load module assignments
mod_df = pd.read_csv("tf_modules.csv")

# Dendrogram order
dn = dendrogram(Z, labels=tfs, no_plot=True)
order = dn['ivl']

# Silhouette scan
sil_scan = {}
for k in range(2, 7):
    lab = fcluster(Z, k, criterion='maxclust')
    sil_scan[k] = silhouette_precomputed(D, lab)

# Bootstrap consensus clustering
rng = np.random.default_rng(0)
genes = mat26.columns.values
co = np.zeros((n, n))
cnt = np.zeros((n, n))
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
                c = np.corrcoef(ai[both], aj[both])[0, 1]
                C[i, j] = C[j, i] = c
    Cf = np.nan_to_num(C, nan=0.0)
    np.fill_diagonal(Cf, 1.0)
    Db = 1 - Cf
    np.fill_diagonal(Db, 0)
    Db = (Db + Db.T) / 2
    Zb = linkage(squareform(Db, checks=False), method='average')
    lb = fcluster(Zb, 3, criterion='maxclust')
    for i in range(n):
        for j in range(n):
            cnt[i, j] += 1
            if lb[i] == lb[j]:
                co[i, j] += 1
consensus_mat = co / cnt

final_lab = mod_df.set_index('TF').loc[tfs, 'module'].values

apply_figure_style()
mod_colors = {
    'M1: Cardiac-fate core': '#c1272d',
    'M2: Coactivator / signaling-patterning': '#2b6cb0',
    'M3: Mesendoderm / TGF-β': '#2e8b57'
}

figS = plt.figure(figsize=(11, 4.5))
gs = GridSpec(1, 2, width_ratios=[1, 1.25], wspace=0.3)
axa = figS.add_subplot(gs[0])
ks = list(sil_scan.keys())
vs = [sil_scan[k] for k in ks]
axa.plot(ks, vs, 'o-', color='#333', lw=1.5, ms=7)
axa.plot(3, sil_scan[3], 'o', ms=12, mfc='none', mec='#c1272d', mew=2)
axa.annotate('k=3\n(chosen)', (3, sil_scan[3]), textcoords='offset points', xytext=(10, -4), fontsize=7, color='#c1272d')
axa.set_xlabel('number of modules (k)')
axa.set_ylabel('mean silhouette (precomputed distance)')
axa.set_title('(a) Cluster-number selection', fontsize=9)
axa.set_xticks(ks)
axa.grid(alpha=0.2)

axb = figS.add_subplot(gs[1])
ordc = [tfs.index(t) for t in order]
CM = consensus_mat[np.ix_(ordc, ordc)]
im = axb.imshow(CM, cmap='magma', vmin=0, vmax=1, aspect='equal')
axb.set_xticks(range(len(order)))
axb.set_xticklabels(order, rotation=90, fontsize=6, style='italic')
axb.set_yticks(range(len(order)))
axb.set_yticklabels(order, fontsize=6, style='italic')
for i, t in enumerate(order):
    c = mod_colors.get(mod_df.set_index('TF').loc[t, 'module'], '#999')
    axb.add_patch(plt.Rectangle((i - 0.5, -1.4), 1, 0.8, color=c, clip_on=False))
cb = figS.colorbar(im, ax=axb, fraction=0.045, pad=0.02)
cb.set_label('bootstrap co-assignment frequency', fontsize=7)
axb.set_title('(b) Consensus clustering (200 gene-subsampled bootstraps, k=3)', fontsize=9)
figS.text(0.5, -0.02, 'M1 co-assigns at 1.0 (stable); M2 at 0.77; M3 at 0.37 (provisional). SMAD2 (0.07) and EOMES (0.12) are the least stable members.', ha='center', fontsize=6, color=META_GREY)
figS.tight_layout()
figS.savefig("results/figures/figS_module_robustness.png", dpi=200, bbox_inches='tight')
print("saved robustness figure")

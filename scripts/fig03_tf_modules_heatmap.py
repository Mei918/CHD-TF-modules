"""
Figure: tf modules heatmap

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig03_tf_modules_heatmap.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform
from matplotlib.gridspec import GridSpec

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
tf_sig = pd.read_csv('results/tables/tf_signatures.csv')

# connectivity scores needed for tf26 list — derive from tf_sig directly
tf26 = sorted(tf_sig['TF'].unique())

# Build TF x gene signed matrix
mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')
mat26 = mat.loc[[t for t in tf26 if t in mat.index]]

tfs = mat26.index.tolist()
n = len(tfs)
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

lab4 = fcluster(Z, 4, criterion='maxclust')

# merge SMAD2 into nearest non-singleton module
smad2_i = tfs.index('SMAD2')
lab = lab4.copy()
dists = {m: D[smad2_i, lab4 == m].mean() for m in [1, 2, 3]}
nearest = min(dists, key=dists.get)
lab[smad2_i] = nearest

name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_df = pd.DataFrame({'TF': tfs, 'module_id': lab})
mod_df['module'] = mod_df['module_id'].map(name_map)
mod_df = mod_df.sort_values('module')

apply_figure_style()

mod_colors = {
    'M1: Cardiac-fate core': '#c1272d',
    'M2: Coactivator / signaling-patterning': '#2b6cb0',
    'M3: Mesendoderm / TGF-β': '#2e8b57'
}

fig = plt.figure(figsize=(9.5, 9.8))
gs = GridSpec(2, 2, height_ratios=[1, 6], width_ratios=[6, 0.3], hspace=0.02, wspace=0.02)

axd = fig.add_subplot(gs[0, 0])
dn = dendrogram(Z, labels=tfs, ax=axd, color_threshold=0, above_threshold_color='#555', no_labels=True)
axd.set_xticks([])
axd.set_yticks([])
for s in axd.spines.values():
    s.set_visible(False)
order2 = dn['ivl']

axh = fig.add_subplot(gs[1, 0])
C2 = corr.loc[order2, order2]
im = axh.imshow(C2.values, cmap='RdBu_r', vmin=-1, vmax=1, aspect='equal')
axh.set_xticks(range(len(order2)))
axh.set_xticklabels(order2, rotation=90, fontsize=7, style='italic')
axh.set_yticks(range(len(order2)))
axh.set_yticklabels(order2, fontsize=7, style='italic')
for i, t in enumerate(order2):
    c = mod_colors.get(mod_df.set_index('TF').loc[t, 'module'], '#999')
    axh.add_patch(plt.Rectangle((i - 0.5, len(order2) - 0.5 + 0.15), 1, 0.7, color=c, clip_on=False))
    axh.add_patch(plt.Rectangle((-1.35, i - 0.5), 0.7, 1, color=c, clip_on=False))

axcb = fig.add_subplot(gs[1, 1])
cb = fig.colorbar(im, cax=axcb)
cb.set_label("signed signature correlation (Pearson)", fontsize=7)

handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in mod_colors.values()]
axh.legend(handles,
           ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β (provisional)'],
           loc='upper left', bbox_to_anchor=(1.05, -0.02), fontsize=6.5, frameon=False,
           title="Module", title_fontsize=7)

axd.set_title("Functional modules of CHD-relevant TFs (hierarchical clustering + signature correlation)", fontsize=9)

fig.savefig("results/figures/fig_tf_modules_heatmap.png", dpi=200, bbox_inches='tight')
print("saved dendrogram-topped module heatmap; order:", order2[:5], "...")

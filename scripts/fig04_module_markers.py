"""
Figure: module markers

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig04_module_markers.png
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
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform

tf_sig = pd.read_csv('results/tables/tf_signatures.csv')

mod_colors = {'M1: Cardiac-fate core': '#c1272d',
              'M2: Coactivator / signaling-patterning': '#2b6cb0',
              'M3: Mesendoderm / TGF-β': '#2e8b57'}

# Build TF x gene signed matrix
mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')

conn_tfs = sorted(tf_sig['TF'].unique())
mat26 = mat.loc[[t for t in conn_tfs if t in mat.index]]
tfs = mat26.index.tolist()
n = len(tfs)

# TF-TF similarity
MINOV = 15
corr = np.full((n, n), np.nan)
for i in range(n):
    for j in range(n):
        a = mat26.iloc[i]; b = mat26.iloc[j]
        both = a.notna() & b.notna()
        if both.sum() >= MINOV:
            corr[i, j] = np.corrcoef(a[both], b[both])[0, 1]
corr_df = pd.DataFrame(corr, index=tfs, columns=tfs)
cf = corr_df.fillna(0.0); np.fill_diagonal(cf.values, 1.0)
D = 1 - cf.values
np.fill_diagonal(D, 0.0)
D = (D + D.T) / 2
cond = squareform(D, checks=False)
Z = linkage(cond, method='average')

lab4 = fcluster(Z, 4, criterion='maxclust')
lab = lab4.copy()

# merge SMAD2 into nearest non-singleton module
smad2_i = tfs.index('SMAD2')
dists = {m: D[smad2_i, lab4 == m].mean() for m in [1, 2, 3]}
nearest = min(dists, key=dists.get)
lab[smad2_i] = nearest

name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_df = pd.DataFrame({'TF': tfs, 'module_id': lab})
mod_df['module'] = mod_df['module_id'].map(name_map)
mod_df = mod_df.sort_values('module')

mod_members = {m: mod_df[mod_df['module'] == m]['TF'].tolist() for m in name_map.values()}


def top_module_genes(tfl, n=15, min_tfs=None):
    if min_tfs is None: min_tfs = max(2, len(tfl) // 3)
    sub = tf_sig[tf_sig['TF'].isin(tfl)]
    g = sub.groupby('gene_names').agg(mean_l2fc=('log2fc', 'mean'), n_tf=('TF', 'nunique'))
    g = g[(g['n_tf'] >= min_tfs) & (~g.index.to_series().str.match(r'^(RPS|RPL|MRP|EEF|EIF)\d'))]
    g['absm'] = g['mean_l2fc'].abs()
    return g.sort_values('absm', ascending=False).head(n).index.tolist()


module_markers = {}
for m, tfl in mod_members.items():
    module_markers[m] = top_module_genes(tfl, n=12)

gene_order = []; gene_mod = {}
for m in ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β']:
    for g in module_markers[m]:
        if g not in gene_order: gene_order.append(g); gene_mod[g] = m

tf_order = [t for m in ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β'] for t in mod_members[m]]
M = mat26.loc[[t for t in tf_order if t in mat26.index], gene_order]

apply_figure_style()
fig, ax = plt.subplots(figsize=(11, 7))
vmax = np.nanpercentile(np.abs(M.values), 95)
im = ax.imshow(M.values, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
ax.set_xticks(range(len(gene_order))); ax.set_xticklabels(gene_order, rotation=90, fontsize=6.5, style='italic')
ax.set_yticks(range(len(M.index))); ax.set_yticklabels(M.index, fontsize=7, style='italic')
cum = 0
for m in ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β']:
    sz = len([t for t in mod_members[m] if t in M.index]); cum += sz
    if cum < len(M.index): ax.axhline(cum - 0.5, color='k', lw=1)
cumg = 0
for m in ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β']:
    szg = len(module_markers[m])
    ax.add_patch(plt.Rectangle((cumg - 0.5, -1.6), szg, 0.8, color=mod_colors[m], clip_on=False))
    cumg += szg
    if cumg < len(gene_order): ax.axvline(cumg - 0.5, color='k', lw=1, alpha=0.5)
cum = 0
for m in ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β']:
    sz = len([t for t in mod_members[m] if t in M.index])
    ax.add_patch(plt.Rectangle((-1.8, cum - 0.5), 0.8, sz, color=mod_colors[m], clip_on=False)); cum += sz
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02); cb.set_label("signed log2 fold-change on TF knockdown", fontsize=7)
ax.set_title("Module marker genes: top shared downstream targets define each module", fontsize=9, pad=12)
ax.set_xlabel("Top module-defining downstream genes (grouped by module)", fontsize=7.5)
fig.text(0.5, 0.005, "Rows = TFs (grouped by module); columns = top 12 consensus downstream genes per module. Red = up on KD, blue = down.", ha='center', fontsize=6, color=META_GREY)
fig.tight_layout()
fig.savefig("results/figures/fig_module_markers.png", dpi=200, bbox_inches='tight')
print("saved module marker heatmap")

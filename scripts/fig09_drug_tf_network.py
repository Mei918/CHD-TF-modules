"""
Figure: drug tf network

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig09_drug_tf_network.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D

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


apply_figure_style()

final = pd.read_csv('results/tables/drug_candidates_ranked.csv')

# Network: top interpretable compounds (with MoA) -> TFs they reverse. Node classes: compound, TF.
# choose top compounds by MoA-annotated + breadth, limit for legibility
annotated = final[final['MoA'] != 'other/unannotated'].copy()
top_comp = annotated.sort_values('rank').head(10)['compound'].tolist()
# edges: compound-TF from comp_rank TFs list
edges = []
for _, r in annotated[annotated['compound'].isin(top_comp)].iterrows():
    for tf in str(r['TFs']).split(','):
        edges.append((r['compound'], tf, r['MoA']))
ed = pd.DataFrame(edges, columns=['compound', 'TF', 'MoA'])
tfs = sorted(ed['TF'].unique())
comps = top_comp
print("network:", len(comps), "compounds,", len(tfs), "TFs,", len(ed), "edges")

# MoA color
moa_fams = sorted(ed['MoA'].unique())
import matplotlib.cm as cm
palette = dict(zip(moa_fams, cm.tab10.colors))

fig, ax = plt.subplots(figsize=(11, 8))
# positions: compounds left column, TFs right column
cy = {c: i for i, c in enumerate(np.linspace(0, len(tfs) - 1, len(comps)))}
comp_y = {c: np.linspace(0, len(tfs) - 1, len(comps))[i] for i, c in enumerate(comps)}
tf_y = {t: i for i, t in enumerate(tfs)}
xc, xt = 0, 6
for _, e in ed.iterrows():
    ax.plot([xc, xt], [comp_y[e['compound']], tf_y[e['TF']]], color=palette[e['MoA']], alpha=0.35, lw=1.0, zorder=1)
# compound nodes
for c in comps:
    moa = ed[ed['compound'] == c]['MoA'].iloc[0]
    ax.scatter(xc, comp_y[c], s=340, color=palette[moa], edgecolor='k', lw=0.6, zorder=3)
    ax.text(xc - 0.15, comp_y[c], c, ha='right', va='center', fontsize=7)
# TF nodes
chd_tf = pd.read_csv('results/tables/chd_tf_list.csv').set_index('TF')
for t in tfs:
    tier = chd_tf.loc[t, 'evidence_tier'] if t in chd_tf.index else 'na'
    mk = {'strong': 'D', 'moderate': 's', 'cardiac-canonical': 'o'}.get(tier, 'o')
    ax.scatter(xt, tf_y[t], s=200, color='#444', marker=mk, edgecolor='k', lw=0.6, zorder=3)
    ax.text(xt + 0.15, tf_y[t], t, ha='left', va='center', fontsize=7, style='italic')
ax.set_xlim(-2, 8); ax.set_ylim(-1, len(tfs)); ax.axis('off')
ax.text(xc, len(tfs) - 0.2, "Candidate compound", ha='center', fontsize=8, weight='bold')
ax.text(xt, len(tfs) - 0.2, "CHD-relevant TF", ha='center', fontsize=8, weight='bold')
# legends
moa_handles = [Line2D([0], [0], marker='o', color='w', markerfacecolor=palette[m], markeredgecolor='k', markersize=9, label=m) for m in moa_fams]
leg1 = ax.legend(handles=moa_handles, title="Compound MoA", loc='upper left', bbox_to_anchor=(-0.02, 1.0), fontsize=6.5, title_fontsize=7, frameon=False)
ax.add_artist(leg1)
tier_handles = [Line2D([0], [0], marker=m, color='w', markerfacecolor='#444', markeredgecolor='k', markersize=9, label=l) for m, l in [('D', 'strong CHD evidence'), ('s', 'moderate'), ('o', 'cardiac-canonical')]]
ax.legend(handles=tier_handles, title="TF CHD evidence", loc='upper right', bbox_to_anchor=(1.02, 1.0), fontsize=6.5, title_fontsize=7, frameon=False)
ax.set_title("Candidate drugs predicted to reverse CHD-transcription-factor knockdown states", fontsize=9, y=1.02)
fig.text(0.5, 0.02, "Edges: compound-TF signature reversal (LINCS L1000CDS2). Only MoA-annotated top-10 compounds shown.", ha='center', fontsize=5.5, color=META_GREY)
fig.savefig("results/figures/fig_drug_tf_network.png", dpi=200, bbox_inches='tight')
print("saved network")

"""
Figure: connectivity bubble

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig08_connectivity_bubble.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import json
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.cm as cm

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


apply_figure_style()

res = pd.DataFrame(json.load(open('results/tables/lincs_results.json')))

res['conn_strength'] = (1 - res['score']).clip(lower=0)
res['signed_conn'] = np.where(res['mode'] == 'reverse', -res['conn_strength'], res['conn_strength'])

res['compound'] = res['compound'].replace('-666', np.nan)
agg = res.dropna(subset=['compound']).groupby(['TF', 'compound', 'mode']).agg(
    n_sig=('sig_id', 'nunique'), n_cell=('cell_id', 'nunique'),
    best_score=('score', 'min'), mean_strength=('conn_strength', 'mean'),
    pubchem_id=('pubchem_id', 'first')).reset_index()
agg['consensus'] = agg['mean_strength'] * np.log1p(agg['n_sig'])

plot_tfs = [t for t in ['CHD7', 'GATA6', 'GATA4', 'TBX5', 'PITX2', 'SMAD4', 'EP300', 'KDM5B', 'NKX2-5', 'MEF2C'] if t in agg['TF'].unique()]
rev = agg[(agg['mode'] == 'reverse') & (agg['TF'].isin(plot_tfs))].copy()
rev_top = rev.sort_values('consensus', ascending=False).groupby('TF').head(8)

comp_breadth = rev_top.groupby('compound')['TF'].nunique().sort_values(ascending=False)
multi = comp_breadth[comp_breadth >= 2].index.tolist()
top_single = rev_top.sort_values('consensus', ascending=False)['compound'].drop_duplicates().head(20).tolist()
sel_comp = list(dict.fromkeys(multi + top_single))[:28]
B = rev_top[rev_top['compound'].isin(sel_comp)].copy()
comp_order = sorted(sel_comp, key=lambda c: (-comp_breadth.get(c, 0), -B[B['compound'] == c]['consensus'].max()))
tf_order2 = [t for t in plot_tfs if t in B['TF'].unique()]

fig, ax = plt.subplots(figsize=(12, 5.5))
xi = {c: i for i, c in enumerate(comp_order)}
yi = {t: i for i, t in enumerate(tf_order2)}
sizes = B['n_sig'] * 22
sc = ax.scatter([xi[c] for c in B['compound']], [yi[t] for t in B['TF']],
                s=sizes, c=B['consensus'], cmap='viridis', edgecolor='k', linewidth=0.4, alpha=0.9)
ax.set_xticks(range(len(comp_order)))
ax.set_xticklabels(comp_order, rotation=90, fontsize=6)
ax.set_yticks(range(len(tf_order2)))
ax.set_yticklabels(tf_order2, fontsize=8, style='italic')
ax.set_ylim(-0.6, len(tf_order2) - 0.4)
ax.set_xlim(-0.6, len(comp_order) - 0.4)
ax.set_title("LINCS compounds predicted to REVERSE CHD-TF knockdown signatures", fontsize=9)
cb = fig.colorbar(sc, ax=ax, fraction=0.02, pad=0.01)
cb.set_label("consensus reversal\n(strength x log(n signatures))", fontsize=6)
for n in [5, 15, 30]:
    ax.scatter([], [], s=n * 22, c='grey', edgecolor='k', linewidth=0.4, label=f"{n} sigs")
ax.legend(title="LINCS signatures", loc='upper right', fontsize=6, title_fontsize=6, frameon=False, bbox_to_anchor=(1.0, 1.18), ncol=3)
ax.grid(True, alpha=0.15, linewidth=0.4)
fig.text(0.5, -0.02, "Compounds ordered by breadth (TFs hit) then consensus. Bubble = # LINCS signatures supporting reversal across cell lines.", ha='center', fontsize=5.5, color=META_GREY)
fig.tight_layout()
fig.savefig("results/figures/fig_connectivity_bubble.png", dpi=200, bbox_inches='tight')
print("saved; compounds shown:", len(comp_order))

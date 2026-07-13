"""
Figure: external validation

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig07_external_validation.png
Environment: cxg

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


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as adx

modules = {
    'M1: Cardiac-fate core': ['CHD7', 'TBX20', 'SMAD4', 'NKX2-5', 'HAND2', 'ISL1', 'KDM5B', 'TBX5', 'MEF2A', 'MEF2C'],
    'M2: Coactivator / signaling-patterning': ['EP300', 'CREBBP', 'CITED2', 'FOXH1', 'GATA6', 'PITX2', 'MEIS1', 'LZTR1', 'LZTS1', 'MYRF', 'ZNF425', 'SMAD2', 'SMAD6'],
    'M3: Mesendoderm / TGF-β': ['GATA4', 'SMAD3', 'EOMES'],
}

ad = adx.read_h5ad('data/prenatal_heart_moduleTFs.h5ad')
ad.var_names = ad.var['feature_name'].astype(str)
X = ad.X
if sp.issparse(X):
    X = X.toarray()
X = np.asarray(X, dtype=float)
# CP10k + log1p
lib = X.sum(1, keepdims=True)
lib[lib == 0] = 1
Xn = np.log1p(X / lib * 1e4)

Xndf = pd.DataFrame(Xn, columns=ad.var_names, index=ad.obs_names)
for m, g in modules.items():
    gg = [x for x in g if x in Xndf.columns]
    ad.obs[m + '_abs'] = Xndf[gg].mean(1).values
cols_abs = [m + '_abs' for m in modules]

ct = ad.obs['cell_type'].astype(str)
vc = ct.value_counts()
keep = vc[vc >= 300].index
ad.obs['ct2'] = np.where(ct.isin(keep), ct, 'other')

tab2 = ad.obs.groupby('ct2', observed=True)[cols_abs].mean()
tab2['n'] = ad.obs.groupby('ct2', observed=True).size()
tab2 = tab2[tab2.index != 'other']
tab2.columns = ['M1', 'M2', 'M3', 'n']

apply_figure_style()

focus_ct = ['cardiac muscle cell', 'ventricular cardiac muscle cell', 'fibroblast', 'stromal cell',
            'mesothelial cell of epicardium', 'endocardial cell', 'endothelial cell',
            'smooth muscle cell', 'epicardial adipocyte']
H = tab2.loc[[c for c in focus_ct if c in tab2.index], ['M1', 'M2', 'M3']].copy()
Hz = (H - H.mean(0)) / H.std(0)
fig, ax = plt.subplots(figsize=(5.2, 5.2))
im = ax.imshow(Hz.values, cmap='RdBu_r', vmin=-1.8, vmax=1.8, aspect='auto')
ax.set_xticks(range(3))
ax.set_xticklabels(['M1\nCardiac-fate', 'M2\nCoactivator', 'M3\nMesendoderm'], fontsize=8)
ax.set_yticks(range(len(H)))
ax.set_yticklabels(H.index, fontsize=8)
for i in range(len(H)):
    for j in range(3):
        ax.text(j, i, f"{H.values[i, j]:.2f}", ha='center', va='center', fontsize=7,
                color='white' if abs(Hz.values[i, j]) > 1.0 else '#222')
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label('relative module score (z across cell types)', fontsize=7)
ax.set_title("Independent validation: module scores in\nprenatal human heart (CELLxGENE, 169,564 cells)", fontsize=9)
ax.set_xlabel("Functional module (mean log-normalized TF expression; cell text = raw)", fontsize=7)
fig.tight_layout()
fig.savefig("results/figures/fig_external_validation.png", dpi=200, bbox_inches='tight')
tab2.to_csv("results/tables/external_module_scores_by_celltype.csv")
print("M3 top cell type:", tab2['M3'].idxmax(), round(tab2['M3'].max(), 2))
print("Within cardiac muscle cell: M1=%.2f M2=%.2f M3=%.2f" % tuple(tab2.loc['cardiac muscle cell', ['M1', 'M2', 'M3']]))
print("saved figure + csv")

"""
Score each module's knockdown impact on differentiation-stage marker programs.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: stage_impact.csv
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


import pandas as pd
import numpy as np

tf_sig = pd.read_csv('results/tables/tf_signatures.csv')
mod_df = pd.read_csv('results/tables/tf_modules.csv')

mod_members = {m: mod_df[mod_df['module'] == m]['TF'].tolist() for m in mod_df['module'].unique()}

stage_markers = {
    'Pluripotency': ['POU5F1', 'NANOG', 'SOX2', 'LIN28A', 'DPPA4', 'ZFP42', 'TDGF1'],
    'Primitive streak / Mesendoderm': ['T', 'MIXL1', 'EOMES', 'GSC', 'WNT3', 'NODAL', 'FGF8'],
    'Cardiac mesoderm': ['MESP1', 'KDR', 'PDGFRA', 'GATA4', 'ISL1', 'HAND1', 'FOXF1'],
    'Cardiac progenitor': ['NKX2-5', 'TBX5', 'GATA4', 'MEF2C', 'HAND2', 'TBX20', 'ISL1'],
    'Cardiomyocyte (structural/functional)': ['TNNT2', 'MYH6', 'MYH7', 'ACTC1', 'NPPA', 'MYL7', 'TTN', 'RYR2', 'PLN', 'TNNI3'],
}

def module_stage_impact(tfl, markers):
    sub = tf_sig[tf_sig['TF'].isin(tfl) & tf_sig['gene_names'].isin(markers)]
    if len(sub) == 0: return np.nan, 0
    return sub['log2fc'].mean(), sub['gene_names'].nunique()

rows = []
for m, tfl in mod_members.items():
    for stage, mk in stage_markers.items():
        val, ncov = module_stage_impact(tfl, mk)
        rows.append(dict(module=m, stage=stage, mean_log2fc=val, n_markers_hit=ncov))
stage_df = pd.DataFrame(rows)
piv = stage_df.pivot(index='module', columns='stage', values='mean_log2fc')[list(stage_markers.keys())]
print("Mean signed log2FC of stage markers on module knockdown (NaN=no marker significant):")
print(piv.round(2).to_string())
stage_df.to_csv("results/tables/module_stage_impact.csv", index=False)

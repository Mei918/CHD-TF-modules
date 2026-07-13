"""
Figure: workflow

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig01_workflow.png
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


import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

apply_figure_style()

fig,ax=plt.subplots(figsize=(11,2.6))
ax.set_xlim(0,7); ax.set_ylim(0,1.4); ax.axis('off')
steps=[("CRISPRi\nPerturb-seq","iPSC → cardiomyocyte\nTF knockdown","#4a5568"),
       ("CHD TF\nselection","29 CHD-relevant TFs\n(de novo variants +\ncurated + canonical)","#2b6cb0"),
       ("Signed\nsignatures","log2 fold-change\nper TF knockdown","#2f855a"),
       ("Functional\nmodules","M1 / M2 / M3\n(correlation clustering)","#c1272d"),
       ("Developmental-\nstage programs","stage-marker impact\n+ pathway enrichment","#805ad5"),
       ("Module-specific\ndrug repurposing","LINCS/L1000\nconnectivity","#dd6b20")]
n=len(steps); w=0.92; gap=(7-n*w)/(n+1)
for i,(title,sub,c) in enumerate(steps):
    x=gap+i*(w+gap)
    box=FancyBboxPatch((x,0.45),w,0.6,boxstyle="round,pad=0.02,rounding_size=0.06",
                       fc=c,ec='none',alpha=0.92); ax.add_patch(box)
    ax.text(x+w/2,0.75,title,ha='center',va='center',fontsize=8,color='white',fontweight='bold')
    ax.text(x+w/2,0.28,sub,ha='center',va='top',fontsize=5.8,color='#333')
    if i<n-1:
        ax.add_patch(FancyArrowPatch((x+w,0.75),(x+w+gap,0.75),arrowstyle='-|>',
                     mutation_scale=13,lw=1.4,color='#555'))
ax.text(3.5,1.28,"Analysis workflow",ha='center',fontsize=10,fontweight='bold')
fig.savefig("results/figures/fig_workflow.png",dpi=200,bbox_inches='tight')
print("saved workflow figure")

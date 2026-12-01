"""
Figure 11: module coherence in two independent perturbation compendia.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: results/figures/fig11_cross_dataset_preservation.png
Environment: python

Run scripts/12_cross_dataset_preservation.py first; the similarity matrices are
rebuilt here from the same compendia, so this script also needs network access.
Paths are repo-relative. Run from the repository root.
"""

import importlib.util
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import matplotlib as mpl

META_GREY = "#888888"
COLOURS = {"M1": "#d62728", "M2": "#1f77b4", "M3": "#2ca02c"}
LABELS = {"M1": "M1: Cardiac-fate core",
          "M2": "M2: Coactivator / signaling-patterning",
          "M3": "M3: Mesendoderm / TGF-\u03b2"}

mpl.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9,
    "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "figure.dpi": 110, "savefig.bbox": "tight",
})

spec = importlib.util.spec_from_file_location("cross", "scripts/12_cross_dataset_preservation.py")
cross = importlib.util.module_from_spec(spec)
sys.modules["cross"] = cross
spec.loader.exec_module(cross)          # rebuilds RESOURCES and writes the tables

sims = {name: cross.signed_similarity(data) for name, data in cross.RESOURCES}
refmap = cross.refmap
S26 = pd.read_csv("results/tables/cross_dataset_preservation.csv")

fig = plt.figure(figsize=(7.6, 5.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.62, wspace=0.42)
panels = [(name, fig.add_subplot(gs[0, k])) for k, (name, _) in enumerate(cross.RESOURCES)]
vmax = max(abs(S[np.triu_indices(len(keys), 1)]).max() for keys, S in sims.values())

for name, ax in panels:
    keys, S = sims[name]
    n = len(keys)
    labels = [refmap[t] for t in keys]
    masked = S.copy()
    np.fill_diagonal(masked, np.nan)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("0.92")
    im = ax.imshow(masked, cmap=cmap, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(n)); ax.set_xticklabels(keys, rotation=90, style="italic")
    ax.set_yticks(range(n)); ax.set_yticklabels(keys, style="italic")
    for tick, lab in zip(ax.get_xticklabels(), labels):
        tick.set_color(COLOURS[lab])
    for tick, lab in zip(ax.get_yticklabels(), labels):
        tick.set_color(COLOURS[lab])
    for b in [i for i in range(1, n) if labels[i] != labels[i - 1]]:
        ax.axhline(b - 0.5, color="0.25", lw=0.8)
        ax.axvline(b - 0.5, color="0.25", lw=0.8)
    ax.set_title("%s\n%d of 26 TFs covered" % (name, n), loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.ax.tick_params(labelsize=7.5)
cb.set_label("signed signature overlap", fontsize=8)

axC = fig.add_subplot(gs[1, :])
sub = S26[S26["module"] != "all (within vs between)"].reset_index(drop=True)
x = np.arange(len(sub))
axC.bar(x, sub["difference"], color=[COLOURS[m] for m in sub["module"]], width=0.6)
axC.axhline(0, color="0.3", lw=0.8)
axC.set_xticks(x)
axC.set_xticklabels(["%s\n%s" % (m, "LINCS" if "LINCS" in r else "PerturbAtlas")
                     for m, r in zip(sub["module"], sub["resource"])])
for tick, m in zip(axC.get_xticklabels(), sub["module"]):
    tick.set_color(COLOURS[m])
axC.set_ylabel("within \u2212 between\nmean overlap")
axC.set_title("Only the coactivator module M2 stays coherent outside cardiac differentiation",
              loc="left")
for xi, (d, p) in enumerate(zip(sub["difference"], sub["P_holm"])):
    axC.text(xi, d + (0.006 if d >= 0 else -0.012), "P = %.2f" % p, ha="center",
             va="bottom" if d >= 0 else "top", fontsize=7.5)
axC.margins(y=0.24)
axC.text(1.0, -0.46,
         "Holm-adjusted permutation P within each resource; module colours as in the matrices above",
         transform=axC.transAxes, ha="right", va="top", fontsize=7, color=META_GREY)

fig.savefig("results/figures/fig11_cross_dataset_preservation.png", dpi=450, bbox_inches="tight")

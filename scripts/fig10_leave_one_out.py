"""
Figure 10: leave-one-out stability of the module partition.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: results/figures/fig10_leave_one_out.png
Environment: python

Run scripts/11_leave_one_out_stability.py first.
Paths are repo-relative. Run from the repository root.
"""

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

loo = pd.read_csv("results/tables/leave_one_out_stability.csv")
freq = pd.read_csv("results/tables/per_tf_reassignment_frequency.csv")

o = loo.sort_values(["removed_module", "ARI"]).reset_index(drop=True)
f2 = freq.sort_values(["module", "TF"]).reset_index(drop=True)

fig, (axA, axB) = plt.subplots(1, 2, figsize=(7.6, 4.3),
                               gridspec_kw=dict(width_ratios=[1, 1], wspace=0.42))

y = np.arange(len(o))[::-1]
axA.barh(y, o["ARI"], color=[COLOURS[m] for m in o["removed_module"]], height=0.72)
axA.set_yticks(y)
axA.set_yticklabels(o["removed_TF"], style="italic")
axA.set_xlim(0.6, 1.02)
axA.set_xlabel("Adjusted Rand index vs. published partition")
axA.set_title("Removing one TF rarely changes the partition", loc="left")
for yy, v in zip(y, o["ARI"]):
    if v < 1:
        axA.text(v - 0.008, yy, "%.2f" % v, va="center", ha="right", color="white", fontsize=7.5)
axA.margins(y=0.01)

yb = np.arange(len(f2))[::-1]
axB.hlines(yb, 0, f2["times_reassigned_of_25"], color=META_GREY, lw=1.0)
axB.scatter(f2["times_reassigned_of_25"], yb, s=34,
            color=[COLOURS[m] for m in f2["module"]], zorder=3)
axB.set_yticks(yb)
axB.set_yticklabels(f2["TF"], style="italic")
axB.set_xlim(-0.15, 3.6)
axB.set_xticks([0, 1, 2, 3])
axB.set_xlabel("Times the TF changed module (of 25 runs)")
axB.set_title("Every M1 member keeps its assignment", loc="left")
axB.margins(y=0.01)

handles = [mpl.lines.Line2D([], [], marker="s", ls="", color=COLOURS[m], label=LABELS[m])
           for m in ("M1", "M2", "M3")]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, -0.035))
fig.savefig("results/figures/fig10_leave_one_out.png", dpi=450, bbox_inches="tight")

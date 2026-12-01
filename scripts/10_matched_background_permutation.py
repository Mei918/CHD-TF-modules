"""
Matched-background permutation test for module-level compound concentration.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: lincs_matched_background.csv (Supplementary Table S16b)
Environment: python

Paths are repo-relative: inputs in results/tables/, outputs in results/tables/.
Run from the repository root.
"""

import numpy as np
import pandas as pd

P = 10000
SEED = 1

conn = pd.read_csv("results/tables/connectivity_scores.csv")
modules = pd.read_csv("results/tables/tf_modules.csv")

tfs = sorted(modules["TF"].tolist())  # alphabetical: the permutation stream depends on this order
mod_of = dict(zip(modules["TF"], modules["module"]))

# each TF keeps its own reversal-mode compound set; the unannotated label is dropped
rev = conn[conn["mode"] == "reverse"]
revsets = {t: set(g["compound"].dropna()) - {"-666"} for t, g in rev.groupby("TF")}


def concentration(assign):
    """Compounds shared by at least ceil(n/2) member TFs of each module."""
    out = {}
    for m in sorted(set(assign.values())):
        mem = [t for t in tfs if assign[t] == m]
        thr = int(np.ceil(len(mem) / 2))
        cnt = {}
        for t in mem:
            for c in revsets.get(t, ()):
                cnt[c] = cnt.get(c, 0) + 1
        out[m] = sum(1 for v in cnt.values() if v >= thr)
    return out


obs = concentration(mod_of)

rng = np.random.default_rng(SEED)
labs = np.array([mod_of[t] for t in tfs])
null = {m: [] for m in obs}
for _ in range(P):
    null_assign = dict(zip(tfs, rng.permutation(labs)))
    c = concentration(null_assign)
    for m in obs:
        null[m].append(c[m])

rows = []
for m in obs:
    nl = np.array(null[m])
    rows.append(dict(
        module=m,
        n_TF=int((labs == m).sum()),
        observed_shared_compounds=obs[m],
        null_mean=round(float(nl.mean()), 1),
        null_sd=round(float(nl.std(ddof=1)), 2),
        null_median=int(np.median(nl)),
        null_p95=int(np.percentile(nl, 95)),
        null_max=int(nl.max()),
        empirical_p=round(float((1 + (nl >= obs[m]).sum()) / (P + 1)), 4),
    ))
bg = pd.DataFrame(rows)
bg.to_csv("results/tables/lincs_matched_background.csv", index=False)
print(bg.to_string(index=False))

"""
Leave-one-out stability of the functional-module partition.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifacts: leave_one_out_stability.csv, per_tf_reassignment_frequency.csv
Environment: python

Each of the 26 analyzable TFs is removed in turn and the similarity matrix and
partition are rebuilt on the remaining 25 under exactly the procedure of
scripts/03_functional_modules.py (>=15 shared significant genes required for a
Pearson correlation, r = 0 below that threshold, average linkage on the
symmetrized 1 - r distance, k = 4 maximum-cluster cut, singleton merged into the
multi-TF cluster at the smallest mean distance with ties broken by lowest
cluster index). Rebuilt clusters are matched to the published modules by maximum
overlap (Hungarian assignment) and agreement is measured by the adjusted Rand
index, reported with and without the tie-broken SMAD2.

Paths are repo-relative: inputs in results/tables/, outputs in results/tables/.
Run from the repository root.
"""

import collections

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import squareform
from scipy.special import comb

MIN_SHARED = 15
K = 4

sig = pd.read_csv("results/tables/tf_signatures.csv")
mods = pd.read_csv("results/tables/tf_modules.csv")

refmap = dict(zip(mods["TF"], mods["module"].str[:2]))
tfs = mods["TF"].tolist()

# canonical row order: order of first appearance in the signature table
CANON = [t for t in dict.fromkeys(sig["TF"]) if t in tfs]

mat = (sig[sig["TF"].isin(tfs)]
       .drop_duplicates(["TF", "gene_names"])
       .pivot(index="TF", columns="gene_names", values="log2fc")
       .reindex(CANON))


def similarity(frame):
    A = frame.values
    n = len(frame)
    R = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n):
            msk = ~np.isnan(A[i]) & ~np.isnan(A[j])
            r = 0.0
            if msk.sum() >= MIN_SHARED:
                r = np.corrcoef(A[i][msk], A[j][msk])[0, 1]
                if np.isnan(r):
                    r = 0.0
            R[i, j] = R[j, i] = r
    return R


def partition(frame):
    R = similarity(frame)
    D = 1 - R
    np.fill_diagonal(D, 0)
    D = (D + D.T) / 2
    Z = linkage(squareform(D, checks=False), method="average")
    lab = fcluster(Z, K, criterion="maxclust")
    for c in sorted(set(lab)):
        if (lab == c).sum() == 1:
            i = int(np.where(lab == c)[0][0])
            multi = sorted({x for x in set(lab) if (lab == x).sum() > 1})
            lab[i] = min((D[i][lab == x].mean(), x) for x in multi)[1]
    return lab, D


def named_partition(order):
    lab, _ = partition(mat.reindex(order))
    groups = {c: [order[i] for i in np.where(lab == c)[0]] for c in sorted(set(lab))}
    keys = sorted(groups)
    mnames = ["M1", "M2", "M3"]
    W = np.array([[len(set(groups[c]) & {t for t in order if refmap[t] == m}) for m in mnames]
                  for c in keys])
    ri, ci = linear_sum_assignment(-W)
    name = {keys[i]: mnames[j] for i, j in zip(ri, ci)}
    for c in keys:
        name.setdefault(c, "X%d" % c)
    return {t: name[c] for c, members in groups.items() for t in members}


def adjusted_rand(a, b):
    a, b = np.asarray(a), np.asarray(b)
    C = np.array([[np.sum((a == x) & (b == y)) for y in np.unique(b)] for x in np.unique(a)])
    sij = comb(C, 2).sum()
    si, sj = comb(C.sum(1), 2).sum(), comb(C.sum(0), 2).sum()
    exp = si * sj / comb(len(a), 2)
    return (sij - exp) / ((si + sj) / 2 - exp)


# the published partition must be reproduced before the leave-one-out runs
base = named_partition(CANON)
assert all(base[t] == refmap[t] for t in CANON), "published partition not reproduced"

rows, moved = [], collections.Counter()
for drop in CANON:
    order = [t for t in CANON if t != drop]
    p = named_partition(order)
    changed = [t for t in order if p[t] != refmap[t]]
    for t in changed:
        moved[t] += 1
    keep = [t for t in order if t != "SMAD2"]
    core = {t for t in order if refmap[t] == "M1"}
    rows.append(dict(
        removed_TF=drop,
        removed_module=refmap[drop],
        ARI=round(adjusted_rand([refmap[t] for t in order], [p[t] for t in order]), 4),
        ARI_excl_SMAD2=round(adjusted_rand([refmap[t] for t in keep], [p[t] for t in keep]), 4),
        n_reassigned=len(changed),
        n_reassigned_excl_SMAD2=len([t for t in changed if t != "SMAD2"]),
        reassigned=";".join("%s:%s->%s" % (t, refmap[t], p[t]) for t in changed) or "none",
        M1_intact=core == {t for t in order if p[t] == "M1"},
        M2_intact=({t for t in order if refmap[t] == "M2"} == {t for t in order if p[t] == "M2"}),
        M3_intact=({t for t in order if refmap[t] == "M3"} == {t for t in order if p[t] == "M3"}),
        M1_members_retained=all(p[t] == "M1" for t in core),
        n_absorbed_into_M1=sum(1 for t in order
                               if refmap[t] != "M1" and p[t] == "M1" and t != "SMAD2"),
    ))

loo = pd.DataFrame(rows)
loo["note"] = np.where(loo["ARI"] == 1, "partition identical",
                       np.where(loo["n_reassigned_excl_SMAD2"] == 0,
                                "only the unassigned SMAD2 moves", "module membership changes"))
loo.to_csv("results/tables/leave_one_out_stability.csv", index=False)

freq = pd.DataFrame({"TF": CANON,
                     "module": [refmap[t] for t in CANON],
                     "times_reassigned_of_25": [moved[t] for t in CANON]})
freq.sort_values(["module", "times_reassigned_of_25"], ascending=[True, False]).to_csv(
    "results/tables/per_tf_reassignment_frequency.csv", index=False)

print("runs with ARI = 1:", int((loo["ARI"] == 1).sum()), "of", len(loo))
print("excluding SMAD2:", int((loo["ARI_excl_SMAD2"] == 1).sum()))
print("lowest ARI:", loo["ARI"].min(), "on removal of",
      loo.loc[loo["ARI"].idxmin(), "removed_TF"])
print("every M1 member retained in all runs:", bool(loo["M1_members_retained"].all()))

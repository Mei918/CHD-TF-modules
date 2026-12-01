"""
Module coherence in two perturbation compendia independent of the source atlas.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifacts: independent_signature_inventory.csv, cross_dataset_preservation.csv
Environment: python

Two gene-set compendia are retrieved through the Enrichr gene-set-library
service: the LINCS L1000 CRISPR knockout consensus signatures and PerturbAtlas
(public bulk RNA-seq perturbation experiments; single-gene knockdown/knockout
entries only, overexpression excluded, source studies pooled per TF). TF pairs
are scored by the signed set overlap

    s = (|Ui n Uj| + |Di n Dj| - |Ui n Dj| - |Di n Uj|) / sqrt(ni * nj),
    ni = (|Ui| + |Di|) / 2,

and preservation is tested as mean within-module minus mean between-module
similarity against a label-permutation null, overall and per module, with Holm
adjustment across the three module tests of each resource. Independently of the
published labels, average linkage on 1 - s is cut at k = 3 and compared with the
published assignment by the adjusted Rand index.

Both compendia profile non-cardiac cell contexts: this asks whether module
coherence survives a change of platform and cellular context, not whether the
module boundaries are correct within cardiomyocyte differentiation.

Paths are repo-relative: inputs in results/tables/, outputs in results/tables/.
Run from the repository root. Requires network access to maayanlab.cloud.
"""

import collections

import numpy as np
import pandas as pd
import requests
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.special import comb

ENRICHR = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s"
N_PERM = 10000
SEED = 20261029

mods = pd.read_csv("results/tables/tf_modules.csv")
refmap = dict(zip(mods["TF"], mods["module"].str[:2]))
tfs = mods["TF"].tolist()
rng = np.random.default_rng(SEED)


def gmt(library):
    text = requests.get(ENRICHR % library, timeout=600).text
    return [line.split("\t") for line in text.strip().split("\n")]


# --- LINCS L1000 CRISPR knockout consensus signatures -----------------------
l1000 = {t[0]: {x.split(",")[0] for x in t[2:] if x} for t in
          gmt("LINCS_L1000_CRISPR_KO_Consensus_Sigs")}
lincs = {}
for tf in tfs:
    up, dn = l1000.get("%s Up" % tf), l1000.get("%s Down" % tf)
    if up and dn:
        lincs[tf] = dict(up=up, dn=dn, n_studies=1)

# --- PerturbAtlas: single-gene loss-of-function entries ---------------------
pa = collections.defaultdict(lambda: dict(up=set(), dn=set(), studies=set()))
for t in gmt("PerturbAtlas"):
    tok = t[0].split()
    if len(tok) < 6:
        continue
    pert, genes, study, direction = tok[2], tok[3], tok[4], tok[5]
    if pert not in ("KD", "KO") or "/" in genes or genes not in tfs:
        continue
    key = "up" if direction == "UP" else "dn"
    pa[genes][key] |= {x.split(",")[0] for x in t[2:] if x}
    pa[genes]["studies"].add(study)
patlas = {k: dict(up=v["up"], dn=v["dn"], n_studies=len(v["studies"]))
           for k, v in pa.items() if v["up"] and v["dn"]}

RESOURCES = [("LINCS L1000 CRISPR-KO consensus", lincs), ("PerturbAtlas KD/KO", patlas)]

inv = [dict(resource=name, TF=tf, module=refmap[tf], n_source_experiments=v["n_studies"],
            n_up=len(v["up"]), n_down=len(v["dn"]))
       for name, data in RESOURCES for tf, v in sorted(data.items())]
pd.DataFrame(inv).to_csv("results/tables/independent_signature_inventory.csv", index=False)


def signed_similarity(data):
    keys = sorted(data, key=lambda t: (refmap[t], t))
    n = len(keys)
    S = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            a, b = data[keys[i]], data[keys[j]]
            num = (len(a["up"] & b["up"]) + len(a["dn"] & b["dn"])
                   - len(a["up"] & b["dn"]) - len(a["dn"] & b["up"]))
            den = np.sqrt((len(a["up"]) + len(a["dn"])) / 2
                          * (len(b["up"]) + len(b["dn"])) / 2)
            S[i, j] = num / den
    return keys, S


def permutation_test(S, labels, target=None):
    iu = np.triu_indices(len(labels), 1)
    labels = np.array(labels)

    def stat(lab):
        if target is None:
            w = np.array([lab[i] == lab[j] for i, j in zip(*iu)])
        else:
            w = np.array([lab[i] == target and lab[j] == target for i, j in zip(*iu)])
        if w.sum() == 0 or (~w).sum() == 0:
            return np.nan, np.nan, np.nan
        return S[iu][w].mean() - S[iu][~w].mean(), S[iu][w].mean(), S[iu][~w].mean()

    obs, within, between = stat(labels)
    if np.isnan(obs):
        return dict(diff=np.nan, within=np.nan, between=np.nan, P=np.nan, n_pairs=0)
    hits = sum(1 for _ in range(N_PERM) if stat(rng.permutation(labels))[0] >= obs)
    npairs = sum(1 for i, j in zip(*iu)
                 if labels[i] == labels[j] and (target is None or labels[i] == target))
    return dict(diff=obs, within=within, between=between, P=(hits + 1) / (N_PERM + 1),
                n_pairs=npairs)


def holm(ps):
    ps = np.asarray(ps, float)
    out = np.empty_like(ps)
    running = 0.0
    for rank, i in enumerate(np.argsort(ps)):
        out[i] = min(1.0, max(running, (len(ps) - rank) * ps[i]))
        running = out[i]
    return out


def adjusted_rand(a, b):
    a, b = np.asarray(a), np.asarray(b)
    C = np.array([[np.sum((a == x) & (b == y)) for y in np.unique(b)] for x in np.unique(a)])
    sij = comb(C, 2).sum()
    si, sj = comb(C.sum(1), 2).sum(), comb(C.sum(0), 2).sum()
    exp = si * sj / comb(len(a), 2)
    return (sij - exp) / ((si + sj) / 2 - exp)


rows = []
for name, data in RESOURCES:
    keys, S = signed_similarity(data)
    labels = [refmap[t] for t in keys]
    overall = permutation_test(S, labels)

    D = 1 - S
    np.fill_diagonal(D, 0)
    D = (D + D.T) / 2
    D[D < 0] = 0
    clusters = fcluster(linkage(squareform(D, checks=False), method="average"), 3,
                        criterion="maxclust")

    rows.append(dict(resource=name, module="all (within vs between)", n_TF=len(keys),
                     n_pairs=overall["n_pairs"], mean_within=round(overall["within"], 4),
                     mean_between=round(overall["between"], 4),
                     difference=round(overall["diff"], 4), P_perm=overall["P"],
                     P_holm=np.nan,
                     ARI_independent_clustering=round(adjusted_rand(labels, clusters), 4)))

    present = [m for m in ("M1", "M2", "M3") if labels.count(m) >= 2]
    per = [permutation_test(S, labels, target=m) for m in present]
    for m, res, p_adj in zip(present, per, holm([r["P"] for r in per])):
        rows.append(dict(resource=name, module=m, n_TF=labels.count(m),
                         n_pairs=res["n_pairs"], mean_within=round(res["within"], 4),
                         mean_between=round(res["between"], 4),
                         difference=round(res["diff"], 4), P_perm=res["P"],
                         P_holm=round(p_adj, 4), ARI_independent_clustering=np.nan))

out = pd.DataFrame(rows)
out.to_csv("results/tables/cross_dataset_preservation.csv", index=False)
print(out.to_string(index=False))

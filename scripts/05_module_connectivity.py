"""
Module-level LINCS L1000 connectivity mapping.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: module_connectivity.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import numpy as np
import urllib.request
import json
import time
import re
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform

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


def post_json(url, payload, timeout=90):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={'content-type': 'application/json'})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, json.loads(r.read())
    except Exception as e:
        return "EXC", str(e)[:200]


DB_VERSION = "cpcd-gse70138-v1.0"


def l1000(up, dn, agg):
    payload = {"data": {"upGenes": up[:150], "dnGenes": dn[:150]},
               "config": {"aggravate": agg, "searchMethod": "geneSet", "share": False, "combination": False, "db-version": DB_VERSION}}
    for i in range(3):
        st, res = post_json("https://maayanlab.cloud/L1000CDS2/query", payload)
        if st == 200 and isinstance(res, dict):
            return res.get('topMeta', [])
        time.sleep(2 * (i + 1))
    return []


# Load tf_signatures
tf_sig = pd.read_csv("results/tables/tf_signatures.csv")

# Load connectivity scores to get tf26
conn = pd.read_csv('results/tables/connectivity_scores.csv')
tf26 = sorted(conn['TF'].unique())

# Build TF x gene signed matrix
mat = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')
mat26 = mat.loc[[t for t in tf26 if t in mat.index]]

tfs = mat26.index.tolist()
n = len(tfs)
corr = np.full((n, n), np.nan)
MINOV = 15
for i in range(n):
    for j in range(n):
        a = mat26.iloc[i]; b = mat26.iloc[j]
        both = a.notna() & b.notna()
        if both.sum() >= MINOV:
            corr[i, j] = np.corrcoef(a[both], b[both])[0, 1]
corr = pd.DataFrame(corr, index=tfs, columns=tfs)
cf = corr.fillna(0.0); np.fill_diagonal(cf.values, 1.0)

D = 1 - cf.values
np.fill_diagonal(D, 0.0)
D = (D + D.T) / 2
cond = squareform(D, checks=False)
Z = linkage(cond, method='average')

lab4 = fcluster(Z, 4, criterion='maxclust')

# merge SMAD2 into nearest non-singleton module
smad2_i = tfs.index('SMAD2')
lab = lab4.copy()
dists = {m: D[smad2_i, lab4 == m].mean() for m in [1, 2, 3]}
nearest = min(dists, key=dists.get)
lab[smad2_i] = nearest

name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_df = pd.DataFrame({'TF': tfs, 'module_id': lab})
mod_df['module'] = mod_df['module_id'].map(name_map)
mod_df = mod_df.sort_values('module')

mod_members = {m: mod_df[mod_df['module'] == m]['TF'].tolist() for m in name_map.values()}

ribo = re.compile(r'^(RPS|RPL|MRPS|MRPL|EEF|EIF)\d')


def clean(genes):
    return [g for g in genes if not ribo.match(str(g))]


def module_genes(tf_list, direction='up', min_tfs=2):
    sub = tf_sig[tf_sig['TF'].isin(tf_list)]
    if direction == 'up':
        sub = sub[sub['log2fc'] > 0]
    else:
        sub = sub[sub['log2fc'] < 0]
    ranked = sub.groupby('gene_names').agg(
        support=('TF', 'nunique'),
        mean_abs_log2fc=('log2fc', lambda x: x.abs().mean()),
    ).reset_index()
    ranked = ranked[ranked['support'] >= min_tfs].sort_values(
        ['support', 'mean_abs_log2fc', 'gene_names'],
        ascending=[False, False, True],
    )
    return ranked['gene_names'].tolist()


mod_gene_sets2 = {}
for m, tfl in mod_members.items():
    mt = 3 if 'Cardiac-fate' in m else 2
    up = clean(module_genes(tfl, 'up', mt))
    dn = clean(module_genes(tfl, 'down', mt))
    mod_gene_sets2[m] = {'up': up, 'down': dn}
    print(f"{m}: up={len(up)} down={len(dn)}")

mod_hits = []
for m, gs in mod_gene_sets2.items():
    up, dn = gs['up'], gs['down']
    hits = l1000(up, dn, False)
    for rank, h in enumerate(hits):
        mod_hits.append(dict(module=m, rank=rank + 1, compound=h.get('pert_desc'),
                             pubchem_id=h.get('pubchem_id'), cell_id=h.get('cell_id'), score=h.get('score'),
                             dose=h.get('pert_dose'), pert_id=h.get('pert_id')))
    print(f"{m}: {len(hits)} reversal hits")

mh = pd.DataFrame(mod_hits)
mh['compound'] = mh['compound'].replace('-666', np.nan)
mh.to_csv("results/tables/module_connectivity.csv", index=False)
print("total module hits:", len(mh))

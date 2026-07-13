"""
Figure: module drug classes

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig06_module_drug_classes.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import json
import urllib.request
import time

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


# Load tf_signatures.csv (need to rebuild from filtered_df and annotation)
# Load required data
tf_sig = pd.read_csv("tf_signatures.csv")
mod_df = pd.read_csv('results/tables/tf_modules.csv')

name_map = {2: 'M1: Cardiac-fate core', 1: 'M2: Coactivator / signaling-patterning', 3: 'M3: Mesendoderm / TGF-β'}
mod_members = {m: mod_df[mod_df['module'] == m]['TF'].tolist() for m in mod_df['module'].unique()}

import re
ribo = re.compile(r'^(RPS|RPL|MRPS|MRPL|EEF|EIF)\d')


def clean(genes):
    return [g for g in genes if not ribo.match(str(g))]


def module_genes(tf_list, direction='up', min_tfs=2):
    sub = tf_sig[tf_sig['TF'].isin(tf_list)]
    if direction == 'up':
        sub = sub[sub['log2fc'] > 0]
    else:
        sub = sub[sub['log2fc'] < 0]
    c = sub.groupby('gene_names')['TF'].nunique()
    return c[c >= min_tfs].index.tolist()


mod_gene_sets2 = {}
for m, tfl in mod_members.items():
    mt = 3 if 'Cardiac-fate' in m else 2
    up = clean(module_genes(tfl, 'up', mt))
    dn = clean(module_genes(tfl, 'down', mt))
    mod_gene_sets2[m] = {'up': up, 'down': dn}
    print(f"{m}: up={len(up)} down={len(dn)}")


def post_json(url, payload, timeout=90):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(), headers={'content-type': 'application/json'})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, json.loads(r.read())
    except Exception as e:
        return "EXC", str(e)[:200]


def l1000(up, dn, agg):
    payload = {"data": {"upGenes": up[:150], "dnGenes": dn[:150]},
               "config": {"aggravate": agg, "searchMethod": "geneSet", "share": False, "combination": False, "db-version": "latest"}}
    for i in range(3):
        st, res = post_json("https://maayanlab.cloud/L1000CDS2/query", payload)
        if st == 200 and isinstance(res, dict):
            return res.get('topMeta', [])
        time.sleep(2 * (i + 1))
    return []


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

moa = {
    'trichostatin A': 'HDAC inhibitor', 'vorinostat': 'HDAC inhibitor', 'pracinostat': 'HDAC inhibitor', 'scriptaid': 'HDAC inhibitor',
    'geldanamycin': 'HSP90 inhibitor', 'radicicol': 'HSP90 inhibitor', 'NVP-AUY922': 'HSP90 inhibitor', 'tanespimycin': 'HSP90 inhibitor', 'alvespimycin': 'HSP90 inhibitor',
    'PD-0325901': 'MEK1/2 inhibitor', 'trametinib': 'MEK1/2 inhibitor', 'selumetinib': 'MEK1/2 inhibitor', 'PD-98059': 'MEK1/2 inhibitor', 'U-0126': 'MEK1/2 inhibitor',
    'AS-605240': 'PI3K inhibitor', 'wortmannin': 'PI3K inhibitor', 'LY-294002': 'PI3K inhibitor', 'GSK-1059615': 'PI3K/mTOR inhibitor',
    'CGP-60474': 'CDK inhibitor', 'BI-2536': 'PLK1 inhibitor', 'purvalanol-a': 'CDK inhibitor', 'alsterpaullone': 'CDK/GSK3 inhibitor',
    'I-BET151': 'BET inhibitor', 'curcubitacin I': 'JAK/STAT inhibitor', 'mitoxantrone': 'topoisomerase II inhibitor',
    'withaferin-a': 'HSP90/NF-kB', 'celastrol': 'HSP90/proteasome', 'importazole': 'importin-b inhibitor',
}


def moac(c):
    c = str(c)
    return moa.get(c, 'other/unannotated')


magg = mh.dropna(subset=['compound']).groupby(['module', 'compound']).agg(
    best_score=('score', 'min'), n_sig=('score', 'size'), n_cell=('cell_id', 'nunique'), pubchem_id=('pubchem_id', 'first')).reset_index()
magg['MoA'] = magg['compound'].map(moac)
magg['strength'] = (1 - magg['best_score']).clip(lower=0)
magg['consensus'] = magg['strength'] * np.log1p(magg['n_sig'])

ann = magg[magg['MoA'] != 'other/unannotated'].copy()
fm = ann.groupby(['module', 'MoA'])['n_sig'].sum().reset_index()

moa_order = ['HSP90 inhibitor', 'HSP90/NF-kB', 'PI3K inhibitor', 'MEK1/2 inhibitor', 'CDK inhibitor', 'PLK1 inhibitor', 'JAK/STAT inhibitor']
mod_order = ['M1: Cardiac-fate core', 'M2: Coactivator / signaling-patterning', 'M3: Mesendoderm / TGF-β']
fm = fm[fm['MoA'].isin(moa_order)]
xi = {m: i for i, m in enumerate(mod_order)}
yi = {a: i for i, a in enumerate(moa_order)}

apply_figure_style()
fig, ax = plt.subplots(figsize=(7.5, 4.5))
sc = ax.scatter([xi[m] for m in fm['module']], [yi[a] for a in fm['MoA']],
                s=fm['n_sig'] * 60, c=fm['n_sig'], cmap='viridis', edgecolor='k', lw=0.5)
ax.set_xticks(range(len(mod_order)))
ax.set_xticklabels(['M1\nCardiac-fate\ncore', 'M2\nCoactivator/\nsignaling', 'M3\nMesendoderm/\nTGF-β'], fontsize=7.5)
ax.set_yticks(range(len(moa_order)))
ax.set_yticklabels(moa_order, fontsize=8)
ax.set_ylim(-0.6, len(moa_order) - 0.4)
ax.set_xlim(-0.6, len(mod_order) - 0.4)
ax.grid(True, alpha=0.15, lw=0.4)
cb = fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
cb.set_label("# supporting LINCS signatures", fontsize=6.5)
for n in [2, 5, 10]:
    ax.scatter([], [], s=n * 60, c='grey', edgecolor='k', lw=0.5, label=str(n))
ax.legend(title="signatures", loc='upper right', bbox_to_anchor=(1.42, 1.0), fontsize=6.5, title_fontsize=6.5, frameon=False)
ax.set_title("Module-specific drug-class connectivity", fontsize=9)
fig.text(0.5, -0.10, "HSP90 inhibitors specifically reverse the mesendoderm/TGF-β module (M3); kinase inhibitors (PI3K/MEK/CDK) target the cardiac-fate core (M1).", ha='center', fontsize=5.3, color=META_GREY, wrap=True)
fig.tight_layout()
fig.savefig("results/figures/fig_module_drug_classes.png", dpi=200, bbox_inches='tight')
print("re-saved")

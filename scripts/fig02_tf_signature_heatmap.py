"""
Figure: tf signature heatmap

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: fig02_tf_signature_heatmap.png
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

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


apply_figure_style()

fd = pd.read_csv('data/Figure5_filtered_df.csv',
   usecols=['region','gene_names','fc','pval-empirical','log(pval)-hypergeom','cpm_perturb','cpm_bg','Significance_score'])

fd['log2fc'] = np.log2(fd['fc'].clip(lower=1e-6))
fd['direction'] = np.where(fd['cpm_perturb'] >= fd['cpm_bg'], 1, -1)

reg2gene = pd.read_csv('data/region2gene.csv')

canonical_cardiac_tf = {'GATA4','GATA6','NKX2-5','TBX5','TBX20','TBX1','TBX18','HAND1','HAND2','MEF2C',
 'MEF2A','PITX2','ZIC3','FOXH1','FOXC1','FOXC2','SMAD2','SMAD3','SMAD4','SMAD6','CITED2','ISL1',
 'MYRF','ZEB2','SALL4','SALL1','TFAP2B','SOX17','PRDM6','KMT2D','CHD7','EP300','CREBBP','KDM5B','NR2F2','MEIS1','WT1','SRF','ESRRB','ETV2','EOMES'}

ge = pd.read_csv('data/Figure1_gene_estat_v3.csv', nrows=1)
tf_universe = [c for c in ge.columns if c != 'sgRNA']
tf_set = set(tf_universe)

chd_genes = pd.read_csv('results/tables/chd_gene_evidence.csv')
chd_dnv_set = set(chd_genes[chd_genes['n_dnv'] >= 2]['symbol'])

reg2gene['is_cardiacTF'] = reg2gene['gene_sym'].isin(canonical_cardiac_tf)
reg2gene['is_TF'] = reg2gene['gene_sym'].isin(tf_set)
reg2gene['is_curated_chd'] = reg2gene['source'].str.contains('CHDgene|OpenTargets', na=False)
reg2gene['is_chd'] = reg2gene['gene_sym'].isin(chd_dnv_set) | reg2gene['is_curated_chd']

sig_regions = set(reg2gene[reg2gene['has_sig_DE']]['region']) if 'has_sig_DE' in reg2gene.columns else set(fd['region'].unique())

foc = reg2gene[((reg2gene['is_cardiacTF']) | (reg2gene['is_TF'] & reg2gene['is_chd'])) & reg2gene['has_sig_DE']].copy()

depth = fd.groupby('region').size().rename('depth')
foc = foc.merge(depth, left_on='region', right_index=True, how='left')
foc['is_promoter'] = foc['source'].str.contains('TFPerturbSeq', na=False)
foc = foc.sort_values(['gene_sym','is_promoter','depth'], ascending=[True,False,False])
best = foc.groupby('gene_sym').first().reset_index()

rows = []
sig_updown = {}
for _, r in best.iterrows():
    tf = r['gene_sym']; reg = r['region']
    sub = fd[fd['region'] == reg].copy()
    sub = sub[['gene_names','log2fc','fc','cpm_perturb','cpm_bg','pval-empirical','log(pval)-hypergeom','Significance_score']]
    sub['TF'] = tf; sub['region'] = reg; sub['source'] = r['source']
    rows.append(sub)
    up = sub[sub['log2fc'] > 0].sort_values('log2fc', ascending=False)['gene_names'].tolist()
    dn = sub[sub['log2fc'] < 0].sort_values('log2fc')['gene_names'].tolist()
    sig_updown[tf] = {'up': up, 'down': dn, 'region': reg, 'source': r['source'], 'n_up': len(up), 'n_down': len(dn)}

tf_sig = pd.concat(rows, ignore_index=True)
tf_sig = tf_sig[['TF','region','source','gene_names','log2fc','fc','cpm_perturb','cpm_bg','pval-empirical','log(pval)-hypergeom','Significance_score']]

summary = pd.DataFrame([{'TF': k, 'region': v['region'], 'source': v['source'], 'n_up': v['n_up'], 'n_down': v['n_down']} for k, v in sig_updown.items()]).sort_values('n_up', ascending=False)

piv = tf_sig.pivot_table(index='TF', columns='gene_names', values='log2fc', aggfunc='first')
gene_score = piv.notna().sum(0) * piv.abs().mean(0)
top_genes = gene_score.sort_values(ascending=False).head(40).index.tolist()
tf_order = summary.sort_values('n_up', ascending=False)['TF'].tolist()
H = piv.loc[[t for t in tf_order if t in piv.index], top_genes]

fig, ax = plt.subplots(figsize=(11, 7.5))
vmax = np.nanpercentile(np.abs(H.values), 97)
im = ax.imshow(H.values, aspect='auto', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
ax.set_xticks(range(len(top_genes))); ax.set_xticklabels(top_genes, rotation=90, fontsize=6, style='italic')
ax.set_yticks(range(len(H.index))); ax.set_yticklabels(H.index, fontsize=7, style='italic')
ax.set_title("CHD-relevant TF knockdown signatures (signed log2 fold-change of top shared DE genes)", fontsize=8)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01)
cb.set_label("log2 fold-change (perturb / background)\nred = up on knockdown, blue = down", fontsize=6)
ax.set_facecolor('#dddddd')
fig.text(0.5, 0.005, "n = 29 TF perturbations; genes ranked by breadth x mean |log2FC|. Grey = not significant in that TF.", ha='center', fontsize=5.5, color=META_GREY)
fig.tight_layout()
fig.savefig("results/figures/fig_tf_signature_heatmap.png", dpi=200, bbox_inches='tight')
print("re-saved clean")

"""
Build signed log2FC TF perturbation signatures from CRISPRi Perturb-seq DE table.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: signed_signatures.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import numpy as np

fd = pd.read_csv('data/Figure5_filtered_df.csv',
   usecols=['region','gene_names','fc','pval-empirical','log(pval)-hypergeom','cpm_perturb','cpm_bg','Significance_score'])
reg2gene = pd.read_csv('data/region2gene.csv')

foc = reg2gene[((reg2gene['is_cardiacTF']) | (reg2gene['is_TF'] & reg2gene['is_chd'])) & reg2gene['has_sig_DE']].copy()
depth = fd.groupby('region').size().rename('depth')
foc = foc.merge(depth, left_on='region', right_index=True, how='left')
foc['is_promoter'] = foc['source'].str.contains('TFPerturbSeq', na=False)
foc = foc.sort_values(['gene_sym','is_promoter','depth'], ascending=[True,False,False])
best = foc.groupby('gene_sym').first().reset_index()

fd['log2fc'] = np.log2(fd['fc'].clip(lower=1e-6))
fd['direction'] = np.where(fd['cpm_perturb'] >= fd['cpm_bg'], 1, -1)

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
tf_sig.to_csv("results/tables/tf_signatures.csv", index=False)

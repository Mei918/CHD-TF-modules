"""
Tier CHD-relevant TFs (strong / moderate / cardiac-canonical) from de novo variant + curated evidence.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: chd_tf_selection.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import json

# Load dependencies
chd_genes = pd.read_csv('results/tables/chd_gene_evidence.csv').set_index('symbol')
reg2gene = pd.read_csv('data/region2gene.csv')

# Load sig_updown from the tf_signatures data
# Reconstruct sig_updown from tf_signatures built earlier in the trace
import numpy as np

fd = pd.read_csv("Figure5_filtered_df.csv",
   usecols=['region','gene_names','fc','pval-empirical','log(pval)-hypergeom','cpm_perturb','cpm_bg','Significance_score'])
fd['log2fc'] = np.log2(fd['fc'].clip(lower=1e-6))

# Reconstruct best regions for focus TFs
foc = reg2gene[((reg2gene['is_cardiacTF']) | (reg2gene['is_TF'] & reg2gene['is_chd'])) & reg2gene['has_sig_DE']].copy()
depth = fd.groupby('region').size().rename('depth')
foc = foc.merge(depth, left_on='region', right_index=True, how='left')
foc['is_promoter'] = foc['source'].str.contains('TFPerturbSeq', na=False)
foc = foc.sort_values(['gene_sym','is_promoter','depth'], ascending=[True,False,False])
best = foc.groupby('gene_sym').first().reset_index()

sig_updown = {}
for _, r in best.iterrows():
    tf = r['gene_sym']; reg = r['region']
    sub = fd[fd['region'] == reg].copy()
    up = sub[sub['log2fc'] > 0].sort_values('log2fc', ascending=False)['gene_names'].tolist()
    dn = sub[sub['log2fc'] < 0].sort_values('log2fc')['gene_names'].tolist()
    sig_updown[tf] = {'up': up, 'down': dn, 'region': reg, 'source': r['source'], 'n_up': len(up), 'n_down': len(dn)}

rows = []
for tf, v in sig_updown.items():
    dnv = chd_genes.loc[tf] if tf in chd_genes.index else None
    n_dnv = int(dnv['n_dnv']) if dnv is not None else 0
    n_lof = int(dnv['n_lof']) if dnv is not None else 0
    src = reg2gene[reg2gene['gene_sym'] == tf]['source'].iloc[0] if (reg2gene['gene_sym'] == tf).any() else ''
    curated = ('CHDgene' in src) or ('OpenTargets' in src)
    if n_dnv >= 3 or (curated and n_dnv >= 1): tier = 'strong'
    elif n_dnv >= 1 or curated: tier = 'moderate'
    else: tier = 'cardiac-canonical'
    rows.append(dict(TF=tf, region=v['region'], perturb_source=v['source'],
                     n_up=v['n_up'], n_down=v['n_down'], n_sig=v['n_up'] + v['n_down'],
                     chd_denovo_variants=n_dnv, chd_lof_variants=n_lof,
                     curated_chd=curated, evidence_tier=tier))

chd_tf = pd.DataFrame(rows).sort_values(['evidence_tier', 'n_sig'], ascending=[True, False])
order = {'strong': 0, 'moderate': 1, 'cardiac-canonical': 2}
chd_tf['_o'] = chd_tf['evidence_tier'].map(order)
chd_tf = chd_tf.sort_values(['_o', 'n_sig'], ascending=[True, False]).drop(columns='_o')
chd_tf.to_csv("results/tables/chd_tf_list.csv", index=False)
print(chd_tf.to_string(index=False))

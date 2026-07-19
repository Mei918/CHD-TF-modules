"""
Rank candidate compounds by breadth and consensus reversal; annotate MoA.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: drug_ranking.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import pandas as pd
import numpy as np
res = pd.read_csv('results/tables/connectivity_scores.csv')
res['compound'] = res['compound'].replace('-666', np.nan)
if 'conn_strength' not in res:
    res['conn_strength'] = (1 - res['score']).clip(lower=0)
if 'signed_conn' not in res:
    res['signed_conn'] = np.where(res['mode'] == 'reverse', -res['conn_strength'], res['conn_strength'])

agg = res.dropna(subset=['compound']).groupby(['TF', 'mode', 'compound'], as_index=False).agg(
    n_sig=('score', 'size'),
    best_score=('score', 'min'),
    mean_strength=('conn_strength', 'mean'),
    pubchem_id=('pubchem_id', 'first'),
)
agg['consensus'] = agg['mean_strength'] * np.log1p(agg['n_sig'])
agg.to_csv('results/tables/connectivity_aggregated.csv', index=False)

rev = agg[agg['mode'] == 'reverse'].copy()
comp_rank = rev.groupby('compound').agg(
    n_TF=('TF', 'nunique'), TFs=('TF', lambda s: ','.join(sorted(set(s)))),
    total_sig=('n_sig', 'sum'), max_consensus=('consensus', 'max'),
    mean_consensus=('consensus', 'mean'), best_score=('best_score', 'min'),
    pubchem_id=('pubchem_id', 'first')).reset_index()
comp_rank['rank_score'] = comp_rank['n_TF'] * comp_rank['mean_consensus'] * np.log1p(comp_rank['total_sig'])
comp_rank = comp_rank.sort_values('rank_score', ascending=False).reset_index(drop=True)
comp_rank.index = comp_rank.index + 1

moa = {
    'trichostatin A': 'HDAC inhibitor', 'vorinostat': 'HDAC inhibitor (approved: CTCL)', 'pracinostat': 'HDAC inhibitor',
    'geldanamycin': 'HSP90 inhibitor', 'radicicol': 'HSP90 inhibitor', 'NVP-AUY922': 'HSP90 inhibitor', 'withaferin-a': 'HSP90/NF-kB modulator',
    'PD-0325901': 'MEK1/2 inhibitor', 'trametinib': 'MEK1/2 inhibitor (approved)', 'selumetinib': 'MEK1/2 inhibitor (approved: NF1)',
    'AS-605240': 'PI3K-gamma inhibitor', 'wortmannin': 'PI3K inhibitor',
    'CGP-60474': 'CDK inhibitor', 'BI-2536': 'PLK1 inhibitor', 'CYT997': 'tubulin/VDA', 'CGP': 'CDK inhibitor', 'mitoxantrone': 'topoisomerase II inhibitor',
    'curcubitacin I': 'JAK/STAT inhibitor', 'piperlongumine (HPLC)': 'ROS inducer/NF-kB', 'I-BET151': 'BET bromodomain inhibitor',
    'afatinib': 'EGFR/HER2 inhibitor (approved)', 'KM 00927': 'kinase inhibitor', 'XMD16-144': 'kinase inhibitor', 'COT-10b': 'kinase inhibitor',
    'S1030': 'kinase inhibitor tool', '89671': 'tool compound', 'KM 00927 ': 'kinase inhibitor'
}

def moa_class(c):
    c = str(c)
    m = moa.get(c, '')
    if m:
        return m
    return 'other/unannotated'

def fam(m):
    if 'HDAC' in m: return 'Chromatin: HDAC inhibition'
    if 'BET' in m: return 'Chromatin: BET bromodomain'
    if 'HSP90' in m: return 'Proteostasis: HSP90'
    if 'MEK' in m: return 'RAS-MAPK'
    if 'PI3K' in m: return 'PI3K-AKT'
    if 'CDK' in m or 'PLK' in m or 'kinase' in m or 'tubulin' in m: return 'Cell-cycle/kinase'
    return 'other'

comp_rank['MoA'] = comp_rank['compound'].map(moa_class)
comp_rank['pathway_family'] = comp_rank['MoA'].map(fam)
comp_rank['candidate_class'] = 'downstream pathway node (reverse TF-KD transcriptional state)'

target_genes = {
    'HDAC inhibitor': ['HDAC1', 'HDAC2', 'HDAC3', 'HDAC6'], 'HDAC inhibitor (approved: CTCL)': ['HDAC1', 'HDAC2', 'HDAC3', 'HDAC6'],
    'HDAC inhibitor ': ['HDAC1', 'HDAC2', 'HDAC3'],
    'HSP90 inhibitor': ['HSP90AA1', 'HSP90AB1', 'HSP90B1'],
    'MEK1/2 inhibitor': ['MAP2K1', 'MAP2K2'], 'MEK1/2 inhibitor (approved)': ['MAP2K1', 'MAP2K2'], 'MEK1/2 inhibitor (approved: NF1)': ['MAP2K1', 'MAP2K2'],
    'PI3K-gamma inhibitor': ['PIK3CG', 'PIK3CA'], 'PI3K inhibitor': ['PIK3CA', 'PIK3CB'],
    'CDK inhibitor': ['CDK1', 'CDK2', 'CDK9'], 'PLK1 inhibitor': ['PLK1'],
    'BET bromodomain inhibitor': ['BRD4', 'BRD2', 'BRD3'], 'EGFR/HER2 inhibitor (approved)': ['EGFR', 'ERBB2'],
    'JAK/STAT inhibitor': ['JAK2', 'STAT3'],
}

tf_sig = pd.read_csv('results/tables/tf_signatures.csv')
xref_rows = []
for row in rev.itertuples(index=False):
    compound_moa = moa_class(row.compound)
    for target_gene in target_genes.get(compound_moa, []):
        match = tf_sig[(tf_sig['TF'] == row.TF) & (tf_sig['gene_names'] == target_gene)]
        if not match.empty:
            xref_rows.append({
                'compound': row.compound,
                'MoA': compound_moa,
                'TF': row.TF,
                'target_gene': target_gene,
                'target_log2fc': float(match.iloc[0]['log2fc']),
            })
xref = pd.DataFrame(xref_rows, columns=['compound', 'MoA', 'TF', 'target_gene', 'target_log2fc']).drop_duplicates()
xref.to_csv('results/tables/compound_target_downstream_xref.csv', index=False)

comp_rank['has_direct_target_link'] = comp_rank['compound'].isin(set(xref['compound']))

mim = agg[agg['mode'] == 'mimic'].copy()
mim_rank = mim.groupby('compound').agg(n_TF=('TF', 'nunique'), TFs=('TF', lambda s: ','.join(sorted(set(s)))),
    total_sig=('n_sig', 'sum'), mean_consensus=('consensus', 'mean'), pubchem_id=('pubchem_id', 'first')).reset_index()
mim_rank['rank_score'] = mim_rank['n_TF'] * mim_rank['mean_consensus'] * np.log1p(mim_rank['total_sig'])
mim_rank = mim_rank.sort_values('rank_score', ascending=False)
mim_rank['MoA'] = mim_rank['compound'].map(moa_class)
mim_rank['candidate_class'] = 'state-mimicker (flag: reproduces CHD-TF-loss transcriptional state)'
mim_rank.to_csv('results/tables/mimic_candidates.csv', index=False)

rev_comps = set(comp_rank[comp_rank['n_TF'] >= 2]['compound'])
mim_comps = set(mim_rank[mim_rank['n_TF'] >= 2]['compound'])
bidirectional = rev_comps & mim_comps

final = comp_rank.reset_index().rename(columns={'index': 'rank'})
final = final[['rank', 'compound', 'MoA', 'pathway_family', 'candidate_class', 'n_TF', 'TFs', 'total_sig', 'best_score', 'max_consensus', 'mean_consensus', 'has_direct_target_link', 'pubchem_id']]
final['bidirectional_flag'] = final['compound'].isin(bidirectional)
final['confidence'] = np.where(final['bidirectional_flag'], 'low (promiscuous: hits both directions)',
                      np.where(final['has_direct_target_link'], 'high (direct downstream-target link)',
                      np.where(final['n_TF'] >= 4, 'medium (broad consensus)', 'exploratory')))
final.to_csv("results/tables/drug_candidates_ranked.csv", index=False)

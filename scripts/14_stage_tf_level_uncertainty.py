"""14_stage_tf_level_uncertainty.py
Re-express the module x stage effects at the level of the contributing transcription
factor and control multiplicity over the testable cells.

Writes results/tables/stage_tf_level_uncertainty.csv   (Table S28)
       results/tables/per_tf_stage_effects.csv         (Table S28b)
       results/tables/stage_leave_one_tf_out.csv       (Table S28c)

Inputs : results/tables/tf_signatures.csv, results/tables/module_stage_impact.csv
Usage  : python scripts/14_stage_tf_level_uncertainty.py
"""
import numpy as np, pandas as pd
from scipy.stats import ttest_1samp, false_discovery_control, t as tdist

S1 = pd.read_csv("results/tables/tf_signatures.csv")
S5 = pd.read_csv("results/tables/module_stage_impact.csv")
SIG = {k: dict(zip(g.gene_names, g.log2fc))
       for k, g in S1.drop_duplicates(["TF", "gene_names"]).groupby("TF")}

rows, per_tf = [], []
for _, r in S5.iterrows():
    genes = set(str(r.genes).split(";")) if pd.notna(r.genes) and str(r.genes) else set()
    tfs = str(r.TFs).split(";") if pd.notna(r.TFs) and str(r.TFs) else []
    vals = {t: float(np.mean([SIG[t][g] for g in genes if g in SIG.get(t, {})]))
            for t in tfs if any(g in SIG.get(t, {}) for g in genes)}
    n = len(vals); v = np.array(list(vals.values()))
    d = dict(module=r.module[:2], stage=r.stage,
             module_level_mean_log2fc=round(r.mean_log2fc, 4), n_entries=int(r.n_entries),
             n_contributing_TFs=n,
             tf_level_mean_log2fc=round(v.mean(), 4) if n else np.nan,
             tf_level_median_log2fc=round(float(np.median(v)), 4) if n else np.nan,
             tf_level_sd=round(float(v.std(ddof=1)), 4) if n > 1 else np.nan)
    if n > 1:
        se = v.std(ddof=1) / np.sqrt(n); tc = tdist.ppf(0.975, n - 1)
        tt, pp = ttest_1samp(v, 0.0)
        d.update(tf_level_se=round(float(se), 4),
                 ci95_low=round(float(v.mean() - tc * se), 4),
                 ci95_high=round(float(v.mean() + tc * se), 4),
                 t_statistic=round(float(tt), 3), p_raw=float(pp),
                 directional_consistency="%d/%d" % (max((v > 0).sum(), (v < 0).sum()), n))
    else:
        d.update(tf_level_se=np.nan, ci95_low=np.nan, ci95_high=np.nan, t_statistic=np.nan,
                 p_raw=np.nan, directional_consistency=("%d/%d" % (n, n)) if n else "0/0")
    rows.append(d)
    for tf, val in vals.items():
        per_tf.append(dict(module=r.module[:2], stage=r.stage, TF=tf, mean_log2fc=round(val, 4)))

S28 = pd.DataFrame(rows); PT = pd.DataFrame(per_tf)
ok = S28.p_raw.notna(); n_tests = int(ok.sum())
S28.loc[ok, "p_BH"] = false_discovery_control(S28.loc[ok, "p_raw"].values, method="bh")
S28["p_raw"] = S28.p_raw.round(4); S28["p_BH"] = S28.p_BH.round(4)
S28["significant_BH_0.05"] = S28.p_BH < 0.05
S28["n_tests_in_BH_family"] = n_tests

loo = []
for _, r in S28[S28["significant_BH_0.05"]].iterrows():
    sub = PT[(PT.module == r.module) & (PT.stage == r.stage)]
    for drop in sub.TF:
        v = sub[sub.TF != drop].mean_log2fc.values
        tt, pp = ttest_1samp(v, 0.0)
        loo.append(dict(module=r.module, stage=r.stage, TF_removed=drop, n_remaining=len(v),
                        mean_log2fc=round(v.mean(), 4), t_statistic=round(float(tt), 3),
                        p_raw=round(float(pp), 4)))

S28.to_csv("results/tables/stage_tf_level_uncertainty.csv", index=False)
PT.to_csv("results/tables/per_tf_stage_effects.csv", index=False)
pd.DataFrame(loo).to_csv("results/tables/stage_leave_one_tf_out.csv", index=False)
print("BH family size:", n_tests, "| significant cells:", int(S28["significant_BH_0.05"].sum()))

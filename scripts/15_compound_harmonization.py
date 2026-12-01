"""15_compound_harmonization.py
Harmonize compound labels that differ only in case or punctuation, re-rank the merged
entries with the published scoring formula, and flag bidirectionality at three criteria.

Writes results/tables/harmonized_compound_ranking.csv (Table S29)

Inputs : results/tables/drug_candidates_ranked.csv (reversal mode)
         results/tables/mimic_candidates.csv       (mimic mode)
Usage  : python scripts/15_compound_harmonization.py
"""
import re
import numpy as np, pandas as pd

norm = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())
tfset = lambda s: set(str(s).split(",")) if pd.notna(s) and str(s) != "nan" else set()

REV = pd.read_csv("results/tables/drug_candidates_ranked.csv")
MIM = pd.read_csv("results/tables/mimic_candidates.csv")
REV["key"] = REV.compound.map(norm); MIM["key"] = MIM.compound.map(norm)

def harmonize(df):
    g = df.groupby("key")
    out = pd.DataFrame({
        "compound": g.compound.first(),
        "merged_names": g.compound.apply(lambda s: ";".join(sorted(set(s)))),
        "n_names_merged": g.size(),
        "MoA": g.MoA.apply(lambda s: next((x for x in s if x != "other/unannotated"),
                                          "other/unannotated")),
        "TFs": g.TFs.apply(lambda s: set().union(*[tfset(x) for x in s])),
        "total_signatures": g.total_sig.sum(),
        # per-signature mean consensus -> signature-count-weighted mean when labels merge
        "mean_consensus": g.apply(lambda d: float(np.average(d.mean_consensus,
                                                             weights=d.total_sig))
                                  if d.total_sig.sum() > 0 else float(d.mean_consensus.mean())),
        "best_connectivity_score": g.apply(lambda d: float(d.best_score.max())
                                           if "best_score" in d else np.nan)})
    out["n_TF"] = out.TFs.map(len)
    # same formula as the unmerged ranking: TF breadth x mean consensus x log(1 + signatures)
    out["final_ranking_score"] = out.n_TF * out.mean_consensus * np.log1p(out.total_signatures)
    return out.reset_index()

R = harmonize(REV); M = harmonize(MIM)
mimic_tfs = dict(zip(M.key, M.TFs))
for k in (1, 2, 3):
    R["bidirectional_ge%dTF" % k] = [len(t) >= k and len(mimic_tfs.get(key, set())) >= k
                                     for key, t in zip(R.key, R.TFs)]
R["n_TF_mimic"] = [len(mimic_tfs.get(key, set())) for key in R.key]
R = R.sort_values("final_ranking_score", ascending=False).reset_index(drop=True)
R["harmonized_rank"] = R.index + 1
R["TFs_reversal"] = R.TFs.map(lambda s: ",".join(sorted(s)))
R["TFs_mimic"] = [",".join(sorted(mimic_tfs.get(key, set()))) for key in R.key]
cols = ["harmonized_rank", "compound", "merged_names", "n_names_merged", "MoA",
        "n_TF", "n_TF_mimic", "total_signatures", "mean_consensus",
        "best_connectivity_score", "final_ranking_score",
        "bidirectional_ge1TF", "bidirectional_ge2TF", "bidirectional_ge3TF",
        "TFs_reversal", "TFs_mimic"]
R[cols].rename(columns={"n_TF": "n_TF_reversal"}).round(
    {"mean_consensus": 4, "final_ranking_score": 4}).to_csv(
    "results/tables/harmonized_compound_ranking.csv", index=False)
print("reversal:", len(R), "| mimic:", len(M),
      "| bidirectional 1/2/3 TF:", [int(R["bidirectional_ge%dTF" % k].sum()) for k in (1, 2, 3)],
      "| no mimic hit:", int((R.n_TF_mimic == 0).sum()))

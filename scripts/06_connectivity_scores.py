"""Query per-TF L1000CDS2 reversal/mimic signatures and cache signed scores."""

import json
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

API_URL = "https://maayanlab.cloud/L1000CDS2/query"
DB_VERSION = "cpcd-gse70138-v1.0"
TOP_GENES = 150


def post_json(payload, timeout=90):
    request = urllib.request.Request(
        API_URL,
        data=json.dumps(payload).encode(),
        headers={"content-type": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return json.loads(response.read())


def query_l1000(up_genes, down_genes, aggravate):
    payload = {
        "data": {"upGenes": up_genes[:TOP_GENES], "dnGenes": down_genes[:TOP_GENES]},
        "config": {
            "aggravate": aggravate,
            "searchMethod": "geneSet",
            "share": False,
            "combination": False,
            "db-version": DB_VERSION,
        },
    }
    last_error = None
    for attempt in range(3):
        try:
            return post_json(payload).get("topMeta", [])
        except Exception as exc:
            last_error = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"L1000CDS2 query failed after 3 attempts: {last_error}")


tf_sig = pd.read_csv("results/tables/tf_signatures.csv")
tf_modules = pd.read_csv("results/tables/tf_modules.csv")
tfs = tf_modules["TF"].tolist()

records = []
raw_cache = []
for tf in tfs:
    signature = tf_sig[tf_sig["TF"] == tf]
    up = signature[signature["log2fc"] > 0].sort_values("log2fc", ascending=False)["gene_names"].astype(str).str.upper().tolist()
    down = signature[signature["log2fc"] < 0].sort_values("log2fc")["gene_names"].astype(str).str.upper().tolist()
    for mode, aggravate in [("reverse", False), ("mimic", True)]:
        hits = query_l1000(up, down, aggravate)
        raw_cache.append({"TF": tf, "mode": mode, "database_version": DB_VERSION, "hits": hits})
        for rank, hit in enumerate(hits, start=1):
            score = float(hit.get("score", np.nan))
            records.append({
                "TF": tf,
                "mode": mode,
                "rank": rank,
                "compound": hit.get("pert_desc"),
                "pert_id": hit.get("pert_id"),
                "pubchem_id": hit.get("pubchem_id"),
                "cell_id": hit.get("cell_id"),
                "dose": hit.get("pert_dose"),
                "dose_unit": hit.get("pert_dose_unit"),
                "time": hit.get("pert_time"),
                "score": score,
                "sig_id": hit.get("sig_id"),
                "conn_strength": max(0.0, 1.0 - score),
                "signed_conn": -(1.0 - score) if mode == "reverse" else (1.0 - score),
            })
        print(f"{tf} {mode}: {len(hits)} hits")

Path("results/tables/lincs_results.json").write_text(json.dumps(raw_cache, indent=2))
pd.DataFrame(records).to_csv("results/tables/connectivity_scores.csv", index=False)

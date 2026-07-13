"""
Convert raw L1000CDS2 scores to signed connectivity.

Part of: Functional Modules of Congenital Heart Disease Transcription Factors
Reproduces artifact: connectivity_scores.csv
Environment: python

Paths are repo-relative: inputs in data/, outputs in results/.
Run from the repository root.
"""

import json
import numpy as np
import pandas as pd

res = pd.DataFrame(json.load(open('results/tables/lincs_results.json')))

res['conn_strength'] = (1 - res['score']).clip(lower=0)
res['signed_conn'] = np.where(res['mode'] == 'reverse', -res['conn_strength'], res['conn_strength'])

res.to_csv("results/tables/connectivity_scores.csv", index=False)

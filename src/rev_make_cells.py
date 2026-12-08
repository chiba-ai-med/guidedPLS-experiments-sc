#!/usr/bin/env python3
# [Revision] Seeded cell subsets of a paired scenario for the class-imbalance analysis.
#   balanced : every guide category down-sampled to at most `cap` cells (same cells in both modalities)
#   mismatch : RNA keeps all cells; in ATAC the largest guide category is down-sampled to `frac`
# Usage: rev_make_cells.py <scenario_dir> <guide> <balanced|mismatch> <value> <seed> <out_rna.txt> <out_atac.txt>
import sys, os, numpy as np, pandas as pd
sdir, guide, mode, value, seed, o1, o2 = sys.argv[1:8]
rng = np.random.default_rng(int(seed))
m1 = pd.read_csv(os.path.join(sdir, "rna_meta.csv")); m2 = pd.read_csv(os.path.join(sdir, "atac_meta.csv"))
g = m1["guide_" + guide].astype(str).values
keep1 = np.ones(len(m1), bool); keep2 = np.ones(len(m2), bool)
if mode == "balanced":
    keep1[:] = False
    for c in np.unique(g):
        idx = np.where(g == c)[0]
        keep1[rng.choice(idx, min(len(idx), int(value)), replace=False)] = True
    keep2 = keep1.copy()
else:
    big = pd.Series(g).value_counts().idxmax(); idx = np.where(g == big)[0]
    keep2[rng.choice(idx, int(round(len(idx) * (1 - float(value)))), replace=False)] = False
os.makedirs(os.path.dirname(o1), exist_ok=True)
m1.loc[keep1, "cell_id"].to_csv(o1, index=False, header=False)
m2.loc[keep2, "cell_id"].to_csv(o2, index=False, header=False)
print(mode, keep1.sum(), keep2.sum())

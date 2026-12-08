#!/usr/bin/env python3
# [Revision] gpls_rank: keep only guided-PLS components whose singular value is
# numerically non-zero (d_i / d_1 > tol). With one-hot guides of I categories the
# guided matrix has rank <= I - 1, so the I-th component returned by guidedPLS()
# is an arbitrary null-space direction. No refitting; scores are copied.
# Usage: rev_truncate_rank.py <gpls_dir> <outdir> [tol=1e-8]
import sys, os, json, pandas as pd, numpy as np
src, out = sys.argv[1], sys.argv[2]; tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
os.makedirs(out, exist_ok=True)
info = json.load(open(os.path.join(src, "info.json")))
d = np.atleast_1d(np.array(info["singular_values"], dtype=float)); keep = int((d / d[0] > tol).sum())
for f in ("Z1.csv", "Z2.csv"):
    pd.read_csv(os.path.join(src, f)).iloc[:, :keep].to_csv(os.path.join(out, f), index=False)
info.update(method="gpls_rank", dims=keep, singular_values=d[:keep].tolist(), rank_tol=tol)
json.dump(info, open(os.path.join(out, "info.json"), "w"), indent=1)
print(f"kept {keep} of {len(d)} components")

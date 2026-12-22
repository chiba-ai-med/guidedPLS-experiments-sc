#!/usr/bin/env python3
# =============================================================================
# [guidedPLS 1.3.1 re-computation] version-specific tables: the old tables with the
# recomputed keys replaced, everything else carried over unchanged
# =============================================================================
#   build  --old output/revision --new output/v1.3.1/revision --targets report/v1.3.1/targets.csv --merged output/v1.3.1/merged_root
#       makes a read-only VIEW for src/rev_summarize.py: runs/<scenario>/<guide>/<method> is a symlink to the
#       NEW run directory for the recomputed keys and to the OLD one for every other key (including the
#       archived gcca runs, which the summary script still needs to keep its bootstrap random stream);
#       rank/ and scenarios/ point to the old directories. Nothing is copied or written into the old tree
#       (the summary script only reads below --root). A recomputed key without new metrics is an error:
#       an old result is never passed off as a new one.
#   check  --old-tables report/revision/tables --new-tables report/v1.3.1/revision/tables --targets ... --out report/v1.3.1/revision
#       one-to-one key check (duplicates, missing, non-finite), proof that the untouched rows are
#       identical, and a cell-by-cell list of what changed in every summary table.
# =============================================================================
import argparse, glob, os, sys
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("cmd", choices=["build", "check"])
ap.add_argument("--old"); ap.add_argument("--new"); ap.add_argument("--targets"); ap.add_argument("--merged")
ap.add_argument("--old-tables"); ap.add_argument("--new-tables"); ap.add_argument("--out")
a = ap.parse_args()
T = pd.read_csv(a.targets); T = T[T.block == "revision"]
keys = set(map(tuple, T[["scenario", "guide", "method"]].values))

if a.cmd == "build":
    old, new, mg = (os.path.abspath(p) for p in (a.old, a.new, a.merged))
    assert not mg.startswith(old + os.sep), "the merged view must not live inside the old tree"
    os.makedirs(mg + "/runs", exist_ok=True)
    for name in ("rank", "scenarios"):
        if not os.path.islink(f"{mg}/{name}"): os.symlink(f"{old}/{name}", f"{mg}/{name}")
    for p in glob.glob(f"{mg}/runs/*/*/*"):               # rebuild the links from scratch (links only, never targets)
        assert os.path.islink(p), p; os.unlink(p)
    n_new = n_old = 0
    for d in sorted(glob.glob(f"{old}/runs/*/*/*")):
        s, g, m = d.split(os.sep)[-3:]
        if not os.path.exists(f"{d}/metrics.csv"): continue
        if (s, g, m) in keys:
            src = f"{new}/runs/{s}/{g}/{m}"
            if not os.path.exists(f"{src}/metrics.csv"): sys.exit(f"recomputed key without new metrics: {s}/{g}/{m}")
            n_new += 1
        else:
            src = d; n_old += 1
        os.makedirs(f"{mg}/runs/{s}/{g}", exist_ok=True); os.symlink(src, f"{mg}/runs/{s}/{g}/{m}")
    missing = keys - {tuple(p.split(os.sep)[-3:]) for p in glob.glob(f"{mg}/runs/*/*/*")}
    assert not missing and n_new == len(keys), (len(missing), n_new, len(keys))
    print(f"merged view: {n_new} recomputed keys -> new runs, {n_old} other keys -> old runs (incl. archived)")
else:
    ot, nt = a.old_tables, a.new_tables
    K = ["scenario", "guide", "method"]
    o, n = pd.read_csv(f"{ot}/all_metrics.csv"), pd.read_csv(f"{nt}/all_metrics.csv")
    rep = {"old_rows": len(o), "new_rows": len(n), "duplicate_keys_new": int(n.duplicated(K).sum()),
           "keys_only_old": len(set(map(tuple, o[K].values)) - set(map(tuple, n[K].values))),
           "keys_only_new": len(set(map(tuple, n[K].values)) - set(map(tuple, o[K].values)))}
    oi, ni = o.set_index(K), n.set_index(K)
    tk = [k for k in oi.index if k in keys]; uk = [k for k in oi.index if k not in keys]
    rep.update(recomputed_keys=len(tk), untouched_keys=len(uk))
    cols = [c for c in oi.columns if c in ni.columns]
    U_o, U_n = oi.loc[uk, cols], ni.loc[uk, cols]
    rep["untouched_rows_identical"] = bool(U_o.equals(U_n))
    rep["columns_identical"] = list(o.columns) == list(n.columns)
    num = [c for c in cols if pd.api.types.is_numeric_dtype(oi[c]) and not pd.api.types.is_bool_dtype(oi[c])]
    rep["nonfinite_pattern_identical"] = bool((oi.loc[tk, num].isna().values == ni.loc[tk, num].isna().values).all())
    rep["nonfinite_cells_recomputed_old"] = int(oi.loc[tk, num].isna().values.sum()); rep["nonfinite_cells_recomputed_new"] = int(ni.loc[tk, num].isna().values.sum())
    perf = {"wall_seconds", "max_rss_mb", "method_seconds", "singular_values"}
    chg = (ni.loc[tk, [c for c in num if c not in perf]] - oi.loc[tk, [c for c in num if c not in perf]]).abs().max(axis=1)
    rep["recomputed_keys_with_any_metric_change"] = int((chg > 0).sum())
    changes = []
    isperf = lambda c: any(t in c for t in ("wall_seconds", "max_rss", "method_seconds"))
    for f in sorted(glob.glob(f"{ot}/*.csv")):
        name = os.path.basename(f); x, y = pd.read_csv(f), pd.read_csv(f"{nt}/{name}")
        r = {"table": name, "rows_old": len(x), "rows_new": len(y), "columns_identical": list(x.columns) == list(y.columns), "identical": bool(x.equals(y))}
        if r["columns_identical"]:
            isnum = lambda c: pd.api.types.is_numeric_dtype(x[c]) and not pd.api.types.is_bool_dtype(x[c])
            idc = [c for c in x.columns if not isnum(c) and c not in ("singular_values", "rel_singular_values")]
            idc += [c for c in ("r", "component", "n_guide_categories") if c in x.columns and c not in idc]
            nc = [c for c in x.columns if isnum(c) and c not in idc and not isperf(c)]
            r["key_unique"] = not x.duplicated(idc).any() and not y.duplicated(idc).any()
            if r["key_unique"]:              # match rows by key (tables sorted by a metric may change their row order)
                j = x[idc + nc].merge(y[idc + nc], on=idc, how="outer", suffixes=("_old", "_new"), indicator=True)
                r["rows_unmatched"] = int((j["_merge"] != "both").sum())
                r["row_order_identical"] = bool(x[idc].reset_index(drop=True).equals(y[idc].reset_index(drop=True)))
                n_ch, mx = 0, 0.0
                for c in nc:
                    dif = j[c + "_new"] - j[c + "_old"]; w = dif.abs() > 0
                    n_ch += int(w.sum()); mx = max(mx, float(dif.abs().max()) if w.any() else 0.0)
                    for _, row in j[w].iterrows():
                        changes.append({"table": name, **{k: row[k] for k in idc}, "column": c, "old": row[c + "_old"], "new": row[c + "_new"], "diff": row[c + "_new"] - row[c + "_old"]})
                r["n_cells_changed"], r["max_abs_change"] = n_ch, mx
        rep["table:" + name] = r
    pd.DataFrame(changes).to_csv(f"{a.out}/table_changes.csv", index=False)
    rows = [{"check": k, "value": v} for k, v in rep.items() if not k.startswith("table:")]
    pd.DataFrame(rows).to_csv(f"{a.out}/merge_checks.csv", index=False)
    pd.DataFrame([v for k, v in rep.items() if k.startswith("table:")]).to_csv(f"{a.out}/table_change_summary.csv", index=False)
    for r in rows: print(r["check"], "=", r["value"])
    print(pd.DataFrame([v for k, v in rep.items() if k.startswith("table:")]).to_string(index=False))
    ok = rep["duplicate_keys_new"] == 0 and rep["keys_only_old"] == 0 and rep["keys_only_new"] == 0 and rep["untouched_rows_identical"] \
         and rep["columns_identical"] and rep["nonfinite_pattern_identical"]
    sys.exit(0 if ok else "merge checks FAILED")

#!/usr/bin/env python3
# [guidedPLS 1.3.1 re-computation] summaries of the timing rows written by src/v131_bench.R
# and, separately, of the Snakemake benchmark files of the old and new production jobs.
# Usage: v131_bench_summary.py <bench_raw.csv> <old revision root> <new revision root> <targets.csv> <outdir>
import sys, os, numpy as np, pandas as pd
raw, oldr, newr, targets, out = sys.argv[1:6]
B = pd.read_csv(raw)
def q(v, p): return float(np.quantile(v, p))
G = B.groupby(["scenario", "guide", "label", "mode", "guidedPLS_version", "omp_threads"])
S = G.agg(n=("fit_elapsed", "size"), fit_runs=("fit_elapsed", lambda v: ";".join(f"{x:.2f}" for x in v)),
          fit_median=("fit_elapsed", "median"), fit_q1=("fit_elapsed", lambda v: q(v, .25)), fit_q3=("fit_elapsed", lambda v: q(v, .75)),
          fit_cpu_median=("fit_cpu", "median"),
          process_runs=("process_seconds", lambda v: ";".join(f"{x:.1f}" for x in v)), process_median=("process_seconds", "median"),
          process_q1=("process_seconds", lambda v: q(v, .25)), process_q3=("process_seconds", lambda v: q(v, .75)),
          read_median=("read_seconds", "median"),
          peak_rss_runs_mb=("peak_rss_mb", lambda v: ";".join(f"{x:.0f}" for x in v)), peak_rss_median_mb=("peak_rss_mb", "median"),
          peak_rss_before_fit_median_mb=("peak_rss_before_fit_mb", "median")).reset_index()
S["fit_iqr"] = S.fit_q3 - S.fit_q1; S["process_iqr"] = S.process_q3 - S.process_q1
S.to_csv(f"{out}/bench_summary.csv", index=False)
rows = []
def ratio(sc, env_a, mode_a, env_b, mode_b, what):
    a = S[(S.scenario == sc) & (S.label == env_a) & (S["mode"] == mode_a)]; b = S[(S.scenario == sc) & (S.label == env_b) & (S["mode"] == mode_b)]
    if len(a) != 1 or len(b) != 1: return
    a, b = a.iloc[0], b.iloc[0]
    rows.append({"scenario": sc, "comparison": what, "numerator": f"{env_a}:{mode_a}", "denominator": f"{env_b}:{mode_b}",
                 "same_environment": env_a == env_b, "fit_median_num": a.fit_median, "fit_median_den": b.fit_median,
                 "speed_ratio_fit": a.fit_median / b.fit_median, "process_median_num": a.process_median, "process_median_den": b.process_median,
                 "speed_ratio_process": a.process_median / b.process_median, "peak_rss_num_mb": a.peak_rss_median_mb, "peak_rss_den_mb": b.peak_rss_median_mb,
                 "memory_ratio": a.peak_rss_median_mb / b.peak_rss_median_mb})
for sc in S.scenario.unique():
    ratio(sc, "container", "gpls_svd", "container", "gpls_qr", "1.3.1 solver svd / qr (container)")
    ratio(sc, "conda", "gpls_svd", "conda", "gpls_qr", "1.3.1 solver svd / qr (conda env)")
    ratio(sc, "conda", "gpls_default", "conda", "gpls_qr", "1.2.0 guidedPLS() / 1.3.1 qr (conda env)")
    ratio(sc, "conda", "gpls_default", "conda", "gpls_svd", "1.2.0 guidedPLS() / 1.3.1 svd (conda env)")
    ratio(sc, "conda", "agg_local_unit", "conda", "agg_pkg_unit", "old local aggpca / aggrPCA unit (conda env)")
    ratio(sc, "conda", "agg_local_ls", "conda", "agg_pkg_ls", "old local aggpca_ls / aggrPCA ls (conda env)")
    ratio(sc, "conda", "gpls_qr", "container", "gpls_qr", "qr: conda env / container (different R and BLAS; not a solver effect)")
pd.DataFrame(rows).to_csv(f"{out}/bench_ratios.csv", index=False)
# ---- production jobs: previous measured job times vs the new jobs (NOT like-for-like: different parallel load, R, BLAS) ----
T = pd.read_csv(targets); T = T[(T.block == "revision") & ~T.method.str.contains("@")]
fam_old = {"gpls": "gpls", "gpls_gam": "gpls_gam", "aggpca_unit": "aggpca", "aggpca_ls": "aggpca_ls"}
pj = []
for (s, g, fam), _ in T.groupby(["scenario", "guide", "fit_family"]):
    fo = f"{oldr}/benchmark/{s}__{g}__{fam_old[fam]}.tsv"; fn = f"{newr}/benchmark/{s}__{g}__{fam_old[fam]}.tsv"
    if not (os.path.exists(fo) and os.path.exists(fn)): continue
    o = pd.read_csv(fo, sep="\t").iloc[0]; n = pd.read_csv(fn, sep="\t").iloc[0]
    pj.append({"scenario": s, "guide": g, "fit_family": fam, "dataset": "PBMC" if s.startswith("PBMC") else "BMMC",
               "old_wall_s": o["s"], "new_wall_s": n["s"], "old_max_rss_mb": o["max_rss"], "new_max_rss_mb": n["max_rss"],
               "old_benchmark_mtime": pd.Timestamp(os.path.getmtime(fo), unit="s").strftime("%Y-%m-%d")})
P = pd.DataFrame(pj); P.to_csv(f"{out}/production_jobs_old_vs_new.csv", index=False)
A = P.groupby(["dataset", "fit_family"]).agg(n=("old_wall_s", "size"), old_wall_median=("old_wall_s", "median"), new_wall_median=("new_wall_s", "median"),
      old_rss_median=("old_max_rss_mb", "median"), new_rss_median=("new_max_rss_mb", "median"), old_total_s=("old_wall_s", "sum"), new_total_s=("new_wall_s", "sum")).reset_index()
A["wall_ratio_old_over_new"] = A.old_wall_median / A.new_wall_median; A["rss_ratio_old_over_new"] = A.old_rss_median / A.new_rss_median
A.to_csv(f"{out}/production_jobs_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(S[["scenario", "label", "mode", "n", "fit_runs", "fit_median", "fit_iqr", "process_median", "peak_rss_runs_mb", "peak_rss_median_mb"]].to_string(index=False))
print(pd.DataFrame(rows)[["scenario", "comparison", "speed_ratio_fit", "speed_ratio_process", "memory_ratio"]].round(2).to_string(index=False))
print(A.round(2).to_string(index=False))

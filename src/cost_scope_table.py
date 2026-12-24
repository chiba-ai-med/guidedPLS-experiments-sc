#!/usr/bin/env python3
# What each time / memory value of Fig. 4b and Fig. S6b covers (start and end of the measured interval, threads,
# repetitions, concurrency, date, source). Values are read from the figure tables; nothing is re-measured.
# The solver benchmark (fit function only) is listed separately so that it is not confused with the job times.
# Usage: python3 src/cost_scope_table.py -> report/final_v131/tables/cost_measurement_scope.csv
import pandas as pd
T = "report/final_v131/tables"; rows = []
f4 = pd.read_csv(f"{T}/fig4b_pbmc_methods.csv").set_index("method"); s6 = pd.read_csv(f"{T}/figS6_organogenesis_methods.csv").set_index("method")
tm = pd.read_csv("output/final_v131/timing/gpls_rank_job_times.csv")
def row(fig, ds, m, mark, w, g, start, end, excl, thr, reps, conc, date, src):
    rows.append(dict(figure=fig, dataset=ds, method=m, symbol=mark, wall_s=w, peak_memory_gb=g, interval_starts_at=start, interval_ends_at=end, not_included=excl,
                     threads=thr, repetitions=reps, concurrent_load=conc, measured=date, tool_and_source=src))
for fig, ds, t, cond in (("Fig. 4b", "PBMC", f4, "germlayer"), ("Fig. S6b", "Organogenesis", s6, "stage")):
    x = tm[tm.dataset == ds]; assert len(x) == 3 and (x.condition == cond).all() and x.labels_identical_to_production.all()
    assert abs(t.loc["gPLS", "wall_s"] - x.wall_s.median()) < 1e-9
    row(fig, ds, "gPLS", "", t.loc["gPLS", "wall_s"], t.loc["gPLS", "peak_memory_gb"], "reading the prepared matrices (.mtx) and metadata", "prediction, embedding and log files written",
        "preprocessing that produced the matrices", "1", "3, sequential; median", f"none (load average {x.load1_before.min():.2f}-{x.load1_before.max():.2f} before each run)",
        f"{x.started.min()[:10]}", "/usr/bin/time (elapsed, maximum resident set size); workflow/final_timing.sh; output/final_v131/timing/gpls_rank_job_times.csv")
    for m in ("Seurat", "Harmony", "Scanorama"):
        row(fig, ds, m, "\u2021", t.loc[m, "wall_s"], t.loc[m, "peak_memory_gb"], "reading the preprocessed objects (.rds)", "predicted labels and embedding written", "preprocessing that produced the objects (incl. the gene activity matrix)",
            "4 declared in the rule; not restricted in the script", "1", "not recorded", "2026-06-01", f"Snakemake benchmark (wall time, sampled max_rss); workflow/run_comparison.smk; output/{ds}/benchmark/{m.lower()}.tsv")
row("Fig. 4b", "PBMC", "Pamona", "\u2020", f4.loc["Pamona", "wall_s"], f4.loc["Pamona", "peak_memory_gb"], "reading 30 principal components per modality", "embedding written",
    "PCA of both modalities; label transfer (kNN) and scoring", "not restricted; not recorded", "1", "run at the same time as the Pamona run without prior", "2026-12-22", "/usr/bin/time; src/rev_pamona.py; output/pamona_full/PBMC_paired/g5/logs/pamona.time")
import json; pc = json.load(open("output/final_v131/Organogenesis/pamona_stage/cost.json")); penv = open("output/final_v131/Organogenesis/pamona_stage/logs/pamona.env").read().split("\n")
assert pc["wall_s"] == s6.loc["Pamona", "wall_s"] and pc["peak_memory_gb"] == s6.loc["Pamona", "peak_memory_gb"] and pc["runs"] == 1
row("Fig. S6b", "Organogenesis", "Pamona", "\u2020", s6.loc["Pamona", "wall_s"], s6.loc["Pamona", "peak_memory_gb"], "reading 30 principal components per modality", "embedding written",
    "conversion of the matrices; PCA of both modalities; label transfer (kNN), UMAP and scoring", f"{pc['threads']} (OMP / OpenBLAS / MKL)", "1", f"no other compute job; file edits and a clean-up of package caches (about 1 min, disk only) took place during the run (load average before the run, right after the PCA step: {penv[1].strip().split('load average:')[-1].strip()})", penv[0][:10],
    "/usr/bin/time (elapsed, maximum resident set size / 1024^2); src/rev_pamona.py; workflow/figS6_pamona.sh; output/final_v131/Organogenesis/pamona_stage/logs/pamona.time")
bs = pd.read_csv("report/v1.3.1/benchmark/bench_summary.csv"); q = lambda s, m: float(bs[(bs.scenario == s) & (bs.label == "container") & (bs["mode"] == m)].fit_median.iloc[0])
for sc, ds in (("PBMC_paired", "PBMC"), ("BMMC_paired_s1d1", "BMMC, one scenario")):
    for md, lab in (("gpls_svd", "guidedPLS() fit, SVD solver"), ("gpls_qr", "guidedPLS() fit, QR solver")):
        rows.append(dict(figure="not in a figure (solver benchmark)", dataset=ds, method=lab, symbol="", wall_s=q(sc, md), peak_memory_gb=float("nan"), interval_starts_at="call of the fit function with matrices in memory",
                         interval_ends_at="return of the fit function", not_included="reading, label transfer, writing", threads="1", repetitions="median of the benchmark repetitions", concurrent_load="see report/v1.3.1/benchmark",
                         measured="2026-12-22", tool_and_source="report/v1.3.1/benchmark/bench_summary.csv (same container for both solvers)"))
pd.DataFrame(rows).to_csv(f"{T}/cost_measurement_scope.csv", index=False)
print(pd.DataFrame(rows)[["figure", "dataset", "method", "symbol", "wall_s", "peak_memory_gb", "repetitions"]].round(2).to_string(index=False))

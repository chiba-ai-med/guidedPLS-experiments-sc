# =============================================================================
# guidedPLS 1.3.1 re-computation (differential): only the conditions that depended on
# guidedPLS() 1.2.0 or on the local Metadata-aggregated PCA code are recomputed.
# =============================================================================
#   export PATH=/home/koki/anaconda3/envs/r-guidedpls/bin:$PATH; conda activate snakemake
#   snakemake -s workflow/Snakefile --cores 16 --use-singularity -p v131_runs      # fits + evaluation
#   snakemake -s workflow/Snakefile --cores 4  --use-singularity -p v131           # + merged tables, comparison
#
# - guidedPLS 1.3.1 is taken from the container ghcr.io/rikenbit/guidedpls:e6c1678 (the commit of
#   release v1.3.1). Only the fit rules carry `container:`; evaluation runs on the host exactly as
#   before. Without --use-singularity the fit rules would see the conda environment's guidedPLS
#   1.2.0 and src/v131_fit.R stops (it asserts the version and the library path).
# - Everything is written under output/v1.3.1/ and report/v1.3.1/. The old results under
#   output/revision/, output/{PBMC,Organogenesis}/ and report/revision/ are only read.
# - Scenarios, cell subsets, guides, seeds, k, bootstrap and the evaluator are the existing ones.
# - Methods that do not depend on guidedPLS()/aggregated PCA are NOT re-run here; their old
#   metrics are carried over when the tables are merged (src/v131_merge.py).
# =============================================================================
V131      = "output/v1.3.1"
VR, VM    = V131 + "/revision", V131 + "/main"
# Default: the image on GHCR. Singularity 3.8.6 from conda (no setuid, no squashfuse) unpacks a SIF to
# /tmp for EVERY job, which does not fit on this machine, so the runs reported in report/v1.3.1 used a
# sandbox directory unpacked once from that same image (manifest digest sha256:626548fb..., SIF sha256
# 25fafc70...):  --config v131_container=$PWD/envs/sif/guidedpls_e6c1678_sandbox
V131_IMG  = config.get("v131_container", "docker://ghcr.io/rikenbit/guidedpls:e6c1678")
# method -> fit family (one fit per family; derived methods differ only in post-processing)
V131_FAMILY = {"gpls": "gpls", "gpls_rank": "gpls", "gpls_raw": "gpls", "gpls_gam": "gpls_gam",
               "aggpca": "aggpca_unit", "aggpca_z": "aggpca_unit", "aggpca_ls": "aggpca_ls", "aggpca_ls_z": "aggpca_ls"}

def v131_runs():
    """the already existing (scenario, guide, method) keys that are recomputed; nothing new is added"""
    return [r for r in rev_runs() if r[2].split("@")[0] in V131_FAMILY]

V131_METRICS = [f"{VR}/runs/{s}/{g}/{m}/metrics.csv" for s, g, m in v131_runs()]
V131_MAIN    = [(ds, c) for ds in ("PBMC", "Organogenesis") for c in guide_conditions_for(ds)]
V131_MAIN_OUT = ([f"{VM}/{ds}/guidedpls/{c}/embeddings.csv" for ds, c in V131_MAIN]
                 + [f"{VM}/{ds}/evaluation/metrics.csv" for ds in ("PBMC", "Organogenesis")])

rule v131_runs:
    input: V131_METRICS, V131_MAIN_OUT

rule v131_keys:              # list of the target keys, for checking before anything is run
    output: "report/v1.3.1/targets.csv"
    run:
        import csv
        os.makedirs("report/v1.3.1", exist_ok=True)
        with open(output[0], "w", newline="") as f:
            w = csv.writer(f); w.writerow(["block", "scenario", "guide", "method", "fit_family"])
            for s, g, m in v131_runs(): w.writerow(["revision", s, g, m, V131_FAMILY[m.split("@")[0]]])
            for ds, c in V131_MAIN: w.writerow(["main", ds, c, "guidedpls", "gpls"])

# ----------------------------------------------------------------------------
# Fits (container)
# ----------------------------------------------------------------------------
rule v131_fit_gpls:
    input:
        x1=RO + "/scenarios/{scenario}/X1.rds",
        meta=RO + "/scenarios/{scenario}/atac_meta.csv",
    output:
        expand(VR + "/runs/{{scenario}}/{{guide}}/gpls/{f}", f=["Z1.csv", "Z2.csv", "info.json", "loadings.rds"]),
        expand(VR + "/runs/{{scenario}}/{{guide}}/gpls_raw/{f}", f=["Z1.csv", "Z2.csv", "info.json"]),
    benchmark: VR + "/benchmark/{scenario}__{guide}__gpls.tsv"
    container: V131_IMG
    threads: 2
    log: VR + "/logs/fit_{scenario}__{guide}__gpls.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/v131_fit.R {RO}/scenarios/{wildcards.scenario} {wildcards.guide} gpls {VR}/runs {RSEED} {RO}/runs > {log} 2>&1"

rule v131_fit_gam:
    input:
        x1=RO + "/scenarios/{scenario}/X1.rds",
        g2=RO + "/scenarios/{scenario}/G2.rds",
    output:
        expand(VR + "/runs/{{scenario}}/{{guide}}/gpls_gam/{f}", f=["Z1.csv", "Z2.csv", "info.json", "loadings.rds"]),
    benchmark: VR + "/benchmark/{scenario}__{guide}__gpls_gam.tsv"
    container: V131_IMG
    threads: 2
    log: VR + "/logs/fit_{scenario}__{guide}__gpls_gam.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/v131_fit.R {RO}/scenarios/{wildcards.scenario} {wildcards.guide} gpls_gam {VR}/runs {RSEED} {RO}/runs > {log} 2>&1"

rule v131_fit_aggpca:
    input:
        x1=RO + "/scenarios/{scenario}/X1.rds",
        meta=RO + "/scenarios/{scenario}/atac_meta.csv",
        old=lambda wc: "{}/runs/{}/{}/{}/info.json".format(RO, wc.scenario, wc.guide, "aggpca" + wc.sfx),
    output:
        expand(VR + "/runs/{{scenario}}/{{guide}}/aggpca{{sfx}}/{f}", f=["Z1.csv", "Z2.csv", "info.json"]),
        expand(VR + "/runs/{{scenario}}/{{guide}}/aggpca{{sfx}}_z/{f}", f=["Z1.csv", "Z2.csv", "info.json"]),
    wildcard_constraints: sfx="|_ls"
    params: proj=lambda wc: "ls" if wc.sfx == "_ls" else "unit"
    benchmark: VR + "/benchmark/{scenario}__{guide}__aggpca{sfx}.tsv"
    container: V131_IMG
    threads: 2
    log: VR + "/logs/fit_{scenario}__{guide}__aggpca{sfx}.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/v131_fit.R {RO}/scenarios/{wildcards.scenario} {wildcards.guide} aggpca_{params.proj} {VR}/runs {RSEED} {RO}/runs > {log} 2>&1"

rule v131_gpls_rank:         # same script and criterion (d_i / d_1 > 1e-8) as rev_gpls_rank
    input:
        VR + "/runs/{scenario}/{guide}/gpls/info.json",
        VR + "/runs/{scenario}/{guide}/gpls/Z1.csv",
    output:
        expand(VR + "/runs/{{scenario}}/{{guide}}/gpls_rank/{f}", f=["Z1.csv", "Z2.csv", "info.json"]),
    shell:
        "python3 src/rev_truncate_rank.py {VR}/runs/{wildcards.scenario}/{wildcards.guide}/gpls "
        "{VR}/runs/{wildcards.scenario}/{wildcards.guide}/gpls_rank"

# ----------------------------------------------------------------------------
# Evaluation (host; the existing evaluator with the existing arguments)
# ----------------------------------------------------------------------------
def _v131_bench(wc):         # derived conditions share the benchmark of their fit (not re-measured)
    fam = V131_FAMILY[wc.method]
    return "{}/benchmark/{}__{}__{}.tsv".format(VR, wc.scenario, wc.guide,
        {"aggpca_unit": "aggpca", "aggpca_ls": "aggpca_ls"}.get(fam, fam))

rule v131_eval:
    input:
        z1=VR + "/runs/{scenario}/{guide}/{method}/Z1.csv",
        info=VR + "/runs/{scenario}/{guide}/{method}/info.json",
        meta=RO + "/scenarios/{scenario}/rna_meta.csv",
    output: VR + "/runs/{scenario}/{guide}/{method}/metrics.csv"
    wildcard_constraints: method="|".join(V131_FAMILY)
    params: d=lambda wc: f"{VR}/runs/{wc.scenario}/{wc.guide}/{wc.method}", bench=_v131_bench
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method {wildcards.method} --z1 {params.d}/Z1.csv --z2 {params.d}/Z2.csv "
        "--info {input.info} --benchmark {params.bench} --k {REV[k]} --seed {RSEED} --dims-sweep --out {output}"

rule v131_eval_on_pamona_cells:      # new scores re-scored on the SAME 3,000 nuclei Pamona was run on (old cells.csv)
    input:
        base=VR + "/runs/{scenario}/{guide}/{method}/metrics.csv",
        cells=ancient(RO + "/runs/{scenario}/{guide}/pamona/cells.csv"),
    output: VR + "/runs/{scenario}/{guide}/{method}@pamonacells/metrics.csv"
    wildcard_constraints: method="|".join(V131_FAMILY)
    params: d=lambda wc: f"{VR}/runs/{wc.scenario}/{wc.guide}/{wc.method}"
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method {wildcards.method}@pamonacells --z1 {params.d}/Z1.csv --z2 {params.d}/Z2.csv --cells {input.cells} "
        "--k {REV[k]} --seed {RSEED} --out {output}"

# ----------------------------------------------------------------------------
# Main analysis (PBMC germlayer; Organogenesis stage / germlayer / stage_germlayer)
# ----------------------------------------------------------------------------
rule v131_main_fit:
    input:
        x1=ancient("output/{dataset}/guidedpls_input/{condition}/X1.mtx"),
        x2=ancient("output/{dataset}/guidedpls_input/{condition}/X2.mtx"),
        y1=ancient("output/{dataset}/guidedpls_input/{condition}/Y1.csv"),
        y2=ancient("output/{dataset}/guidedpls_input/{condition}/Y2.csv"),
    output: VM + "/{dataset}/guidedpls/{condition}/fit_qr.rds"
    benchmark: VM + "/{dataset}/benchmark/guidedpls_{condition}__fit.tsv"
    container: V131_IMG
    threads: 4
    log: VM + "/{dataset}/logs/fit_{condition}.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/v131_main_fit.R {input.x1} {input.x2} {input.y1} {input.y2} {output} qr > {log} 2>&1"

rule v131_main_knn:          # unchanged kNNWarping / voting code of src/run_guidedpls.R on the new fit
    input:
        fit=VM + "/{dataset}/guidedpls/{condition}/fit_qr.rds",
        x1=ancient("output/{dataset}/guidedpls_input/{condition}/X1.mtx"),
        x2=ancient("output/{dataset}/guidedpls_input/{condition}/X2.mtx"),
        y1=ancient("output/{dataset}/guidedpls_input/{condition}/Y1.csv"),
        y2=ancient("output/{dataset}/guidedpls_input/{condition}/Y2.csv"),
        rna_meta=ancient("output/{dataset}/guidedpls_input/{condition}/rna_metadata.csv"),
    output:
        labels=VM + "/{dataset}/guidedpls/{condition}/predicted_labels.csv",
        rdata=VM + "/{dataset}/guidedpls/{condition}/guidedpls.RData",
    params: r=config["guidedpls_r"], k=config["guidedpls_k"]
    log: VM + "/{dataset}/logs/knn_{condition}.log"
    shell:
        "Rscript src/run_guidedpls.R {input.x1} {input.x2} {input.y1} {input.y2} {input.rna_meta} "
        "{output.labels} {output.rdata} {params.r} {params.k} {input.fit} > {log} 2>&1"

rule v131_main_embeddings:
    input:
        rdata=VM + "/{dataset}/guidedpls/{condition}/guidedpls.RData",
        rna_meta=ancient("output/{dataset}/preprocess/rna_metadata.csv"),
        atac_meta=ancient("output/{dataset}/preprocess/atac_metadata.csv"),
    output: VM + "/{dataset}/guidedpls/{condition}/embeddings.csv"
    shell: "Rscript src/save_gpls_embeddings.R {input.rdata} {input.rna_meta} {input.atac_meta} {output}"

rule v131_main_evaluate:     # guided-PLS rows from the new runs; baselines are read from the old outputs, not re-run
    input:
        atac_meta=ancient("output/{dataset}/preprocess/atac_metadata.csv"),
        gp=lambda wc: [f"{VM}/{wc.dataset}/guidedpls/{c}/predicted_labels.csv" for c in guide_conditions_for(wc.dataset)],
    output:
        metrics=VM + "/{dataset}/evaluation/metrics.csv",
        per_class=VM + "/{dataset}/evaluation/per_class_f1.csv",
    params:
        conditions=lambda wc: ",".join(guide_conditions_for(wc.dataset)),
        methods=lambda wc: ",".join(comparison_methods_for(wc.dataset)) or "NONE",
    shell:
        "python3 src/evaluate.py --atac-meta {input.atac_meta} --guidedpls-dir {VM}/{wildcards.dataset}/guidedpls "
        "--comparison-dir output/{wildcards.dataset}/comparison --conditions {params.conditions} "
        "--methods {params.methods} --out-metrics {output.metrics} --out-per-class {output.per_class}"

# ----------------------------------------------------------------------------
# Version-specific tables and old-vs-new comparison (host)
# ----------------------------------------------------------------------------
rule v131_summary:           # same summary script, order and seed; old rows carried over through a read-only view
    input: V131_METRICS, targets="report/v1.3.1/targets.csv"
    output:
        "report/v1.3.1/revision/tables/all_metrics.csv",
        "report/v1.3.1/revision/merge_checks.csv",
    params: classes=";".join(f"{s}={v[3]}:{v[0]}:{v[1]}" for s, v in BMMC_SC.items())
    shell:
        "python3 src/v131_merge.py build --old {RO} --new {VR} --targets {input.targets} --merged {V131}/merged_root && "
        "python3 src/rev_summarize.py --root {V131}/merged_root --out report/v1.3.1/revision "
        "--pbmc-guide {G_PBMC} --bmmc-guide {G_BMMC} --seed {RSEED} --bmmc-classes '{params.classes}' && "
        "python3 src/v131_merge.py check --old-tables report/revision/tables --new-tables report/v1.3.1/revision/tables "
        "--targets {input.targets} --out report/v1.3.1/revision"

rule v131_compare:
    input: V131_METRICS, V131_MAIN_OUT, targets="report/v1.3.1/targets.csv"
    output:
        "report/v1.3.1/revision/diff_by_key.csv",
        "report/v1.3.1/revision/diff_loadings_full_precision.csv",
        "report/v1.3.1/main/diff_main_analysis.csv",
    shell:
        "mkdir -p report/v1.3.1/main && "
        "python3 src/v131_compare.py --old {RO} --new {VR} --targets {input.targets} --out report/v1.3.1/revision --k {REV[k]} && "
        "Rscript src/v131_compare_full_precision.R {input.targets} {RO} {VR} {VM} report/v1.3.1"

rule v131:
    input:
        "report/v1.3.1/revision/tables/all_metrics.csv",
        "report/v1.3.1/revision/diff_by_key.csv",
        "report/v1.3.1/main/diff_main_analysis.csv",

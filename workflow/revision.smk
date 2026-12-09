# =============================================================================
# Revision analyses for BIOINF-2026-2613 (reviewer-requested single-cell additions)
# =============================================================================
# Everything here lives under output/revision/ (intermediate, git-ignored) and
# report/revision/ (tables, figures, notes; version-controlled). Nothing from
# the main analysis (output/PBMC, output/Organogenesis, plot/Figures) is rewritten.
#
#   snakemake -s workflow/Snakefile --cores 16 --resources scanorama=1 pamona=3 -p revision
#
# (`scanorama=1` is required: src/run_scanorama.py uses fixed /tmp file names.)
#
# Layout
#   output/revision/scenarios/{scenario}/           X1.rds X2.rds [G2.rds] *_meta.csv [rna.rds atac.rds]
#   output/revision/runs/{scenario}/{guide}/{method}/   Z1.csv Z2.csv info.json metrics.csv
#   output/revision/benchmark/{scenario}__{guide}__{method}.tsv
#   output/revision/rank/{scenario}__{guide}.csv
# A scenario = (RNA cell set, ATAC cell set). See report/revision/DESIGN.md.
# =============================================================================
import zlib, random as _random

REV   = config["revision"]
RSEED = REV["seed"]
RO    = "output/revision"
VPY   = REV["venv_python"]            # venv with POT / Pamona / anndata (envs/revision-requirements.txt)

# ----------------------------------------------------------------------------
# Scenario catalogue
# ----------------------------------------------------------------------------
BMMC_BATCHES = REV["bmmc"]["batches"]
def _site(b):  return b.split("d")[0]
def _donor(b): return "d" + b.split("d")[1]

BMMC_SC = {}                                       # scenario -> (rna_batch, atac_batch, atac_set, class)
for b in BMMC_BATCHES:
    BMMC_SC[f"BMMC_paired_{b}"] = (b, b, "S1", "same_cells")
    BMMC_SC[f"BMMC_split_{b}"]  = (b, b, "S2", "same_donor_same_site")
_cross = []
for a_ in BMMC_BATCHES:
    for b in BMMC_BATCHES:
        if a_ == b: continue
        same_site, same_donor = _site(a_) == _site(b), _donor(a_) == _donor(b)
        if same_site and not same_donor:
            BMMC_SC[f"BMMC_x_{a_}_{b}"] = (a_, b, "S2", "cross_donor_same_site")
        elif same_donor and not same_site:
            BMMC_SC[f"BMMC_x_{a_}_{b}"] = (a_, b, "S2", "same_donor_cross_site")
        else:
            _cross.append((a_, b))
_rng = _random.Random(RSEED)                       # seeded draw of cross-donor / cross-site pairs
for a_, b in sorted(_rng.sample(sorted(_cross), REV["bmmc"]["n_cross_site_pairs"])):
    BMMC_SC[f"BMMC_x_{a_}_{b}"] = (a_, b, "S2", "cross_donor_cross_site")

PBMC_VARIANTS = REV["pbmc"]["variants"]            # name -> {mode, value}
PBMC_SC = ["PBMC_paired"] + [f"PBMC_{v}" for v in PBMC_VARIANTS]

G_PBMC, G_BMMC = REV["pbmc"]["main_guide"], REV["bmmc"]["main_guide"]
# gcca (our PC-space guided-CCA derivative) was dropped from the comparison on 2026-12-09 and is NOT an
# active target any more: it is in none of the method lists below, so `revision` / `revision_runs` never
# schedule it. The 2026-12-08 runs under output/revision/runs/*/*/gcca* and the code path in
# src/rev_linear_methods.R are kept untouched as an archive (see report/revision/tables/archive/).
ARCHIVED = ["gcca"]
# Metadata-aggregated PCA (as in guidedPLS-experiments-sim) + guided-PLS under the same post-processing (gpls_raw)
AGGPCA   = ["aggpca", "aggpca_ls", "aggpca_z", "aggpca_ls_z", "gpls_raw"]
LINEAR   = ["gpls", "centroid", "pca_procrustes"] + AGGPCA
BASELINE = ["seurat", "harmony", "scanorama"]

def rev_runs():
    """(scenario, guide, method) triples to evaluate."""
    runs = []
    # --- A: donor analysis (BMMC), main guide, all methods ---
    for s in BMMC_SC:
        for m in LINEAR + ["gpls_rank", "meta_majority", "pamona", "gpls_gam"] + BASELINE:
            runs.append((s, G_BMMC, m))
    # --- B / C: PBMC main benchmark with the added baselines ---
    for m in LINEAR + ["gpls_rank", "meta_majority", "pca", "pamona", "pamona_noprior", "gpls_gam",
                       "gpls_classmean", "gpls_classsqrt"] + BASELINE:
        runs.append(("PBMC_paired", G_PBMC, m))
    # methods re-scored on the cells Pamona was run on (Pamona is sub-sampled on PBMC)
    for m in LINEAR + ["gpls_rank", "meta_majority"] + BASELINE:
        runs.append(("PBMC_paired", G_PBMC, m + "@pamonacells"))
    # --- D: metadata granularity / class imbalance ---
    for g in REV["pbmc"]["guides"]:
        for m in ["gpls", "gpls_rank", "gpls_classmean", "gpls_classsqrt", "centroid",
                  "pca_procrustes", "meta_majority"] + AGGPCA:
            runs.append(("PBMC_paired", g, m))
    for v in PBMC_VARIANTS:
        for m in ["gpls", "gpls_rank", "gpls_classmean", "gpls_classsqrt", "meta_majority"] + AGGPCA:
            runs.append((f"PBMC_{v}", G_PBMC, m))
    for s in REV["bmmc"]["granularity_scenarios"]:
        for g in REV["bmmc"]["guides"]:
            for m in ["gpls", "gpls_rank", "gpls_classmean", "meta_majority"] + AGGPCA:
                runs.append((s, g, m))
    runs = sorted(set(runs))
    assert not [r for r in runs if r[2].split("@")[0] in ARCHIVED], "archived method in the active targets"
    return runs

def rev_rank_targets():
    t = [("PBMC_paired", g) for g in REV["pbmc"]["guides"]]
    t += [(f"PBMC_{v}", G_PBMC) for v in PBMC_VARIANTS]
    t += [(s, g) for s in REV["bmmc"]["granularity_scenarios"] for g in REV["bmmc"]["guides"]]
    t += [(s, G_BMMC) for s in BMMC_SC]
    return sorted(set(t))

REV_METRICS = [f"{RO}/runs/{s}/{g}/{m}/metrics.csv" for s, g, m in rev_runs()]
REV_RANKS   = [f"{RO}/rank/{s}__{g}.csv" for s, g in rev_rank_targets()]

wildcard_constraints:
    scenario=r"(PBMC|BMMC)_[A-Za-z0-9_]+",
    guide=r"[A-Za-z0-9_]+",
    batch=r"s\d+d\d+",

rule revision:
    input:
        "report/revision/tables/all_metrics.csv",
        "report/revision/tables/rank_spectrum.csv",
        "report/revision/tables/scenarios.csv",

rule revision_runs:          # all method runs + rank analyses, without the summary step
    input: REV_METRICS, REV_RANKS

# ----------------------------------------------------------------------------
# Scenarios: PBMC (from the existing preprocess outputs; nothing is recomputed there)
# ----------------------------------------------------------------------------
rule rev_scenario_pbmc_paired:
    input:
        rna=ancient("output/PBMC/preprocess/rna_combined.rds"),
        atac=ancient("output/PBMC/preprocess/atac_processed.rds"),
        lmap="config/revision_label_map_PBMC.tsv",
    output:
        expand(RO + "/scenarios/PBMC_paired/{f}",
               f=["X1.rds", "X2.rds", "G2.rds", "rna_meta.csv", "atac_meta.csv"]),
    log: RO + "/logs/scenario_PBMC_paired.log"
    shell:
        "Rscript src/rev_prepare_scenario.R rna_rds={input.rna} atac_rds={input.atac} "
        "outdir={RO}/scenarios/PBMC_paired label_map={input.lmap} "
        "extra_guides=seurat_clusters n_hvg={config[n_hvg]} > {log} 2>&1"

rule rev_cells_pbmc_variant:
    input:
        RO + "/scenarios/PBMC_paired/rna_meta.csv",
    output:
        rna=RO + "/cells/PBMC_{variant}_rna.txt",
        atac=RO + "/cells/PBMC_{variant}_atac.txt",
    wildcard_constraints: variant="|".join(PBMC_VARIANTS) or "NONE"
    params:
        mode=lambda wc: PBMC_VARIANTS[wc.variant]["mode"],
        value=lambda wc: PBMC_VARIANTS[wc.variant]["value"],
    shell:
        "python3 src/rev_make_cells.py {RO}/scenarios/PBMC_paired {G_PBMC} {params.mode} "
        "{params.value} {RSEED} {output.rna} {output.atac}"

rule rev_scenario_pbmc_variant:
    input:
        rna=ancient("output/PBMC/preprocess/rna_combined.rds"),
        atac=ancient("output/PBMC/preprocess/atac_processed.rds"),
        lmap="config/revision_label_map_PBMC.tsv",
        c1=RO + "/cells/PBMC_{variant}_rna.txt",
        c2=RO + "/cells/PBMC_{variant}_atac.txt",
    output:
        expand(RO + "/scenarios/PBMC_{{variant}}/{f}", f=["X1.rds", "X2.rds", "rna_meta.csv", "atac_meta.csv"]),
    wildcard_constraints: variant="|".join(PBMC_VARIANTS) or "NONE"
    log: RO + "/logs/scenario_PBMC_{variant}.log"
    shell:
        "Rscript src/rev_prepare_scenario.R rna_rds={input.rna} atac_rds={input.atac} "
        "rna_cells={input.c1} atac_cells={input.c2} save_gam=0 "
        "outdir={RO}/scenarios/PBMC_{wildcards.variant} label_map={input.lmap} "
        "extra_guides=seurat_clusters n_hvg={config[n_hvg]} > {log} 2>&1"

# ----------------------------------------------------------------------------
# Scenarios: BMMC multiome (GSE194122; 10 donors, 4 sites, 13 batches; the 11 batches used cover 8 donors)
# ----------------------------------------------------------------------------
rule rev_bmmc_extract:
    input:
        h5ad=ancient(REV["bmmc"]["h5ad"]),
    output:
        d=temp(directory(RO + "/BMMC/raw/{batch}")),
    params: n=REV["bmmc"]["n_per_set"]
    resources: h5ad=1
    log: RO + "/logs/bmmc_extract_{batch}.log"
    shell:
        "{VPY} -W ignore src/rev_extract_bmmc.py {input.h5ad} {wildcards.batch} {params.n} {RSEED} {output.d} > {log} 2>&1"

rule rev_bmmc_build:
    input:
        d=RO + "/BMMC/raw/{batch}",
    output:
        rna=RO + "/BMMC/preprocess/{batch}_rna.rds",
        atac=RO + "/BMMC/preprocess/{batch}_atac.rds",
        cells=expand(RO + "/BMMC/cells/{{batch}}_{s}.txt", s=["S1_R", "S1_A", "S2_A"]),
    log: RO + "/logs/bmmc_build_{batch}.log"
    shell:
        "Rscript src/rev_build_bmmc_seurat.R {input.d} {output.rna} {output.atac} "
        "{RO}/BMMC/cells/{wildcards.batch} > {log} 2>&1"

rule rev_scenario_bmmc:
    input:
        rna=lambda wc: f"{RO}/BMMC/preprocess/{BMMC_SC['BMMC_' + wc.name][0]}_rna.rds",
        atac=lambda wc: f"{RO}/BMMC/preprocess/{BMMC_SC['BMMC_' + wc.name][1]}_atac.rds",
        c1=lambda wc: f"{RO}/BMMC/cells/{BMMC_SC['BMMC_' + wc.name][0]}_S1_R.txt",
        c2=lambda wc: "{}/BMMC/cells/{}_{}_A.txt".format(RO, *BMMC_SC['BMMC_' + wc.name][1:3]),
        lmap="config/revision_label_map_BMMC.tsv",
    output:
        expand(RO + "/scenarios/BMMC_{{name}}/{f}",
               f=["X1.rds", "X2.rds", "G2.rds", "rna_meta.csv", "atac_meta.csv", "rna.rds", "atac.rds"]),
    wildcard_constraints: name="|".join(s[5:] for s in BMMC_SC)
    log: RO + "/logs/scenario_BMMC_{name}.log"
    shell:
        "Rscript src/rev_prepare_scenario.R rna_rds={input.rna} atac_rds={input.atac} "
        "rna_cells={input.c1} atac_cells={input.c2} save_seurat=1 "
        "outdir={RO}/scenarios/BMMC_{wildcards.name} label_map={input.lmap} "
        "n_hvg={config[n_hvg]} > {log} 2>&1"

# ----------------------------------------------------------------------------
# Methods
# ----------------------------------------------------------------------------
rule rev_linear:
    input:
        x1=RO + "/scenarios/{scenario}/X1.rds",
        meta=RO + "/scenarios/{scenario}/atac_meta.csv",
    output:
        z1=RO + "/runs/{scenario}/{guide}/{method}/Z1.csv",
        z2=RO + "/runs/{scenario}/{guide}/{method}/Z2.csv",
        info=RO + "/runs/{scenario}/{guide}/{method}/info.json",
    wildcard_constraints:      # gcca stays matchable only so that the archived runs remain reproducible on explicit request
        method="gpls|gpls_classmean|gpls_classsqrt|gpls_gam|centroid|pca|pca_procrustes|gcca|aggpca|aggpca_ls|aggpca_z|aggpca_ls_z|gpls_raw"
    benchmark: RO + "/benchmark/{scenario}__{guide}__{method}.tsv"
    threads: 2
    log: RO + "/logs/run_{scenario}__{guide}__{method}.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/rev_linear_methods.R {RO}/scenarios/{wildcards.scenario} {wildcards.guide} "
        "{wildcards.method} {RO}/runs/{wildcards.scenario}/{wildcards.guide}/{wildcards.method} "
        "{RSEED} {REV[npc]} > {log} 2>&1"

rule rev_gpls_rank:
    input:
        RO + "/runs/{scenario}/{guide}/gpls/info.json",
        RO + "/runs/{scenario}/{guide}/gpls/Z1.csv",
    output:
        z1=RO + "/runs/{scenario}/{guide}/gpls_rank/Z1.csv",
        z2=RO + "/runs/{scenario}/{guide}/gpls_rank/Z2.csv",
        info=RO + "/runs/{scenario}/{guide}/gpls_rank/info.json",
    shell:
        "python3 src/rev_truncate_rank.py {RO}/runs/{wildcards.scenario}/{wildcards.guide}/gpls "
        "{RO}/runs/{wildcards.scenario}/{wildcards.guide}/gpls_rank"

def _pamona_pca(wc):   # PCA inputs do not depend on the guide; reuse the main-guide run
    g = G_PBMC if wc.scenario.startswith("PBMC") else G_BMMC
    return f"{RO}/runs/{wc.scenario}/{g}/pca/Z1.csv"

rule rev_pamona:
    input:
        pca=_pamona_pca,
    output:
        z1=RO + "/runs/{scenario}/{guide}/{method}/Z1.csv",
        z2=RO + "/runs/{scenario}/{guide}/{method}/Z2.csv",
        info=RO + "/runs/{scenario}/{guide}/{method}/info.json",
        cells=RO + "/runs/{scenario}/{guide}/{method}/cells.csv",
    wildcard_constraints: method="pamona|pamona_noprior"
    params:
        g=lambda wc: wc.guide if wc.method == "pamona" else "none",
        pca=lambda wc, input: os.path.dirname(input.pca),
    benchmark: RO + "/benchmark/{scenario}__{guide}__{method}.tsv"
    threads: 4
    resources: pamona=1
    log: RO + "/logs/run_{scenario}__{guide}__{method}.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} MKL_NUM_THREADS={threads} "
        "{VPY} -W ignore src/rev_pamona.py {RO}/scenarios/{wildcards.scenario} {params.g} {params.pca} "
        "{RO}/runs/{wildcards.scenario}/{wildcards.guide}/{wildcards.method} "
        "{RSEED} {REV[pamona][gamma]} {REV[pamona][max_cells]} > {log} 2>&1"

# --- existing GAM-based baselines (scripts unchanged) on BMMC scenarios -------
rule rev_baseline_seurat:
    input: rna=RO + "/scenarios/{scenario}/rna.rds", atac=RO + "/scenarios/{scenario}/atac.rds"
    output:
        labels=RO + "/runs/{scenario}/{guide}/seurat/predicted_labels.csv",
        emb=RO + "/runs/{scenario}/{guide}/seurat/embeddings.csv",
    wildcard_constraints: scenario="BMMC_[A-Za-z0-9_]+"
    benchmark: RO + "/benchmark/{scenario}__{guide}__seurat.tsv"
    threads: 2
    log: RO + "/logs/run_{scenario}__{guide}__seurat.log"
    shell: "Rscript src/run_seurat_transfer.R {input.rna} {input.atac} {output.labels} {RSEED} {output.emb} > {log} 2>&1"

rule rev_baseline_harmony:
    input: rna=RO + "/scenarios/{scenario}/rna.rds", atac=RO + "/scenarios/{scenario}/atac.rds"
    output:
        labels=RO + "/runs/{scenario}/{guide}/harmony/predicted_labels.csv",
        emb=RO + "/runs/{scenario}/{guide}/harmony/embeddings.csv",
    wildcard_constraints: scenario="BMMC_[A-Za-z0-9_]+"
    benchmark: RO + "/benchmark/{scenario}__{guide}__harmony.tsv"
    threads: 2
    log: RO + "/logs/run_{scenario}__{guide}__harmony.log"
    shell: "Rscript src/run_harmony_knn.R {input.rna} {input.atac} {output.labels} {RSEED} {REV[k]} {output.emb} > {log} 2>&1"

rule rev_baseline_scanorama:
    input: rna=RO + "/scenarios/{scenario}/rna.rds", atac=RO + "/scenarios/{scenario}/atac.rds"
    output:
        labels=RO + "/runs/{scenario}/{guide}/scanorama/predicted_labels.csv",
        emb=RO + "/runs/{scenario}/{guide}/scanorama/embeddings.csv",
    wildcard_constraints: scenario="BMMC_[A-Za-z0-9_]+"
    benchmark: RO + "/benchmark/{scenario}__{guide}__scanorama.tsv"
    threads: 2
    resources: scanorama=1
    log: RO + "/logs/run_{scenario}__{guide}__scanorama.log"
    shell: "python3 src/run_scanorama.py {input.rna} {input.atac} {output.labels} {RSEED} {REV[k]} {output.emb} > {log} 2>&1"

# --- PBMC: reuse the main-analysis baseline outputs as they are (read-only) ---
rule rev_baseline_pbmc_link:
    input:
        labels=ancient("output/PBMC/comparison/{method}/predicted_labels.csv"),
        emb=ancient("output/PBMC/comparison/{method}/embeddings.csv"),
        bench=ancient("output/PBMC/benchmark/{method}.tsv"),
    output:
        labels=RO + "/runs/PBMC_paired/{guide}/{method}/predicted_labels.csv",
        emb=RO + "/runs/PBMC_paired/{guide}/{method}/embeddings.csv",
        bench=RO + "/benchmark/PBMC_paired__{guide}__{method}.tsv",
    wildcard_constraints: method="seurat|harmony|scanorama"
    shell: "cp {input.labels} {output.labels}; cp {input.emb} {output.emb}; cp {input.bench} {output.bench}"

# ----------------------------------------------------------------------------
# Evaluation
# ----------------------------------------------------------------------------
rule rev_eval_embedding:
    input:
        z1=RO + "/runs/{scenario}/{guide}/{method}/Z1.csv",
        info=RO + "/runs/{scenario}/{guide}/{method}/info.json",
        meta=RO + "/scenarios/{scenario}/rna_meta.csv",
    output: RO + "/runs/{scenario}/{guide}/{method}/metrics.csv"
    wildcard_constraints:
        method="gpls|gpls_rank|gpls_classmean|gpls_classsqrt|gpls_gam|centroid|pca|pca_procrustes|gcca|aggpca|aggpca_ls|aggpca_z|aggpca_ls_z|gpls_raw|pamona|pamona_noprior"
    params:
        d=lambda wc: f"{RO}/runs/{wc.scenario}/{wc.guide}/{wc.method}",
        cells=lambda wc: f"--cells {RO}/runs/{wc.scenario}/{wc.guide}/{wc.method}/cells.csv" if wc.method.startswith("pamona") else "",
        bench=lambda wc: "{}/benchmark/{}__{}__{}.tsv".format(RO, wc.scenario, wc.guide, "gpls" if wc.method == "gpls_rank" else wc.method),
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method {wildcards.method} --z1 {params.d}/Z1.csv --z2 {params.d}/Z2.csv {params.cells} "
        "--info {input.info} --benchmark {params.bench} --k {REV[k]} --seed {RSEED} --dims-sweep --out {output}"

rule rev_eval_baseline:
    input:
        labels=RO + "/runs/{scenario}/{guide}/{method}/predicted_labels.csv",
        emb=RO + "/runs/{scenario}/{guide}/{method}/embeddings.csv",
        meta=RO + "/scenarios/{scenario}/rna_meta.csv",
    output: RO + "/runs/{scenario}/{guide}/{method}/metrics.csv"
    wildcard_constraints: method="seurat|harmony|scanorama"
    params: bench=lambda wc: f"{RO}/benchmark/{wc.scenario}__{wc.guide}__{wc.method}.tsv"
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method {wildcards.method} --pred-labels {input.labels} --joint-emb {input.emb} "
        "--benchmark {params.bench} --k {REV[k]} --seed {RSEED} --out {output}"

rule rev_eval_majority:
    input: meta=RO + "/scenarios/{scenario}/rna_meta.csv"
    output: RO + "/runs/{scenario}/{guide}/meta_majority/metrics.csv"
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method meta_majority --majority --seed {RSEED} --out {output}"

# every method re-scored on the cell subset Pamona was run on (PBMC only)
rule rev_eval_on_pamona_cells:
    input:
        base=RO + "/runs/{scenario}/{guide}/{method}/metrics.csv",
        cells=RO + "/runs/{scenario}/{guide}/pamona/cells.csv",
    output: RO + "/runs/{scenario}/{guide}/{method}@pamonacells/metrics.csv"
    params:
        d=lambda wc: f"{RO}/runs/{wc.scenario}/{wc.guide}/{wc.method}",
        mode=lambda wc: ("--majority" if wc.method == "meta_majority" else
                         "--joint-emb {d}/embeddings.csv" if wc.method in BASELINE else
                         "--z1 {d}/Z1.csv --z2 {d}/Z2.csv").format(d=f"{RO}/runs/{wc.scenario}/{wc.guide}/{wc.method}"),
    shell:
        "python3 src/rev_evaluate.py --scenario-dir {RO}/scenarios/{wildcards.scenario} --guide {wildcards.guide} "
        "--method {wildcards.method}@pamonacells {params.mode} --cells {input.cells} "
        "--k {REV[k]} --seed {RSEED} --out {output}"

rule rev_rank:
    input:
        x1=RO + "/scenarios/{scenario}/X1.rds",
    output: RO + "/rank/{scenario}__{guide}.csv"
    threads: 2
    log: RO + "/logs/rank_{scenario}__{guide}.log"
    shell:
        "OMP_NUM_THREADS={threads} OPENBLAS_NUM_THREADS={threads} "
        "Rscript src/rev_rank_analysis.R {RO}/scenarios/{wildcards.scenario} {wildcards.guide} {output} {RSEED} > {log} 2>&1"

# ----------------------------------------------------------------------------
# Summary tables + figures (version-controlled)
# ----------------------------------------------------------------------------
rule rev_summary:
    input:
        metrics=REV_METRICS,
        ranks=REV_RANKS,
    output:
        "report/revision/tables/all_metrics.csv",
        "report/revision/tables/rank_spectrum.csv",
        "report/revision/tables/scenarios.csv",
    params:
        classes=";".join(f"{s}={v[3]}:{v[0]}:{v[1]}" for s, v in BMMC_SC.items()),
    shell:
        "python3 src/rev_summarize.py --root {RO} --out report/revision "
        "--pbmc-guide {G_PBMC} --bmmc-guide {G_BMMC} --seed {RSEED} --bmmc-classes '{params.classes}'"

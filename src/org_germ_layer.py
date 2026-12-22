#!/usr/bin/env python3
# =============================================================================
# Organogenesis: RNA cell type -> germ layer, from one fixed table
# (config/organogenesis_celltype_germ_layer.tsv), and germ-layer scoring.
# Everything is matched as strings. A duplicated key, two keys that collide
# after normalisation, an assignment outside the label system, a predicted
# label that is not in the table and a missing value are all different
# conditions and are reported separately; none is silently dropped.
# =============================================================================
import hashlib, json, re
import numpy as np, pandas as pd

TABLE = "config/organogenesis_celltype_germ_layer.tsv"
VERSION_FILE = "config/organogenesis_celltype_germ_layer.version.json"
# The mapping used BEFORE the table was fixed (dictionary formerly typed into src/merge_rna.R), archived by cell type.
# The earlier scoring is defined by this file, never by the germ_layer column of a metadata file: that column holds
# the old dictionary in files preprocessed before 2026-12-22 and the fixed table in files preprocessed afterwards.
OLD_MAP_FILE = "report/final_v131/tables/figS6_old_mapping/figS6_celltype_to_germ_layer_map.csv"
CLASSES = ["Endoderm", "ExE embryo", "Mesoderm", "Neuroectoderm", "Surface ectoderm"]   # label system of the ATAC annotation
UNKNOWN = "Unknown"

def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()

def norm(s):
    """Normalisation used only to DETECT near-duplicate keys (never to match)."""
    return re.sub(r"[^a-z0-9]+", " ", str(s).casefold()).strip()

def validate_table(df):
    for c in ("celltype", "germ_layer", "status"):
        if c not in df.columns: raise ValueError(f"mapping table: column '{c}' missing")
    k = df["celltype"]
    if k.isna().any() or (k.astype(str).str.strip() == "").any(): raise ValueError("mapping table: empty key")
    if (k != k.astype(str).str.strip()).any(): raise ValueError("mapping table: key with leading/trailing blanks")
    dup = k[k.duplicated(keep=False)]
    if len(dup):
        g = df[df.celltype.isin(dup)].groupby("celltype").germ_layer.nunique()
        kind = "with different assignments" if (g > 1).any() else "(same assignment)"
        raise ValueError(f"mapping table: duplicated key {kind}: {sorted(set(dup))}")
    n = k.map(norm); col = n[n.duplicated(keep=False)]
    if len(col): raise ValueError(f"mapping table: keys collide after normalisation: {sorted(k[n.isin(col)])}")
    bad = sorted(set(df.germ_layer) - set(CLASSES) - {UNKNOWN})
    if bad: raise ValueError(f"mapping table: assignment outside the label system: {bad}")
    st = set(df.status) - {"confirmed", "unresolved"}
    if st: raise ValueError(f"mapping table: unknown status {sorted(st)}")
    if ((df.status == "unresolved") != (df.germ_layer == UNKNOWN)).any():
        raise ValueError("mapping table: 'unresolved' must be Unknown and 'confirmed' must be a germ layer")

def load_map(path=TABLE, pinned=True):
    """Return (dict celltype -> germ layer, table). With pinned=True the file must have the recorded hash."""
    if pinned:
        v = json.load(open(VERSION_FILE))
        if sha256(path) != v["sha256"]: raise ValueError(f"{path}: sha256 differs from the pinned version {v['version']}")
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    validate_table(df)
    return dict(zip(df.celltype, df.germ_layer)), df

def apply_map(labels, mapping):
    """labels -> germ layer. Missing values and labels absent from the table raise; a listed type
    without a germ layer gives 'Unknown' (it stays in every denominator)."""
    s = pd.Series(labels, dtype=object).reset_index(drop=True)
    if s.isna().any(): raise ValueError(f"{int(s.isna().sum())} missing labels")
    s = s.astype(str)
    unk = sorted(set(s) - set(mapping))
    if unk: raise KeyError(f"labels not in the mapping table (exact match): {unk[:5]}{' ...' if len(unk) > 5 else ''}")
    return s.map(mapping)

def join_by_id(ids_pred, values, ids_truth):
    """Align 'values' (given in the order of ids_pred) to ids_truth. Duplicated, missing or extra IDs raise."""
    a = pd.Series(list(ids_pred), dtype=object); b = pd.Series(list(ids_truth), dtype=object)
    if a.isna().any() or b.isna().any(): raise ValueError("missing cell ID")
    if a.duplicated().any() or b.duplicated().any(): raise ValueError("duplicated cell ID")
    if len(a) != len(b) or set(a) != set(b): raise ValueError(f"cell ID sets differ ({len(set(a) - set(b))} only in predictions, {len(set(b) - set(a))} only in truth)")
    return pd.Series(list(values), index=a).reindex(b).reset_index(drop=True)

def score(pred_gl, truth, classes=CLASSES):
    """All cells stay in the denominator; a prediction of 'Unknown' is an error.
    Returns summary dict, confusion (rows = truth, columns = classes + Unknown), per-class table."""
    p = pd.Series(list(pred_gl), dtype=object); t = pd.Series(list(truth), dtype=object)
    if len(p) != len(t): raise ValueError("length mismatch")
    if t.isna().any(): raise ValueError(f"{int(t.isna().sum())} cells without a reference germ layer: report them, do not drop them")
    if p.isna().any(): raise ValueError("missing predicted germ layer")
    if set(t) - set(classes): raise ValueError(f"reference labels outside the label system: {sorted(set(t) - set(classes))}")
    if set(p) - set(classes) - {UNKNOWN}: raise ValueError(f"predicted labels outside the label system: {sorted(set(p) - set(classes) - {UNKNOWN})}")
    cols = list(classes) + [UNKNOWN]
    cm = pd.crosstab(pd.Categorical(t, categories=classes), pd.Categorical(p, categories=cols), dropna=False)
    cm.index.name, cm.columns.name = "true", "predicted"
    n = int(cm.values.sum()); diag = int(sum(cm.loc[c, c] for c in classes)); per = []
    for c in classes:
        tp = int(cm.loc[c, c]); fp = int(cm[c].sum()) - tp; fn = int(cm.loc[c].sum()) - tp
        pr = tp / (tp + fp) if tp + fp else 0.0; rc = tp / (tp + fn) if tp + fn else 0.0
        per.append(dict(germ_layer=c, n_true=tp + fn, n_predicted=tp + fp, tp=tp, precision=pr, recall=rc, f1=2 * pr * rc / (pr + rc) if pr + rc else 0.0))
    n_unk = int(cm[UNKNOWN].sum())
    return (dict(n_correct=diag, denominator=n, accuracy=diag / n, n_predicted_unknown=n_unk, mapped_prediction_rate=(n - n_unk) / n,
                 n_mapped_predictions=n - n_unk, accuracy_among_mapped_predictions=diag / (n - n_unk) if n > n_unk else float("nan")), cm, pd.DataFrame(per))

def validate_keys(keys, values, what="mapping"):
    """Keys: no blanks, no duplicates (reported with / without different assignments), no collisions after normalisation;
    values inside the label system or 'Unknown'."""
    k = pd.Series(list(keys), dtype=object); v = pd.Series(list(values), dtype=object)
    if k.isna().any() or (k.astype(str).str.strip() == "").any(): raise ValueError(f"{what}: empty key")
    dup = sorted(set(k[k.duplicated(keep=False)]))
    if dup:
        diff = any(v[k == d].nunique() > 1 for d in dup)
        raise ValueError(f"{what}: duplicated key {'with different assignments' if diff else '(same assignment)'}: {dup}")
    n = k.map(norm)
    if n.duplicated().any(): raise ValueError(f"{what}: keys collide after normalisation: {sorted(k[n.isin(n[n.duplicated()])])}")
    bad = sorted(set(v) - set(CLASSES) - {UNKNOWN})
    if bad: raise ValueError(f"{what}: assignment outside the label system: {bad}")

def load_old_map(path=OLD_MAP_FILE):
    """Archived earlier mapping, celltype -> germ layer ('Unknown' where the old dictionary had no entry)."""
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    if list(df.columns) != ["celltype", "germ_layer"]: raise ValueError(f"{path}: expected the columns celltype, germ_layer")
    validate_keys(df.celltype, df.germ_layer, "earlier mapping")
    return dict(zip(df.celltype, df.germ_layer))

def maps_for(rna_celltypes, old_map, new_map):
    """Check both mappings against the cell types present in the RNA metadata and return them restricted to those keys.
    Only the cell-type column of the metadata is used; a germ_layer column, if any, plays no role.
    A cell type missing from either mapping is an error (it could otherwise be dropped silently)."""
    ct = pd.Series(list(rna_celltypes), dtype=object)
    if ct.isna().any() or (ct.astype(str).str.strip() == "").any(): raise ValueError("RNA metadata: missing cell type")
    present = sorted(set(ct.astype(str)))
    for name, mp in (("earlier mapping", old_map), ("fixed table", new_map)):
        miss = [c for c in present if c not in mp]
        if miss: raise KeyError(f"{name}: no entry for RNA cell type(s) {miss[:5]}{' ...' if len(miss) > 5 else ''}")
    return {c: old_map[c] for c in present}, {c: new_map[c] for c in present}

def score_old_new(pred_celltype, truth, rna_celltypes, old_map, new_map):
    """The pair (earlier scoring, current scoring) of one set of predicted cell types."""
    om, nm = maps_for(rna_celltypes, old_map, new_map)
    return score(apply_map(pred_celltype, om), truth), score(apply_map(pred_celltype, nm), truth)

def mapping_counts(rna_celltypes, mp):
    """Number of RNA cell types / cells with a germ layer under a mapping."""
    ct = pd.Series(list(rna_celltypes), dtype=object).astype(str); gl = apply_map(ct, mp)
    return dict(celltypes=int(ct.nunique()), cells=int(len(ct)), celltypes_mapped=int(ct[gl != UNKNOWN].nunique()), cells_mapped=int((gl != UNKNOWN).sum()),
                celltypes_unknown=int(ct[gl == UNKNOWN].nunique()), cells_unknown=int((gl == UNKNOWN).sum()))

def stage_majority(rna_stage, rna_celltype, atac_stage, truth, new_map):
    """Guide-only reference for the stage guide, at the level of germ layers: within each stage, the most frequent germ
    layer of the RNA cells (each cell converted with the fixed table first; 'Unknown' cells are counted and can win) is
    assigned to every ATAC cell of that stage. The ATAC reference labels are used for scoring only.
    This is NOT 'most frequent cell type per stage, converted afterwards', and not 'largest class of the reference'.
    A tie within a stage is an error (no silent choice). Returns (per-stage table, summary dict, predictions)."""
    r = pd.DataFrame(dict(stage=list(rna_stage), gl=list(apply_map(rna_celltype, new_map)))); a = pd.Series(list(atac_stage), dtype=object)
    if r.stage.isna().any() or a.isna().any(): raise ValueError("missing stage")
    if set(a) - set(r.stage): raise ValueError(f"ATAC stage(s) without RNA cells: {sorted(set(a) - set(r.stage))}")
    rows, lab = [], {}
    for st, g in r.groupby("stage"):
        c = g.gl.value_counts().sort_index(); top = c[c == c.max()]
        if len(top) > 1: raise ValueError(f"stage {st}: tie between {list(top.index)}")
        lab[st] = top.index[0]
        rows.append(dict(stage=st, n_rna=int(len(g)), majority_germ_layer=top.index[0], n_rna_majority=int(top.iloc[0]), **{f"n_rna_{k}": int(c.get(k, 0)) for k in CLASSES + [UNKNOWN]}))
    pred = a.map(lab); t = pd.Series(list(truth), dtype=object); tab = pd.DataFrame(rows)
    tab["n_atac"] = [int((a == s_).sum()) for s_ in tab.stage]; tab["n_atac_correct"] = [int(((a == s_) & (pred == t)).sum()) for s_ in tab.stage]
    summ, _, _ = score(pred, t)
    return tab, summ, pred

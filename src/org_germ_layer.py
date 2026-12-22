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

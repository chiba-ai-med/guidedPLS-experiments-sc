#!/usr/bin/env python3
# =============================================================================
# Builds config/organogenesis_celltype_germ_layer.tsv (RNA cell type -> germ layer).
# Source of the assignment: the group table of the authors of the RNA atlas
#   Qiu et al. 2022, Nat Genet 54:328-341, code repository github.com/ChengxiangQiu/tome_code,
#   help_code/mouse_celltype_group.txt (commit a41bed3, 2021-10-16); codes defined in
#   help_code/create_map.py: "1: neuroectoderm; 2: surface ectoderm; 3: endoderm; 4: mesoderm;
#   5: exe germ layer; 0: other" (the node colours of the trajectory graph of that paper).
# The table is fixed BEFORE any re-scoring and does not use predictions, prediction accuracies or
# per-cell ATAC labels. The cell-type -> germ-layer nomenclature of the ATAC metadata file is read
# for one purpose only: a type whose assignment there contradicts the RNA authors' table is left
# unresolved (the two label systems cannot be aligned for it).
# Usage: org_build_germ_layer_table.py <downloaded mouse_celltype_group.txt> [output.tsv]
#   (the source file is not redistributed here; its sha256 is checked)
# =============================================================================
import sys, json, datetime, pandas as pd
sys.path.insert(0, "src"); import org_germ_layer as og
SRC_SHA = "79b129eb06365f00ddaeb0de2a0c86edf6a20f65ccd0c014baeb4eb19f0ed46c"
SRC = ("Qiu et al. 2022 Nat Genet 54:328 (RNA atlas), code repository github.com/ChengxiangQiu/tome_code, "
       "help_code/mouse_celltype_group.txt, commit a41bed3 (2021-10-16); group codes in help_code/create_map.py")
CODE = {"1": "Neuroectoderm", "2": "Surface ectoderm", "3": "Endoderm", "4": "Mesoderm", "5": "ExE embryo", "0": og.UNKNOWN}
CODE_NAME = {"1": "neuroectoderm", "2": "surface ectoderm", "3": "endoderm", "4": "mesoderm", "5": "exe germ layer", "0": "other"}
OLD = "old_dictionary_merge_rna_R.tsv"

src = sys.argv[1]; assert og.sha256(src) == SRC_SHA, "source file differs from the recorded version"
g = pd.read_csv(src, sep="\t", header=None, names=["celltype", "code"], dtype=str, keep_default_na=False)
assert g.celltype.is_unique and set(g.code) <= set(CODE)
g = g.set_index("celltype").code

# cell types of the RNA annotation files at the three stages used (cells kept by the authors' QC), and of the current subsample
raw = []
for f, ds in (("data/Organogenesis/GSE186069_scRNA/GSE186069_cell_annotate.csv.gz", "GSE186069"), ("data/Organogenesis/GSE186068_scRNA/GSE186068_cell_annotate.csv.gz", "GSE186068")):
    d = pd.read_csv(f, usecols=["development_stage", "celltype", "removed_by_low_quality_or_doublets"], dtype=str)
    d = d[(d.removed_by_low_quality_or_doublets == "No") & d.development_stage.isin(["8.5", "9.5", "10.5"])]
    assert not d.celltype.isna().any(); d["dataset"] = ds; raw.append(d)
raw = pd.concat(raw)
ds_of = raw.groupby("celltype").dataset.agg(lambda s: "; ".join(sorted(set(s))))
st_of = raw.groupby("celltype").development_stage.agg(lambda s: "; ".join("E" + x for x in sorted(set(s), key=float)))
rna = pd.read_csv("output/Organogenesis/preprocess/rna_metadata.csv", dtype=str, keep_default_na=False)
n_all = rna.celltype.value_counts(); n_st = pd.crosstab(rna.celltype, rna.Stage)
# earlier mapping: from the archived table (by cell type), not from the germ_layer column of the metadata, which holds the
# earlier dictionary or the fixed table depending on when the preprocessing was run. The current TSV is not read either.
old_col = og.load_old_map(); assert set(old_col) == set(rna.celltype), "archived earlier mapping and RNA cell types differ"
atac = pd.read_csv("data/Organogenesis/CNP0003941_scATAC/mouse.embryo.E8.5.E9.5-E10.5.metadata.upload.txt", sep="\t", dtype=str)
atac_nom = atac.groupby("celltype")["Germ.layer"].agg(lambda s: "|".join(sorted(set(s))))        # nomenclature only (one value per name)
assert not atac_nom.str.contains("|", regex=False).any()

rows = []
for ct in sorted(set(raw.celltype)):
    if ct not in g.index: raise SystemExit(f"cell type without an entry in the source table: {ct}")
    code = g[ct]; gl = CODE[code]; status = "confirmed"; note = ""
    basis = f"RNA atlas authors' group table: code {code} = {CODE_NAME[code]}"
    a = atac_nom.get(ct, "")
    if code == "0":
        status, note = "unresolved", "The RNA atlas authors place it in 'other' (none of the five groups); kept as Unknown."
    elif a and a != gl:
        status, note, gl = "unresolved", (f"Sources disagree: RNA atlas authors' table = {CODE_NAME[code]}; the ATAC metadata lists the same name under {a}. "
                                           "Qiu et al. describe these cells as bridging paraxial mesoderm and spinal cord neuroectoderm (mixed lineage). Kept as Unknown."), og.UNKNOWN
    rows.append(dict(celltype=ct, rna_dataset=ds_of[ct], rna_stages_in_annotation=st_of[ct], rna_cells=int(n_all.get(ct, 0)),
                     rna_cells_E8_5=int(n_st.loc[ct, "E8.5"]) if ct in n_st.index else 0, rna_cells_E9_5=int(n_st.loc[ct, "E9.5"]) if ct in n_st.index else 0,
                     rna_cells_E10_5=int(n_st.loc[ct, "E10.5"]) if ct in n_st.index else 0,
                     old_germ_layer=old_col.get(ct, "(not in the current subsample)"), source_group_code=code, source_group=CODE_NAME[code],
                     germ_layer=gl, status=status, basis=basis, source=SRC, same_name_in_atac_metadata=a if a else "(name not used in the ATAC metadata)", note=note))
t = pd.DataFrame(rows); og.validate_table(t)
OUT = sys.argv[2] if len(sys.argv) > 2 else og.TABLE                 # a second argument writes a copy elsewhere (to compare with the pinned file)
t.to_csv(OUT, sep="\t", index=False, lineterminator="\n")
if OUT != og.TABLE: print("written:", OUT, og.sha256(OUT)); sys.exit(0)
json.dump(dict(version="1", fixed_on="2026-12-22", sha256=og.sha256(og.TABLE), n_celltypes=len(t), n_in_current_rna=int((t.rna_cells > 0).sum()),
               rule="germ layer = group of the RNA atlas authors' table; 'other' and types whose group contradicts the ATAC nomenclature stay Unknown (unresolved)",
               source=SRC, source_sha256=SRC_SHA), open(og.VERSION_FILE, "w"), indent=1)
cur = t[t.rna_cells > 0]
print(len(t), "cell types in the table;", len(cur), "in the current RNA subsample")
print(cur.groupby(["status", "germ_layer"]).rna_cells.agg(["size", "sum"]))
print("changed vs old dictionary (mapped before):"); print(cur[(cur.old_germ_layer != "Unknown") & (cur.old_germ_layer != cur.germ_layer)][["celltype", "rna_cells", "old_germ_layer", "germ_layer", "status"]].to_string(index=False))

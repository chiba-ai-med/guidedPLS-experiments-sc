# =============================================================================
# Organogenesis: RNA cell type -> germ layer from the shared table
# config/organogenesis_celltype_germ_layer.tsv (same file as src/org_germ_layer.py).
# Labels are matched as character strings (never by factor codes), exactly.
# =============================================================================
ORG_GERM_LAYER_TABLE <- "config/organogenesis_celltype_germ_layer.tsv"
ORG_GERM_LAYER_CLASSES <- c("Endoderm", "ExE embryo", "Mesoderm", "Neuroectoderm", "Surface ectoderm")

load_germ_layer_map <- function(path = ORG_GERM_LAYER_TABLE) {
  tab <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE, quote = "", na.strings = character(0), colClasses = "character")
  key <- tab$celltype
  if (is.null(key) || is.null(tab$germ_layer)) stop("mapping table: columns 'celltype' and 'germ_layer' are required")
  if (any(is.na(key) | trimws(key) == "") || any(key != trimws(key))) stop("mapping table: empty key or key with blanks")
  if (anyDuplicated(key)) stop("mapping table: duplicated key: ", paste(unique(key[duplicated(key)]), collapse = ", "))
  nk <- trimws(gsub("[^a-z0-9]+", " ", tolower(key)))
  if (anyDuplicated(nk)) stop("mapping table: keys collide after normalisation: ", paste(key[nk %in% nk[duplicated(nk)]], collapse = ", "))
  bad <- setdiff(tab$germ_layer, c(ORG_GERM_LAYER_CLASSES, "Unknown"))
  if (length(bad)) stop("mapping table: assignment outside the label system: ", paste(bad, collapse = ", "))
  stats::setNames(tab$germ_layer, key)
}

map_germ_layer <- function(celltype, map = load_germ_layer_map()) {
  x <- as.character(celltype)                       # a factor is converted to its labels, not its integer codes
  if (anyNA(x)) stop(sum(is.na(x)), " missing cell-type labels")
  i <- match(x, names(map))                         # exact match only (no partial matching)
  if (anyNA(i)) stop("cell types not in the mapping table: ", paste(head(unique(x[is.na(i)]), 5), collapse = ", "))
  unname(map[i])
}

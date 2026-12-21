# =============================================================================
# 05_mmr_atlas/05h_lowlevel_celltype_markers.R
# Stage: 05 MMR atlas -- low-level cell-type marker genes (pseudobulk)
# -----------------------------------------------------------------------------
# PURPOSE : Top marker genes for each MMR-atlas (Pelka) LOW-LEVEL cell type
#           (cl295v11SubFull). Pseudobulk (Seurat AggregateExpression) per
#           sample x cell type, then limma-voom one-vs-rest: each cell type vs
#           the mean of all others, adjusting for tumour/normal and blocking on
#           donor. Up to 500 significant (FDR < 0.05) positive markers per type.
# INPUTS  : REF_MMR_ATLAS
# OUTPUTS : <out>/Lowlevel_celltype_markers_pseudobulk.csv
# FIGURES : None directly. Cell-type abundance sets (cM10, cTNI02, cE09, cE07; Methods,
#           Atlas-derived signatures) used in Fig 7B, Table S12, Supp Figs S5, S6 and
#           Tables S13, S14.
# =============================================================================
if (!exists("PROJECT_ROOT")) source("config.R")


library(Seurat)
library(tidyverse)
library(qs)
library(limma)
library(edgeR)

source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)

out_dir <- "./Results_paper/analyses/MMR_atlas_lowlevel_markers/"
system(paste0("mkdir -p ", out_dir))

mmr_atlas <- qread(REF_MMR_ATLAS)

# Safe id per low-level cell type (cl295v11SubFull names have spaces/()/+ that
# break makeContrasts); mapped back to the real names for the output.
ct_map <- tibble(cell_type = sort(unique(mmr_atlas$cl295v11SubFull))) %>%
  mutate(id = paste0("ct", row_number()))
mmr_atlas$id          <- as.vector(deframe(ct_map)[mmr_atlas$cl295v11SubFull])
mmr_atlas$Sample_name <- mmr_atlas$PatientTypeID
mmr_atlas$Sample_cell <- paste0(mmr_atlas$Sample_name, "__", mmr_atlas$id)

# Drop sample x cell-type groups with < 15 cells
keep_grp <- mmr_atlas@meta.data %>% count(Sample_cell) %>% filter(n >= 15) %>% pull(Sample_cell)
mmr_atlas <- subset(mmr_atlas, subset = Sample_cell %in% keep_grp)

# Pseudobulk: sum raw counts per sample x cell type
bound_counts <- AggregateExpression(mmr_atlas, assays = "RNA", group.by = "Sample_cell",
                                    slot = "counts")$RNA %>% as.matrix()

# Pseudobulk annotation, aligned to the count columns (parse Sample_name / id)
bulk_anno <- tibble(Sample_cell = colnames(bound_counts)) %>%
  mutate(Sample_name = sub("--.*", "", Sample_cell),
         id          = sub(".*--", "", Sample_cell),
         T_N         = ifelse(grepl("-T", Sample_name), "T", "N")) %>%     # tumour vs normal
  left_join(ct_map, by = "id") %>%
  mutate(id = factor(id), T_N = factor(T_N))
stopifnot(all(bulk_anno$Sample_cell == colnames(bound_counts)))

# DGEList -> filter -> TMM
rnaseq <- DGEList(bound_counts)
design <- model.matrix(~0 + id + T_N, data = bulk_anno)   # adjust for tumour/normal
colnames(design) <- gsub("^id", "", colnames(design))
rownames(design) <- rownames(rnaseq$samples)
keep <- rowSums(cpm(rnaseq) > 1) > (0.05 * ncol(rnaseq))
rnaseq <- rnaseq[keep, , keep.lib.sizes = FALSE]
rnaseq <- calcNormFactors(rnaseq)

# voom + limma
# fit <- voomLmFit(rnaseq, design = design, 
#                  sample.weights = TRUE, plot = TRUE)
v <- voom(rnaseq, design = design, 
                 plot = TRUE)

fit <- lmFit(v, design)

# One-vs-rest contrasts (cell-type coefficients only, not the T_N term)
ids   <- grep("^ct[0-9]+$", colnames(design), value = TRUE)
contr <- setNames(sapply(ids, function(x) {
  others <- setdiff(ids, x)
  paste0(x, " - (", paste(others, collapse = " + "), ")/", length(others))
}), ids)
cont.matrix <- makeContrasts(contrasts = contr, levels = design)
colnames(cont.matrix) <- ids
fit2 <-contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

# Top 500 significant (FDR < 0.05) positive markers per cell type, by log2FC
id2ct <- deframe(ct_map[, c("id", "cell_type")])
top_marks <- map_dfr(ids, function(x) {
  topTable(fit2, coef = x, number = Inf, sort.by = "none") %>%
    rownames_to_column("gene") %>%
    filter(adj.P.Val < 0.05, logFC > 0) %>%
    slice_max(logFC, n = 500, with_ties = FALSE) %>%
    mutate(cell_type = id2ct[x])
}) %>%
  dplyr::select(cell_type, gene, logFC, AveExpr, t, P.Value, adj.P.Val) %>%
  arrange(cell_type, desc(logFC))

write_csv(top_marks, paste0(out_dir, "Lowlevel_celltype_markers_pseudobulk.csv"))
print(top_marks %>% count(cell_type, name = "n_markers"))


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

# =============================================================================
# 04_reference_signatures/04a_generate_fetal_stem_gene_sig.R
# Stage: 04 Reference signatures -- foetal/stem gene sets
# -----------------------------------------------------------------------------
# PURPOSE : Pseudobulk the Gut Cell Atlas by sample/cell type; limma-voom contrasts to define stem (adult stem vs enterocyte) and foetal (2nd-trim enterocyte vs adult) up/down gene sets. Writes the .gmt consumed by downstream GSEA.
# INPUTS  : REF_GUT_ATLAS; ./Intermediate/lognorm_merged_integrated_annotated.qs
# OUTPUTS : Stem_fetal_gene_sigs.gmt ......... legacy set IDs, consumed by 03a/05a/05d/06d/12b/12c/13/14/15
#           Foetal_stem_gene_sets_v2.gmt .... same sets under self-describing IDs
#           Foetal_stem_gene_set_membership.csv ... tidy set/gene table (Table S06)
#           Foetal_stem_gene_set_index.csv ........ one row per set (ID, label, category, n)
# FIGURES : Fig 2A-F (Plots/Figure2A_..Figure2F_*.pdf; Figure2_full.pdf);
#           Table S5 + its GMT (Foetal_stem_gene_set_membership.csv,
#           Stem_fetal_gene_sigs.gmt); Table S6 (Figure2E_gsea_source_data.csv).
#           The Stem/Fetal sets are read by 05d, 05f, 12b, 13a and 14a.
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(Seurat)
library(tidyverse)
library(qs)
library(SeuratDisk)
library(SingleR)
library(celldex)
library(ggrastr)
library(ggrepel)   # volcano_plot() in R/functions.R calls geom_text_repel() unqualified
library(ggridges)
library(RColorBrewer)
library(limma)
library(edgeR)
library(Glimma)
library(sccomp)
library(ComplexHeatmap)
library(cluster)
library(factoextra)
library(Polychrome)
library(GSA)
library(parallel)
library(ActivePathways)
library(GSVA)
library(fgsea)
library(circlize) 
library(cowplot)

# Source custom functions for the pipeline
source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)

# ---------------------------------------------------------
# PAPER THEME AND COLOR SETUP
# ---------------------------------------------------------
# Set ggplot2 themes and establish global color palettes for
# consistent publication styling across all figures.
#
# Legend sizing follows the convention already used in 08c/08d: legend text a
# little under the base size, small keys, tight spacing.
blank_theme <- theme_bw(base_size = 7) +
  theme(panel.grid        = element_blank(),
        strip.background  = element_blank(),
        plot.title        = element_text(size = 7),
        legend.title      = element_text(size = 6),
        legend.text       = element_text(size = 4.5),
        legend.key.size   = unit(2, "mm"),
        legend.key.width  = unit(2, "mm"),
        legend.spacing.y  = unit(0.5, "mm"),
        legend.spacing.x  = unit(0.5, "mm"))

cell_types <- c("Epi", "Plasma", "Fibro", "Peri", "Macro", "Granulo", "TCD4", "SmoothMuscle", "Endo",
                "B", "DC", "ILC", "Schwann", "Mast", "Mono", "TCD8", "NK", "TZBTB16", "Tgd","QC_fail")

colors <- c("#DEA0FD", "green", "#f99379", "yellowgreen","#654522" ,"#dcd300", "#fdbf6f", "#b2df8a" ,"#CC79A7","#cab2d6",
            "#6a3d9a", "#1f78b4", "#85660D", "#2b3d26","#D55E00", "#a6cee3","darkblue","lightpink", "#1C7F93",
            "grey")

gsea_cols <- c("Up" = "#ff7f00", "Down" = "#a6cee3")

slide_names <- c("1", "2", "3", "4", "5", "6", "7", "8", "9")
slide_alias <- data.frame(Slide = c("Tumour_A", "Tumour_B", "Normal_A", 
                                    "Run5850.2186.1", "Run5850.2186.2", "10501A", "120131", "148191A", "3461G"),
                          slide_names = slide_names,
                          slide_names_long = c("Slide 1 (Tumour A)", "Slide 2 (Tumour B)", "Slide 3 (Normal A)", "Slide 4 (5850.2186.1)", 
                                               "Slide 5 (5850.2186.2)", "Slide 6 (10501A)", "Slide 7 (120131)", 
                                               "Slide 8 (148191A)", "Slide 9 (3461G)"))

cell_type_colors <- setNames(colors, cell_types)

Donor_cols <- c("118" = "#875692", "150" = "#f99379", "73" = "magenta",
                "64" = "lightblue",  "170" = "red", "7" = "blue",
                "142" ="black",  "67" = "darkgreen",
                "278" =  "#40E0D0", "NC" = "#708090",
                "130" = "#800000", "280" = "#008080",
                "46" = "#FFA500", "7" = "#4B0082")

Sample_cols <- c("118T" = "#875692", "150T" = "#f99379", 
                 "73T" = "magenta","73N" = "purple",
                 "64T" = "lightblue", "64N" = "cyan1", 
                 "170T" = "red", "7N" = "blue","170N" = "pink",
                 "142N" ="black",  "67T" = "darkgreen",
                 "278N" = "#40E0D0", "NC" = "#708090",
                 "130T" = "#800000", "278T" ="#00FF00", 
                 "280T" = "#008080", "46T" = "#FFA500", 
                 "7T" = "#4B0082")

sample_type_cols <- c("N" = "lightblue", "T" = "orange")

nichecols <- c("Vasculature" = "darkred", 
               "Epithelial mass" = "violet",
               "SMC epithelial rich" = "#875692",
               "Normal like 2" = "darkblue",
               "Macrophage rich" = "#654522",
               "Granulocyte rich" = "#dcd300",
               "Stroma" = "#f99379",
               "Normal like" = "blue",
               "TLS" = "darkgreen",
               "QC_fail" = "grey")

nichecols_underscore <- nichecols
names(nichecols_underscore) <- gsub(" ", "_", names(nichecols_underscore))

quiet <- function(x) {
  sink(tempfile())
  on.exit(sink())
  invisible(force(x))
}

# ---------------------------------------------------------
# DIRECTORY SETUP & DATA LOADING
# ---------------------------------------------------------
# Define output directories and create them if they do not exist
base_dir <- "./Results_paper/analyses/fetal_sig_atlas_publication/"
outdir <- base_dir
pseudobulk_dir <- paste0(base_dir, "Fetal_vs_adult_pseudobulk/")

system(paste0("mkdir -p ", outdir))
system(paste0("mkdir -p ", pseudobulk_dir, c("Plots/", "toptables/", "treat_lfc_1/", "glimma/volcano/")))

# Load pre-computed Seurat object
fetal_gut_atlas <- qread(REF_GUT_ATLAS)

# ---------------------------------------------------------
# QC AND FILTERING
# ---------------------------------------------------------
# Isolate epithelial cells and calculate mitochondrial/ribosomal metrics
epi <- fetal_gut_atlas[, fetal_gut_atlas$category == "Epithelial"]

epi[["percent.mt"]] <- PercentageFeatureSet(epi, pattern = "^MT-")
epi[["percent.ribo"]] <- PercentageFeatureSet(epi, pattern = "^RPL|^RPS")

# Compute robust z-scores for RNA metrics to identify sample-specific outliers
md <- epi@meta.data %>%
  group_by(sample.name) %>%
  mutate(m = median(nFeature_RNA), s = mad(nFeature_RNA), robzscore_nFeature_RNA = abs((nFeature_RNA - m) / s)) %>%
  mutate(m = median(nCount_RNA), s = mad(nCount_RNA), robzscore_nCount_RNA = abs((nCount_RNA - m) / s)) %>%
  mutate(m = median(percent.mt), s = mad(percent.mt), robzscore_percent.mt = abs((percent.mt - m) / s)) %>%
  mutate(m = median(percent.ribo), s = mad(percent.ribo), robzscore_percent.ribo = abs((percent.ribo - m) / s)) %>%
  ungroup() %>%
  data.frame()

rownames(md) <- md$Barcode
epi@meta.data <- md

# Filter cells passing strict feature depth and z-score boundaries
min_features <- 200 
min_QC_robz <- 2.5

epi <- subset(epi, subset = !is.na(robzscore_nFeature_RNA) & 
                nFeature_RNA > min_features & 
                robzscore_nFeature_RNA < min_QC_robz & 
                robzscore_percent.mt < min_QC_robz & 
                robzscore_nCount_RNA < min_QC_robz)

# ---------------------------------------------------------
# METADATA PREP & NICHE COMPOSITION
# ---------------------------------------------------------
# Standardize metadata naming conventions and drop rare combinations
epi$Manual_toplevel_pred <- epi$Integrated_05
epi <- epi[, epi$Age_group %in% c("Pediatric", "First trim", "Second trim", "Adult")]

to_bulk_anno <- epi@meta.data %>%
  dplyr::select(Barcode, Manual_toplevel_pred, Sample_name = sample.name, 
                Sample_type = Age_group, Region, Sex = Gender) %>%
  mutate(Sample_cell = paste0(Sample_name, "_", Manual_toplevel_pred))

# Filter out groups containing fewer than 10 cells to stabilize pseudobulking
to_drop <- to_bulk_anno %>% group_by(Sample_cell, Sample_type) %>% summarise(count = n(), .groups = "drop")
keep <- to_drop %>% filter(count >= 10, !grepl("_NA", Sample_type))
to_bulk_anno <- to_bulk_anno %>% filter(Sample_cell %in% keep$Sample_cell)

# Calculate composition proportions for barplot
cell_type_counts <- to_bulk_anno %>%
  group_by(Sample_name, Sample_type, Manual_toplevel_pred) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Sample_name) %>%
  mutate(total = sum(count), Pct = count/total*100) %>%
  arrange(-Pct) %>%
  dplyr::rename(Count = count, Total_cells_per_sample = total, Percent_total_cells = Pct)

qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))

plt_comp <- ggplot(data = cell_type_counts, aes(x = Sample_name, y = Percent_total_cells, fill = Manual_toplevel_pred)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Sample_type, scales = "free_x") +
  labs(x = "Sample", y = "Percent of total", fill = "Niche") +
  blank_theme +
  scale_fill_manual(values = col_vector) +
  guides(fill = guide_legend(ncol = 2)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

# Faceted plot requires full width (180mm) to avoid crowding
ggsave(filename = paste0(pseudobulk_dir, "Plots/Per_sample_cell_type_composition.pdf"), 
       plot = plt_comp, width = 180, height = 120, units = "mm")

# ---------------------------------------------------------
# PSEUDOBULK AGGREGATION
# ---------------------------------------------------------
# Sum counts across barcodes within identical sample/cell-type pairs
epi$type <- as.character(epi$Age_group)
epi$Manual_toplevel_pred <- as.character(epi$Manual_toplevel_pred)
epi$sample.name <- as.character(epi$sample.name)

pb_counts <- epi@assays$RNA@counts

get_pb <- function(i, to_bulk_anno) {
  d_t <- unique(to_bulk_anno$Sample_cell)[i]
  anno_filt <- to_bulk_anno %>% filter(Sample_cell == d_t)
  counts_dt <- pb_counts[, anno_filt$Barcode, drop = FALSE]
  
  summed <- data.frame(rowSums(counts_dt)) %>% dplyr::rename(!!d_t := 1)
  if(i == 1) summed <- summed %>% rownames_to_column("Gene")
  return(summed)
}

pb_list <- mclapply(X = 1:length(unique(to_bulk_anno$Sample_cell)), FUN = get_pb, to_bulk_anno, mc.cores = 15)
bound <- bind_cols(pb_list)

bound_counts <- bound %>% dplyr::select(-Gene) %>% as.matrix()
rownames(bound_counts) <- bound$Gene

condensed_SC_anno <- to_bulk_anno %>% dplyr::select(-Barcode) %>% distinct(Sample_cell, .keep_all = TRUE)

# Format target matrix column names to ensure compatibility with limma/edgeR parsing
bulk_anno <- data.frame(Sample_cell = colnames(bound_counts), check.names = FALSE) %>%
  left_join(condensed_SC_anno, by = "Sample_cell") %>%
  mutate(Sample_type = gsub(" ", "_", Sample_type),
         Manual_toplevel_pred = gsub(" |/", "_", Manual_toplevel_pred),
         Sample_name = as.character(Sample_name)) %>%
  filter(Sample_name != "nan", Region %in% c("LargeInt", "REC")) %>%
  mutate(Region = factor(Region, levels = c("LargeInt", "REC")),
         Sample_type_cell = paste0(Sample_type, "_", Manual_toplevel_pred))

# ---------------------------------------------------------
# EDGER & LIMMA VOOM PIPELINE
# ---------------------------------------------------------
rnaseq <- DGEList(bound_counts[, bulk_anno$Sample_cell])

# Clean special characters from IDs that disrupt model.matrix parsing
rownames(rnaseq) <- gsub("\\+", "_pos_", rownames(rnaseq))
colnames(rnaseq) <- gsub("\\+", "_pos_", colnames(rnaseq))
colnames(rnaseq) <- gsub("\\'|-|\\(|\\)| ", "_", colnames(rnaseq))
bulk_anno$Sample_cell <- gsub("\\+", "_pos_", bulk_anno$Sample_cell)
bulk_anno$Sample_cell <- gsub("\\'|-|\\(|\\)| ", "_", bulk_anno$Sample_cell)

# Define experimental design incorporating sex and region as covariates
design <- model.matrix(~0 + Sample_type_cell + Sex + Region, data = bulk_anno)
colnames(design) <- gsub("Sample_type_cell|\\+", "", colnames(design))
colnames(design) <- gsub("\\'|-|\\(|\\)", "_", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

# Discard lowly expressed genes prior to normalization
keep <- filterByExpr(rnaseq, design = design)
rnaseq <- rnaseq[keep, , keep.lib.sizes=FALSE]
rnaseq <- calcNormFactors(rnaseq)

cpm_raw <- edgeR::cpm(rnaseq, log = TRUE)
fit <- voomLmFit(rnaseq, design, sample.weights = TRUE)

# ---------------------------------------------------------
# CONTRASTS & DIFFERENTIAL EXPRESSION
# ---------------------------------------------------------
# Formulate dynamic contrasts scaling to all adult cell subsets
adult_cell_types <- grep("^Adult_", colnames(design), value = TRUE)

contrast_formulas <- sapply(adult_cell_types, function(target) {
  others <- setdiff(adult_cell_types, target)
  paste0(target, " - (", paste(others, collapse = " + "), ")/", length(others))
})
names(contrast_formulas) <- paste0(adult_cell_types, "_vs_OtherAdults")
cont.matrix.adults <- do.call(makeContrasts, c(as.list(contrast_formulas), list(levels = colnames(design))))

# Compute pan-fetal vs pan-adult comparisons
fetal_cols <- grep("trim", colnames(design), value = TRUE)
adult_cols <- grep("Adult_", colnames(design), value = TRUE)

pan_fetal_formula <- paste0("(", paste(fetal_cols, collapse = " + "), ")/", length(fetal_cols))
pan_adult_formula <- paste0("(", paste(adult_cols, collapse = " + "), ")/", length(adult_cols))

# Define primary focused hypotheses
manual_formulas <- list(
  Stem = "Adult_Stem_cells - Adult_Colonocyte",
  Fetal = "(First_trim_Colonocyte + Second_trim_Colonocyte)/2 - Adult_Colonocyte",
  Trim_2_vs_trim_1 = "Second_trim_Colonocyte - First_trim_Colonocyte",
  Fetal_vs_Adult_Goblet = "Second_trim_Goblet_cell - Adult_Goblet_cell",
  Fetal_vs_Adult_Stem = "(First_trim_Stem_cells + Second_trim_Stem_cells)/2 - Adult_Stem_cells",
  Pan_Fetal_vs_Adult = paste0(pan_fetal_formula, " - ", pan_adult_formula)
)
cont.matrix_orig <- do.call(makeContrasts, c(manual_formulas, list(levels = colnames(design))))
cont.matrix <- cbind(cont.matrix_orig, cont.matrix.adults)

fit.cont <- contrasts.fit(fit, cont.matrix)
fit.cont <- eBayes(fit.cont)
summa.fit <- decideTests(fit.cont)
treat_fit <- treat(fit.cont, lfc = 1)

# Summarize significant testing results for plotting
de_summary <- data.frame(summary(summa.fit), check.names = FALSE) %>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3) %>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))

plot_summary <- de_summary %>%
  filter(`Direction if significant` != "NotSig", `Number of genes` > 10) %>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] * -1)) %>%
  arrange(`Direction if significant`, -`Number of genes`) %>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

plt_de <- ggplot(data = plot_summary, aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`)) +
  geom_bar(stat = "identity") +
  blank_theme

# Simple bar chart is allocated half width (90mm)
ggsave(filename = paste0(pseudobulk_dir, "Plots/DE_Summary_Barplot.pdf"), 
       plot = plt_de, width = 90, height = 100, units = "mm")

# Export all tabular DE summary files to disk
for(contrast in colnames(cont.matrix)) {
  topTable(fit.cont, coef=contrast, sort.by="p", number = Inf) %>%
    rownames_to_column("SYMBOL") %>% write_csv(paste0(pseudobulk_dir, "toptables/", contrast, ".csv"))
  
  topTreat(treat_fit, coef=contrast, sort.by="p", number = Inf) %>%
    rownames_to_column("SYMBOL") %>% write_csv(paste0(pseudobulk_dir, "treat_lfc_1/", contrast, ".csv"))
}

# ---------------------------------------------------------
# COMPILE TOPTABLES & GENERATE GMTS
# ---------------------------------------------------------
# Concatenate files and derive directional signatures for the top 500 significant hits
all_toptables <- list.files(paste0(pseudobulk_dir, "toptables/"), full.names = TRUE)
toptables_compiled <- bind_rows(lapply(all_toptables, function(f) read_csv(f) %>% mutate(contrast = gsub(".csv", "", basename(f)))))
toptables_signif <- toptables_compiled %>% filter(adj.P.Val < 0.05) %>% arrange(adj.P.Val)

# =============================================================================
# FIGURE 2 REBUILD -- SINGLE RE-ENTRY POINT
# =============================================================================
# Rebuilds Figure 2 end to end from here down. Re-run with:
#
#   f <- file.path(CODE_ROOT, "04_reference_signatures/04a_generate_fetal_stem_gene_sig.R")
#   L <- readLines(f)
#   eval(parse(text = L[grep("^# FIGURE 2 REBUILD -- SINGLE RE-ENTRY POINT$", L):length(L)]),
#        envir = .GlobalEnv)
#
# Expects: toptables_signif, manual_formulas, gmt_stem_fetal, pseudobulk_dir,
# blank_theme. Seurat objects are loaded only if missing.
# =============================================================================

# Clear graphics state left over from earlier runs, and close any dangling device.
while (grDevices::dev.cur() > 1) grDevices::dev.off()
ComplexHeatmap::ht_opt(RESET = TRUE)
grDevices::pdf.options(reset = TRUE)

# Top-N cut on the moderated t-statistic among FDR-significant genes, not a
# fold-change threshold.
TOP_N_SET <- 500

gmt_stem_fetal <- list()
for(contrast_name in names(manual_formulas)) {
  up_genes <- toptables_signif %>% filter(contrast == contrast_name, logFC > 0) %>% slice_max(order_by = t, n = TOP_N_SET) %>% pull(SYMBOL)
  if(length(up_genes) > 0) gmt_stem_fetal[[paste0(contrast_name, "_up")]] <- list(id = paste0(contrast_name, "_up"), name = paste0(contrast_name, "_up"), genes = up_genes)

  down_genes <- toptables_signif %>% filter(contrast == contrast_name, logFC < 0) %>% slice_min(order_by = t, n = TOP_N_SET) %>% pull(SYMBOL)
  if(length(down_genes) > 0) gmt_stem_fetal[[paste0(contrast_name, "_down")]] <- list(id = paste0(contrast_name, "_down"), name = paste0(contrast_name, "_down"), genes = down_genes)
}

# Save the GMT file
class(gmt_stem_fetal) <- "GMT"
is.GMT(gmt_stem_fetal)
write.GMT(gmt_stem_fetal, file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt"))

# ---------------------------------------------------------
# GENE-SET NAMING: IDs, READER-FACING LABELS, CATEGORIES
# ---------------------------------------------------------
# Name layers:
#   contrast  -- limma contrast name; drives toptables/<contrast>.csv. Do not rename.
#   legacy_id -- set name in Stem_fetal_gene_sigs.gmt, read by 03a/05a/05d/06d/12b/12c/13/14/15.
#   set_id    -- self-describing id, written to the v2 .gmt and the CSVs.
#   label     -- reader-facing name for figures.
#   category  -- biological axis, used to facet the Figure 2e bar chart.
# Labels use "foetal" to match the manuscript; legacy_id keeps "Fetal" as written
# in the existing .gmt.
set_meta <- data.frame(
  contrast = c("Stem", "Stem",
               "Fetal", "Fetal",
               "Trim_2_vs_trim_1", "Trim_2_vs_trim_1",
               "Fetal_vs_Adult_Goblet", "Fetal_vs_Adult_Goblet",
               "Fetal_vs_Adult_Stem", "Fetal_vs_Adult_Stem",
               "Pan_Fetal_vs_Adult", "Pan_Fetal_vs_Adult"),
  direction = rep(c("up", "down"), 6),
  legacy_id = c("Stem_up", "Stem_down",
                "Fetal_up", "Fetal_down",
                "Trim_2_vs_trim_1_up", "Trim_2_vs_trim_1_down",
                "Fetal_vs_Adult_Goblet_up", "Fetal_vs_Adult_Goblet_down",
                "Fetal_vs_Adult_Stem_up", "Fetal_vs_Adult_Stem_down",
                "Pan_Fetal_vs_Adult_up", "Pan_Fetal_vs_Adult_down"),
  set_id = c("GCA_ISC_vs_enterocyte_up",          "GCA_ISC_vs_enterocyte_dn",
             "GCA_foetal_vs_adult_enterocyte_up", "GCA_foetal_vs_adult_enterocyte_dn",
             "GCA_trim2_vs_trim1_enterocyte_up",  "GCA_trim2_vs_trim1_enterocyte_dn",
             "GCA_foetal_vs_adult_goblet_up",     "GCA_foetal_vs_adult_goblet_dn",
             "GCA_foetal_vs_adult_ISC_up",        "GCA_foetal_vs_adult_ISC_dn",
             "GCA_foetal_vs_adult_allcell_up",    "GCA_foetal_vs_adult_allcell_dn"),
  # The four reported sets are named after their contrast (higher group first),
  # so the up and down halves of one contrast read as two sides of it.
  label = c("Adult stem vs adult enterocyte",        "Adult enterocyte vs adult stem",
            "Foetal enterocyte vs adult enterocyte", "Adult enterocyte vs foetal enterocyte",
            "2nd vs 1st trimester enterocyte",       "1st vs 2nd trimester enterocyte",
            "Foetal goblet",                         "Adult goblet",
            "Foetal intestinal stem cell",           "Adult ISC (vs foetal)",
            "Foetal, all lineages",                  "Adult, all lineages"),
  # The down half of each contrast gets its own axis: Stem_down is enterocyte
  # differentiation, Fetal_down is adult maturation.
  category = c("CBC / LGR5 stem",     "Differentiation",
               "Foetal / oncofoetal", "Maturation",
               rep("Foetal / oncofoetal", 8)),
  # The four the manuscript reports. The other eight go to Table S06 only.
  in_figure2 = c(TRUE, TRUE, TRUE, TRUE, rep(FALSE, 8)),
  stringsAsFactors = FALSE
)

# The limma contrast each set comes from. Exported with the .gmt and .csv so a
# reader can see which contrast produced which set.
set_meta$contrast_formula <- unlist(manual_formulas)[set_meta$contrast]

# Category colours, matched to the stem_pal used in 12b and 14 so the three
# stemness axes keep one scheme across Figure 2, TCGA survival and GSE50760.
stem_cat_palette <- c("Foetal / oncofoetal"    = "#e08214",
                      "Revival / regenerative" = "#8073ac",
                      "CBC / LGR5 stem"        = "grey45")

# legacy_id or set_id -> reader-facing label. Unrecognised names pass through
# unchanged so published sets (Merlos_Suarez_ISC etc.) are unaffected.
set_label_lut <- setNames(c(set_meta$label, set_meta$label),
                          c(set_meta$legacy_id, set_meta$set_id))
relabel_sets <- function(x) ifelse(x %in% names(set_label_lut), unname(set_label_lut[x]), x)

# Fail if a contrast has no matching metadata row.
stopifnot(all(names(manual_formulas) %in% set_meta$contrast))
stopifnot(all(names(gmt_stem_fetal) %in% set_meta$legacy_id))

# ---------------------------------------------------------
# EXPORT: v2 GMT + MEMBERSHIP / INDEX CSVs
# ---------------------------------------------------------
# Same gene sets as above, keyed by the self-describing set_id.
gmt_v2 <- list()
for (i in seq_len(nrow(set_meta))) {
  lid <- set_meta$legacy_id[i]
  if (is.null(gmt_stem_fetal[[lid]])) next   # contrast produced no genes in this direction
  sid <- set_meta$set_id[i]
  gmt_v2[[sid]] <- list(id = sid, name = sid, genes = gmt_stem_fetal[[lid]]$genes)
}
class(gmt_v2) <- "GMT"
is.GMT(gmt_v2)
write.GMT(gmt_v2, file.path(MSIGDB_DIR, "Foetal_stem_gene_sets_v2.gmt"))

# Annotated copies of the legacy-named .gmt and its CSV. Same gene lists; the
# .gmt description field (column 2) holds the figure name and contrast instead
# of repeating the set name, and the CSV gains those as columns.
annot_desc <- setNames(
  sprintf("%s | contrast: %s", set_meta$label, set_meta$contrast_formula),
  set_meta$legacy_id)

gmt_lines <- vapply(names(gmt_stem_fetal), function(id) {
  paste(c(id, annot_desc[[id]], gmt_stem_fetal[[id]]$genes), collapse = "\t")
}, character(1))
writeLines(gmt_lines, file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs_annotated.gmt"))

bind_rows(lapply(names(gmt_stem_fetal), function(id) {
  m <- set_meta[set_meta$legacy_id == id, ]
  data.frame(signature_id = id, figure_name = m$label, contrast = m$contrast_formula,
             direction = m$direction, n_genes = length(gmt_stem_fetal[[id]]$genes),
             gene_symbol = gmt_stem_fetal[[id]]$genes,
             stringsAsFactors = FALSE)
})) %>%
  write_csv(file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs_annotated.csv"))

# Long membership table, one row per (set, gene). CSV form of the .gmt, for Table S06.
set_membership <- bind_rows(lapply(seq_len(nrow(set_meta)), function(i) {
  lid <- set_meta$legacy_id[i]
  if (is.null(gmt_stem_fetal[[lid]])) return(NULL)
  genes <- gmt_stem_fetal[[lid]]$genes
  data.frame(set_id     = set_meta$set_id[i],
             legacy_id  = lid,
             label      = set_meta$label[i],
             category   = set_meta$category[i],
             contrast   = set_meta$contrast[i],
             direction  = set_meta$direction[i],
             in_figure2 = set_meta$in_figure2[i],
             rank       = seq_along(genes),   # position in the t-statistic ordering
             SYMBOL     = genes,
             stringsAsFactors = FALSE)
}))

# Join the per-gene statistics so the CSV stands alone.
set_membership <- set_membership %>%
  left_join(toptables_signif %>% dplyr::select(contrast, SYMBOL, logFC, t, P.Value, adj.P.Val),
            by = c("contrast", "SYMBOL")) %>%
  arrange(set_id, rank)

write_csv(set_membership, paste0(pseudobulk_dir, "Foetal_stem_gene_set_membership.csv"))

# One row per set: the index a reader scans before opening the membership table.
set_index <- set_membership %>%
  group_by(set_id, legacy_id, label, category, contrast, direction, in_figure2) %>%
  summarise(n_genes = dplyr::n(), .groups = "drop") %>%
  mutate(selection = paste0("top ", TOP_N_SET, " by |t| among FDR < 0.05")) %>%
  arrange(desc(in_figure2), set_id)

write_csv(set_index, paste0(pseudobulk_dir, "Foetal_stem_gene_set_index.csv"))

print(set_index, n = Inf)

# ---------------------------------------------------------
# SIGNATURE OVERLAPS & CORRELATIONS
# ---------------------------------------------------------
# Ingest external signatures mapped for cross-reference
published_sigs <- read_csv(PUBLISHED_GENE_SETS) %>%
  dplyr::rename(Merlos_Suarez_ISC = `Merlos-Suarez ISC`, Mzoughi_OnF = `Mzoughi (OnF)`,
                Vasquez_RSC = `Vasquez RSC`, Munoz_Mouse_ISC = `Mouse ISC`,
                Ayyaz_Mouse_REVsc = `Mouse REVsc`, Mustata_Mouse_Fetal = `Mouse fetal (Musata)`, 
                Moorman_Fetal = Ganesh_trim1_vs_trim2)

colnames(published_sigs) <- gsub("_", " ", colnames(published_sigs))
# Published comparators excluded from the figure. Dropping them here removes them
# from all_comparisons, so they disappear from the GSEA bars, the UpSet and the
# Jaccard cross-tab in one place. The fgsea cache notices the set list changed
# and re-runs.
PUB_DROP <- c("Merlos Suarez ISC")

pub_list <- list()
for(col_name in setdiff(colnames(published_sigs), PUB_DROP)) {
  genes <- toupper(na.omit(published_sigs[[col_name]]))
  pub_list[[col_name]] <- genes[genes != ""]
}
if (length(PUB_DROP)) message("Published sets dropped: ", paste(PUB_DROP, collapse = ", "))

my_sigs <- lapply(gmt_stem_fetal, function(x) x$genes)
names(my_sigs) <- gsub("_", " ", names(my_sigs))
my_sigs <- my_sigs[names(my_sigs) %in% c("Stem up", "Stem down", "Fetal up", "Fetal down")]
names(my_sigs) <- paste0("* ", names(my_sigs))

all_comparisons <- c(my_sigs, pub_list)
comb_mat <- make_comb_mat(all_comparisons)
comb_mat_filt <- comb_mat[comb_size(comb_mat) >= 10]

# UpSet plot requires full width to properly display intersection bars
pdf(paste0(pseudobulk_dir, "Plots/Overlapping_gene_expression_UpSet.pdf"), width = 5, height = 4)
UpSet(comb_mat_filt, comb_order = order(comb_size(comb_mat_filt), decreasing = TRUE),
      set_order = order(set_size(comb_mat_filt), decreasing = TRUE), comb_col = "black",
      top_annotation = upset_top_annotation(comb_mat_filt, add_numbers = TRUE),
      right_annotation = upset_right_annotation(comb_mat_filt, add_numbers = TRUE))
dev.off()

# Compute intersection over union for all signature pairs
calc_jaccard <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  union <- length(union(set1, set2))
  if (union == 0) return(0)
  return(intersection / union)
}

sig_names <- names(all_comparisons)
n_sigs <- length(sig_names)
jaccard_mat <- matrix(0, nrow = n_sigs, ncol = n_sigs, dimnames = list(sig_names, sig_names))

for(i in 1:n_sigs) {
  for(j in 1:n_sigs) {
    jaccard_mat[i, j] <- calc_jaccard(all_comparisons[[i]], all_comparisons[[j]])
  }
}

max_overlap <- max(jaccard_mat[jaccard_mat < 1])
if(max_overlap == 0) max_overlap <- 0.1 

# High density correlation matrix requires full width (7.08 inches)
pdf(paste0(pseudobulk_dir, "Plots/Signature_Correlation_Jaccard_Matrix.pdf"), width = 4, height = 3.54)
Heatmap(jaccard_mat, name = "Jaccard\nSimilarity", col = colorRamp2(c(0, max_overlap), c("white", "red")), 
        cluster_rows = TRUE, cluster_columns = TRUE, show_row_dend = TRUE, show_column_dend = TRUE,
        row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
        row_title = "Gene Signatures", column_title = "Gene Signature Overlap Matrix\n(* = Derived Signature)")
dev.off()

# ---------------------------------------------------------
# OURS x PUBLISHED JACCARD CROSS-TAB (FIGURE-READY)
# ---------------------------------------------------------
# Our four sets as rows, published sets as columns. Fill is Jaccard, the number
# in each cell is the shared gene count.

# Display names and stemness axis for the published comparators, as used in 12b
# and 14. Defined here because the Figure 2e code below reuses them.
published_lut <- c(
  "Merlos Suarez ISC"   = "Merlos-Suarez ISC",
  "Mzoughi OnF"         = "Mzoughi oncofoetal",
  "Vasquez RSC"         = "Vasquez revival SC",
  "Moorman Fetal"       = "Moorman foetal",
  "Munoz Mouse ISC"     = "Munoz ISC (mouse)",
  "Ayyaz Mouse REVsc"   = "Ayyaz revival SC (mouse)",
  "Mustata Mouse Fetal" = "Mustata foetal (mouse)"
)
published_cat <- c(
  "Merlos Suarez ISC"   = "CBC / LGR5 stem",
  "Munoz Mouse ISC"     = "CBC / LGR5 stem",
  "Vasquez RSC"         = "Revival / regenerative",
  "Ayyaz Mouse REVsc"   = "Revival / regenerative",
  "Mzoughi OnF"         = "Foetal / oncofoetal",
  "Moorman Fetal"       = "Foetal / oncofoetal",
  "Mustata Mouse Fetal" = "Foetal / oncofoetal"
)

# Shared label table, written next to the .gmt so any script that reads
# Stem_fetal_gene_sigs.gmt can also read the reader-facing names. This is the one
# source of truth for how these sets are labelled in Figures 2, 5 and 7.
gene_set_labels <- dplyr::bind_rows(
  set_meta %>% dplyr::transmute(pathway = legacy_id, label, category,
                                source = "This study (Gut Cell Atlas)"),
  tibble(pathway  = names(published_lut),
         label    = unname(published_lut),
         category = unname(published_cat[names(published_lut)]),
         source   = "Published stem / foetal")
) %>%
  dplyr::filter(!pathway %in% PUB_DROP)

write_csv(gene_set_labels, file.path(MSIGDB_DIR, "Gene_set_labels.csv"))
message("Wrote Gene_set_labels.csv (", nrow(gene_set_labels), " sets) to ", MSIGDB_DIR)

# Rows: our four sets, in the Figure 2 order. Columns: published, grouped by axis.
ours_keys <- paste0("* ", gsub("_", " ", c("Stem_up", "Stem_down", "Fetal_up", "Fetal_down")))
pub_keys  <- c("Munoz Mouse ISC",                            # CBC / LGR5
               "Vasquez RSC", "Ayyaz Mouse REVsc",            # revival
               "Mzoughi OnF", "Moorman Fetal", "Mustata Mouse Fetal")  # foetal

# Only keep comparators that actually loaded from the published-sets CSV
pub_keys  <- intersect(pub_keys, names(pub_list))
ours_keys <- intersect(ours_keys, names(my_sigs))
stopifnot(length(ours_keys) > 0, length(pub_keys) > 0)

cross_J <- outer(ours_keys, pub_keys,
                 Vectorize(function(a, b) calc_jaccard(all_comparisons[[a]], all_comparisons[[b]])))
cross_N <- outer(ours_keys, pub_keys,
                 Vectorize(function(a, b) length(intersect(all_comparisons[[a]], all_comparisons[[b]]))))

dimnames(cross_J) <- list(relabel_sets(ours_keys), unname(published_lut[pub_keys]))
dimnames(cross_N) <- dimnames(cross_J)

# The heatmap itself is drawn by draw_overlap_heatmap() in the FIGURE 2 PLOTTING
# section at the end of this script -- see the note there on re-running.
pub_axis_vec <- unname(published_cat[pub_keys])

# Quotable pairwise table: sizes, shared count, Jaccard, and the shared symbols.
overlap_pairs <- expand.grid(ours = ours_keys, published = pub_keys,
                             stringsAsFactors = FALSE) %>%
  mutate(
    our_set        = relabel_sets(ours),
    published_set  = unname(published_lut[published]),
    published_axis = unname(published_cat[published]),
    n_our          = lengths(all_comparisons[ours]),
    n_published    = lengths(all_comparisons[published]),
    n_shared       = mapply(function(a, b) length(intersect(all_comparisons[[a]], all_comparisons[[b]])), ours, published),
    jaccard        = mapply(function(a, b) calc_jaccard(all_comparisons[[a]], all_comparisons[[b]]), ours, published),
    shared_genes   = mapply(function(a, b) paste(sort(intersect(all_comparisons[[a]], all_comparisons[[b]])), collapse = ";"), ours, published)
  ) %>%
  dplyr::select(our_set, published_set, published_axis, n_our, n_published,
                n_shared, jaccard, shared_genes) %>%
  arrange(desc(jaccard))

write_csv(overlap_pairs, paste0(pseudobulk_dir, "Signature_overlap_ours_vs_published.csv"))

# Headline numbers for the text, so the two-part claim can be quoted directly.
message(sprintf(
  "Ours vs published overlap: median Jaccard %.3f, max %.3f (%s vs %s, %d shared genes)",
  median(overlap_pairs$jaccard), max(overlap_pairs$jaccard),
  overlap_pairs$our_set[1], overlap_pairs$published_set[1], overlap_pairs$n_shared[1]
))

# ---------------------------------------------------------
# CONDENSED Z-SCORED HEATMAPS
# ---------------------------------------------------------
# Arrange metadata bounds and subset count matrices for concise visual summaries
key_cell_types <- c("Stem_cells", "TA", "Enterocyte", "Colonocyte", "Goblet_cell")
bulk_anno_condensed <- bulk_anno %>% filter(Manual_toplevel_pred %in% key_cell_types) %>% mutate(Cell_Type = factor(Manual_toplevel_pred, levels = key_cell_types))

age_cols <- c("Adult" = "#D55E00", "First_trim" = "#56B4E9", "Second_trim" = "#009E73")
cell_type_cols_heat <- c("Stem_cells" = "#CC79A7", "TA" = "#0072B2", "Enterocyte" = "#E69F00", "Colonocyte" = "#F0E442", "Goblet_cell" = "#999999")

# Define key genes that are often mentioned in the literature
# Regenerative Stem Cell Signature
regenerative_stem_cell_sig <- c(
  "ANXA1", "TIMP2", "CLU", "IL1RN", "ANXA5", "ARL4C", "CNN2", 
  "CXCL16", "EFEMP1", "FLNA", "GLIPR1", "ICAM1", "LAPTM5", 
  "PDZK1IP1", "PLAUR", "PLK2", "PMEPA1", "RBMS1", "S100A4", 
  "TSPAN4", "TUBB6", "VAMP5", "WFDC2"
)

# CBC Stem Cell Signature
cbc_stem_cell_sig <- c(
  "OLFM4", "ASCL2", "EPHB2", "EPHB3", "LGR5", 
  "MEX3A", "SLCO3A1", "SMOC2", "PROM1"
)

# Define key genes to anchor at the top of heatmaps
helen_stem <- c("LGR5", "OLFM4", "ASCL2", "EPHB2", "CLU", "ANXA1")

bulk_anno_stem_ordered <- bulk_anno_condensed %>%
  mutate(stemness = case_when(Cell_Type == "Stem_cells" ~ 4, Cell_Type == "TA" ~ 3, Cell_Type %in% c("Enterocyte", "Colonocyte") ~ 2, TRUE ~ 1)) %>%
  arrange(stemness, Cell_Type)

stem_column_order <- bulk_anno_stem_ordered$Sample_cell

# Configure annotations with horizontal legends for bottom placement
ha_stem <- HeatmapAnnotation(
  Age = bulk_anno_stem_ordered$Sample_type, 
  Cell_Type = bulk_anno_stem_ordered$Cell_Type, 
  col = list(Age = age_cols, Cell_Type = cell_type_cols_heat),
  annotation_legend_param = list(
    Age = list(direction = "horizontal"),
    Cell_Type = list(direction = "horizontal", nrow = 1)
  )
)

# Extract top markers (ordered by t-statistic/significance) 
top_stem_up <- toptables_signif %>% filter(contrast == "Stem", logFC > 0) %>% slice_max(order_by = t, n = 10) %>% pull(SYMBOL) 
top_stem_down <- toptables_signif %>% filter(contrast == "Stem", logFC < 0) %>% slice_min(order_by = t, n = 10) %>% pull(SYMBOL)

# Combine gene lists and construct a splitting factor to force categorical row ordering
stem_genes <- c(helen_stem, top_stem_up, top_stem_down)
stem_row_split <- factor(c(rep("Key Genes", length(helen_stem)), 
                           rep("Up", length(top_stem_up)), 
                           rep("Down", length(top_stem_down))), 
                         levels = c("Key Genes", "Up", "Down"))

mat_stem <- cpm_raw[stem_genes, stem_column_order]
mat_stem_scaled <- t(scale(t(mat_stem)))

# Flag significant genes with an asterisk
sig_stem <- toptables_signif %>% filter(contrast == "Stem") %>% pull(SYMBOL)
rownames(mat_stem_scaled) <- ifelse(rownames(mat_stem_scaled) %in% sig_stem, 
                                    paste0(rownames(mat_stem_scaled), " *"), 
                                    rownames(mat_stem_scaled))

# Create the heatmap object with a horizontal main legend
ht_stem <- Heatmap(mat_stem_scaled, 
                   top_annotation = ha_stem, 
                   name = "Z-score", 
                   show_column_names = FALSE, 
                   cluster_columns = FALSE, 
                   cluster_rows = FALSE,
                   column_order = stem_column_order, 
                   column_split = bulk_anno_stem_ordered$Cell_Type, 
                   cluster_column_slices = FALSE,
                   row_names_gp = gpar(fontsize = 8, fontface = "italic"), 
                   row_split = stem_row_split, 
                   cluster_row_slices = FALSE, 
                   row_title_rot = 0, 
                   row_title_gp = gpar(fontsize = 9, fontface = "bold"),
                   column_title = "Adult Stem vs Colonocyte Markers\n(* = Significant)",
                   heatmap_legend_param = list(direction = "horizontal"))

# Draw heatmap and explicitly force all legends to the bottom
pdf(paste0(pseudobulk_dir, "Plots/Top_Stem_Markers_Split_Heatmap.pdf"), width = 6, height = 4)
draw(ht_stem, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE)
dev.off()


bulk_anno_fetal_ordered <- bulk_anno_condensed %>%
  mutate(Age_factor = factor(Sample_type, levels = c("First_trim", "Second_trim", "Adult"))) %>%
  arrange(Age_factor, desc(Cell_Type == "Stem_cells"), desc(Cell_Type == "TA"), Cell_Type)

fetal_column_order <- bulk_anno_fetal_ordered$Sample_cell

# Configure annotations with horizontal legends for bottom placement
ha_fetal <- HeatmapAnnotation(
  Age = bulk_anno_fetal_ordered$Sample_type, 
  Cell_Type = bulk_anno_fetal_ordered$Cell_Type, 
  col = list(Age = age_cols, Cell_Type = cell_type_cols_heat),
  annotation_legend_param = list(
    Age = list(direction = "horizontal"),
    Cell_Type = list(direction = "horizontal", nrow = 1)
  )
)

# Extract top markers (ordered by t-statistic/significance) and remove any overlap with key genes
top_fetal_up <- toptables_signif %>% filter(contrast == "Fetal", logFC > 0) %>% slice_max(order_by = t, n = 10) %>% pull(SYMBOL) %>% setdiff(helen_stem)
top_fetal_down <- toptables_signif %>% filter(contrast == "Fetal", logFC < 0) %>% slice_min(order_by = t, n = 10) %>% pull(SYMBOL) %>% setdiff(helen_stem)

# Combine gene lists and construct a splitting factor
fetal_genes <- c(helen_stem, top_fetal_up, top_fetal_down)
fetal_row_split <- factor(c(rep("Key Genes", length(helen_stem)), 
                            rep("Up", length(top_fetal_up)), 
                            rep("Down", length(top_fetal_down))), 
                          levels = c("Key Genes", "Up", "Down"))

mat_fetal <- cpm_raw[fetal_genes, fetal_column_order]
mat_fetal_scaled <- t(scale(t(mat_fetal)))

# Flag significant genes with an asterisk
sig_fetal <- toptables_signif %>% filter(contrast == "Fetal") %>% pull(SYMBOL)
rownames(mat_fetal_scaled) <- ifelse(rownames(mat_fetal_scaled) %in% sig_fetal, 
                                     paste0(rownames(mat_fetal_scaled), " *"), 
                                     rownames(mat_fetal_scaled))

# Create the heatmap object with a horizontal main legend
ht_fetal <- Heatmap(mat_fetal_scaled, 
                    top_annotation = ha_fetal, 
                    name = "Z-score", 
                    show_column_names = FALSE, 
                    cluster_columns = FALSE, 
                    cluster_rows = FALSE,
                    column_order = fetal_column_order, 
                    column_split = bulk_anno_fetal_ordered$Age_factor, 
                    cluster_column_slices = FALSE,
                    row_names_gp = gpar(fontsize = 8, fontface = "italic"), 
                    row_split = fetal_row_split, 
                    cluster_row_slices = FALSE, 
                    row_title_rot = 0, 
                    row_title_gp = gpar(fontsize = 9, fontface = "bold"),
                    column_title = "Fetal vs Adult Colonocyte Markers\n(* = Significant)",
                    heatmap_legend_param = list(direction = "horizontal"))

# Draw heatmap and explicitly force all legends to the bottom
pdf(paste0(pseudobulk_dir, "Plots/Top_Fetal_Markers_Split_Heatmap.pdf"), width = 6, height = 4)
draw(ht_fetal, heatmap_legend_side = "bottom", annotation_legend_side = "bottom", merge_legend = TRUE)
dev.off()
# ---------------------------------------------------------
# SEURAT DOTPLOTS
# ---------------------------------------------------------
# Subsetting single-cell matrices dynamically for standard feature visualizations
key_cell_types_seurat <- c("Stem cells", "TA", "Enterocyte", "Colonocyte", "Goblet cell")
epi_subset <- subset(epi, subset = Manual_toplevel_pred %in% key_cell_types_seurat)

epi_subset$Cell_Type <- factor(epi_subset$Manual_toplevel_pred, levels = rev(key_cell_types_seurat))
epi_subset$Age_factor <- factor(epi_subset$Age_group, levels = c("First trim", "Second trim", "Pediatric", "Adult"))

dp_raw_helen <- DotPlot(epi_subset, features = helen_stem, group.by = "Cell_Type")

plt_helen <- ggplot(dp_raw_helen$data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 0.5) +
  scale_fill_viridis_c(option = "magma", name = "Scaled\nexp") +
  scale_size_continuous(range = c(0, 5), name = "% exp") +
  blank_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
        panel.grid.major = element_line(color = "grey90")) +
  labs(title = "Key stem cell markers", x = "Gene", y = "Cell type") 

# Low dimensionality plot fits easily within half width (90mm) bounds
ggsave(filename = paste0(pseudobulk_dir, "Plots/Helen_key_genes_dotplot.pdf"), plot = plt_helen, width = 90, height = 80, units = "mm")

top_20_stem <- c(top_stem_up, top_stem_down) %>% unique()
dp_raw_stem <- DotPlot(epi_subset, features = top_20_stem, group.by = "Cell_Type")
plt_stem <- ggplot(dp_raw_stem$data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 0.5) +
  scale_fill_viridis_c(option = "magma", name = "Scaled\nexp") +
  scale_size_continuous(range = c(0, 5), name = "% exp") +
  blank_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
        panel.grid.major = element_line(color = "grey90")) +
  labs(title = "Top 20 adult stem vs colonocyte markers", x = "Gene", y = "Cell type") 

# Extending dot plot string density dictates full width (180mm) to prevent overlapping labels
ggsave(filename = paste0(pseudobulk_dir, "Plots/Top_20_Stem_Markers_DotPlot.pdf"), plot = plt_stem, width = 180, height = 100, units = "mm")

top_20_fetal <- c(top_fetal_up, top_fetal_down) %>% unique()
dp_raw_fetal <- DotPlot(epi_subset, features = top_20_fetal, group.by = "Age_factor")
plt_fetal <- ggplot(dp_raw_fetal$data, aes(x = features.plot, y = id)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 0.5) +
  scale_fill_viridis_c(option = "magma", name = "Scaled\nexp") +
  scale_size_continuous(range = c(0, 5), name = "% exp") +
  blank_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"),
        panel.grid.major = element_line(color = "grey90")) +
  labs(title = "Top 20 fetal vs adult markers", x = "Gene", y = "Age group") 

# Extending dot plot string density dictates full width (180mm) to prevent overlapping labels
ggsave(filename = paste0(pseudobulk_dir, "Plots/Top_20_Fetal_Markers_DotPlot.pdf"), plot = plt_fetal, width = 180, height = 100, units = "mm")

target_genes <- c("FXYD5", "LY6E", "PIGR")
epi_subset$Plot_Group <- paste(epi_subset$Cell_Type, epi_subset$Age_factor, sep = "|")
dp_raw_target <- quiet(DotPlot(epi_subset, features = target_genes, group.by = "Plot_Group"))

plot_df <- dp_raw_target$data %>%
  separate(id, into = c("Cell_type", "Age_group"), sep = "\\|") %>%
  mutate(Age_group = factor(Age_group, levels = c("First trim", "Second trim", "Pediatric", "Adult")),
         Cell_type = factor(Cell_type, levels = rev(key_cell_types_seurat)))

plt_impressive <- ggplot(plot_df, aes(x = Age_group, y = Cell_type)) +
  geom_point(aes(size = pct.exp, fill = avg.exp.scaled), shape = 21, color = "black", stroke = 0.5) +
  facet_grid(~features.plot) +
  scale_fill_viridis_c(option = "magma", name = "Scaled\nexp") +
  scale_size_continuous(range = c(0, 5), name = "% exp") +
  blank_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), 
        strip.background = element_rect(fill = "grey20", color = "black"),
        strip.text = element_text(color = "white", face = "bold.italic"), 
        panel.grid.major = element_line(color = "grey90")) +
  labs(title = "Expression profile of FXYD5, LY6E, and PIGR", x = "Age group", y = "Cell type")

# Faceted horizontal splits necessitate full width (180mm) bounds
ggsave(filename = paste0(pseudobulk_dir, "Plots/Impressive_Key_Genes_DotPlot.pdf"), plot = plt_impressive, width = 180, height = 50, units = "mm")

# ---------------------------------------------------------
# GSVA AND SIGNATURE CORRELATION (PEARSON)
# ---------------------------------------------------------
# Compute gene set variation scores across aggregated groups and derive correlations
param <- gsvaParam(exprData = as.matrix(cpm_raw), geneSets = all_comparisons)
gsva_res <- quiet(gsva(param))
gsva_cor_full <- cor(t(gsva_res), method = "pearson")

derived_names <- names(my_sigs)
published_names <- names(pub_list)
all_names <- c(published_names, derived_names)
gsva_cor_focused <- gsva_cor_full[derived_names, all_names]

# Text length of signature identities warrants full width (7.08 inches) output
pdf(paste0(pseudobulk_dir, "Plots/GSVA_Derived_vs_Published_Correlations.pdf"), width = 7.08, height = 5)
ht <- Heatmap(gsva_cor_focused, name = "Pearson\nr",
              col = circlize::colorRamp2(c(-1, 0, 1), c("#0072B2", "white", "#D55E00")), 
              show_row_names = TRUE, show_column_names = TRUE, column_names_rot = 45,
              row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8), 
              row_title = "Derived signatures (GSVA score)", row_title_gp = gpar(fontsize = 10, fontface = "bold"),
              column_title = "Both signatures (GSVA score)\n(* = Derived)", column_title_gp = gpar(fontsize = 10, fontface = "bold"),
              cluster_rows = TRUE, cluster_columns = TRUE)
print(ht)
dev.off()

# ---------------------------------------------------------
# FGSEA
# ---------------------------------------------------------
# Evaluate functional enrichment using derived differential expression t-statistics
stem_stats <- sort(fit.cont$t[, "Stem"], decreasing = TRUE)
fetal_stats <- sort(fit.cont$t[, "Fetal"], decreasing = TRUE)

set.seed(42)
fgsea_stem <- fgsea(pathways = pub_list, stats = stem_stats, minSize = 5, maxSize = 600)

set.seed(42)
fgsea_fetal <- fgsea(pathways = pub_list, stats = fetal_stats, minSize = 5, maxSize = 600)

fgsea_combined <- bind_rows(
  fgsea_stem %>% mutate(Contrast = "Stem") %>% as_tibble(),
  fgsea_fetal %>% mutate(Contrast = "Fetal") %>% as_tibble()
) %>%
  arrange(padj) %>%
  mutate(leadingEdge = sapply(leadingEdge, paste, collapse = "/"))

plot_data <- fgsea_combined %>%
  mutate(Significance = case_when(padj < 0.05 ~ "Significant", TRUE ~ "Not significant")) 

plt_fgsea <- ggplot(plot_data, aes(x = forcats::fct_reorder(pathway, NES), y = NES, fill = Significance)) +
  geom_bar(stat = "identity", color = "black", alpha = 0.9) +
  coord_flip() +
  facet_wrap(~Contrast) +
  scale_fill_manual(values = c("Significant" = gsea_cols["Up"], "Not significant" = "grey80")) +
  blank_theme +
  labs(title = "Enrichment of published signatures",
       x = "Published signature",
       y = "NES") +
  theme(panel.grid.minor = element_blank(), axis.text.y = element_text(face = "italic")) 

# High density y-axis labeling and horizontal orientation requires full width (180mm) limits
ggsave(filename = paste0(pseudobulk_dir, "Plots/FGSEA_Published_Signatures_NES.pdf"), plot = plt_fgsea, width = 180, height = 120, units = "mm")

# ---------------------------------------------------------
# GSVA SCORE CORRELATION MATRIX (ALL SIGNATURES)
# ---------------------------------------------------------
gsva_cor_matrix <- cor(t(gsva_res), method = "pearson")

# High axis text density mandates full width mapping (7.08 inches squared)
pdf(paste0(pseudobulk_dir, "Plots/GSVA_All_Signatures_Correlation.pdf"), width = 7.08, height = 7.08)
ht_gsva_cor <- Heatmap(gsva_cor_matrix,
                       name = "Pearson r",
                       col = circlize::colorRamp2(c(-1, 0, 1), c("#0072B2", "white", "#D55E00")),
                       cluster_rows = TRUE, cluster_columns = TRUE,
                       show_row_dend = TRUE, show_column_dend = TRUE,
                       row_names_gp = gpar(fontsize = 8), column_names_gp = gpar(fontsize = 8),
                       column_names_rot = 45,
                       row_title = "Gene Signatures",
                       column_title = "GSVA Correlation Matrix",
                       column_title_gp = gpar(fontsize = 10, fontface = "bold")
)
print(ht_gsva_cor)
dev.off()

# ---------------------------------------------------------
# TUMOUR VS NORMAL FGSEA (DERIVED + PUBLISHED SIGNATURES)
# ---------------------------------------------------------

# 1. Load the T vs N differential expression tables
#
# "_tt" = limma toptables (data frames). Kept distinct from cosmx_epi / mmr_epi
# below, which are the Seurat epithelial subsets.
cosmx_epi_tt <- read_csv("./Results_paper/analyses/Pseudobulk_T_vs_N_HQ/toptables/T_Epi-N_Epi.csv")
mmr_epi_tt   <- read_csv("./Results_paper/analyses/MMR_atlas_T_vs_N/toptables/T_Epi-N_Epi.csv")

# 2. Extract and format the ranked gene lists (sorted by t-statistic)
cosmx_ranks <- cosmx_epi_tt %>%
  dplyr::filter(!is.na(SYMBOL) & !is.na(t)) %>%
  dplyr::arrange(SYMBOL, desc(abs(t))) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
  dplyr::select(SYMBOL, t) %>%
  tibble::deframe() %>%
  sort(decreasing = TRUE)

mmr_ranks <- mmr_epi_tt %>%
  dplyr::filter(!is.na(SYMBOL) & !is.na(t)) %>%
  dplyr::arrange(SYMBOL, desc(abs(t))) %>%
  dplyr::distinct(SYMBOL, .keep_all = TRUE) %>%
  dplyr::select(SYMBOL, t) %>%
  tibble::deframe() %>%
  sort(decreasing = TRUE)

hallmark <- paste0(MSIGDB_DIR, "/h.all.v2023.1.Hs.symbols.gmt")

gene_set <- GSA.read.gmt(hallmark)
gene_set_formatted <- gene_set$genesets
names(gene_set_formatted) <- gene_set$geneset.names

# Keep track of hallmark names so we can filter by them later
hallmark_names <- names(gene_set_formatted)

# Note: Assuming 'all_comparisons' is defined earlier in your script
all_comparisons_use <- c(all_comparisons, gene_set_formatted)

# 3. Run FGSEA using 'all_comparisons_use'
# Cached: re-running the figure rebuild reuses the existing results unless the
# gene sets have changed. rm(fgsea_cosmx_all, fgsea_mmr_all) to force a rerun.
fgsea_cached <- exists("fgsea_cosmx_all") && exists("fgsea_mmr_all") &&
  setequal(fgsea_cosmx_all$pathway, names(all_comparisons_use))

if (fgsea_cached) {
  message("Reusing cached fgsea results (", length(all_comparisons_use), " gene sets).")
} else {
  set.seed(42)
  fgsea_cosmx_all <- fgsea(pathways = all_comparisons_use, stats = cosmx_ranks, minSize = 3, maxSize = 2000) %>%
    dplyr::mutate(Dataset = "CosMx (T vs N Epi)")

  set.seed(42)
  fgsea_mmr_all <- fgsea(pathways = all_comparisons_use, stats = mmr_ranks, minSize = 3, maxSize = 2000) %>%
    dplyr::mutate(Dataset = "MMR Atlas (T vs N Epi)")
}

# 4. Combine and format for plotting
fgsea_all_combined <- dplyr::bind_rows(fgsea_cosmx_all, fgsea_mmr_all) %>%
  dplyr::mutate(Significance = ifelse(!is.na(padj) & padj < 0.05, "Significant", "Not significant")) %>%
  # Bar fill is -log10(FDR); non-significant sets are left NA and drawn grey.
  dplyr::mutate(FDR_Fill = ifelse(!is.na(padj) & padj < 0.05, -log10(padj), NA_real_)) %>%
  dplyr::mutate(Pval_Label = paste0("FDR = ", sprintf("%.2e", padj))) %>%
  dplyr::mutate(Pval_Label = ifelse(is.na(padj), "Not tested", Pval_Label)) %>%
  dplyr::mutate(Hjust = ifelse(NES > 0, -0.1, 1.1)) %>%
  dplyr::mutate(Hjust = ifelse(is.na(Hjust), -0.1, Hjust)) %>%
  dplyr::mutate(pathway_clean = gsub("\\* ", "Derived: ", pathway))

# --- SPLIT, FILTER, & LABEL THE DATA ---
#
# Hallmarks shown as bars are the top few by scRNA-seq FDR; see N_HALLMARK.
# Hallmarks shown as context: the strongest few in the scRNA-seq, which is the
# deeper dataset and so the better-powered ranking. Chosen by FDR rather than
# hand-picked, and the same sets are then shown for both platforms.
N_HALLMARK <- 5

# Candidates must be testable in BOTH datasets. Ranking on scRNA-seq FDR alone
# can pick a set with too few genes on the 1,000-gene CosMx panel for fgsea to
# score (minSize = 3), which then draws an empty cell in the CosMx column --
# MYC_TARGETS_V2 is one such set.
hallmark_testable <- fgsea_all_combined %>%
  dplyr::filter(pathway %in% hallmark_names, !is.na(NES)) %>%
  dplyr::count(pathway) %>%
  dplyr::filter(n == dplyr::n_distinct(fgsea_all_combined$Dataset)) %>%
  dplyr::pull(pathway)

message(sprintf("Hallmarks testable in both datasets: %d of %d",
                length(hallmark_testable), length(hallmark_names)))

HALLMARK_KEEP <- fgsea_all_combined %>%
  dplyr::filter(pathway %in% hallmark_testable,
                Dataset == "MMR Atlas (T vs N Epi)") %>%
  dplyr::arrange(padj) %>%
  dplyr::slice_head(n = N_HALLMARK) %>%
  dplyr::pull(pathway)

message("Hallmarks kept (top ", N_HALLMARK, " by scRNA-seq FDR): ",
        paste(gsub("^HALLMARK_", "", HALLMARK_KEEP), collapse = ", "))

# Reader-facing names for the four derived sets. my_sigs was renamed upstream to
# "* Stem up" style, so rebuild that form from set_meta rather than hard-coding.
derived_lut <- setNames(set_meta$label,
                        paste0("* ", gsub("_", " ", set_meta$legacy_id)))

# published_lut / published_cat are defined in the signature-overlap section
# above and reused here so the two panels cannot label a comparator differently.

# Assign every tested set to a group and a display label in one pass.
fgsea_all_combined <- fgsea_all_combined %>%
  dplyr::mutate(
    # Gene set source, as in the 05d/05f bar charts: hallmarks are "MSigDB".
    Signature_Group = dplyr::case_when(
      pathway %in% hallmark_names      ~ "MSigDB",
      pathway %in% names(derived_lut)  ~ "This study (Gut Cell Atlas)",
      TRUE                             ~ "Published stem / foetal"
    ),
    # Hallmark names in sentence case, as 05f's tidy_set_label() does.
    pathway_clean = dplyr::case_when(
      pathway %in% names(derived_lut)   ~ unname(derived_lut[pathway]),
      pathway %in% names(published_lut) ~ unname(published_lut[pathway]),
      TRUE ~ stringr::str_to_sentence(gsub("_", " ", gsub("^HALLMARK_", "", pathway)))
    ),
    Category = dplyr::case_when(
      pathway %in% names(derived_lut) ~
        set_meta$category[match(pathway, paste0("* ", gsub("_", " ", set_meta$legacy_id)))],
      pathway %in% names(published_cat) ~ unname(published_cat[pathway]),
      TRUE ~ "Hallmark"
    )
  )

# --- d(i): NES concordance across the two platforms -------------------------
# Every set fgsea could score in both datasets. This is the pathway-level
# counterpart to the gene-level correlation already shown in Figure 2c.
nes_wide <- fgsea_all_combined %>%
  dplyr::select(pathway, pathway_clean, Signature_Group, Category, Dataset, NES) %>%
  tidyr::pivot_wider(names_from = Dataset, values_from = NES) %>%
  dplyr::rename(NES_cosmx = `CosMx (T vs N Epi)`, NES_mmr = `MMR Atlas (T vs N Epi)`) %>%
  dplyr::filter(!is.na(NES_cosmx), !is.na(NES_mmr))

nes_r     <- cor(nes_wide$NES_cosmx, nes_wide$NES_mmr, method = "pearson")
nes_rho   <- cor(nes_wide$NES_cosmx, nes_wide$NES_mmr, method = "spearman")
nes_agree <- mean(sign(nes_wide$NES_cosmx) == sign(nes_wide$NES_mmr))

# Concordance statistics are quoted in the text, so write them out rather than
# leaving them to be read off the plot.
tibble(n_sets = nrow(nes_wide), pearson_r = nes_r, spearman_rho = nes_rho,
       direction_agreement = nes_agree) %>%
  write_csv(paste0(pseudobulk_dir, "FGSEA_NES_platform_concordance.csv"))

# --- d(ii): curated bar chart ------------------------------------------------
# Hallmarks are restricted to HALLMARK_KEEP; the custom and published stem/
# foetal sets are all retained so the two can be compared row for row.
fgsea_final_unordered <- fgsea_all_combined %>%
  dplyr::filter(Signature_Group != "MSigDB" | pathway %in% HALLMARK_KEEP)

# Extract just the MMR Atlas NES values to create a sorting reference
mmr_nes_reference <- fgsea_final_unordered %>%
  dplyr::filter(Dataset == "MMR Atlas (T vs N Epi)") %>%
  dplyr::select(pathway_clean, NES) %>%
  tibble::deframe()

# Facet rows for the bar chart, top to bottom, in the order used by the 05f
# cTNI02 bar chart: maturation -> foetal -> differentiation -> CBC stem ->
# revival, hallmarks last. Ours-vs-published is carried by bar outline colour.
CATEGORY_LEVELS <- c("Maturation", "Foetal / oncofoetal", "Differentiation",
                     "CBC / LGR5 stem", "Revival / regenerative", "Hallmark")

# Note: no set from this study is in "Revival / regenerative"; that row holds
# published sets only (Vasquez, Ayyaz).
stopifnot(all(fgsea_final_unordered$Category %in% CATEGORY_LEVELS))

# Apply the sorting reference
fgsea_final <- fgsea_final_unordered %>%
  dplyr::mutate(
    Category = factor(Category, levels = CATEGORY_LEVELS),
    Signature_Group = factor(Signature_Group,
                             levels = c("This study (Gut Cell Atlas)",
                                        "Published stem / foetal",
                                        "MSigDB"))) %>%
  # Map the MMR NES onto every row based on the pathway name
  dplyr::mutate(MMR_NES = mmr_nes_reference[as.character(pathway_clean)]) %>%
  # Sort by category and then strictly by the MMR NES value
  dplyr::arrange(Category, MMR_NES) %>%
  # Overwrite pathway_clean as a factor with levels strictly matching this arranged order
  dplyr::mutate(pathway_clean = factor(pathway_clean, levels = unique(pathway_clean)))

message("Sets per category in the Figure 2E bar chart:")
print(fgsea_final %>% dplyr::distinct(Category, pathway_clean) %>% dplyr::count(Category))

# The bars, the scatter and the assembled panel are all drawn by the FIGURE 2
# PLOTTING section at the end of this script -- see the note there on re-running.

# Source data for the GSEA bars (panel f), so every bar traces to a number.
fgsea_final %>%
  dplyr::select(Dataset, Signature_Group, Category, set = pathway_clean,
                pathway_source = pathway, NES, pval, padj, size) %>%
  dplyr::arrange(Signature_Group, set, Dataset) %>%
  write_csv(paste0(pseudobulk_dir, "Figure2E_gsea_source_data.csv"))
# -----------------------------------------------------------------------------
# 1. DATA LOADING
# -----------------------------------------------------------------------------

# Load the annotated log-normalized Seurat objects
# Loaded only if missing, so re-running from the marker skips the slow reads.
# Use rm(mmr_atlas, cosmx) to force a reload from disk.
if (!exists("mmr_atlas")) mmr_atlas <- qread(REF_MMR_ATLAS)
if (!exists("cosmx"))     cosmx     <- qread("./Intermediate/lognorm_merged_integrated_annotated.qs")

# Load the Stem and Fetal Differential Expression tables
stem_df  <- read_csv("./Results_paper/analyses/fetal_sig_atlas_publication/Fetal_vs_adult_pseudobulk/toptables/Stem.csv")
fetal_df <- read_csv("./Results_paper/analyses/fetal_sig_atlas_publication/Fetal_vs_adult_pseudobulk/toptables/Fetal.csv")

# -----------------------------------------------------------------------------
# 2. FEATURE ALIGNMENT & SELECTION
# -----------------------------------------------------------------------------

# Identify genes physically present in both the CosMx and MMR atlas datasets
shared_features <- intersect(rownames(cosmx), rownames(mmr_atlas))

# Helper function to extract top 5 up/down shared significant genes by t-statistic.
# Returns a named list for automatic facet grouping and labeling in DotPlot.
get_top_genes_list <- function(de_table, shared_genes, name_prefix) {
  shared_de <- de_table %>% 
    dplyr::filter(SYMBOL %in% shared_genes & adj.P.Val < 0.05)
  
  top_up <- shared_de %>% 
    dplyr::filter(logFC > 0) %>% 
    dplyr::slice_max(order_by = t, n = 5) %>% 
    dplyr::pull(SYMBOL)
  
  top_dn <- shared_de %>% 
    dplyr::filter(logFC < 0) %>% 
    dplyr::slice_min(order_by = t, n = 5) %>% 
    dplyr::pull(SYMBOL)
  
  out_list <- list()
  out_list[[paste0(name_prefix, " Up")]]   <- top_up
  out_list[[paste0(name_prefix, " Down")]] <- top_dn
  
  return(out_list)
}

# Extract top genes for Stem and Fetal as named lists
list_stem  <- get_top_genes_list(stem_df, shared_features, "Stem")
list_fetal <- get_top_genes_list(fetal_df, shared_features, "Fetal")

# Combine into a single named list of features 
genes_to_plot <- c(list_stem, list_fetal)

# -----------------------------------------------------------------------------
# 3. SEURAT SUBSETTING & IDENTITY SETUP
# -----------------------------------------------------------------------------

# Subset to epithelial cells. Cached like fgsea above: the figure rebuild reuses
# the existing subsets. rm(cosmx_epi, mmr_epi) to force them to be rebuilt.
if (!inherits(mget("cosmx_epi", ifnotfound = list(NULL))$cosmx_epi, "Seurat") ||
    !inherits(mget("mmr_epi",   ifnotfound = list(NULL))$mmr_epi,   "Seurat")) {

  Idents(cosmx) <- "Manual_toplevel_pred"
  Idents(mmr_atlas) <- "clMidwayPr"

  cosmx_epi <- subset(cosmx, idents = "Epi")
  mmr_epi   <- subset(mmr_atlas, idents = "Epi")

  # Identity becomes tumour vs normal, which is the dot plot y-axis
  Idents(cosmx_epi) <- "Sample_type"
  Idents(mmr_epi)   <- "SPECIMEN_TYPE"
} else {
  message("Reusing cached epithelial subsets.")
}

# MMR status for panel f: tumours split MMRp / MMRd, normals kept as one group.
# Set outside the cache guard above so it applies to reused subsets too.
mmr_epi$MMR_group <- factor(
  ifelse(mmr_epi$SPECIMEN_TYPE == "N", "N", as.character(mmr_epi$MMRStatus)),
  levels = c("N", "MMRp", "MMRd"))
print(table(mmr_epi$MMR_group, useNA = "ifany"))

# -----------------------------------------------------------------------------
# 4. CUSTOM THEME DEFINITION
# -----------------------------------------------------------------------------

# blank_theme is defined ONCE in "PAPER THEME AND COLOR SETUP" at the top of this
# script, with Arial and the reduced legend sizing. It used to be redefined here,
# which silently overrode the earlier version for everything below this line --
# so the same plot looked different depending on where in the script it was made.

# -----------------------------------------------------------------------------
# 5. COMBINED FACETED DOTPLOT GENERATION & EXPORT (NO REPEATS)
# -----------------------------------------------------------------------------

# 1. Identify shared features present in BOTH datasets
shared_features <- intersect(rownames(cosmx_epi), rownames(mmr_epi))

# Filter the custom signatures to only include shared features
reg_sig_shared <- intersect(regenerative_stem_cell_sig, shared_features)
cbc_sig_shared <- intersect(cbc_stem_cell_sig, shared_features)
all_sig_genes  <- c(reg_sig_shared, cbc_sig_shared)

# 2. Extract Top DE genes for plotting 
list_stem  <- get_top_genes_list(stem_df, shared_features, "Stem")
list_fetal <- get_top_genes_list(fetal_df, shared_features, "Fetal")

# Combine all Top DE lists into one flat list
de_lists <- c(list_stem, list_fetal)

# Remove genes already in the custom signatures so they don't plot twice
de_lists_unique <- lapply(de_lists, function(genes) setdiff(genes, all_sig_genes))

# 3. Combine your custom signatures and the unique DE genes into one master list
grouped_features <- c(
  list(
    "Regenerative stem" = reg_sig_shared,
    "CBC stem"          = cbc_sig_shared
  ),
  de_lists_unique
)

# Convert the dynamically generated DE list names to sentence case 
names(grouped_features)[3:length(grouped_features)] <- stringr::str_to_sentence(names(grouped_features)[3:length(grouped_features)])

# Force every item in the list to ONLY include genes that definitely exist 
grouped_features <- lapply(grouped_features, function(genes) intersect(genes, shared_features))

# Remove any categories that might have dropped to 0 genes
grouped_features <- grouped_features[lengths(grouped_features) > 0]

# --- Generate individual plot panels ---

# CosMx DotPlot
dp_cosmx <- DotPlot(cosmx_epi, features = grouped_features) +
  blank_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"),
    strip.text.x = element_text(size = 7, color = "black"),
    panel.spacing = unit(0.2, "lines") 
  ) +
  labs(title = "CosMx (T vs N): Key signatures & unique top DE genes", x = "Gene", y = "Condition")

# MMR Atlas DotPlot
dp_mmr <- DotPlot(mmr_epi, features = grouped_features) +
  blank_theme +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"),
    strip.text.x = element_text(size = 7, color = "black"),
    panel.spacing = unit(0.2, "lines") 
  ) +
  labs(title = "MMR atlas (T vs N): Key signatures & unique top DE genes", x = "Gene", y = "Condition")

# --- Combine Layout ---

# Stack them vertically to perfectly align the faceted x-axis columns
final_combined_plot <- cowplot::plot_grid(
  dp_cosmx, dp_mmr, 
  ncol = 1, 
  align = "v",
  axis = "lr"
)

# Print visualization to current graphic device/viewer
print(final_combined_plot)

# Save the publication-ready graphic at exactly 180mm wide
ggsave(
  filename = "./Results_paper/analyses/MMR_atlas_T_vs_N/Plots/Epi_Faceted_Signatures_And_Top_Genes_Dotplots.pdf",
  plot = final_combined_plot,
  width = 180,  
  height = 70, 
  units = "mm"
)

# -----------------------------------------------------------------------------
# 6. STEM / FOETAL SIGNATURE DOTPLOTS (MMR ATLAS) -- EXTRA FIGURE 2e PANEL
# -----------------------------------------------------------------------------
# The custom stem and foetal sets on their own, split by contrast. Facet labels
# come from set_meta so they match the .gmt index and Table S06.

# Genes per direction, restricted to those present in the object so DotPlot
# does not silently drop any.
N_TOP_DOT <- 20

# Genes measurable in the object being plotted.
# Check the type: rownames() on a data frame would return row indices, not genes.
if (!inherits(mmr_epi, "Seurat")) {
  stop("mmr_epi is a ", class(mmr_epi)[1], ", not a Seurat object. ",
       "Run the 'SEURAT SUBSETTING & IDENTITY SETUP' section first ",
       "(the toptables are cosmx_epi_tt / mmr_epi_tt).")
}
mmr_present <- rownames(mmr_epi)

# Helper: top n genes of a contrast in one direction, by moderated t, restricted
# to genes actually present in the object.
# The logFC filter guards the case where a contrast has fewer than n genes in
# that direction.
top_by_t <- function(contrast_name, n, direction = c("up", "down"), present = mmr_present) {
  direction <- match.arg(direction)
  d <- toptables_signif %>%
    dplyr::filter(contrast == contrast_name, SYMBOL %in% present)
  out <- if (direction == "up") {
    d %>% dplyr::filter(logFC > 0) %>% dplyr::slice_max(n = n, order_by = t, with_ties = FALSE) %>% dplyr::pull(SYMBOL)
  } else {
    d %>% dplyr::filter(logFC < 0) %>% dplyr::slice_min(n = n, order_by = t, with_ties = FALSE) %>% dplyr::pull(SYMBOL)
  }
  if (length(out) < n) {
    warning(sprintf("%s %s: only %d of %d requested genes available in the object",
                    contrast_name, direction, length(out), n))
  }
  out
}

# Pull the reader-facing labels straight from the set metadata table.
lab_of <- function(legacy) set_meta$label[match(legacy, set_meta$legacy_id)]

group_features_stem <- list()
group_features_stem[[lab_of("Stem_up")]]   <- top_by_t("Stem", N_TOP_DOT, "up")
group_features_stem[[lab_of("Stem_down")]] <- top_by_t("Stem", N_TOP_DOT, "down")

group_features_fetal <- list()
group_features_fetal[[lab_of("Fetal_up")]]   <- top_by_t("Fetal", N_TOP_DOT, "up")
group_features_fetal[[lab_of("Fetal_down")]] <- top_by_t("Fetal", N_TOP_DOT, "down")

dotplot_dir <- "./Results_paper/analyses/MMR_atlas_T_vs_N/Plots/"

# Record exactly which genes were drawn, so the panel can be audited against
# Table S06 without re-running the script.
bind_rows(
  tibble(panel = "stem",   set_label = rep(names(group_features_stem),  lengths(group_features_stem)),  SYMBOL = unlist(group_features_stem,  use.names = FALSE)),
  tibble(panel = "foetal", set_label = rep(names(group_features_fetal), lengths(group_features_fetal)), SYMBOL = unlist(group_features_fetal, use.names = FALSE))
) %>%
  write_csv(paste0(dotplot_dir, "Epi_stem_and_foetal_signature_dotplot_genes.csv"))

# The dot plots themselves are drawn by the FIGURE 2 PLOTTING section below.



# =============================================================================
# FIGURE 2 -- ASSEMBLY. RE-RUNNABLE
# =============================================================================
# Everything above computes; nothing above draws. This section builds every
# Figure 2 panel and assembles the complete figure.
#
# PANELS
#   a  CosMx tumour vs normal EC volcano ........... cosmx_epi_tt
#   b  Pelka scRNA-seq T vs N EC volcano ........... mmr_epi_tt
#   c  logFC correlation, CosMx vs Pelka ........... both of the above
#   d  regenerative + CBC stem gene expression ..... both objects, one legend
#   e  i  NES platform concordance ................. nes_wide
#      ii curated GSEA bars ......................... fgsea_final
#   f  i  stem signature dot plot .................. group_features_stem
#      ii foetal signature dot plot ................ group_features_fetal
# -----------------------------------------------------------------------------

# ---- style knobs (edit here, not inside the functions) ----------------------
FIG2 <- list(
  # --- type sizes. One place, so every panel matches. ---
  size_title       = 7,
  size_axis_title  = 7,
  size_axis_text   = 6,
  size_strip       = 6,
  size_legend_ttl  = 6,
  size_legend_txt  = 5,
  size_gene_lab    = 2.0,   # ggrepel, in mm not pt
  size_panel_lab   = 8,     # a/b/c/... panel letters

  # --- colours ---
  col_group    = c("Hallmark"                    = "grey65",
                   "This study (Gut Cell Atlas)"  = "#cc4c02",
                   "Published stem / foetal"      = "#1f78b4"),
  # Bar outline on the GSEA chart: carries ours-vs-published now that the facet
  # rows are used for the biological axis instead.
  col_outline  = c("This study (Gut Cell Atlas)" = "#cc4c02",
                   "Published stem / foetal"     = "#1f78b4",
                   "MSigDB"                      = "grey35"),
  # -log10(FDR) fill, light to dark, as in 05f
  fdr_light    = "#fed98e",
  fdr_dark     = "#cc4c02",
  jaccard_high = "#cc4c02",
  cor_sig      = "purple",
  cor_other    = "grey85",
  dot_low      = "lightgrey",
  dot_high     = "blue",
  col_mmr      = c("N" = "grey45", "MMRp" = "#1f78b4", "MMRd" = "#cc4c02"),
  pt_small     = 0.8, pt_large = 1.8,

  rev_height   = 1.1,       # height of the reversion plot relative to d
  volc_alpha   = 0.45,      # point alpha on the volcanoes, so labels read over them
  volc_top_n   = 10,        # shared genes labelled per volcano, by FDR
  # Labelled but not highlighted; not on the CosMx panel.
  extra_labels = c("FXYD5", "LY6E"),
  # The highlight set is derived, not listed: every gene significant in CosMx,
  # used in a, b and c so all three call out the same genes.
  n_label      = 10,        # how many highlighted genes carry a text label

  # saved sizes, mm
  w_volc = 60,  h_volc = 60,
  w_bars = 180, h_bars = 115,
  w_dot  = 180, h_dot  = 45,
  w_full = 180, h_full = 230
)

# ---- one theme, applied to every panel --------------------------------------
fig2_theme <- function(aspect = NULL) {
  th <- blank_theme +
    theme(plot.title         = element_text(size = FIG2$size_title,
                                            margin = margin(b = 1)),
          plot.subtitle      = element_text(size = FIG2$size_axis_text,
                                            margin = margin(b = 1)),
          axis.title         = element_text(size = FIG2$size_axis_title),
          axis.text          = element_text(size = FIG2$size_axis_text),
          strip.text         = element_text(size = FIG2$size_strip),
          legend.title       = element_text(size = FIG2$size_legend_ttl),
          legend.text        = element_text(size = FIG2$size_legend_txt),
          legend.key.size    = unit(2.5, "mm"),
          legend.margin      = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"),
          plot.margin        = margin(2, 2, 2, 2))
  if (!is.null(aspect)) th <- th + theme(aspect.ratio = aspect)
  th
}

# ---- dot plot helpers -------------------------------------------------------
# DotPlot() is used only for its summary table; the plot it returns is discarded
# and the points are drawn below as one faceted ggplot. avg.exp.scaled is scaled
# within each DotPlot call, so within each dataset.
dot_data <- function(obj, feats, dataset, group_by = NULL) {
  if (!inherits(obj, "Seurat")) {
    stop("dot_data() needs a Seurat object; got a ", class(obj)[1],
         ". Run the 'SEURAT SUBSETTING & IDENTITY SETUP' section.")
  }
  d <- suppressWarnings(DotPlot(obj, features = feats, group.by = group_by)$data)
  d$Dataset <- dataset
  d
}

draw_dot_panel <- function(dat, title, facet_rows = TRUE, xlab = "Gene",
                           mark_sig = FALSE, ylab = "Condition") {
  p <- ggplot(dat, aes(x = features.plot, y = id,
                       size = pct.exp, colour = avg.exp.scaled)) +
    geom_point() +
    scale_colour_gradient(low = FIG2$dot_low, high = FIG2$dot_high,
                          name = "Average\nexpression") +
    scale_size(range = c(0, 5), name = "Percent\nexpressed") +
    fig2_theme() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "italic"),
          panel.spacing = unit(0.15, "lines"),
          legend.key.height = unit(3, "mm")) +
    labs(title = title, x = xlab, y = ylab)

  # Asterisk above the top row for genes significant in that dataset's
  # tumour vs normal contrast.
  if (mark_sig && any(dat$sig)) {
    top_id <- rev(levels(factor(dat$id)))[1]
    ann <- dat %>%
      dplyr::filter(sig) %>%
      dplyr::distinct(Dataset, feature.groups, features.plot) %>%
      dplyr::mutate(id = top_id)
    p <- p + geom_text(data = ann, aes(x = features.plot, y = id, label = "*"),
                       inherit.aes = FALSE, size = 2.2, vjust = -0.6)
  }

  if (facet_rows) {
    p + facet_grid(Dataset ~ feature.groups, scales = "free_x", space = "free_x")
  } else {
    p + facet_wrap(~ feature.groups, scales = "free_x", nrow = 2)
  }
}

# ---- a / b: tumour vs normal volcanoes --------------------------------------
# top_n = 0 suppresses volcano_plot()'s own labels; all labelling happens in the
# single repel layer below.
# Only genes measured in BOTH CosMx and the scRNA-seq are labelled, plus
# FIG2$extra_labels, which are scRNA-seq-only genes the Results text names.
# Firebrick marks the CosMx-significant genes, the same set highlighted on panel
# c, so all three panels call out one consistent group.
# label_set is shared by a, b and c. `extra` adds genes that are labelled but
# not highlighted (panel b only).
draw_volcano <- function(tt, title, label_set, extra = character(0)) {
  lab <- tt %>%
    dplyr::filter(SYMBOL %in% c(label_set, extra)) %>%
    dplyr::mutate(is_hit = SYMBOL %in% label_set)

  # volcano_plot() draws its points opaque, which buries the gene labels. Dim
  # that layer in place rather than duplicating the helper from R/functions.R.
  p <- volcano_plot(tt, title = title, top_n = 0)
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
      p$layers[[i]]$aes_params$alpha <- FIG2$volc_alpha
    }
  }

  p +
    ggrepel::geom_text_repel(
      data = lab,
      aes(x = logFC, y = -log10(adj.P.Val), label = SYMBOL),
      inherit.aes = FALSE, size = FIG2$size_gene_lab,
      fontface = ifelse(lab$is_hit, "bold.italic", "italic"),
      colour = ifelse(lab$is_hit, "firebrick", "black"),
      min.segment.length = 0, box.padding = 0.3, max.overlaps = 30,
      segment.size = 0.2) +
    fig2_theme(aspect = 1)
}

# ---- c: CosMx vs Pelka logFC correlation ------------------------------------
build_fig2c <- function(cosmx_tt = cosmx_epi_tt, mmr_tt = mmr_epi_tt,
                        highlight, label_set) {
  joined <- mmr_tt %>%
    dplyr::select(SYMBOL, logFC_MMR = logFC, fdr_MMR = adj.P.Val) %>%
    dplyr::inner_join(
      cosmx_tt %>% dplyr::select(SYMBOL, logFC_CosMx = logFC, fdr_CosMx = adj.P.Val),
      by = "SYMBOL") %>%
    dplyr::mutate(
      Sig_Both  = fdr_MMR < 0.05 & fdr_CosMx < 0.05,
      Highlight = factor(ifelse(SYMBOL %in% highlight, "Significant in CosMx", "Other"),
                         levels = c("Other", "Significant in CosMx"))) %>%
    dplyr::arrange(Highlight)

  # Two definitions of "the significant genes", kept apart because they give
  # different numbers and the manuscript quotes the first:
  #   sig_cosmx -- FDR < 0.05 in CosMx only. This is what 03a used for the
  #                published r = 0.91 and is the set highlighted in a/b/c.
  #   sig_both  -- FDR < 0.05 in both datasets. A much smaller, stricter set.
  sig_cosmx <- dplyr::filter(joined, fdr_CosMx < 0.05)
  sig_both  <- dplyr::filter(joined, Sig_Both)

  r_of     <- function(d) if (nrow(d) > 2) cor(d$logFC_MMR, d$logFC_CosMx) else NA_real_
  agree_of <- function(d) if (nrow(d) > 0) mean(sign(d$logFC_MMR) == sign(d$logFC_CosMx)) else NA_real_

  stats <- list(
    n_all           = nrow(joined),
    r_all           = cor(joined$logFC_MMR, joined$logFC_CosMx),
    n_sig           = nrow(sig_cosmx),
    r_sig           = r_of(sig_cosmx),
    agree_sig       = agree_of(sig_cosmx),
    n_sig_both      = nrow(sig_both),
    r_sig_both      = r_of(sig_both),
    agree_sig_both  = agree_of(sig_both))

  # The same genes labelled on a and b; the purple points are every
  # CosMx-significant gene.
  lab <- dplyr::filter(joined, SYMBOL %in% label_set)

  p <- ggplot(joined, aes(x = logFC_MMR, y = logFC_CosMx, colour = Highlight)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75", linewidth = 0.4) +
    geom_point(size = 0.8, alpha = 0.7, shape = 16, stroke = 0) +
    scale_colour_manual(values = c("Other" = FIG2$cor_other,
                                   "Significant in CosMx" = FIG2$cor_sig)) +
    geom_smooth(method = "lm", colour = "black", se = FALSE, linewidth = 0.5) +
    ggrepel::geom_text_repel(
      data = lab, aes(label = SYMBOL), size = FIG2$size_gene_lab,
      fontface = "bold.italic", colour = "firebrick", min.segment.length = 0,
      box.padding = 0.4, max.overlaps = 30, show.legend = FALSE) +
    fig2_theme(aspect = 1) +
    theme(legend.position = "none") +
    labs(x = expression('scRNA-seq '~log[2]~' FC'),
         y = expression('CosMx '~log[2]~' FC'),
         title = "CosMx vs scRNA-seq",
         subtitle = sprintf("r = %.2f all; r = %.2f CosMx-sig. (n = %d)",
                            stats$r_all, stats$r_sig, stats$n_sig))

  list(plot = p, data = joined, stats = stats)
}

# ---- d: regenerative + CBC stem gene expression, both platforms -------------
# Genes measurable in both objects and significant in the tumour vs normal contrast.
select_stem_genes <- function() {
  shared <- intersect(rownames(cosmx_epi), rownames(mmr_epi))
  sets <- list("Regenerative stem" = regenerative_stem_cell_sig,
               "CBC stem"          = cbc_stem_cell_sig)

  # No significance filter: the panel shows the whole signature, so a gene that
  # does not move is as informative as one that does. The only requirement is
  # that both technologies measure it, since it is drawn for both.
  out <- lapply(sets, function(g) intersect(g, shared))

  for (n in names(out)) {
    missing <- setdiff(sets[[n]], shared)
    message(sprintf("Panel d, %s: %d of %d genes measured by both (%s)",
                    n, length(out[[n]]), length(sets[[n]]),
                    if (length(missing)) paste("not measured:", paste(missing, collapse = ", "))
                    else "all present"))
  }
  keep <- out[lengths(out) > 0]
  if (length(keep) == 0) stop("Panel d has no genes measured by both technologies.")
  keep
}

build_fig2d <- function() {
  feats <- select_stem_genes()
  dat <- dplyr::bind_rows(
    dot_data(cosmx_epi, feats, "CosMx"),
    dot_data(mmr_epi,   feats, "scRNA-seq"))

  # Significance is per dataset, from that dataset's tumour vs normal contrast.
  sig_lookup <- dplyr::bind_rows(
    cosmx_epi_tt %>% dplyr::transmute(Dataset = "CosMx", SYMBOL,
                                      sig = adj.P.Val < 0.05),
    mmr_epi_tt   %>% dplyr::transmute(Dataset = "scRNA-seq", SYMBOL,
                                      sig = adj.P.Val < 0.05))

  dat <- dat %>%
    dplyr::left_join(sig_lookup,
                     by = c("Dataset", "features.plot" = "SYMBOL")) %>%
    dplyr::mutate(sig = dplyr::coalesce(sig, FALSE))

  n_sig <- dat %>% dplyr::filter(sig) %>%
    dplyr::distinct(Dataset, features.plot) %>% dplyr::count(Dataset)
  message("Panel d, genes marked significant (* = FDR < 0.05 tumour vs normal):")
  print(n_sig)

  list(panel = draw_dot_panel(dat, "Regenerative and CBC stem genes",
                              facet_rows = TRUE, mark_sig = TRUE),
       genes = feats)
}

# ---- e: curated bar chart -----------------------------------------------
# Rows are the biological axis; bar outline colour marks ours vs published.
draw_gsea_bars <- function(dat = fgsea_final) {
  # "CosMx (T vs N Epi)" / "MMR Atlas (T vs N Epi)" are too long for the strip
  # at panel width and were being clipped.
  dat <- dat %>%
    dplyr::mutate(Dataset = factor(dplyr::recode(as.character(Dataset),
                                                 "CosMx (T vs N Epi)"     = "CosMx",
                                                 "MMR Atlas (T vs N Epi)" = "scRNA-seq"),
                                   levels = c("CosMx", "scRNA-seq")))
  ggplot(dat, aes(x = pathway_clean, y = NES, fill = FDR_Fill)) +
    geom_col(aes(colour = Signature_Group), width = 0.7, linewidth = 0.35) +
    coord_flip() +
    facet_grid(Category ~ Dataset, scales = "free_y", space = "free_y") +
    # FDR_Fill is -log10(FDR) for sets with FDR < 0.05, NA (grey) otherwise.
    scale_fill_gradient(low = FIG2$fdr_light, high = FIG2$fdr_dark,
                        na.value = "grey85", name = expression(-log[10]*"(FDR)"),
                        guide = guide_colourbar(direction = "horizontal",
                                                title.position = "top",
                                                title.hjust = 0.5,
                                                barwidth = unit(12, "mm"),
                                                barheight = unit(2, "mm"),
                                                order = 1)) +
    # drop = FALSE keeps all three sources in the legend, as in 05f.
    scale_colour_manual(values = FIG2$col_outline, name = "Gene set source",
                        drop = FALSE) +
    guides(colour = guide_legend(override.aes = list(fill = NA),
                                 title.position = "top", nrow = 1, order = 2)) +
    fig2_theme() +
    theme(panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.5),
          strip.background = element_rect(fill = "grey95", color = "black"),
          strip.text.y     = element_text(size = FIG2$size_strip, face = "bold", angle = 0),
          strip.text.x     = element_text(size = FIG2$size_strip, face = "bold"),
          # Fill bar above the source key, both left-aligned under the panel.
          legend.position  = "bottom", legend.box = "vertical",
          legend.box.just  = "left", legend.justification = "left") +
    labs(x = "Gene signature", y = "Normalised enrichment score (NES)",
         title = "Gene sets enriched in tumour\nvs normal epithelium") +
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.1)))
}

# ---- f: stem / foetal signature dot plots -----------------------------------
build_fig2f <- function() {
  dat <- dplyr::bind_rows(
    dot_data(mmr_epi, group_features_stem,  "scRNA-seq", group_by = "MMR_group"),
    dot_data(mmr_epi, group_features_fetal, "scRNA-seq", group_by = "MMR_group"))

  # Asterisk marks significance in the Pelka tumour vs normal contrast, not in
  # the Gut Cell Atlas contrast the genes were selected on.
  dat <- dat %>%
    dplyr::left_join(mmr_epi_tt %>% dplyr::transmute(SYMBOL, sig = adj.P.Val < 0.05),
                     by = c("features.plot" = "SYMBOL")) %>%
    dplyr::mutate(sig = dplyr::coalesce(sig, FALSE))

  message(sprintf("Panel f: %d of %d genes significant in the Pelka tumour vs normal contrast",
                  dplyr::n_distinct(dat$features.plot[dat$sig]),
                  dplyr::n_distinct(dat$features.plot)))

  n <- sum(lengths(group_features_stem)) + sum(lengths(group_features_fetal))
  # The asterisk is the OVERALL tumour vs normal result, not a per-MMR-group
  # test, so it is drawn once above the top row rather than per row.
  draw_dot_panel(dat, paste0("Stem and foetal signature genes by MMR status (top ",
                             n, ", limma t)"),
                 facet_rows = FALSE, mark_sig = TRUE, ylab = "MMR status")
}

# ---- per-sample reversion plot ---------------------------------------------
# Each Pelka sample scored on two axes: foetal enterocyte and adult enterocyte
# differentiation. Matched normal and tumour from one donor are joined by a line.
# Tumours split MMRp / MMRd.
MMR_DIR <- "./Results_paper/analyses/MMR_atlas_T_vs_N/"

build_reversion_panel <- function(dir = MMR_DIR,
                                  x_set = "Fetal_up", y_set = "Stem_down") {
  cpm_file <- file.path(dir, "Pseudobulk_log2_CPMs.csv")
  ann_file <- file.path(dir, "Pseudobulk_annotation.csv")
  for (fl in c(cpm_file, ann_file)) {
    if (!file.exists(fl)) stop("Missing ", fl, " -- run 05a first.")
  }

  cpm <- readr::read_csv(cpm_file, show_col_types = FALSE)
  ann <- readr::read_csv(ann_file, show_col_types = FALSE) %>%
    dplyr::filter(Manual_toplevel_pred == "Epi")

  # 05a writes the CPMs through data.frame(), which passes the column names
  # through make.names(); the annotation keeps the originals. Match on the
  # normalised form rather than assuming they are identical.
  ann$col <- make.names(ann$Sample_cell)
  keep <- intersect(ann$col, colnames(cpm))
  message(sprintf("Reversion panel: %d of %d epithelial samples matched to CPM columns",
                  length(keep), nrow(ann)))
  if (length(keep) < 4) stop("Too few samples matched between CPM and annotation.")
  ann <- ann %>% dplyr::filter(col %in% keep)

  mat <- as.matrix(cpm[, ann$col])
  rownames(mat) <- cpm$Gene

  sets <- lapply(gmt_stem_fetal[c(x_set, y_set)], function(x) x$genes)
  names(sets) <- c(x_set, y_set)
  scores <- GSVA::gsva(GSVA::ssgseaParam(mat, sets), verbose = FALSE)

  lab_of_set <- function(id) set_meta$label[match(id, set_meta$legacy_id)]

  dat <- data.frame(col = colnames(scores),
                    x = scores[x_set, ], y = scores[y_set, ],
                    stringsAsFactors = FALSE) %>%
    dplyr::left_join(ann, by = "col") %>%
    dplyr::mutate(Group = factor(ifelse(Sample_type == "N", "N", MMRStatus),
                                 levels = c("N", "MMRp", "MMRd")))

  paired <- dat %>% dplyr::count(Donor) %>% dplyr::filter(n == 2) %>% dplyr::pull(Donor)
  message(sprintf("Reversion panel: %d donors with matched normal and tumour", length(paired)))

  # Source data for the panel: one row per sample, the two scores plotted plus
  # the grouping used. Goes to the supplement alongside the figure.
  dat %>%
    dplyr::transmute(Sample = Sample_name, Donor, Sample_type, MMR_status = MMRStatus,
                     Group, matched_pair = Donor %in% paired,
                     !!paste0(lab_of_set(x_set), " score") := x,
                     !!paste0(lab_of_set(y_set), " score") := y) %>%
    dplyr::arrange(Group, Donor) %>%
    write_csv(paste0(pseudobulk_dir, "Figure2F_reversion_scores.csv"))

  ggplot(dat, aes(x = x, y = y)) +
    geom_line(data = dplyr::filter(dat, Donor %in% paired),
              aes(group = Donor), colour = "grey75", linewidth = 0.25) +
    geom_point(aes(colour = Group), size = 1.2, alpha = 0.9) +
    scale_colour_manual(values = FIG2$col_mmr, name = NULL) +
    fig2_theme(aspect = 1) +
    theme(legend.position = "bottom") +
    labs(x = paste0(lab_of_set(x_set), " score"),
         y = paste0(lab_of_set(y_set), " score"),
         title = "Per-sample reversion",
         subtitle = "lines join matched normal and tumour from one donor")
}

# ---- supplement: ours x published Jaccard cross-tab -------------------------
draw_overlap_heatmap <- function(J = cross_J, N = cross_N, axis = pub_axis_vec) {
  ha <- HeatmapAnnotation(
    Axis = axis, col = list(Axis = stem_cat_palette),
    annotation_name_gp = gpar(fontsize = FIG2$size_strip),
    annotation_legend_param = list(Axis = list(direction = "horizontal", nrow = 1,
                                               title_gp = gpar(fontsize = FIG2$size_legend_ttl),
                                               labels_gp = gpar(fontsize = FIG2$size_legend_txt))))
  Heatmap(J, name = "Jaccard",
          col = colorRamp2(c(0, max(J, 0.05)), c("white", FIG2$jaccard_high)),
          top_annotation = ha, cluster_rows = FALSE, cluster_columns = FALSE,
          row_names_gp = gpar(fontsize = FIG2$size_strip),
          column_names_gp = gpar(fontsize = FIG2$size_strip),
          column_names_rot = 45,
          heatmap_legend_param = list(direction = "horizontal",
                                      title_gp = gpar(fontsize = FIG2$size_legend_ttl),
                                      labels_gp = gpar(fontsize = FIG2$size_legend_txt)),
          cell_fun = function(j, i, x, y, w, h, fill) {
            grid.text(N[i, j], x, y, gp = gpar(fontsize = FIG2$size_legend_txt))
          },
          column_title = "Overlap with published stem / foetal signatures",
          column_title_gp = gpar(fontsize = FIG2$size_title))
}

# -----------------------------------------------------------------------------
# BUILD
# -----------------------------------------------------------------------------
# Returns every panel plus the assembled figure. No side effects.
build_figure2 <- function() {

  # Genes measured by both technologies; the only ones either volcano may label.
  shared_tt <- intersect(cosmx_epi_tt$SYMBOL, mmr_epi_tt$SYMBOL)

  # Every CosMx-significant gene colours the points in c; the strongest n_label
  # of them are the genes labelled on a, b and c alike.
  cosmx_sig <- cosmx_epi_tt %>% dplyr::filter(adj.P.Val < 0.05) %>% dplyr::pull(SYMBOL)
  label_set <- cosmx_epi_tt %>%
    dplyr::filter(adj.P.Val < 0.05, SYMBOL %in% shared_tt) %>%
    dplyr::arrange(adj.P.Val) %>%
    dplyr::slice_head(n = FIG2$n_label) %>%
    dplyr::pull(SYMBOL)
  message("Labelled on a, b and c: ", paste(label_set, collapse = ", "))

  a <- draw_volcano(cosmx_epi_tt, "CosMx", label_set)
  b <- draw_volcano(mmr_epi_tt,   "Pelka et al. scRNA-seq", label_set,
                    extra = FIG2$extra_labels)
  c_out <- build_fig2c(highlight = cosmx_sig, label_set = label_set)

  d_out <- build_fig2d()

  e <- draw_gsea_bars()

  g <- build_reversion_panel()
  f_panel <- build_fig2f()

  row_abc <- cowplot::plot_grid(a, b, c_out$plot, nrow = 1,
                                labels = c("a", "b", "c"),
                                label_size = FIG2$size_panel_lab)
  # d over the reversion plot in the left column, e alongside spanning both.
  col_de <- cowplot::plot_grid(d_out$panel, g, ncol = 1,
                               rel_heights = c(1, FIG2$rev_height),
                               labels = c("d", "f"),
                               label_size = FIG2$size_panel_lab)
  row_mid <- cowplot::plot_grid(col_de, e, nrow = 1, rel_widths = c(1, 1.3),
                                labels = c("", "e"),
                                label_size = FIG2$size_panel_lab)
  full <- cowplot::plot_grid(row_abc, row_mid, f_panel, ncol = 1,
                             rel_heights = c(1, 1.8, 1),
                             labels = c("", "", "g"),
                             label_size = FIG2$size_panel_lab)

  list(a = a, b = b, c = c_out$plot, c_stats = c_out$stats, c_data = c_out$data,
       d = d_out$panel, d_genes = d_out$genes,
       e = g, f = e, g = f_panel,
       overlap = draw_overlap_heatmap(),
       full = full)
}

# -----------------------------------------------------------------------------
# SAVE
# -----------------------------------------------------------------------------
save_figure2 <- function(p, plotdir = paste0(pseudobulk_dir, "Plots/"),
                         dotdir = dotplot_dir) {

  # Each save is isolated so one bad panel names itself and the rest still write,
  # rather than a bare grid error stopping the run with no indication of which
  # figure caused it.
  st <- new.env(parent = emptyenv())
  st$failed <- character(0)
  gg <- function(file, plot, w, h, dir = plotdir) {
    tryCatch(
      ggsave(paste0(dir, file), plot, width = w, height = h, units = "mm", device = "pdf"),
      error = function(e) {
        st$failed <- c(st$failed, file)
        message("FAILED to save ", file, ": ", conditionMessage(e))
        while (grDevices::dev.cur() > 1) grDevices::dev.off()
      })
  }

  gg("Figure2A_cosmx_volcano.pdf",              p$a,    FIG2$w_volc, FIG2$h_volc)
  gg("Figure2B_scrnaseq_volcano.pdf",           p$b,    FIG2$w_volc, FIG2$h_volc)
  gg("Figure2C_logFC_correlation.pdf",          p$c,    FIG2$w_volc, FIG2$h_volc)
  gg("Figure2D_regenerative_cbc_stem.pdf",      p$d,    FIG2$w_dot,  2 * FIG2$h_dot)
  gg("Figure2F_reversion.pdf",                  p$e,    70,          75)
  gg("Figure2E_gsea_bars.pdf",                  p$f,    FIG2$w_bars, FIG2$h_bars)
  gg("Figure2_full.pdf",                        p$full, FIG2$w_full, FIG2$h_full)

  gg("Epi_stem_and_foetal_signature_dotplots.pdf", p$g, FIG2$w_dot, 2 * FIG2$h_dot, dir = dotdir)

  pdf(paste0(plotdir, "Signature_overlap_ours_vs_published_Jaccard.pdf"),
      width = 3.5, height = 2.0)
  draw(p$overlap, heatmap_legend_side = "bottom",
       annotation_legend_side = "bottom", merge_legend = TRUE)
  dev.off()

  as.data.frame(p$c_stats) %>%
    write_csv(paste0(pseudobulk_dir, "Figure2C_correlation_stats.csv"))

  # Genes drawn in panel d, so the selection can be audited without re-running.
  tibble(set = rep(names(p$d_genes), lengths(p$d_genes)),
         SYMBOL = unlist(p$d_genes, use.names = FALSE)) %>%
    write_csv(paste0(pseudobulk_dir, "Figure2D_genes.csv"))

  if (length(st$failed) > 0) {
    warning(length(st$failed), " figure(s) did not save: ",
            paste(st$failed, collapse = ", "))
  } else {
    message("All Figure 2 outputs saved to ", plotdir)
  }
  invisible(st$failed)
}

# -----------------------------------------------------------------------------
# Preview one panel at a time; the assembled figure needs a device the size of
# the saved PDF.
preview_figure2 <- function(p, panel = "e") {
  tryCatch(print(p[[panel]]),
           error = function(e)
             message("Device too small for panel '", panel, "': ", conditionMessage(e),
                     "\nOpen ", pseudobulk_dir, "Plots/Figure2_full.pdf instead."))
}

figure2 <- build_figure2()

message(sprintf(paste0("Figure 2c: all genes r = %.2f (n = %d); ",
                       "CosMx-significant r = %.2f (n = %d), %.0f%% same direction; ",
                       "significant in both r = %.2f (n = %d), %.0f%% same direction"),
                figure2$c_stats$r_all, figure2$c_stats$n_all,
                figure2$c_stats$r_sig, figure2$c_stats$n_sig, 100 * figure2$c_stats$agree_sig,
                figure2$c_stats$r_sig_both, figure2$c_stats$n_sig_both,
                100 * figure2$c_stats$agree_sig_both))

save_figure2(figure2)


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

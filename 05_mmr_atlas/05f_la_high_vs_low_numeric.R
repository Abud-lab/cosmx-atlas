# =============================================================================
# 05_mmr_atlas/05f_la_high_vs_low_numeric.R
# Stage: 05 MMR atlas -- TLS high vs low (numeric/boxplots)
# -----------------------------------------------------------------------------
# PURPOSE : Numeric/boxplot companion to 05e for TLS-associated genes.
# INPUTS  : REF_MMR_ATLAS; fit object from 05e
# OUTPUTS : boxplots and numeric summaries for TLS contrast; Plots/GSEA barplot.pdf
# FIGURES : Fig 5B (Plots/GSEA barplot.pdf), Fig 5C (per-gene plots); Table S9
#           (Compiled_toptables_significant_genes.csv). Epithelial toptable = naive
#           CD4+ T-cell response signature (12b, 13a, 14a).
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
library(rstatix)
library(ggrepel)
library(cowplot)
library(GSVA)
library(fgsea)

# Source the R functions I have created
source(file.path(CODE_ROOT, "R/functions.R"))

# Set a homedir for the analysis so as to no use hardcoded file paths
setwd(PROJECT_ROOT)
pseudobulk_dir <- "./Results_paper/analyses/MMR_atlas_TLS_numeric/"

system(paste0("mkdir -p ", pseudobulk_dir, "/Plots"))
system(paste0("mkdir -p ", pseudobulk_dir, "/Tables"))

# Read in the MMR atlas with logtransformed counts
mmr_atlas <- qread(REF_MMR_ATLAS)

# Take a loot at the MMR atlas and see if you can do any better
# with processing
mmr_atlas$Sample_name <- mmr_atlas$PatientTypeID
mmr_atlas@assays$RNA@data[1:20,1:20]
mmr_atlas$Manual_toplevel_pred <- mmr_atlas$clMidwayPr

# Study annotations
unique(mmr_atlas$clMidwayPr)

cTNI02_tab <- mmr_atlas@meta.data %>%
  select(Sample_name = PatientTypeID, cl295v11SubFull, MMRStatus, Age, TissueSiteSimple) %>%
  mutate(T_N = gsub(".*_", "", Sample_name)) %>%
  mutate(MMRStatus = replace(MMRStatus, is.na(MMRStatus), "Normal sample")) %>%
  mutate(iscTNI02 = ifelse(cl295v11SubFull == "cTNI02 (CD4+ IL7R+SELL+)", 1, 0)) %>%
  group_by(Sample_name, MMRStatus) %>%
  mutate(Total = n()) %>%
  group_by(Sample_name, Total, MMRStatus, Age) %>%
  summarise(Total_cTNI02 = sum(iscTNI02)) %>%
  ungroup() %>%
  mutate(Pct_cTNI02 = Total_cTNI02/Total*100) %>%
  mutate(MMRStatus = factor(MMRStatus, levels = c("Normal sample", "MMRp", "MMRd"))) %>%
  group_by(MMRStatus) %>%
  mutate(Mean_cTNI02_pct = mean(Pct_cTNI02)) %>%
  ungroup()

# Save the target cell tab
write_csv(cTNI02_tab, paste0(pseudobulk_dir, "Tables/MMR atlas cTNI02 pcts.csv"))

hist(cTNI02_tab$Pct_cTNI02)

stat.test <- cTNI02_tab %>%
  wilcox_test(Pct_cTNI02 ~ MMRStatus) %>%
  add_significance()
stat.test

Figure_4_a <- ggplot(data = cTNI02_tab, aes(x = MMRStatus, y = Pct_cTNI02)) +
  geom_boxplot(outlier.alpha = 0) +
  geom_jitter(height = 0, width = 0.3) +
  labs(x = "MMR status", y = "Percent cTNI02 (CD4+)") +
  blank_theme +
  geom_hline(yintercept = 2, linetype = 2)

Figure_4_a

save <- paste0(pseudobulk_dir, "/Plots/Per sample cell cTNI02 proportion.pdf")
ggsave(filename = save, plot = Figure_4_a, width = 4, height = 4)

# Grab the percentages to join with the single-cell annotation
cTNI02_pcts <- cTNI02_tab %>%
  select(Sample_name, Pct_cTNI02)

to_bulk_anno <- mmr_atlas@meta.data %>%
  dplyr::select(Barcode = sampleID, Manual_toplevel_pred, Sample_name = PatientTypeID,
                Sample_type = SPECIMEN_TYPE, MMRStatus, Sex, TumorStage, TissueSiteSimple) %>%
  mutate(T_N = gsub(".*_", "", Sample_name)) %>%
  mutate(Sample_cell = paste0(Sample_name, "_", Manual_toplevel_pred)) %>%
  filter(T_N == "T") %>%
  left_join(cTNI02_pcts, by = "Sample_name")

# Keep only conditions where we have a decent number of cells
to_drop <- to_bulk_anno %>%
  group_by(Sample_cell, Sample_type, T_N) %>%
  summarise(count = n()) %>%
  ungroup()

keep <- to_drop %>%
  filter(count >= 10) %>%
  filter(!grepl("_NA", Sample_type))

to_bulk_anno <- to_bulk_anno %>%
  filter(Sample_cell %in% keep$Sample_cell)

# Plot the niche composition of each sample
cell_type_counts <- to_bulk_anno %>%
  group_by(Sample_name, Sample_type, Manual_toplevel_pred) %>%
  summarise(count = n()) %>%
  group_by(Sample_name) %>%
  mutate(total = sum(count)) %>%
  ungroup() %>%
  mutate(Pct = count/total*100) %>%
  arrange(-Pct) %>%
  dplyr::rename(Count = count, Total_cells_per_sample = total, Percent_total_cells = Pct) %>%
  write_csv(paste0(pseudobulk_dir, "Sample_compositions.csv"))

# Get a big vector of different colours
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))

# Cell type composition plot
plt <- ggplot(data = cell_type_counts, aes(x = Sample_name, y = Percent_total_cells, fill = Manual_toplevel_pred)) +
  geom_bar(stat = "identity") +
  facet_wrap(~Sample_type, scales = "free_x") +
  labs(x = "Sample", y = "Percent of total", fill = "Niche") +
  blank_theme +
  scale_fill_manual(values = col_vector) +
  guides(fill = guide_legend(ncol = 2)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

plt

save <- paste0(pseudobulk_dir, "/Plots/Per sample cell type composition.pdf")
ggsave(filename = save, plot = plt, width = 8, height = 5)

# Get the raw counts
pb_counts <- mmr_atlas@assays$RNA@counts

# Get the number of samples to test
nums <- 1:length(unique(to_bulk_anno$Sample_cell))

# Parallelise making pseudobulk counts
pb_list <- mclapply(X = nums, FUN = get_pb, to_bulk_anno, aggr_col = "Sample_cell", mc.cores = 15)

# Bind the PB counts
bound <- bind_cols(pb_list)

bound[1:5,1:5]

saveRDS(bound, paste0(pseudobulk_dir, "bound_counts.rds"))
bound <- readRDS(paste0(pseudobulk_dir, "bound_counts.rds"))

# Convert back to a matrix
bound_counts <- bound %>%
  dplyr::select(-Gene) %>%
  as.matrix()
rownames(bound_counts) <- bound$Gene

# See how many cell types x samples we've ended up with
dim(bound_counts)

# Make a condensed annotation for the PB
condensed_SC_anno <- to_bulk_anno %>%
  dplyr::select(-Barcode) %>%
  distinct(Sample_cell, .keep_all = T)

bulk_anno <- data.frame(Sample_cell = colnames(bound_counts), check.names = F) %>%
  left_join(condensed_SC_anno, by = "Sample_cell") %>%
  mutate(Donor = gsub("_T|_N", "", Sample_name)) %>%
  mutate(Sample_type_cell = paste0(Sample_type, "_", Manual_toplevel_pred)) %>%
  mutate(log2_cTNI02 = log2(Pct_cTNI02 + 0.1)) %>%
  filter(Manual_toplevel_pred != "Schwann") %>%
  # Save the Pseudobulk annotation
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

bulk_anno <- read_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

# Make a DGElist
rnaseq <- DGEList(bound_counts[,bulk_anno$Sample_cell])

# Remove weird characters
rownames(rnaseq) <- gsub("\\+", "_pos_", rownames(rnaseq))
colnames(rnaseq) <- gsub("\\+", "_pos_", colnames(rnaseq))
colnames(rnaseq) <- gsub("\\'|-|\\(|\\)", "_", colnames(rnaseq))
bulk_anno$Sample_cell <- gsub("\\+", "_pos_", bulk_anno$Sample_cell)

# Sanity check
sum(colnames(rnaseq) == bulk_anno$Sample_cell) == length(bulk_anno$Sample_cell)

bulk_relevant <- bulk_anno %>%
  select(Sample_cell, Sample_name, Cell_type = Manual_toplevel_pred, log2_cTNI02, MMRStatus,TissueSiteSimple, Sex)

table(bulk_anno$MMRStatus, bulk_anno$TissueSiteSimple)

design <- model.matrix(~0 + Manual_toplevel_pred + Manual_toplevel_pred:log2_cTNI02 + 
                         Manual_toplevel_pred:MMRStatus + Manual_toplevel_pred:TissueSiteSimple + 
                         Sex, data = bulk_anno)

is.fullrank(design)

# Neaten up design row and colnames
colnames(design) <- gsub("Manual_toplevel_pred|\\+", "", colnames(design))
colnames(design) <- gsub("\\'|-|\\(|\\)", "_", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

# Filter
keep <- rowSums(cpm(rnaseq)>1)>(0.05 * nrow(design))
table(keep)
rnaseq <- rnaseq[keep,, keep.lib.sizes=FALSE]

rnaseq <- calcNormFactors(rnaseq)

# No need to filter as all probes are expressed from single-cell
# Get the TMM normalised CPMs in case anyone wants to work with it
cpm <- edgeR::cpm(rnaseq, log =T) %>%
  data.frame() %>%
  rownames_to_column("Gene") %>%
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_log2_CPMs.csv"))

# Do a glimma MDS of batch removed counts
system(paste0("mkdir -p ", pseudobulk_dir,"glimma/mds/"))

# Save and MDS plot per cell type
for(celltype in unique(bulk_anno$Manual_toplevel_pred)){
  
  print(celltype)
  
  mds_save <- paste0(pseudobulk_dir,"glimma/mds/", celltype, "_MDS.html")
  
  # Filter down to just one cell type
  rseq_filt <- rnaseq[,grepl(celltype, colnames(rnaseq))]
  
  if(ncol(rseq_filt) < 3){
    next
  }
  
  htmlwidgets::saveWidget(glimmaMDS(rseq_filt, groups = bulk_anno[grepl(celltype, colnames(rnaseq)),],
                                    labels = bulk_anno$donor_sampletype_cell[grepl(celltype, colnames(rnaseq))]), mds_save)
}

# Normalise and fit linear model
fit <- voomLmFit(rnaseq, design = design,
                 block = bulk_anno$Sample_name,
                 sample.weights = T,
                 plot = T)

saveRDS(fit, paste0(pseudobulk_dir, "fit.rds"))
#fit <- readRDS(paste0(pseudobulk_dir, "fit.rds"))

colnames(design)

fit.cont <- eBayes(fit)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F) %>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3) %>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig"))) %>%
  arrange(`Direction if significant`, `Number of genes`) %>%
  write_csv(paste0(pseudobulk_dir, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig") %>%
  filter(`Number of genes` > 2) %>%
  filter(grepl("\\:", Contrast)) %>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1)) %>%
  arrange(`Direction if significant`, -`Number of genes`) %>%
  mutate(Contrast = gsub("_", " ", Contrast)) %>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

de_genes <- ggplot(data = plot_summary, aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`)) +
  geom_bar(stat = "identity") +
  labs(fill = "Direction") +
  blank_theme +
  theme(legend.key.size = unit(4, 'mm')) +
  scale_fill_manual(values = c("red", "blue"))

de_genes

# Make the output directory
system(paste0("mkdir -p ", pseudobulk_dir, "/toptables/"))

VOL <- paste0(pseudobulk_dir, "glimma/volcano/")
system(paste0("mkdir -p ", VOL))

# Get all the toptables
for(contrast in colnames(design)){
  
  if(!grepl("\\:log2_cTNI02", contrast)){
    next()
  }
  
  output <- paste0(pseudobulk_dir, "toptables/", contrast, ".csv")
  
  # Get back to just the cell type
  cont_first <- gsub("\\:log2_cTNI02", "", contrast)
  
  toptable <- topTable(fit.cont, coef=contrast, sort.by="p", number = Inf) %>%
    rownames_to_column("SYMBOL") %>%
    mutate(cell_type = cont_first) %>%
    write_csv(output)
  
  bulk_filt <- bulk_anno %>%
    filter(Manual_toplevel_pred == cont_first) %>%
    arrange(log2_cTNI02)
  
  rnaseq_filt <- rnaseq[,bulk_filt$Sample_cell]
  v_filt = fit$EList$E[,bulk_filt$Sample_cell]
  
  vol_save <- paste0(pseudobulk_dir, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast, main = gsub("_"," ",contrast),
                                        dge = rnaseq_filt, groups = round(bulk_filt$log2_cTNI02, digits = 3)), vol_save)
  
}

# Delete extra glimma files
system(paste0("rm -r ", pseudobulk_dir, "glimma/*/*_files"))

# Compile the toptables to compare with CPDB
all_toptables <- list.files(paste0(pseudobulk_dir, "toptables/"), full.names = T)

tt_list <- list()
for(i in 1:length(all_toptables)){
  
  contrast <- gsub(".csv", "", basename(all_toptables[i]))
  
  tt <- read_csv(all_toptables[i]) %>%
    mutate(contrast = contrast)
  
  tt_list[[i]] <- tt
  
}

# Compile toptables and save the significant results
toptables_compiled <- bind_rows(tt_list)

toptables_signif <- toptables_compiled %>%
  filter(adj.P.Val < 0.05) %>%
  arrange(adj.P.Val) %>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

# Gene set collections
gsea_gmt_dir <- MSIGDB_DIR
collections <- list.files(gsea_gmt_dir, full.names = T,pattern = "*.symbols.gmt")
# Keep only some collections
keep <- c(31,24)
collections <- collections[keep]
# Add on my fetal signature
collections <- c(collections,file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt"))

# Make a directory
system(paste0("mkdir -p ", pseudobulk_dir,"gsea/camera/"))
system(paste0("mkdir -p ", pseudobulk_dir,"gsea/fry/"))

# Read published oncofetal gene sets
onf_gs <- read_csv(PUBLISHED_GENE_SETS)

onf_gs_list <- list(ISC = onf_gs$`Merlos-Suarez ISC`,OnF = onf_gs$`Mzoughi (OnF)`, RSC = onf_gs$`Vasquez RSC`)

# Combine all collections together for correct FDR estimation
gene_set_list <- list()
for(collection in collections){
  print(collection)
  
  collection_name <- gsub(".Hs.symbols.gmt|.gmt","", basename(collection))
  
  gene_set <- quiet(GSA.read.gmt(collection))
  gene_set_formatted <- gene_set$genesets
  names(gene_set_formatted) <- gene_set$geneset.names
  
  gene_set_list <- c(gene_set_list, gene_set_formatted)
  
}

# Read the published lists as well. 05d did this and 05f did not, so the
# published sets were never scored here and could not appear on the barplot.
published_sigs <- read_csv(file.path(dirname(MSIGDB_DIR), "Publsihed gene sets.csv"),
                           show_col_types = FALSE) %>%
  dplyr::rename(Merlos_Suarez_ISC = `Merlos-Suarez ISC`, Mzoughi_OnF = `Mzoughi (OnF)`,
                Vasquez_RSC = `Vasquez RSC`, Munoz_Mouse_ISC = `Mouse ISC`,
                Ayyaz_Mouse_REVsc = `Mouse REVsc`, Mustata_Mouse_Fetal = `Mouse fetal (Musata)`,
                Moorman_Fetal = Ganesh_trim1_vs_trim2)

colnames(published_sigs) <- gsub("_", " ", colnames(published_sigs))
pub_list <- list()
for(col_name in colnames(published_sigs)) {
  genes <- toupper(na.omit(published_sigs[[col_name]]))
  pub_list[[col_name]] <- genes[genes != ""]
}

gene_set_list <- c(gene_set_list, onf_gs_list, pub_list)

conts <- colnames(design)[grepl("\\:log2", colnames(design))]

indexed <- ids2indices(gene.sets = gene_set_list, identifiers = rownames(rnaseq$counts), remove.empty=TRUE)

# Run GSEA utilizing voom weights, sample weights, and the blocking correlation
mclapply(X = conts, 
         FUN = run_GSEA_all, 
         y = fit$EList,                         # Pass the full EList to retain weights
         design = design, 
         pseudobulk_dir = pseudobulk_dir, 
         indexed = indexed,
         block = bulk_anno$Sample_name,         # Provide the repeated-measures block
         correlation = fit$correlation,         # Provide the intra-block correlation from the fit
         mc.cores = 12)

# Save some gene sets to to plot/to use as DE in other datasets
# Compile the camera results
all_camera <- list.files(paste0(pseudobulk_dir,"gsea/camera/"), full.names = T)

clist <- list()
for(i in 1:length(all_camera)){
  
  contrast <- gsub("\\.csv", "", basename(all_camera[i]))
  
  tt <- read_csv(all_camera[i], col_types = cols(.default = "c")) %>%
    mutate(contrast = contrast) %>%
    select(-Contrast)
  
  clist[[i]] <- tt
  
}

# Compile toptables and save the significant results
camera_compiled <- bind_rows(clist) %>%
  mutate(FDR = as.numeric(FDR)) %>%
  arrange(FDR) %>%
  # Fix the cell type naming 
  mutate(cell_type = gsub("\\:log2_cTNI02", "", contrast)) %>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))

# Save some gene sets to to plot/to use as DE in other datasets
# Compile the fry results
all_fry <- list.files(paste0(pseudobulk_dir,"gsea/fry/"), full.names = T)

flist <- list()
for(i in 1:length(all_fry)){
  
  contrast <- gsub("\\.csv", "", basename(all_fry[i]))
  
  tt <- read_csv(all_fry[i], col_types = cols(.default = "c")) %>%
    mutate(contrast = contrast) %>%
    select(-Contrast)
  
  flist[[i]] <- tt
  
}

# Compile toptables and save the significant results
fry_compiled <- bind_rows(flist) %>%
  mutate(FDR = as.numeric(FDR)) %>%
  arrange(FDR) %>%
  # Fix the cell type naming 
  mutate(cell_type = gsub("\\:log2_cTNI02", "", contrast)) %>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_fry.csv"))

# Make a directory for fgsea
system(paste0("mkdir -p ", pseudobulk_dir, "gsea/fgsea/"))

fgsea_results_list <- list()

# Get unique contrasts from the compiled toptables
unique_contrasts <- unique(toptables_compiled$contrast)

for(cont in unique_contrasts){
  
  # 1. Filter toptable for the specific contrast
  tt_sub <- toptables_compiled %>%
    filter(contrast == cont) %>%
    filter(!is.na(t)) %>%
    filter(!is.na(SYMBOL)) %>%
    distinct(SYMBOL, .keep_all = TRUE) # Remove duplicate symbols if any exist
  
  # 2. Create the ranked list: named numeric vector based on t-statistic
  ranks <- tt_sub$t
  names(ranks) <- tt_sub$SYMBOL
  
  # Sort ranks in decreasing order (required by fgsea)
  ranks <- sort(ranks, decreasing = TRUE)
  
  # 3. Run fgsea (fgseaMultilevel is the modern, faster implementation)
  # NOTE: fgseaMultilevel returns NA pval/NES for pathways that are not enriched
  # enough for it to estimate a p-value (it targets small p-values). Those sets
  # are tested but cannot be plotted -- see the !is.na(NES) filter below.
  set.seed(42)                                   # fgsea permutations are stochastic
  fgsea_res <- fgseaMultilevel(pathways = gene_set_list,
                               stats = ranks,
                               minSize = 10,
                               maxSize = 5000,
                               nPermSimple = 10000)   # stable estimates for gene sets with unbalanced stats
  
  # 4. Format and save
  # Convert leadingEdge list to character string for CSV saving
  fgsea_formatted <- fgsea_res %>%
    as_tibble() %>%
    arrange(padj) %>%
    mutate(leadingEdge = sapply(leadingEdge, paste, collapse=",")) %>%
    mutate(contrast = cont) %>%
    mutate(cell_type = gsub("\\:log2_cTNI02", "", cont)) 
  
  write_csv(fgsea_formatted, paste0(pseudobulk_dir, "gsea/fgsea/", cont, "_fgsea.csv"))
  
  fgsea_results_list[[cont]] <- fgsea_formatted
}

# Compile toptables and save the significant results
fgsea_compiled <- bind_rows(fgsea_results_list) %>%
  arrange(padj) %>%
  filter(padj < 0.05) %>%
  write_csv(paste0(pseudobulk_dir, "Compiled_gene_sets_fgsea.csv"))

cpm_mat <- edgeR::cpm(rnaseq, log =T)

# -------------------------------------------------------------------------
# PLOTTING FUNCTION FOR cTNI02
# -------------------------------------------------------------------------
plot_gene_vs_cTNI02_single <- function(cpm, gene, cell_type_interest, bulk_anno, toptables_compiled, outdir) {
  
  system(paste0("mkdir -p ", outdir))
  
  limma_stats <- toptables_compiled %>%
    filter(SYMBOL == gene, cell_type == cell_type_interest)
  
  if(nrow(limma_stats) > 0) {
    stats_label <- paste0("logFC ", round(limma_stats$logFC[1], 2),
                          "\nFDR ", signif(limma_stats$adj.P.Val[1], 2))
  } else {
    stats_label <- "No DE stats"
  }
  
  plot_data <- cpm[gene, , drop = FALSE] %>%
    data.frame(check.names = FALSE) %>%
    t() %>%
    data.frame() %>%
    rownames_to_column("Sample_cell") %>%
    dplyr::rename(CPM = 2) %>%
    left_join(bulk_anno, by = "Sample_cell") %>%
    filter(Manual_toplevel_pred == cell_type_interest)
  
  plt <- ggplot(data = plot_data, aes(x = log2_cTNI02, y = CPM, color = Manual_toplevel_pred)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.5) +
    annotate("text", x = -Inf, y = Inf, label = stats_label,
             hjust = -0.1, vjust = 1.1, size = 1.8, colour = "grey20", lineheight = 0.9) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
    scale_color_manual(values = cell_type_colors) +
    blank_theme +
    theme(legend.position = "none") +
    labs(
      x = NULL,
      y = NULL,
      title = bquote(italic(.(gene)) ~ .(paste0("(", cell_type_interest, ")")))
    )
  
  # Standalone PDF keeps its own axis titles
  save_path <- paste0(outdir, "/", gene, "_vs_log2_cTNI02_", cell_type_interest, ".pdf")
  ggsave(filename = save_path,
         plot = plt + labs(x = expression('Log'[2]*' cTNI02 proportion'),
                           y = expression('Log'[2]*' CPM')),
         width = 50, height = 55, units = "mm")
  
  plt
}

# -------------------------------------------------------------------------

plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "CXCL14", 
  cell_type_interest = "Fibro", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p1 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "ADH1C", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p2 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "ZG16", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p3 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "PIGR", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p4 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "MADCAM1", 
  cell_type_interest = "Endo", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p5 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "ACKR1", 
  cell_type_interest = "Endo", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

p6 <- plot_gene_vs_cTNI02_single(
  cpm = cpm_mat, 
  gene = "HMGN1", 
  cell_type_interest = "B", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

panels <- plot_grid(plotlist = list(p1, p2, p3, p4, p5, p6), ncol = 2,
                    align = "hv", axis = "tblr")

y_lab <- ggdraw() + draw_label(expression('Log'[2]*' CPM'), angle = 90, size = 7)
x_lab <- ggdraw() + draw_label(expression('Log'[2]*' cTNI02 proportion'), size = 7)

grid <- plot_grid(y_lab, panels, ncol = 2, rel_widths = c(0.04, 1))
grid <- plot_grid(grid, x_lab, ncol = 1, rel_heights = c(1, 0.04))

outdir <- paste0(pseudobulk_dir, "/Plots/")
save_path <- paste0(outdir, "/key_genes_grid_vs_log2_cTNI02.pdf")
ggsave(filename = save_path, plot = grid, width = 90, height = 135, units = "mm")


for_bp <- toptables_compiled %>%
  filter(contrast == "Epi:log2_cTNI02") %>%
  arrange(t)

# Stem_up / Stem_down are the current names for what used to be
# Stem_up/down in the old Fetal_gene_sigs.gmt.
indexed_bp <- ids2indices(gene.sets = gene_set_list, identifiers = for_bp$SYMBOL, remove.empty=TRUE)
stopifnot(all(c("Stem_up", "Stem_down") %in% names(indexed_bp)))

# Make some barcode plots of some key gene sets
pdf(paste0(pseudobulk_dir, "Plots/", "T_cTNI02_stem.pdf"), width = 9, height = 6)

t_stats <- for_bp$t
names(t_stats) <- for_bp$SYMBOL

# barcodeplot() wants row indices, which is what ids2indices returns; the gene
# symbols in gene_set_list are not what it expects.
barcodeplot(statistics = t_stats,
            index  = indexed_bp$Stem_up,
            index2 = indexed_bp$Stem_down,
            main = "Change with cTNI02 infiltration\nAdult intestinal stem cell vs adult enterocyte differentiation")
dev.off()

# ---------------------------------------------------------
# GSEA BARPLOT -- ENRICHMENT WITH IL7R+SELL+ CD4 T INFILTRATION
# ---------------------------------------------------------
# Set categories and label tidying, kept identical to Figure 2. GO and hallmark
# terms get their collection prefix stripped (the facet strip already says which
# collection it is) and sentence case applied.
SET_CATEGORY_LEVELS <- c("Maturation", "Foetal / oncofoetal", "Revival / regenerative",
                         "Differentiation", "CBC / LGR5 stem", "Hallmark", "GO", "Other")

set_category <- function(x) dplyr::case_when(
  grepl("^HALLMARK_", x)     ~ "Hallmark",
  grepl("^GO(BP|CC|MF)_", x) ~ "GO",
  TRUE                       ~ "Other")

# GO terms keep their ontology class on the label ("BP: Aerobic respiration")
# since the facet strip only says GO. Everything else drops its collection
# prefix and takes sentence case.
tidy_set_label <- function(x) {
  cls <- ifelse(grepl("^GO(BP|CC|MF)_", x), sub("^GO(BP|CC|MF)_.*$", "\\1", x), NA_character_)
  y <- sub("^(HALLMARK|GOBP|GOCC|GOMF|KEGG|REACTOME|WP)_", "", x)
  y <- tolower(gsub("_", " ", y))
  y <- paste0(toupper(substring(y, 1, 1)), substring(y, 2))
  ifelse(is.na(cls), y, paste0(cls, ": ", y))
}

# Ported from Paper_code_V3/"MMR atlas LA high vs low numeric.R" (~line 625),
# which was the only place this panel was made. Set names and the provenance
# colouring follow Figure 2 via Gene_set_labels.csv, written by 04a.
gene_set_labels <- read_csv(file.path(MSIGDB_DIR, "Gene_set_labels.csv"),
                            show_col_types = FALSE)%>%
  mutate(label = replace(label, label == "Adult enterocyte", "Adult enterocyte vs foetal enterocyte"))%>%
  mutate(label = replace(label, label == "Adult enterocyte differentiation", "Adult enterocyte vs adult stem"))%>%
  mutate(label = replace(label, label == "Adult intestinal stem cell", "Adult stem vs adult enterocyte"))%>%
  mutate(label = replace(label, label == "Foetal enterocyte", "Foetal enterocyte vs adult enterocyte"))%>%
  mutate(category = replace(category,   grepl("Adult enterocyte vs adult stem", label), "Differentiation"))%>%
  mutate(category = replace(category,   grepl("Adult enterocyte vs foetal enterocyte", label), "Maturation"))
# Which published sets to show. The archive block used colnames(published_sigs),
# which does not exist in this script; the shared table is the equivalent and
# already excludes Merlos-Suarez.
published_shown <- gene_set_labels$pathway[gene_set_labels$source == "Published stem / foetal"]

FGSEA_epi <- read_csv("./Results_paper/analyses/MMR_atlas_TLS_numeric/gsea/fgsea/Epi:log2_cTNI02_fgsea.csv")
top_10_pathways <- FGSEA_epi$pathway[1:10]

top_10_pathways <- c(published_shown,
                     "Stem_down",
                     "Stem_up",
                     "Fetal_down",
                     "Fetal_up",
                     top_10_pathways
)%>%
  unique()

# Merlos-Suarez reaches fgsea twice: as "Merlos Suarez ISC" via pub_list and as
# the alias "ISC" via onf_gs_list. Excluded from the barplot only -- it is still
# scored, so the FDRs of every other set are unchanged.
# Merlos-Suarez, plus the eight derived sets that are not the four the paper
# reports. They are scored, but only the Figure 2 four are shown, so this panel
# and Figure 2 name the same signatures.
BARPLOT_DROP <- c("Merlos Suarez ISC", "Merlos_Suarez_ISC", "ISC",
                  "Pan_Fetal_vs_Adult_up", "Pan_Fetal_vs_Adult_down",
                  "Fetal_vs_Adult_Goblet_up", "Fetal_vs_Adult_Goblet_down",
                  "Fetal_vs_Adult_Stem_up", "Fetal_vs_Adult_Stem_down",
                  "Trim_2_vs_trim_1_up", "Trim_2_vs_trim_1_down")
top_10_pathways <- setdiff(top_10_pathways, BARPLOT_DROP)

FGSEA_epi <- FGSEA_epi%>%
  filter(pathway %in% top_10_pathways)%>%
  mutate(padj = replace(padj, padj > 0.01, NA))%>%
  # Drop sets where NES could not be calculated
  filter(!is.na(NES))%>%
  # Custom stem/foetal sets take the labels used in Figure 2; GO and hallmark
  # terms keep the tidied MSigDB name.
  left_join(gene_set_labels, by = "pathway") %>%
  mutate(source        = replace_na(source, "MSigDB"),
         category      = ifelse(!is.na(category), category, set_category(pathway)),
         pathway_clean = ifelse(!is.na(label), label, tidy_set_label(pathway))) %>%
  mutate(pathway_clean = str_wrap(pathway_clean, width = 50)) %>%
  # One row per set before building the factor: duplicate labels would give
  # duplicate factor levels, which is an error.
  distinct(pathway_clean, .keep_all = TRUE) %>%
  mutate(category = factor(category, levels = SET_CATEGORY_LEVELS)) %>%
  # Sort by category then NES, then lock the level order in, as in Figure 2
  arrange(category, NES) %>%
  mutate(pathway_clean = factor(pathway_clean, levels = unique(pathway_clean)),
         source = factor(source, levels = c("This study (Gut Cell Atlas)",
                                            "Published stem / foetal", "MSigDB")))

plt_bar <- ggplot(FGSEA_epi, aes(x = pathway_clean, y = NES, fill = -log10(padj))) +
  geom_col(aes(colour = source), width = 0.7, linewidth = 0.35) +
  scale_colour_manual(values = c("This study (Gut Cell Atlas)" = "#cc4c02",
                                 "Published stem / foetal"     = "#1f78b4",
                                 "MSigDB"                      = "grey35"),
                      name = NULL, drop = FALSE) +
  guides(colour = guide_legend(override.aes = list(fill = NA))) +
  coord_flip() +
  facet_grid(category ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(
    low = "#fed98e",
    high = "#cc4c02",
    na.value = "grey85",
    name = "-log10(FDR)",
    guide = guide_colorbar(direction = "horizontal", title.position = "top", title.hjust = 0.5)
  ) +
  blank_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    strip.background = element_rect(fill = "grey95", color = "black"),
    strip.text.x = element_text(face = "bold"),
    # Horizontal, as in Figure 2: facet_grid(category ~ .) rotates the right-hand
    # strip 90 degrees by default.
    strip.text.y = element_text(face = "bold", angle = 0),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(3, "mm")
  ) +
  labs(
    x = "Gene signature",
    y = "Normalised enrichment score (NES)",
    title = "Enrichment with CD4+ IL7R+SELL+ infiltration"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1)))

print(plt_bar)

ggsave(plot = plt_bar, filename = paste0(pseudobulk_dir, "Plots/GSEA barplot.pdf"),
       width = 100, height = 100, units = "mm")


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

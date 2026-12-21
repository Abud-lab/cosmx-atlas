# =============================================================================
# 05_mmr_atlas/05d_granulocyte_high_vs_low_numeric.R
# Stage: 05 MMR atlas -- granulocyte high vs low (numeric/boxplots)
# -----------------------------------------------------------------------------
# PURPOSE : Numeric/boxplot + barcode-plot companion to 05c: per-gene expression boxplots and GSEA barcode plots for the granulocyte contrast.
# INPUTS  : REF_MMR_ATLAS; fit object from 05c
# OUTPUTS : boxplots (CXCL14, PPBP), barcode/enrichment plots
# FIGURES : Fig 6C (Plots/Faceted_GSEA_Epi_Top_Fibro_Bottom.pdf), Fig 6D
#           (Plots/Volcano.pdf), Fig 6E (per-gene fibroblast panels: CXCL14, FAP,
#           MMP3); Table S10 (Compiled_toptables_significant_genes.csv). Epithelial
#           toptable = granulocyte-response signature (12b, 13a, 14a); fibroblast
#           toptable = CXCL14+ fibroblast signature.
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

# Read in the MMR atlas with logtransformed counts
mmr_atlas <- qread(REF_MMR_ATLAS)

pseudobulk_dir <- "./Results_paper/analyses/MMR_atlas_Neu_numeric/"

system(paste0("mkdir -p ", pseudobulk_dir, "/Plots"))

# Take a loot at the MMR atlas and see if you can do any better
# with processing

mmr_atlas$Sample_name <- mmr_atlas$PatientTypeID

mmr_atlas@assays$RNA@data[1:20,1:20]

mmr_atlas$Manual_toplevel_pred <- mmr_atlas$clMidwayPr

# Study annotations
unique(mmr_atlas$clMidwayPr)

granulo_tab <- mmr_atlas@meta.data%>%
  select(Sample_name = PatientTypeID, Manual_toplevel_pred,MMRStatus)%>%
  mutate(T_N = gsub(".*_", "", Sample_name))%>%
  mutate(isgranulo = ifelse(Manual_toplevel_pred == "Granulo", 1, 0))%>%
  group_by(Sample_name,MMRStatus)%>%
  mutate(Total = n())%>%
  group_by(Sample_name, Total,MMRStatus)%>%
  summarise(Total_granulo = sum(isgranulo))%>%
  ungroup()%>%
  mutate(Pct_granulo = Total_granulo/Total*100)%>%
  mutate(MMRStatus = replace(MMRStatus, is.na(MMRStatus), "Normal sample"))%>%
  mutate(MMRStatus = factor(MMRStatus, levels = c("Normal sample", "MMRp", "MMRd")))%>%
  group_by(MMRStatus)%>%
  mutate(Mean_granulo_pct = mean(Pct_granulo))%>%
  ungroup()

# Save the granulocyte tab
write_csv(granulo_tab, "./Results_paper/Tables/MMR atlas granulo pcts.csv")

hist(granulo_tab$Pct_granulo)

stat.test <- granulo_tab %>%
  wilcox_test(Pct_granulo ~ MMRStatus) %>%
  add_significance()
stat.test

Figure_4_a <- ggplot(data = granulo_tab, aes(x = MMRStatus, y = Pct_granulo))+
  geom_boxplot(outlier.alpha = 0)+
  geom_jitter(height = 0, width = 0.3)+
  labs(x = "MMR status", y = "Percent granulocytes")+
  blank_theme+
  geom_hline(yintercept = 2, linetype = 2)

Figure_4_a

save <- paste0(pseudobulk_dir, "/Plots/Per sample cell granulocyte proportion.pdf")
ggsave(filename = save, plot = Figure_4_a, width = 4, height = 4)

# Samples with > 2% granulocyte infiltration
granulo_keep <- granulo_tab$Sample_name[granulo_tab$Pct_granulo >2]

granulo_pcts <- granulo_tab%>%
  select(Sample_name, Pct_granulo)

granulo_pcts_tumour <- granulo_pcts%>%
  filter(!grepl("_N", Sample_name))%>%
  mutate(High = Pct_granulo >2)

hist(granulo_pcts_tumour$Pct_granulo, breaks = 100)

table(granulo_pcts_tumour$High)

to_bulk_anno <- mmr_atlas@meta.data%>%
  dplyr::select(Barcode = sampleID, Manual_toplevel_pred, Sample_name = PatientTypeID,
                Sample_type = SPECIMEN_TYPE, MMRStatus, Sex, TumorStage)%>%
  mutate(T_N = gsub(".*_", "", Sample_name))%>%
  mutate(Sample_cell = paste0(Sample_name, "_", Manual_toplevel_pred))%>%
  filter(T_N == "T")%>%
  mutate(Sample_type = ifelse(Sample_name %in% granulo_keep, "Granulo_high", "Granulo_low"))%>%
  left_join(granulo_pcts)

# Keep only conditions where we have a decent number of cells
to_drop <- to_bulk_anno %>%
  group_by(Sample_cell,Sample_type, T_N)%>%
  summarise(count = n())%>%
  ungroup()

keep <- to_drop%>%
  filter(count >= 10)%>%
  filter(!grepl("_NA", Sample_type))

to_bulk_anno <- to_bulk_anno %>%
  filter(Sample_cell %in% keep$Sample_cell)

# Plot the niche composition of each sample
cell_type_counts <- to_bulk_anno %>%
  group_by(Sample_name, Sample_type, Manual_toplevel_pred)%>%
  summarise(count = n())%>%
  group_by(Sample_name)%>%
  mutate(total = sum(count))%>%
  ungroup()%>%
  mutate(Pct = count/total*100)%>%
  arrange(-Pct)%>%
  dplyr::rename(Count = count, Total_cells_per_sample = total, Percent_total_cells = Pct)%>%
  write_csv(paste0(pseudobulk_dir, "Sample_compositions.csv"))

# Get a big vector of different colours
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))

# Cell type composition plot
plt <- ggplot(data = cell_type_counts, aes(x = Sample_name, y = Percent_total_cells, fill =Manual_toplevel_pred))+
  geom_bar(stat = "identity")+
  facet_wrap(~Sample_type, scales = "free_x")+
  labs(x = "Sample", y = "Percent of total", fill = "Niche")+
  blank_theme+
  scale_fill_manual(values = col_vector)+
  guides(fill = guide_legend(ncol = 2))+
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

#bound <- readRDS( paste0(pseudobulk_dir, "bound_counts.rds"))

# Convert back to a matrix
bound_counts <- bound%>%
  dplyr::select(-Gene)%>%
  as.matrix()
rownames(bound_counts) <- bound$Gene

# See how many cell types x samples we've ended up with
dim(bound_counts)

# Make a condensed annotation for the PB
condensed_SC_anno <- to_bulk_anno%>%
  dplyr::select(-Barcode)%>%
  distinct(Sample_cell,.keep_all = T)

bulk_anno <- data.frame(Sample_cell = colnames(bound_counts), check.names = F)%>%
  left_join(condensed_SC_anno)%>%
  mutate(Donor = gsub("_T|_N","", Sample_name))%>%
  mutate(Sample_type_cell = paste0(Sample_type, "_", Manual_toplevel_pred))%>%
  mutate(log2_granulo = log2(Pct_granulo + 0.1))%>%
  filter(Manual_toplevel_pred != "Schwann")%>%
  # Save the Pseudobulk annotation
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

# bulk_anno <- read_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

# Make a DGElist
rnaseq <- DGEList(bound_counts[,bulk_anno$Sample_cell])

# Remove weird characters
rownames(rnaseq) <- gsub("\\+", "_pos_", rownames(rnaseq))
colnames(rnaseq) <- gsub("\\+", "_pos_", colnames(rnaseq))
colnames(rnaseq) <- gsub("\\'|-|\\(|\\)", "_", colnames(rnaseq))
bulk_anno$Sample_cell <- gsub("\\+", "_pos_", bulk_anno$Sample_cell)

# Sanity check
sum(colnames(rnaseq) == bulk_anno$Sample_cell) == length(bulk_anno$Sample_cell)

bulk_relevant <- bulk_anno%>%
  select(Sample_cell, Sample_name, Cell_type = Manual_toplevel_pred, log2_granulo, MMRStatus, Sex)

design <- model.matrix(~0 + Manual_toplevel_pred + Manual_toplevel_pred:log2_granulo + 
                         Manual_toplevel_pred:MMRStatus + Sex, data = bulk_anno)

# Neaten up design row and colnames
colnames(design) <- gsub("Manual_toplevel_pred|\\+", "", colnames(design))
colnames(design) <- gsub("\\'|-|\\(|\\)", "_", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

#keep <- filterByExpr(study_counts, design = design)
keep <- rowSums(cpm(rnaseq)>1)>(0.05 * nrow(design))
table(keep)
rnaseq <- rnaseq[keep,, keep.lib.sizes=FALSE]

rnaseq <- calcNormFactors(rnaseq)

# No need to filter as all probes are expressed from single-cell
# Get the TMM normalised CPMs in case anyone wants to work with it
cpm <- edgeR::cpm(rnaseq, log =T)%>%
  data.frame()%>%
  rownames_to_column("Gene")%>%
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_log2_CPMs.csv"))

# Do a glimma MDS of batch removed counts
system(paste0("mkdir -p ", pseudobulk_dir,"glimma/mds/"))
#mds_save <- paste0(paste0(pseudobulk_dir,"glimma/", "MDS.html"))
#htmlwidgets::saveWidget(glimmaMDS(rnaseq, groups = bulk_anno, labels = bulk_anno$Sample_cell), mds_save)

# Save and MDS plot per cell type
for(celltype in unique(bulk_anno$Manual_toplevel_pred)){
  
  print(celltype)
  
  mds_save <-paste0(pseudobulk_dir,"glimma/mds/", celltype, "_MDS.html")
  
  # Filter downn to just one cell type
  rseq_filt <- rnaseq[,grepl(celltype, colnames(rnaseq))]
  
  if(ncol(rseq_filt) <3){
    next
  }
  
  htmlwidgets::saveWidget(glimmaMDS(rseq_filt, groups = bulk_anno[grepl(celltype, colnames(rnaseq)),],
                                    labels = bulk_anno$donor_sampletype_cell[grepl(celltype, colnames(rnaseq))]), mds_save)
}

# Normalise and fit linear model
# Block on sample
# Use weights per 'pseudo-bulk' sample as well
# fit <- voomLmFit(rnaseq, design = design, 
#                  block = bulk_anno$Sample_name, 
#                  sample.weights = T,
#                  plot = T)

#saveRDS(fit, paste0(pseudobulk_dir, "fit.rds"))
fit <- readRDS(paste0(pseudobulk_dir, "fit.rds"))

colnames(design)

fit.cont <- eBayes(fit)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(pseudobulk_dir, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig")%>%
  filter(`Number of genes` >2)%>%
  filter(grepl("\\:", Contrast))%>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1))%>%
  arrange(`Direction if significant`,-`Number of genes`)%>%
  mutate(Contrast = gsub("_", " ", Contrast))%>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

de_genes <- ggplot(data = plot_summary, aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`))+
  geom_bar(stat = "identity")+
  labs(fill = "Direction")+
  blank_theme+
  theme(legend.key.size = unit(4, 'mm'))+
  scale_fill_manual(values = c("red", "blue"))

de_genes

# Make the output directory
system(paste0("mkdir -p ", pseudobulk_dir, "/toptables/"))

VOL <- paste0(pseudobulk_dir, "glimma/volcano/")
system(paste0("mkdir -p ", VOL))

# Get all the toptables
for(contrast in colnames(design)){
  
  if(!grepl("\\:log2_granulo", contrast)){
    next()
  }
  
  output <- paste0(pseudobulk_dir, "toptables/", contrast, ".csv")
  
  # Get back to just the cell type
  cont_first <- gsub("\\:log2_granulo", "", contrast)
  
  toptable <- topTable(fit.cont,coef=contrast,sort.by="p",number = Inf)%>%
    rownames_to_column("SYMBOL")%>%
    mutate(cell_type = cont_first)%>%
    write_csv(output)
  
  bulk_filt <- bulk_anno%>%
    filter(Manual_toplevel_pred == cont_first)%>%
    arrange(log2_granulo)
  
  rnaseq_filt <- rnaseq[,bulk_filt$Sample_cell]
  v_filt = fit$EList$E[,bulk_filt$Sample_cell]
  
  vol_save <- paste0(pseudobulk_dir, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast,main = gsub("_"," ",contrast),
                                        dge = rnaseq_filt, groups = round(bulk_filt$log2_granulo,digits = 3)), vol_save)
  
}

# Delete extra glimma files
system(paste0("rm -r ", pseudobulk_dir, "glimma/*/*_files"))

# Compile the toptables to compare with CPDB
all_toptables <- list.files(paste0(pseudobulk_dir, "toptables/"), full.names = T)

tt_list <- list()
for(i in 1:length(all_toptables)){
  
  contrast <- gsub(".csv", "", basename(all_toptables[i]))
  
  tt <- read_csv(all_toptables[i])%>%
    mutate(contrast = contrast)
  
  tt_list[[i]] <- tt
  
  
}

# Compile toptables and save the significant results
toptables_compiled <- bind_rows(tt_list)

toptables_signif <- toptables_compiled %>%
  filter(adj.P.Val < 0.05)%>%
  arrange(adj.P.Val)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

# Gene set collections
gsea_gmt_dir <- MSIGDB_DIR
collections <- list.files(gsea_gmt_dir, full.names = T,pattern = "*.symbols.gmt")
# Keep only some collections
keep <- c(31,24)
collections <- collections[keep]
# Add on my fetal signature
collections <- c(collections,file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt"))
# De-duplicated: this line was present twice, so every custom set was scored and
# returned twice by fgsea.
collections <- unique(collections)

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

# Read some publsihed lists as well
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

indexed <- ids2indices(gene.sets = gene_set_list, identifiers = rownames(rnaseq$counts), 
                       remove.empty=TRUE)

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
  
  tt <- read_csv(all_camera[i], col_types = cols(.default = "c"))%>%
    mutate(contrast = contrast)%>%
    select(-Contrast)
  
  clist[[i]] <- tt
  
}

# Compile toptables and save the significant results
camera_compiled <- bind_rows(clist)%>%
  mutate(FDR = as.numeric(FDR))%>%
  arrange(FDR)%>%
  # Fix the cell type naming
  mutate(cell_type = gsub(".*Granulo_low_", "", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))

# Save some gene sets to to plot/to use as DE in other datasets
# Compile the camera results
all_fry <- list.files(paste0(pseudobulk_dir,"gsea/fry/"), full.names = T)

flist <- list()
for(i in 1:length(all_fry)){
  
  contrast <- gsub("\\.csv", "", basename(all_fry[i]))
  
  tt <- read_csv(all_fry[i], col_types = cols(.default = "c"))%>%
    mutate(contrast = contrast)%>%
    select(-Contrast)
  
  flist[[i]] <- tt
  
}

# Compile toptables and save the significant results
fry_compiled <- bind_rows(flist)%>%
  mutate(FDR = as.numeric(FDR))%>%
  arrange(FDR)%>%
  # Fix the cell type naming
  mutate(cell_type = gsub(".*Granulo_low_", "", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))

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
    mutate(cell_type = gsub("\\:log2_granulo", "", cont)) 
  
  write_csv(fgsea_formatted, paste0(pseudobulk_dir, "gsea/fgsea/", cont, "_fgsea.csv"))
  
  fgsea_results_list[[cont]] <- fgsea_formatted
}

# Compile toptables and save the significant results
fgsea_compiled <- bind_rows(fgsea_results_list) %>%
  arrange(padj)%>%
  filter(padj< 0.05)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_gene_sets_fgsea.csv"))

#fgsea_compiled <- read_csv(paste0(pseudobulk_dir, "Compiled_gene_sets_fgsea.csv"))

cpm_mat <- edgeR::cpm(rnaseq, log =T)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "CXCL14", 
  cell_type_interest = "Fibro", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "FAP", 
  cell_type_interest = "Fibro", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "MMP3", 
  cell_type_interest = "Fibro", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)


plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "INHBA", 
  cell_type_interest = "Mono", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "PHGR1", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)


plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "DNASE1L3", 
  cell_type_interest = "Macro", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "GUCA2A", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "DNASE1L3", 
  cell_type_interest = "Mono", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "SLPI", 
  cell_type_interest = "Granulo", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

plot_gene_vs_granulo_single(
  cpm = cpm_mat, 
  gene = "BCL2A1", 
  cell_type_interest = "Epi", 
  bulk_anno = bulk_anno, 
  toptables_compiled = toptables_compiled,
  outdir = paste0(pseudobulk_dir, "/Plots/")
)

for_bp <- toptables_compiled%>%
  filter(contrast == "Epi:log2_granulo")%>%
  arrange(t)

indexed_bp <- ids2indices(gene.sets = gene_set_list, identifiers = for_bp$SYMBOL, remove.empty=TRUE)
length(indexed_bp$Stem_up)
length(indexed_bp$Stem_down)

# Make some barcode plots of some key gene sets
pdf(paste0(pseudobulk_dir, "Plots/", "T_granulo_stem.pdf"), width = 9, height = 6)
barcodeplot(for_bp$t,
            index= indexed_bp$Stem_up,
            index2 = indexed_bp$Stem_down,
            main="Change with neutrophil infiltration\nAdult stem vs Adult enterocyte")
dev.off()

# Make some barcode plots of some key gene sets
pdf(paste0(pseudobulk_dir, "Plots/", "T_granulo_fetal.pdf"), width = 9, height = 6)
barcodeplot(for_bp$t,
            index= indexed_bp$Fetal_up,
            index2 = indexed_bp$Fetal_down,
            main="Change with neutrophil infiltration\nFetal enterocyte vs Adult enterocyte")
dev.off()

# Make some volcano plots
tt_mono <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Mono:log2_granulo.csv")%>%
  filter(adj.P.Val < 0.05)

tt_granulo <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Granulo:log2_granulo.csv")%>%
  filter(adj.P.Val < 0.05)

tt_epi <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Epi:log2_granulo.csv")%>%
  filter(adj.P.Val < 0.05)

tt_fibro <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Fibro:log2_granulo.csv")%>%
  filter(adj.P.Val < 0.05)

# Make volcano plots of key cell types
fig_4b_i <- volcano_plot(tt_mono, "Granulocyte high monocytes", top_n = 5)

fig_4b_i

fig_4b_ii <-  volcano_plot(tt_granulo, "Granulocyte high granulocytes", top_n = 5)

fig_4b_ii

fig_4b_iii <-  volcano_plot(tt_fibro, "Fibroblasts vs granulocyte infiltration", top_n = 5)

fig_4b_iii

fig_4b_iv <-  volcano_plot(tt_epi, "Granulocyte high epi", top_n = 5)

fig_4b_iv

four_b_volcano <- plot_grid(fig_4b_i,fig_4b_ii,fig_4b_iii,fig_4b_iv, labels = c("b"), 
                            label_size = 8, nrow = 2)

ggsave(plot = four_b_volcano,filename =  paste0(pseudobulk_dir, "Plots/Volcano.pdf"),
       width = 100, height = 110, units = "mm")

# FGSEA plot of key pathways

library(tidyverse)

# ==============================================================================
# 1. SETUP GENE SET LABELS & PATHWAYS
# ==============================================================================

gene_set_labels <- read_csv(file.path(MSIGDB_DIR, "Gene_set_labels.csv"),
                            show_col_types = FALSE) %>%
  mutate(label = replace(label, label == "Adult enterocyte", "Adult enterocyte vs foetal enterocyte")) %>%
  mutate(label = replace(label, label == "Adult enterocyte differentiation", "Adult enterocyte vs adult stem")) %>%
  mutate(label = replace(label, label == "Adult intestinal stem cell", "Adult stem vs adult enterocyte")) %>%
  mutate(label = replace(label, label == "Foetal enterocyte", "Foetal enterocyte vs adult enterocyte")) %>%
  mutate(category = replace(category, grepl("Adult enterocyte vs adult stem", label), "Differentiation")) %>%
  mutate(category = replace(category, grepl("Adult enterocyte vs foetal enterocyte", label), "Maturation"))

published_shown <- gene_set_labels$pathway[gene_set_labels$source == "Published stem / foetal"]

BARPLOT_DROP <- c("Merlos Suarez ISC", "Merlos_Suarez_ISC", "ISC",
                  "Pan_Fetal_vs_Adult_up", "Pan_Fetal_vs_Adult_down",
                  "Fetal_vs_Adult_Goblet_up", "Fetal_vs_Adult_Goblet_down",
                  "Fetal_vs_Adult_Stem_up", "Fetal_vs_Adult_Stem_down",
                  "Trim_2_vs_trim_1_up", "Trim_2_vs_trim_1_down")

# Pathways for Tumour Epithelium (excluding GO terms)
epi_pathways <- setdiff(c(published_shown,
                          "Stem_down", "Stem_up", "Fetal_down", "Fetal_up",
                          "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                          "HALLMARK_HYPOXIA",
                          "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                          "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"), BARPLOT_DROP)

SET_CATEGORY_LEVELS <- c("Maturation", "Foetal / oncofoetal", "Revival / regenerative",
                         "Differentiation", "CBC / LGR5 stem", "Hallmark", "Other")

set_category <- function(x) dplyr::case_when(
  grepl("^HALLMARK_", x) ~ "Hallmark",
  TRUE                   ~ "Other"
)

tidy_set_label <- function(x) {
  y <- sub("^(HALLMARK|KEGG|REACTOME|WP)_", "", x)
  y <- tolower(gsub("_", " ", y))
  paste0(toupper(substring(y, 1, 1)), substring(y, 2))
}

# ==============================================================================
# 2. READ & PROCESS EPITHELIUM (Full set minus GO)
# ==============================================================================

FGSEA_epi <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/gsea/fgsea/Epi:log2_granulo_fgsea.csv", show_col_types = FALSE) %>%
  filter(pathway %in% epi_pathways) %>%
  mutate(padj = replace(padj, padj > 0.01, NA)) %>%
  filter(!is.na(NES)) %>%
  left_join(gene_set_labels, by = "pathway") %>%
  mutate(
    compartment   = "Tumour Epithelium",
    source        = replace_na(source, "MSigDB"),
    category      = ifelse(!is.na(category), category, set_category(pathway)),
    pathway_clean = ifelse(!is.na(label), label, tidy_set_label(pathway))
  )%>%
  filter(!(padj > 0.05 & source == "MSigDB"))

# ==============================================================================
# 3. READ & PROCESS FIBROBLASTS (Hallmarks ONLY)
# ==============================================================================

FGSEA_fibro <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/gsea/fgsea/Fibro:log2_granulo_fgsea.csv", show_col_types = FALSE) %>%
  filter(grepl("^HALLMARK_", pathway)) %>%  # Strictly filter for Fibro hallmarks
  mutate(padj = replace(padj, padj > 0.01, NA)) %>%
  filter(!is.na(NES)) %>%
  left_join(gene_set_labels, by = "pathway") %>%
  mutate(
    compartment   = "Fibroblasts (Stroma)",
    source        = "MSigDB",
    category      = "Hallmark",
    pathway_clean = ifelse(!is.na(label), label, tidy_set_label(pathway))
  )%>%
  filter(!(padj > 0.05 & source == "MSigDB"))%>%
  arrange(NES)%>%
  slice_min(padj,n= 5)

# ==============================================================================
# 4. COMBINE & BUILD VERTICALLY STACKED FACET PLOT
# ==============================================================================

FGSEA_combined <- bind_rows(FGSEA_epi, FGSEA_fibro) %>%
  mutate(pathway_clean = str_wrap(pathway_clean, width = 45)) %>%
  distinct(compartment, pathway_clean, .keep_all = TRUE) %>%
  mutate(
    category    = factor(category, levels = SET_CATEGORY_LEVELS),
    compartment = factor(compartment, levels = c("Tumour Epithelium", "Fibroblasts (Stroma)")),
    # Create a compartment-specific unique ID to prevent factor collisions across facets
    pathway_id  = paste(pathway_clean, compartment, category, sep = "___")
  ) %>%
  arrange(compartment, category, NES) %>%
  mutate(
    pathway_id = factor(pathway_id, levels = unique(pathway_id)),
    source     = factor(source, levels = c("This study (Gut Cell Atlas)",
                                           "Published stem / foetal", "MSigDB"))
  )

plt_bar_stacked <- ggplot(FGSEA_combined, aes(x = pathway_id, y = NES, fill = -log10(padj))) +
  geom_col(aes(colour = source), width = 0.7, linewidth = 0.35) +
  scale_colour_manual(values = c("This study (Gut Cell Atlas)" = "#cc4c02",
                                 "Published stem / foetal"     = "#1f78b4",
                                 "MSigDB"                      = "grey35"),
                      name = NULL, drop = FALSE) +
  # Clean the axis labels by removing the unique compartment suffix
  scale_x_discrete(labels = function(x) gsub("___.*$", "", x)) +
  guides(colour = guide_legend(override.aes = list(fill = NA))) +
  coord_flip() +
  # Stack compartments vertically with categories nested inside
  facet_grid(compartment + category ~ ., scales = "free_y", space = "free_y") +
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
    strip.text.y = element_text(face = "bold", angle = 0),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.key.size = unit(3, "mm")
  ) +
  labs(
    x = "Gene signature", 
    y = "Normalised enrichment score (NES)", 
    title = "Enrichment with granulocyte infiltration" 
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.1))) 

print(plt_bar_stacked)

ggsave(plot = plt_bar_stacked, 
       filename = paste0(pseudobulk_dir, "Plots/Faceted_GSEA_Epi_Top_Fibro_Bottom.pdf"),
       width = 120, height = 90, units = "mm")



DotPlot(mmr_atlas, features = c("EMP1", "EPCAM"), group.by = "clMidwayPr")

# Load differential expression results
de_results <- read_csv("./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Epi:log2_granulo.csv")

regenerative_stem_cell_sig <- c(
  "ANXA1", "TIMP2", "CLU", "IL1RN", "ANXA5", "ARL4C", "CNN2", 
  "CXCL16", "EFEMP1", "FLNA", "GLIPR1", "ICAM1", "LAPTM5", 
  "PDZK1IP1", "PLAUR", "PLK2", "PMEPA1", "RBMS1", "S100A4", 
  "TSPAN4", "TUBB6", "VAMP5", "WFDC2"
)

cbc_stem_cell_sig <- c(
  "OLFM4", "ASCL2", "EPHB2", "EPHB3", "LGR5", 
  "MEX3A", "SLCO3A1", "SMOC2", "PROM1"
)

functional_genes <- data.frame(
  SYMBOL = c(
    "ZG16", "SLC26A3", "GUCA2A", "GUCA2B", "CA4", "CA1", "MS4A12", 
    "NNMT", "BCL2A1", "OLR1", "KLK6", "MUC5AC", "ALOX15B",
    regenerative_stem_cell_sig,
    cbc_stem_cell_sig        
  ),
  Function = c(
    "Mature goblet cell marker",
    "Mature enterocyte ion transporter",
    "Intestinal homeostatic hormone",
    "Intestinal homeostatic hormone",
    "Mature colonic fluid transport",
    "Colonic pH & fluid transport",
    "Colon-specific epithelial marker",
    "Metabolic rewiring & stress protection",
    "Anti-apoptotic survival",
    "Oxidative stress response & EMT",
    "Tissue remodeling & invasion",
    "Ectopic stress-response mucin",
    "Inflammatory lipid metabolism",
    rep("Regenerative stem cell", length(regenerative_stem_cell_sig)),
    rep("CBC stem cell", length(cbc_stem_cell_sig))
  ),
  Category = c(
    rep("Loss of Differentiation", 7),
    rep("Hypoxic Survival & Invasion", 6),
    rep("Regenerative Stem Cell marker", length(regenerative_stem_cell_sig)),
    rep("CBC Stem Cell marker", length(cbc_stem_cell_sig))
  )
)

plot_data <- merge(functional_genes, de_results, by = "SYMBOL")

plot_data <- plot_data %>%
  arrange(logFC) %>%
  mutate(
    SYMBOL = factor(SYMBOL, levels = SYMBOL),
    Significance = ifelse(adj.P.Val < 0.05, "Significant", "Not Significant")
  )

plt_functional_de <- ggplot(plot_data, aes(x = logFC, y = SYMBOL, color = Category, alpha = Significance)) +
  geom_segment(aes(x = 0, xend = logFC, y = SYMBOL, yend = SYMBOL), color = "grey80", linewidth = 1) +
  geom_point(aes(size = -log10(adj.P.Val))) +
  geom_text(
    aes(
      label = Function, 
      x = logFC + ifelse(logFC > 0, 0.05, -0.05)
    ),
    hjust = ifelse(plot_data$logFC > 0, 0, 1),
    size = 2.5, 
    color = "black",
    fontface = "plain" 
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.5) +
  scale_alpha_manual(values = c("Significant" = 1, "Not Significant" = 0.3)) +
  scale_color_manual(values = c("Loss of Differentiation" = "#3182bd", 
                                "Hypoxic Survival & Invasion" = "#de2d26",
                                "Regenerative Stem Cell marker" = "#31a354",
                                "CBC Stem Cell marker" = "#756bb1")) +
  scale_x_continuous(limits = c(-1.8, 1.5)) + 
  theme_classic() +
  labs(
    title = "Key Transcriptomic Shifts in Tumour Epithelium",
    subtitle = "Functional response to increasing granulocyte infiltration",
    x = "Log2 Fold Change (per unit increase in log2_granulo)",
    y = "Gene Symbol",
    size = "-log10(FDR)",
    alpha = "Significance"
  ) +
  blank_theme +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.key.size = unit(3, "mm"),
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "italic", color = "black", size = 6) 
  )

print(plt_functional_de)

ggsave(plot = plt_functional_de, filename = paste0(pseudobulk_dir, 
                                                   "Plots/Key epi genes barplot.pdf"),
       width = 130, height = 150, units = "mm")


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

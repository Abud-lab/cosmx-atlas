# =============================================================================
# 08_xenium_validation/08c_xenium_niche_pseudobulk.R
# Stage: 08 Xenium validation -- niche pseudobulk DE
# -----------------------------------------------------------------------------
# PURPOSE : Faithful pseudobulk DE of each MMR-atlas cell type within a niche vs
#           all other niches in Xenium (mirrors Paper_code_V3/Xenium validation.R).
#           Loads the niche-annotated object from 08b, pseudobulks in-memory with
#           AggregateExpression, fits limma (~0 + Niche_Cell; NO slide term - a
#           slide term over-corrects and drops single-sample niches present in
#           Table S8), and writes the niche DE toptables (Table S8).
# INPUTS  : processed_banksy_harmony.qs (saved by 08b), MSigDB GMTs
# OUTPUTS : Compiled_toptables_significant_genes.csv (Table S8); per-gene niche
#           plots; camera GSEA; key granulocyte-response gene panel
# FIGURES : Table S8 (Compiled_toptables_significant_genes.csv).
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(tidyverse)   # 2.0.0
library(Seurat)   # 5.1.0
library(qs)   # 0.26.3
library(SingleR)   # 2.6.0
library(harmony)   # 1.2.1
library(scider)   # 1.5.6
library(SpatialExperiment)   # 1.14.0
library(FNN)   # 1.1.4
library(factoextra)   # 1.0.7
library(Banksy)   # 1.0.0
library(data.table)   # 1.15.4
library(SummarizedExperiment)   # 1.34.0
library(SpatialExperiment)   # 1.14.0
library(scater)   # 1.32.1
library(cowplot)   # 1.1.3
library(limma)   # 3.60.4
library(edgeR)   # 4.2.1
library(Glimma)   # 2.14.0
library(parallel)   # 4.4.0
library(GSA)   # 1.03.3

blank_theme <- theme_bw(base_size = 6)+
  theme(panel.grid=element_blank(),
        strip.background = element_blank(),
        legend.title = element_text(size = 6),
        legend.text  = element_text(size = 4.5),
        legend.key.size = unit(2, "mm"),     
        legend.key.width = unit(2, "mm"),
        legend.spacing.y = unit(0.5, "mm"),    
        legend.spacing.x = unit(0.5, "mm"))

run_GSEA <- function(contrast , collection, rnaseq, v, design, cont.matrix, pseudobulk_dir){
  
  collection_name <- gsub(".Hs.symbols.gmt|.gmt","", basename(collection))
  
  gene_set <- quiet(GSA.read.gmt(collection))
  gene_set_formatted <- gene_set$genesets
  names(gene_set_formatted) <- gene_set$geneset.names
  indexed <- ids2indices(gene.sets = gene_set_formatted, identifiers = rownames(rnaseq$counts), remove.empty=TRUE)
  
  camera_result <- camera(y = v ,index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`,"NGenes" , "Direction", "PValue", "FDR")%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast= contrast)
  
  fry_result <- fry(y = v ,index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`,"NGenes" , "Direction", "PValue", "FDR")%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast= contrast)
  
  # Make a directory
  system(paste0("mkdir -p ", pseudobulk_dir,"gsea/camera/"))
  system(paste0("mkdir -p ", pseudobulk_dir,"gsea/fry/"))
  
  write_csv(camera_result, paste0(pseudobulk_dir,"gsea/camera/",collection_name, "_", contrast,".csv"))
  write_csv(fry_result, paste0(pseudobulk_dir,"gsea/fry/",collection_name, "_", contrast,".csv"))
  
}


# Plot the expression of a gene in all celltypes
plot_gene_celltype <- function(cpm, gene, bulk_anno, outdir, axes = T){
  
  # Make a plot of a single gene
  single_gene <- cpm[gene,]%>%
    data.frame(check.rows = F)%>%
    rownames_to_column("Slide_Niche_Cell")%>%
    dplyr::rename(CPM = 2)%>%
    left_join(bulk_anno)%>%
    group_by(Niche_Cell)%>%
    mutate(median_cpm = median(CPM))%>%
    ungroup()%>%
    arrange(-median_cpm)%>%
    mutate(Cell = factor(Cell, levels = unique(Cell)))
  
  plt <- ggplot(data = single_gene, aes(x = Cell, y = CPM))+ 
    geom_jitter(width = 0.1, height = 0, aes(colour = Cell, shape = Slide), size = 1)+
    facet_wrap(~Niche, scales = "free_y")+
    guides(colour ="none")+
    blank_theme+
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))+
    labs(x = "Cell type", y = expression('Mean log'[2]*' CPM'), fill = "Sample")+
    stat_summary(fun = "median", fun.min = "median", fun.max= "median", linewidth= 0.3, geom = "crossbar")+
    scale_colour_manual(values = cell_type_colors)+
    ggtitle(gene)+
    theme(plot.title = element_text(face = "italic"))+
    coord_flip()
  
  ggsave(paste0(outdir, gene, " cell type expression.pdf"), width = 9, height = 5)
  
  if(axes == F){
    plt <- plt+labs(x = NULL, y = NULL)
  }
  
  print(plt)
  
}


# Define a function to shut up some other functions
quiet <- function(x) {
  sink(tempfile())
  on.exit(sink())
  invisible(force(x))
}

# Identify niches and annotate them with their common cellular makeup
palette_30 <- c(
  "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
  "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf",
  "#393b79", "#637939", "#8c6d31", "#843c39", "#7b4173",
  "#ff9896", "#31a354", "#756bb1", "#636363", "#e6550d",
  "#3182bd", "#98df8a", "#c5b0d5", "#c49c94", "#f7b6d2",
  "#c7c7c7", "#dbdb8d", "#9edae5", "#6b6ecf", "#e7ba52"
)

nichecols <- palette_30[1:10]

niche_names <- c(paste0("N", 1:10))

names(nichecols) <- niche_names

sample_cols <- c(
  "P1" = "#E69F00",  # orange
  "P2" = "#56B4E9",  # sky blue
  "P5" = "#009E73"   # bluish green
)

# Set colours for cell type
cell_types <- c("Epi", "Plasma", "Fibro", "Peri", "Macro", "Granulo", "TCD4", "SmoothMuscle", "Endo",
                "B", "DC", "ILC", "Schwann", "Mast", "Mono", "TCD8", "NK", "TZBTB16", "Tgd","QC_fail")

colors <- c("#DEA0FD", "green", "#f99379", "yellowgreen","#654522" ,"#dcd300", "#fdbf6f", "#b2df8a" ,"#CC79A7","#cab2d6",
            "#6a3d9a", "#1f78b4", "#85660D", "#2b3d26","#D55E00", "#a6cee3","darkblue","lightpink", "#1C7F93",
            "grey")

cell_type_colors <- setNames(colors, cell_types)


real_names <- c("N1" = "LA", 
                "N2" ="Normal_crypts", 
                "N3" ="Stroma_1", 
                "N4" ="Tumour_1", 
                "N5" ="Tumour_2",
                "N6" ="Stroma_2",
                "N7" ="Tumour_3",
                "N8" ="Tumour_4",
                "N9" = "SMC_rich",
                "N10" = "Pericyte_rich",
                "N11" = "Tumour_edge",
                "N12" = "Granulocyte_rich",
                "N13" = "Crypt_top",
                "N14" =  "Stroma_immune_1",
                "N15" = "Stroma_immune_2",
                "N16" = "Normal_adjacent",
                "N17" = "P2_specific_1",
                "N18" = "P2_specific_2",
                "N19" = "P2_specific_3")

real_names_df <- data.frame("Niche_named"= real_names)%>%
  rownames_to_column("Niche")


outdir <- XENIUM_COMBINED_DIR

# Niche display-name lookup (identical to 08b real_names / Table S8)
niche_df <- data.frame(Niche = names(real_names), real_names = unname(real_names))

# Load the BANKSY/Harmony niche object 08b already saved (processed_banksy_harmony.qs),
# then apply niche names + the per-niche cell-type filter here. Cheap; no BANKSY
# re-run; reproduces exactly what 08b did just before pseudobulking.
spe <- qread(paste0(outdir, "processed_banksy_harmony.qs"))
seu <- as.Seurat(spe, data = NULL)

md_niche <- seu@meta.data %>%
  mutate(Niche = paste0("N", clust_Harmony_BANKSY_k50_res0.55)) %>%
  left_join(real_names_df, by = "Niche")
seu$Niche       <- md_niche$Niche
seu$Niche_named <- md_niche$Niche_named
seu$Niche_Cell  <- paste0(seu$Niche_named, "_", seu$MMR_atlas_midlevel_pred, "_", seu$sample)

# Keep niche x cell-type combinations with a reasonable number of cells
niche_cell_table <- table(seu$Niche_Cell) %>%
  data.frame() %>%
  filter(Freq > 20)
seu <- seu[, seu$Niche_Cell %in% niche_cell_table$Var1]

# Pseudobulk the niches
avg_expr <- AggregateExpression (seu, group.by = c("Niche_named", "MMR_atlas_midlevel_pred", "sample"), return.seurat=TRUE)
niche_counts <- avg_expr@assays$originalexp$counts

niche_counts[1:5,1:5]

# Output directory for this analysis
pseudobulk_dir <-  paste0(outdir, "pseudobulk/output/")

system(paste0("mkdir -p ", pseudobulk_dir, "/plots/"))

# Get the cellular makeup of each niche to possibly include in the DE model
sc_md_nichecomp <- seu@meta.data%>%
  mutate(Slide_Niche_Cell = paste0(sample,"_",Niche_named, "_", MMR_atlas_midlevel_pred))%>%
  mutate(pb_sample_comp = paste0(sample, "_", Niche_named))

# Rows are the PB sample, cols are the cell type composition
comp_mat <- sc_md_nichecomp %>%
  group_by(pb_sample_comp, MMR_atlas_midlevel_pred) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  pivot_wider(names_from = MMR_atlas_midlevel_pred, values_from = n_cells, values_fill = 0) %>%
  column_to_rownames("pb_sample_comp")

# Convert to fractions
comp_frac <- sweep(as.matrix(comp_mat), 1, rowSums(as.matrix(comp_mat)), FUN = "/")
# if some rows sum to 0 (shouldn't), handle:
comp_frac[is.na(comp_frac)] <- 0

# Use PCA on the fractions to capture main variation in composition
pc <- prcomp(comp_frac, center = TRUE, scale. = FALSE)

# Variance explained (per PC)
var_explained <- pc$sdev^2 / sum(pc$sdev^2) * 100
var_explained

# Quick plot
plot(var_explained, type = "b", xlab = "PC", ylab = "% variance explained")

# Take the first PC as it seems to explain most of the variance
n_comp_pcs <- 3
comp_pcs <- as.data.frame(pc$x[, 1:n_comp_pcs, drop = FALSE])
colnames(comp_pcs) <- paste0("CompPC", 1:n_comp_pcs)
comp_pcs$pb_sample_comp <- rownames(comp_frac)

# Set up the annotation and keep tumour only
bulk_anno <- data.frame(Slide_Niche_Cell = colnames(niche_counts))%>%
  separate(Slide_Niche_Cell, into = c("Niche","Cell", "Slide"),sep = "_",remove = F)%>%
  mutate(Niche = gsub("-", "_",Niche ))%>%
  mutate(Cell = gsub("-", "_",Cell ))%>%
  mutate(Niche_Cell = paste0(Niche, "_", Cell))%>%
  mutate(pb_sample_comp =  paste0(Slide,"_", Niche))%>%
  # Add composition PCs
  left_join(comp_pcs)%>%
  mutate(Niche = factor(Niche, levels= niche_df$real_names))%>%
  write_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

#bulk_anno <- read_csv(paste0(pseudobulk_dir, "Pseudobulk_annotation.csv"))

xenium_combined <- niche_counts[,bulk_anno$Slide_Niche_Cell]

# Write the raw niche pseudobulk so 08e (MMR niche-mapped) can read it back.
qsave(xenium_combined, paste0(pseudobulk_dir, "Raw_psedubulk_Xenium.qs"))
#xenium_combined <- qread(paste0(pseudobulk_dir, "Raw_psedubulk_Xenium.qs"))

# Make a DGElist
rnaseq <- DGEList(xenium_combined)

# Remove weird characters

# Sanity check
identical(colnames(rnaseq), bulk_anno$Slide_Niche_Cell)

# Doing it this way over corrects
design <- model.matrix(~0 + Niche_Cell, data = bulk_anno)

# Neaten up design row and colnames
colnames(design) <- gsub("Niche_Cell", "", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

hist(as.matrix(xenium_combined), breaks = 100000, xlim = c(0,200))

keep <- filterByExpr(rnaseq, design = design, min.count = 10)
table(keep)
rownames(rnaseq)[keep == F]
#hist(combined["KRT1",], breaks = 100)
#rnaseq <- rnaseq[keep,, keep.lib.sizes=FALSE]

rnaseq <- calcNormFactors(rnaseq, method = "TMMwsp")

# Save the counts as a reference for single cell
cpm <- cpm(rnaseq, log =T)
qsave(cpm, paste0(pseudobulk_dir, "Pseudobulk_log2_CPMs.qs"))

# Do a glimma MDS of batch removed counts
system(paste0("mkdir -p ", pseudobulk_dir,"glimma/mds/")) 

# Save and MDS plot per cell type
for(celltype in unique(bulk_anno$Cell)){
  
  print(celltype)
  
  mds_save <- paste0(paste0(pseudobulk_dir,"glimma/mds/", celltype, "_MDS.html"))
  
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype)
  
  rseq_filt <- cpm[,bulk_filt$Slide_Niche_Cell]
  
  if(length(bulk_filt$Slide_Niche_Cell) <3){
    next
  }
  
  htmlwidgets::saveWidget(glimmaMDS(rseq_filt, groups = bulk_filt,
                                    labels = bulk_filt$Niche_Cell), mds_save)
}

# Flat voom mean-variance
v <- voomWithQualityWeights(rnaseq, design = design, plot = T)

fit <- lmFit(v , design)

# Works variably well, but I might just be better off trying to filter post DE
#fit <- voomLmFit(rnaseq, design = design, plot = T, block = bulk_anno$pb_sample_comp)

qsave(v, paste0(pseudobulk_dir, "voom_object.rds"))
qsave(fit, paste0(pseudobulk_dir, "fit_object.rds"))

#fit <- readRDS(paste0(pseudobulk_dir, "fit_object.rds"))

# Automate a contrast matrix
# Compare each niche to all other niches
niches <- unique(bulk_anno$Niche)

colnames(design)

contrast_lines <- character()
i2 <- 0
for(i in 1:length(unique(bulk_anno$Cell))){
  
  cell_type <- unique(bulk_anno$Cell)[i]
  
  # Look over all the contrasts assuming the first is the baseline
  for(i3 in 1:length(niches)){
    
    contrast_1 <- niches[i3]
    contrast_2 <- niches[niches != contrast_1]
    contrast_2 <- paste0(contrast_2, "_", cell_type)
    contrast_1 <- paste0(contrast_1, "_", cell_type)
    
    # Make sure the contrast/cell combo is present
    contrast_2 <- contrast_2[contrast_2 %in% colnames(design)]
    
    if(contrast_1 %in% colnames(design) & (length(contrast_2) > 0)){
      
      i2 <- i2+1
      
      clen <- length(contrast_2)
      # Make a combined contrast2 (all conditions/length)
      contrast_2 <- paste0(contrast_2, collapse = "+")
      contrast_2 <- paste0("(",contrast_2, ")/",clen)
      
      # Test condition - baseline
      contrast_line <- paste0(contrast_1, "-", contrast_2)
      
      print(contrast_line)
      
      contrast_lines[i2] <- c(contrast_line)
      
    }
    
  }
  
}

cont.matrix <- eval(as.call(c(as.symbol("makeContrasts"),as.list
                              (contrast_lines),levels=list(design))))

colnames(cont.matrix) <- gsub("-.*", "", colnames(cont.matrix))

# cont.matrix2 <- makeContrasts(
#   # ==== Epithelial contrasts ====
#   Stroma_1_vs_Tumour24_Epi = Stroma_1_Epi - (Tumour_2_Epi + Tumour_4_Epi)/2,
#   Tumour_1_vs_Tumour24_Epi = Tumour_1_Epi - (Tumour_2_Epi + Tumour_4_Epi)/2,
#   StromaImmune_vs_Tumour24_Epi = ((Stroma_immune_1_Epi + Stroma_immune_2_Epi)/2) - ((Tumour_2_Epi + Tumour_4_Epi)/2),
#   FibroImmune_vs_Tumour24_Epi = Fibro_immune_Epi - ((Tumour_2_Epi + Tumour_4_Epi)/2),
#   
#   # ==== Macrophage contrasts ====
#   Stroma_1_vs_Tumour24_Macro = Stroma_1_Macro - (Tumour_2_Macro + Tumour_4_Macro)/2,
#   Tumour_1_vs_Tumour24_Macro = Tumour_1_Macro - (Tumour_2_Macro + Tumour_4_Macro)/2,
#   StromaImmune_vs_Tumour24_Macro = ((Stroma_immune_1_Macro + Stroma_immune_2_Macro)/2) - ((Tumour_2_Macro + Tumour_4_Macro)/2),
#   FibroImmune_vs_Tumour24_Macro = Fibro_immune_Macro - ((Tumour_2_Macro + Tumour_4_Macro)/2),
#   
#   # ==== Fibroblast contrasts ====
#   Stroma_1_vs_Tumour24_Fibro = Stroma_1_Fibro - (Tumour_2_Fibro + Tumour_4_Fibro)/2,
#   Tumour_1_vs_Tumour24_Fibro = Tumour_1_Fibro - (Tumour_2_Fibro + Tumour_4_Fibro)/2,
#   StromaImmune_vs_Tumour24_Fibro = ((Stroma_immune_1_Fibro + Stroma_immune_2_Fibro)/2) - ((Tumour_2_Fibro + Tumour_4_Fibro)/2),
#   FibroImmune_vs_Tumour24_Fibro = Fibro_immune_Fibro - ((Tumour_2_Fibro + Tumour_4_Fibro)/2),
#   
#   levels = design
# )

cont.matrix <- cbind(cont.matrix)

hist(colSums(cont.matrix), xlim = c(-1,1))

fit.cont <- contrasts.fit(fit, cont.matrix)
fit.cont <- eBayes(fit.cont)
summa.fit <- decideTests(fit.cont)
summary(summa.fit)

de_summary <- data.frame(summary(summa.fit), check.names = F)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(pseudobulk_dir, "Significant_genes_summary.csv"))

plot_summary <- de_summary %>%
  filter(`Direction if significant`!= "NotSig")%>%
  filter(`Number of genes` >0)%>%
  group_by(Contrast)%>%
  mutate(Total_genes = sum(`Number of genes`))%>%
  ungroup()%>%
  mutate(`Number of genes` = replace(`Number of genes`, `Direction if significant` == "Down", `Number of genes`[`Direction if significant` == "Down"] *-1))%>%
  arrange(-Total_genes)%>%
  mutate(Contrast = gsub("_", " ", Contrast))%>%
  mutate(Contrast = factor(Contrast, levels = unique(Contrast)))

ggplot(data = plot_summary[1:50,], aes(y = Contrast, x = `Number of genes`, fill = `Direction if significant`))+
  geom_bar(stat = "identity")+
  blank_theme

ggsave(filename =  paste0(pseudobulk_dir, "/plots/Niche_DE_genes.pdf"), width = 15, height = 10)

# Make the output directory
system(paste0("mkdir -p ", pseudobulk_dir, "/toptables/"))
#system(paste0("rm ", pseudobulk_dir, "/toptables/*.csv"))

# Make a vector of all contrast types to remove

VOL <- paste0(pseudobulk_dir, "glimma/volcano/")
MA <- paste0(pseudobulk_dir, "glimma/MA/")
system(paste0("mkdir -p ", VOL))
system(paste0("mkdir -p ", MA))

# Get all the toptables
tt_list <- list()
for(i in 1:length(colnames(cont.matrix))){
  
  contrast <- colnames(cont.matrix)[i]
  
  output <- paste0(pseudobulk_dir, "toptables/", contrast, ".csv")
  
  toptable <- topTable(fit.cont,coef=contrast,sort.by="p",number = Inf)%>%
    rownames_to_column("SYMBOL")%>%
    mutate(contrast = contrast)%>%
    write_csv(output)
  
  tt_list[[i]] <- toptable
  
  # Skip glimma if no significant genes
  if(sum(toptable$adj.P.Val < 0.05) == 0){
    
    next()
    
  }
  
  # Get the celltype in
  celltype_plot <- gsub(".*_", "",contrast)
  
  # Get just the cells of the selected celltype
  bulk_filt <- bulk_anno%>%
    filter(Cell == celltype_plot)
  
  cpm_filt <- cpm[,bulk_filt$Slide_Niche_Cell]
  
  MA_fac <- factor(bulk_filt$Niche_Cell, levels = unique(bulk_filt$Niche_Cell))
  
  vol_save <- paste0(pseudobulk_dir, "glimma/volcano/",contrast,"_", "glimma_volcano.html")
  htmlwidgets::saveWidget(glimmaVolcano(fit.cont, coef = contrast, main = contrast,
                                        counts = cpm_filt, transform.counts = "none",
                                        groups = MA_fac), vol_save)
  
  MA_save <- paste0(pseudobulk_dir, "glimma/MA/",contrast,"_", "glimma_MA.html")
  htmlwidgets::saveWidget(glimmaMA(x = fit.cont, coef = contrast,main = contrast,
                                   counts = cpm_filt,transform.counts = "none",
                                   groups = MA_fac), MA_save)
  
}

# Drop the glimma files
system(paste0("rm -r ",pseudobulk_dir, "/glimma/*/*_files"))

# Compile toptables and save the significant results
toptables_signif <- bind_rows(tt_list)%>%
  filter(adj.P.Val < 0.05)%>%
  mutate(Cell_type = gsub(".*_", "", contrast))%>%
  mutate(Niche = gsub("_[^_]*$", "", contrast))%>%
  group_by(SYMBOL, Niche)%>%
  mutate(Niche_DE = n())%>%
  ungroup()%>%
  group_by(SYMBOL)%>%
  mutate(Total_DE = n())%>%
  ungroup()%>%
  arrange(adj.P.Val)%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))


toptables_signif_ruobing <- toptables_signif%>%
  filter(grepl("_vs_", contrast))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes_ruobing.csv"))

plot_gene_celltype (cpm, "ASCL2", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "KRT23", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "GPX2", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "REG3A", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLCA4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "THBS4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "DES", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "SPIB", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLCA1", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "REG4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "CLU", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "PIGR", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "IL1RN", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)
plot_gene_celltype (cpm, "BMP4", bulk_anno, paste0(pseudobulk_dir,"plots/"), axes = F)

# Looks like about 2 is the cutoff for not expressed
# toptables_signif_with_ref <- bind_rows(tt_list)%>%
#   arrange(adj.P.Val)%>%
#   mutate(Cell_type = gsub(".*_", "", contrast))%>%
#   left_join(mmr_atlas_ref_CPMs)%>%
#   #filter(Tum > 2)%>%
#   group_by(SYMBOL)%>%
#   mutate(Gene_DE_N_times = n())%>%
#   ungroup()

# Gene set collections
gsea_gmt_dir <- MSIGDB_DIR
collections <- list.files(gsea_gmt_dir, full.names = T,pattern = "*.symbols.gmt")
# Keep only some collections
keep <- c(31,20)
#keep <- c(31)
collections <- collections[keep]
# Add on my fetal signature
collections <- c(collections,file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt"))

# Make a directory
system(paste0("mkdir -p ", pseudobulk_dir,"gsea/camera/"))

# Loop over gene sets and run GSEA for each contrast
for(collection in collections){
  print(collection)
  
  mclapply(X = colnames(cont.matrix),run_GSEA, collection, rnaseq, v, design, 
           cont.matrix, pseudobulk_dir = pseudobulk_dir, mc.cores = 10)
  
}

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
  write_csv(paste0(pseudobulk_dir, "Compiled_significant_gene_sets_camera.csv"))


# Key granulocyte-response genes in the neutrophil-niche epithelium (Xenium)
# ---------------------------------------------------------------------------
# The targeted Xenium panel (~422 genes) is too small for reliable set-level
# enrichment of the atlas Stem/Fetal signatures (each covers 5-10% of its genes),
# so the granulocyte-response is shown gene-by-gene rather than as FGSEA. Unlike
# the CosMx V1 panel, the regenerative axis (REG1A/REG3A/REG4/DUOX2) IS on the
# Xenium panel, so both the inflammation and dedifferentiation genes can be shown.
# The granulocyte-rich niche is N12 Granulocyte_rich (see 08b real_names / Table S8).
# Same genes plotted in the Xenium validation source (IL1B + regenerative REG genes).
key_genes <- c("IL1B", "REG1A", "REG3A", "REG4", "CA4")
key_genes <- key_genes[key_genes %in% rownames(cpm)]

epi_key <- cpm[key_genes, , drop = FALSE] %>%
  as.data.frame(check.names = FALSE) %>%
  rownames_to_column("Gene") %>%
  pivot_longer(-Gene, names_to = "Slide_Niche_Cell", values_to = "CPM") %>%
  left_join(bulk_anno, by = "Slide_Niche_Cell") %>%
  filter(Cell == "Epi") %>%
  mutate(Niche_group = ifelse(grepl("Granulocyte", Niche),
                              "Granulocyte-rich", "Other niches")) %>%
  mutate(Niche_group = factor(Niche_group, levels = c("Other niches", "Granulocyte-rich")),
         Gene = factor(Gene, levels = key_genes))

plt_key <- ggplot(epi_key, aes(x = Niche_group, y = CPM, fill = Niche_group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.3) +
  geom_jitter(width = 0.12, height = 0, size = 0.5, alpha = 0.5) +
  facet_wrap(~Gene, scales = "free_y", nrow = 2) +
  scale_fill_manual(values = c("Other niches" = "grey80",
                               "Granulocyte-rich" = "#cc4c02"), guide = "none") +
  blank_theme +
  theme(axis.text.x = element_text(angle = 30, vjust = 1, hjust = 1),
        strip.text = element_text(face = "italic")) +
  labs(x = NULL, y = expression('log'[2]*' CPM'),
       title = "Granulocyte-response genes in Xenium epithelium")

ggsave(plot = plt_key,
       filename = paste0(pseudobulk_dir, "plots/Granulocyte key genes Xenium epithelium.pdf"),
       width = 130, height = 80, units = "mm")


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

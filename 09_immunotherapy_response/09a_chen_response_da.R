# =============================================================================
# 09_immunotherapy_response/09a_chen_response_da.R
# Stage: 09 Immunotherapy response -- annotation + DA
# -----------------------------------------------------------------------------
# PURPOSE : Load Chen et al. (GSE236581) scRNA-seq; QC (robust-Z>3, >100 genes); SingleR annotation vs MMR atlas (broad + subtype); sccomp Dirichlet-multinomial DA of responder vs non-responder by tissue/timepoint, adjusting for age.
# INPUTS  : GSE236581 raw 10x + GEO metadata; REF_MMR_ATLAS
# OUTPUTS : ./Results_paper/analyses/Immunotherapy/pseudobulk/filtered_counts.qs; DA results
# FIGURES : Table S11 (sccomp_table_response.csv); sccomp fit read by 09b.
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(Seurat)
library(tidyverse)
library(qs)
library(SingleR) 
library(GEOquery)
library(limma)
library(edgeR)
library(Glimma)
library(sccomp)

# Set a homedir for the analysis so as to no use hardcoded file paths
setwd(PROJECT_ROOT)

# Get GEO metadata
GSE236581 <- getGEO("GSE236581", GSEMatrix=T)

# Get all the samples under the GSE object
all_meta <- list()
for(i in 1:length(GSE236581)){

  meta <- Biobase::pData(phenoData(GSE236581[[i]]))%>%
    data.frame()%>%
    mutate(Platform = names(GSE236581)[i])

  all_meta[[i]]<-meta

}
# Add on the SRR ids
GSE236581_anno <- bind_rows(all_meta)

tenx <- Read10X("./Results_paper/analyses/Immunotherapy/raw/tenx/")

# Make it into a seurat object
seu <- CreateSeuratObject(tenx)

rm(tenx)

# Add on mito pcts
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

# Add on some metadata
seu$Sample <- gsub("_.*", "", colnames(seu))

seu$Barcode <- colnames(seu)

unique(seu$Sample)

md2 <- seu@meta.data%>%
  group_by(Sample)%>%
  mutate(m = median(nFeature_RNA))%>%
  mutate(s = mad(nFeature_RNA))%>%
  mutate(robzscore_nFeature_RNA = abs((nFeature_RNA - m) / (s)))%>%
  mutate(m = median(nCount_RNA))%>%
  mutate(s = mad(nCount_RNA))%>%
  mutate(robzscore_nCount_RNA = abs((nCount_RNA - m) / (s)))%>%
  mutate(m = median(percent.mt))%>%
  mutate(s = mad(percent.mt))%>%
  mutate(robzscore_percent.mt = abs((percent.mt - m) / (s)))%>%
  ungroup()%>%
  data.frame()%>%
  # Drop orig.ident since it sometimes is present and seems to cause an errorss
  dplyr::select(-any_of(c("orig.ident")))

rownames(md2) <- md2$Barcode
seu@meta.data <- md2

min_QC_robz <- 3

# Subset down based on QC cutoffs for each sample
VlnPlot(seu, features = "robzscore_nCount_RNA", pt.size = -1, group.by = "Sample")+ NoLegend()+
  geom_hline(yintercept = min_QC_robz)
VlnPlot(seu, features = "robzscore_percent.mt", pt.size = -1, group.by = "Sample")+ NoLegend()+
  geom_hline(yintercept = min_QC_robz)

seu <- subset(seu, subset =  nFeature_RNA > 100 & robzscore_nFeature_RNA < min_QC_robz & robzscore_percent.mt < min_QC_robz & robzscore_nCount_RNA < min_QC_robz)

# # Read the clinical data
clin <- read_csv("./Results_paper/analyses/Immunotherapy/raw/GSE236581_immunotherapy_response.csv")
table(clin$`dMMR/pMMR`, clin$Response,clin$`Treatment Regimen`)
table(clin$`dMMR/pMMR`, clin$Response)
table(clin$Age, clin$Response)
table(clin$`Tumor stage`)


GSE236581_anno_key <- GSE236581_anno%>%
  dplyr::select(title, tissue.ch1, treatment.stage.ch1, )

md <- seu@meta.data%>%
  mutate(`Patient ID` = gsub("-.*", "", Sample))%>%
  mutate(`Patient ID` = gsub("CRC", "P", `Patient ID`))%>%
  left_join(clin)%>%
  mutate(title = gsub("CRC", "P", Sample))%>%
  left_join(GSE236581_anno_key)

rownames(md)<- md$Barcode

#  Add the metadata back on with all annotations
seu@meta.data <- md

mmr_atlas <- qread(REF_MMR_ATLAS)

# Run singleR
predictions_mmr <- SingleR(test=seu@assays$RNA$counts,
                           ref= mmr_atlas@assays$RNA$counts, labels=mmr_atlas$clMidwayPr,
                           aggr.ref = T, num.threads = 10)

table(predictions_mmr$labels)

seu$mmr_midlevel <- predictions_mmr$labels

predictions_mmr_lowlevel <- SingleR(test=seu@assays$RNA$counts,
                           ref= mmr_atlas@assays$RNA$counts, labels=mmr_atlas$cl295v11SubFull,
                           aggr.ref = T, num.threads = 20)

table(predictions_mmr_lowlevel$labels)

seu$mmr_lowlevel <- predictions_mmr_lowlevel$labels

# Set the output directory
pseudobulk_dir <- "./Results_paper/analyses/Immunotherapy/pseudobulk_MMR_covariate/"
system(paste0("mkdir -p ", pseudobulk_dir))

# ==============================================================================
# 1. Load and Clean Data
# ==============================================================================

# Load the pre-saved object
seu <- qread("./Results_paper/analyses/Immunotherapy/pseudobulk/filtered_counts.qs")

# Drop the non CRC samples
seu <- seu[,seu$`Cancer Type` != "Duodenal carcinoma"]

# Clean Response: Only keep CR, PR, SD
seu <- seu[, seu$Response %in% c("CR", "PR", "SD")]

# Create "Responder" (CR+PR) vs "NonResponder" (SD) variable
# This allows us to compare Response vs Non-Response regardless of MMR
seu$Response_Simple <- ifelse(seu$Response %in% c("CR", "PR"), "Responder", "NonResponder")

# Clean MMR variable for design matrix
seu$MMR <- seu$`dMMR/pMMR`

# sccomp

seu$condition <- paste(seu$Response_Simple, 
                       seu$tissue.ch1, 
                       seu$treatment.stage.ch1, sep = "_")
seu$condition <- gsub(" ", "_", seu$condition)

# For sccomp, we need a group for the cell-level abundance
# We can use the low-level annotations
seu$groups_lowlevel <- paste(gsub("-","_",seu$mmr_lowlevel), seu$`Patient ID`, 
                             seu$tissue.ch1, seu$treatment.stage.ch1, sep = "__")


# ==============================================================================
# 2. SCCOMP Analysis (Response vs Non-Response)
# ==============================================================================

sccomp_res <- seu |>
  sccomp_estimate(
    formula_composition = ~ 0 + condition + Age,
    sample = "Sample",
    cell_group = "mmr_lowlevel",
    cores = 20,
    verbose = FALSE,
    bimodal_mean_variability_association = T
  ) |>
  sccomp_test(
    contrasts = c(
      # ==========================================
      # TUMOR: Responder vs NonResponder (SD)
      # ==========================================
      "conditionResponder_Tumor_Pre - conditionNonResponder_Tumor_Pre",
      "conditionResponder_Tumor_Post - conditionNonResponder_Tumor_Post",
      
      # ==========================================
      # ADJACENT NORMAL
      # ==========================================
      "conditionResponder_Adjacent_normal_tissue_Pre - conditionNonResponder_Adjacent_normal_tissue_Pre",
      "conditionResponder_Adjacent_normal_tissue_Post - conditionNonResponder_Adjacent_normal_tissue_Post",
      
      # ==========================================
      # PERIPHERAL BLOOD
      # ==========================================
      "conditionResponder_Peripheral_blood_Pre - conditionNonResponder_Peripheral_blood_Pre",
      "conditionResponder_Peripheral_blood_Post - conditionNonResponder_Peripheral_blood_Post"
    )
  )

# Save sccomp results
plots <- sccomp_res |> plot()
ggsave(plots$credible_intervals_1D, filename = paste0(pseudobulk_dir, "/sccomp_1d_intervals.pdf"), 
       width = 500, height = 800, units = "mm")

sccomp_res_df <- data.frame(sccomp_res) %>%
  filter(c_FDR < 0.05) %>%
  arrange(c_FDR, -abs(c_effect)) %>%
  write_csv(paste0(pseudobulk_dir, "/sccomp_table_response.csv"))

# ==============================================================================
# 3. Pseudobulk & Limma-Voom
# ==============================================================================

# 1. Pseudobulk aggregation
# We aggregate by Sample. We must include MMR in the grouping key to preserve it in metadata,
# but our biological group for design will be 'condition' (Response_Tissue_Time).
seu$pseudobulk_group <- paste(seu$mmr_midlevel, seu$Sample, sep = "::")

avg_expr <- AggregateExpression(seu, group.by = "pseudobulk_group", return.seurat = TRUE)
counts <- avg_expr@assays$RNA$counts

head(colnames(counts))

# 2. Create Bulk Metadata
# We extract metadata from the original object based on the sample IDs in the columns
# (More robust than parsing the string if we have the original mapping, 
# but here we rely on the sample name containing the ID)

bulk_anno <- data.frame(Sample_Unique = colnames(counts)) %>%
  separate(Sample_Unique, into = c("Sample_ID", "CellType"), sep = "__", remove = FALSE)

# Join back the simplified metadata from the Seurat object
# We create a lookup table from the Seurat metadata
meta_lookup <- seu@meta.data %>%
  dplyr::select(Sample, Patient_ID = `Patient ID`, Response_Simple, 
                Tissue = tissue.ch1, Timepoint = treatment.stage.ch1, 
                MMR, Age) %>%
  distinct()

bulk_anno <- bulk_anno %>%
  left_join(meta_lookup, by = c("Sample_ID" = "Sample")) %>%
  # Create the simplified Condition (Response + Tissue + Time)
  mutate(Condition = paste(Response_Simple, Tissue, Timepoint, sep = "_")) %>%
  mutate(Condition = gsub(" ", "_", Condition)) %>%
  # Ensure MMR is a factor
  mutate(MMR = factor(MMR))

system(paste0("mkdir -p ", pseudobulk_dir, "glimma/mds/"))
system(paste0("mkdir -p ", pseudobulk_dir, "toptables/"))
system(paste0("mkdir -p ", pseudobulk_dir, "glimma/volcano/"))

# 3. Limma Loop
for(celltype in unique(bulk_anno$CellType)){
  
  print(paste("Running", celltype))
  
  # A. Subset
  sub_anno <- bulk_anno %>% filter(CellType == celltype)
  sub_counts <- counts[, sub_anno$Sample_Unique]
  
  # B. DGEList
  y <- DGEList(counts = sub_counts)
  # Filter genes based on the biological groups (Condition)
  keep <- filterByExpr(y, group = sub_anno$Condition)
  y <- y[keep, , keep.lib.sizes=FALSE]
  y <- calcNormFactors(y)
  
  # C. Save MDS (Color by Condition, shape by MMR if possible, but glimma takes groups)
  mds_save <- paste0(pseudobulk_dir, "glimma/mds/", celltype, "_MDS.html")
  try({
    htmlwidgets::saveWidget(glimmaMDS(y, groups = sub_anno, labels = sub_anno$Condition), mds_save)
  })
  
  # D. Design Matrix: Condition + MMR
  # ~ 0 + Condition + MMR
  # This fits a mean for each (Response_Tissue_Time) group, plus a shift for MMR.
  # Note: Since MMR is not part of 'Condition', the model assumes the MMR effect is
  # consistent across all Conditions (main effects model). This aligns with "modelled as not of interest".
  
  design <- model.matrix(~ 0 + Condition + Age, data = sub_anno)
  
  # Clean column names
  colnames(design) <- gsub("Condition", "", colnames(design))
  colnames(design) <- gsub("MMR", "", colnames(design))
  
  # Voom
  v <- voom(y, design, plot = FALSE)
  fit <- lmFit(v, design)
  
  design_cols <- colnames(design)
  
  # F. Contrast Generation: Responder vs NonResponder
  # Logic: Look for pairs of Responder_X and NonResponder_X
  
  # Extract suffixes (Tissue_Timepoint)
  suffixes <- unique(gsub("^(Responder_|NonResponder_)", "", design_cols))
  # Remove the MMR columns from the suffix list (they don't start with Responder/NonResponder)
  suffixes <- suffixes[!suffixes %in% c("dMMR", "pMMR")]
  
  cont.matrix <- matrix(0, nrow = length(design_cols), ncol = 0)
  rownames(cont.matrix) <- design_cols
  
  for (suffix in suffixes) {
    
    col_Resp <- paste0("Responder_", suffix)
    col_NonResp <- paste0("NonResponder_", suffix)
    
    # Check if both columns exist in the design
    if (col_Resp %in% design_cols && col_NonResp %in% design_cols) {
      
      # Contrast: Responder - NonResponder
      # Since MMR is an additive term in the design, this contrast compares
      # Responders to NonResponders *for a fixed MMR status*.
      contrast_vec <- setNames(rep(0, length(design_cols)), design_cols)
      
      contrast_vec[col_Resp] <- 1
      contrast_vec[col_NonResp] <- -1
      
      c_name <- paste0("Responder_vs_NonResponder_", suffix)
      
      cont.matrix <- cbind(cont.matrix, contrast_vec)
      colnames(cont.matrix)[ncol(cont.matrix)] <- c_name
    }
  }
  
  if(ncol(cont.matrix) > 0){
    
    # G. Fit Contrasts
    fit2 <- contrasts.fit(fit, cont.matrix)
    fit2 <- eBayes(fit2, robust = TRUE)
    
    # Save Summary
    write_csv(data.frame(summary(decideTests(fit2))), 
              paste0(pseudobulk_dir, "toptables/", celltype, "_summary.csv"))
    
    # H. Save Toptables
    for(contrast_name in colnames(cont.matrix)){
      
      toptable <- topTable(fit2, coef = contrast_name, sort.by = "p", number = Inf) %>%
        rownames_to_column("SYMBOL")
      
      write_csv(toptable, paste0(pseudobulk_dir, "toptables/", celltype, "_", contrast_name, ".csv"))
      
      # I. Volcano Plot
      if(sum(toptable$adj.P.Val < 0.05) > 5){
        suffix_clean <- gsub("Responder_vs_NonResponder_", "", contrast_name)
        
        # Filter samples matching this suffix for the plot
        relevant_samples <- sub_anno[grepl(suffix_clean, sub_anno$Condition), ]
        
        if(nrow(relevant_samples) > 0){
          y_filt <- y[, relevant_samples$Sample_Unique]
          
          vol_save <- paste0(pseudobulk_dir, "glimma/volcano/", celltype, "_", contrast_name, "_volcano.html")
          try({
            htmlwidgets::saveWidget(
              glimmaVolcano(fit2, coef = contrast_name, main = paste(celltype, contrast_name),
                            counts = y_filt$counts, groups = relevant_samples$Condition), 
              vol_save
            )
          })
        }
      }
    }
  }
}

# Clean up
system(paste0("rm -r ", pseudobulk_dir, "glimma/*/*_files"))

# ==============================================================================
# 4. Compile Results
# ==============================================================================

all_toptables <- list.files(paste0(pseudobulk_dir, "toptables/"), pattern = ".csv", full.names = T)
all_toptables <- all_toptables[!grepl("_summary.csv", all_toptables)]

tt_list <- list()
for(i in seq_along(all_toptables)){
  fname <- basename(all_toptables[i])
  tt <- read_csv(all_toptables[i], show_col_types = FALSE) %>%
    mutate(Source_File = fname)
  tt_list[[i]] <- tt
}

toptables_signif <- bind_rows(tt_list) %>%
  filter(adj.P.Val < 0.05) %>%
  arrange(adj.P.Val) %>%
  mutate(celltype = gsub("_.*", "", Source_File))%>%
  write_csv(paste0(pseudobulk_dir, "Compiled_toptables_significant_genes.csv"))

print("Analysis with MMR as covariate Complete.")


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

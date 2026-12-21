# =============================================================================
# 09_immunotherapy_response/09b_chen_response_sccomp_plot.R
# Stage: 09 Immunotherapy response -- sccomp plotting
# -----------------------------------------------------------------------------
# PURPOSE : Plot the Chen DA results: responder vs non-responder (CR/PR vs SD), with MMR as a covariate.
# INPUTS  : filtered_counts.qs from 09a
# OUTPUTS : sccomp interval plots for key TLS-associated cell types
# FIGURES : Fig 7A (sccomp hit plots).
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

# Load shared path configuration (expects working dir = repo root on first run)
if (!exists("PROJECT_ROOT")) source("config.R")

library(tidyverse)
library(Seurat)
library(qs)

# ==============================================================================
# 1. Setup & Data Loading
# ==============================================================================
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

# Define your output directory if not already set
pseudobulk_dir <- "./Results_paper/analyses/Immunotherapy/pseudobulk_MMR_covariate/"
system(paste0("mkdir -p ", pseudobulk_dir, "plots/"))

# Load sccomp results (if not already in environment)
sccomp_stats <- read_csv(paste0(pseudobulk_dir, "sccomp_table_Response_adjusted_MMR.csv"))

# ==============================================================================
# 2. Calculate Real Proportions (Handling Zeros Correctly)
# ==============================================================================

# Create a lookup table for sample metadata
# We do this because the 'count' function drops unused columns
meta_map <- seu@meta.data %>%
  dplyr::select(Sample, Response_Simple, tissue.ch1, treatment.stage.ch1, MMR) %>%
  distinct()

# Calculate proportions
props_df <- seu@meta.data %>%
  # 1. Count cells per Sample and CellType
  dplyr::count(Sample, mmr_lowlevel) %>%
  
  # 2. IMPORTANT: Fill in missing combinations with 0
  # This ensures a sample with 0 B-cells is recorded as 0, not missing
  complete(Sample, mmr_lowlevel, fill = list(n = 0)) %>%
  
  # 3. Calculate Totals per Sample (Denominator)
  group_by(Sample) %>%
  mutate(Total_Cells = sum(n)) %>%
  ungroup() %>%
  
  # 4. Calculate Proportion
  mutate(prop = n / Total_Cells) %>%
  
  # 5. dplyr::rename for consistency
  dplyr::rename(CellType = mmr_lowlevel) %>%
  
  # 6. Add the clinical metadata back
  left_join(meta_map, by = "Sample") %>%
  
  # 7. dplyr::rename columns for the plotting function
  dplyr::rename(Tissue = tissue.ch1, 
         Timepoint = treatment.stage.ch1)%>%
  filter(Timepoint != "On")

# ==============================================================================
# 3. Define Plotting Function
# ==============================================================================

plot_sccomp_hit <- function(target_cell, target_tissue) {
  
  # Filter data for this specific cell and tissue
  plot_data <- props_df %>%
    filter(CellType == target_cell) %>%
    filter(Tissue == target_tissue) %>%
    # Set factor levels for clean plotting order
    mutate(Response_Simple = factor(Response_Simple, levels = c("Responder", "NonResponder")))%>%
    mutate(Timepoint = factor(Timepoint, levels = c("Pre", "Post")))
  
  # Create Plot
  p <- ggplot(plot_data, aes(x = Response_Simple, y = prop, fill = Response_Simple)) +
    # Boxplot showing the main comparison
    geom_boxplot(alpha = 0.4, outlier.shape = NA) +
    
    # Jittered points COLORED by MMR
    # This reveals if the effect is driven by MMR status (confounding) or valid across both
    geom_jitter(aes(color = MMR), width = 0.2, size = 3, alpha = 0.8) +
    
    # Facet by Timepoint to separate Pre/On/Post
    facet_wrap(~Timepoint, scales = "free_y") +
    
    # Colors
    scale_fill_manual(values = c("NonResponder" = "grey70", "Responder" = "#E69F00")) +
    scale_color_manual(values = c("dMMR" = "#D55E00", "pMMR" = "#0072B2")) +
    
    # Labels
    labs(title = paste0(target_cell, " in ", target_tissue),
         subtitle = "Responder vs Non-Responder (Points colored by MMR)",
         y = "Proportion of Total Cells",
         x = "Response") +
    
    theme_bw() +
    theme(strip.background = element_rect(fill = "white"),
          panel.grid = element_blank())
  
  return(p)
}

# Get top 10 significant hits
top_hits <- sccomp_stats %>%
  arrange(abs(c_effect)) 

print(paste("Found", nrow(top_hits), "significant hits to plot."))

if(nrow(top_hits) > 0){
  for(i in 1:nrow(top_hits)) {
    
    # --- FIX IS HERE ---
    # sccomp uses the original column name in the output.
    # We used cell_group = "mmr_lowlevel" in the estimate step, so the column is "mmr_lowlevel"
    curr_cell <- top_hits$mmr_lowlevel[i]
    
    # Extract Tissue from the parameter string
    param_str <- top_hits$parameter[i]
    
    curr_tissue <- NA
    if(grepl("Tumor", param_str)) curr_tissue <- "Tumor"
    if(grepl("Adjacent", param_str)) curr_tissue <- "Adjacent normal tissue"
    if(grepl("Peripheral", param_str)) curr_tissue <- "Peripheral blood"
    
    # Safety check: ensure both cell and tissue are detected
    if(!is.na(curr_tissue) && !is.null(curr_cell) && length(curr_cell) > 0){
      
      print(paste("Plotting:", curr_cell, "in", curr_tissue))
      
      tryCatch({
        # Generate plot
        p <- plot_sccomp_hit(curr_cell, curr_tissue)
        
        # Create safe filename
        safe_name <- gsub("[^[:alnum:]]", "_", curr_cell)
        filename <- paste0(pseudobulk_dir, "plots/TopHit_", i, "_", safe_name, "_", curr_tissue, ".pdf")
        
        # Save
        ggsave(filename, p, width = 8, height = 6)
      }, error = function(e){
        print(paste("Skipping", curr_cell, "- Error in plotting:", e$message))
      })
      
    } else {
      print(paste("Skipping row", i, "- Could not identify Cell Type or Tissue."))
    }
  }
} else {
  print("No significant hits found (FDR < 0.05).")
}


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

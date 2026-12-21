# =============================================================================
# 01_cosmx_processing/01e_probe_comparison.R
# Stage: 01 CosMx processing -- V1 vs V2 probe panel comparison
# -----------------------------------------------------------------------------
# PURPOSE : List every probe of the two CosMx panels and which panel carries
#           it: the V1 (TAP) panel of slides 1-5 and the V2 (commercial) panel
#           of slides 6-9. Probes on both panels are the ones the combined
#           analyses use. Code taken unchanged from the probe-name step of the
#           earlier combined-probeset script (where it had been run once and
#           commented out); only the final renamed copy for Table S16 is new.
# INPUTS  : ./raw/Run5654_Tumor_A/ (a V1 slide); ./raw/10501A/ (a V2 slide)
# OUTPUTS : Intermediate/Probenames.csv (read by 01a, so run this first)
#           Results_paper/Tables/Table S16. CosMx V1-V2 probe comparison.csv
# FIGURES : Table S16 (Probenames.csv with the columns renamed: either = Probe,
#           g1 = Commercial, TAP = TAP, both = Both)
# -----------------------------------------------------------------------------
# NOTE: figure and table numbers are the final Cancer Research numbering;
#       README.md maps every figure panel and table to its script.
# =============================================================================

if (!exists("PROJECT_ROOT")) source("config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})

source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)
system(paste0("mkdir -p ", "./Intermediate/ ./Results_paper/Tables/"))

# Read the counts only out of one slide of each panel
Tumor_A <- get_nano_counts(data.dir = "./raw/Run5654_Tumor_A/",sample_name = "Tumour_A")
g1 <- get_nano_counts_FIX(data.dir = "./raw/10501A/",sample_name = "10501A")

# Get a data frame of probe changes
rownames(g1)[!rownames(g1) %in% rownames(Tumor_A)]
rownames(Tumor_A)[!rownames(Tumor_A) %in% rownames(g1)]

names_g <- data.frame(either = rownames(g1), g1 = rownames(g1))
names_nano <- data.frame(either = rownames(Tumor_A), TAP = rownames(Tumor_A))

# Save the names of the different probes
all_names <- full_join(names_g, names_nano)%>%
  mutate(both = replace(either, is.na(g1)| is.na(TAP), NA))%>%
  arrange(both)%>%
  write_csv("./Intermediate/Probenames.csv")

# Table S16: the same table with reader-facing column names
write_csv(all_names %>%
            select(Probe = either, Commercial = g1, TAP, Both = both),
          "./Results_paper/Tables/Table S16. CosMx V1-V2 probe comparison.csv")


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

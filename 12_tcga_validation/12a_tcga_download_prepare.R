# =============================================================================
# 12_tcga_validation/12a_tcga_download_prepare.R
# Stage: 12 TCGA validation -- download expression + attach clinical
# -----------------------------------------------------------------------------
# PURPOSE : Download TCGA-COAD + TCGA-READ STAR counts, build a primary-tumour
#           log2-CPM matrix (one sample per patient), and attach survival,
#           stage, sex and MSI -- all read from the cBioPortal PanCancer
#           clinical table (one tidy source). Saves one object for 12b.
# INPUTS  : GDC (via TCGAbiolinks); Results/coadread_tcga_pan_can_atlas_2018_clinical_data.tsv
# OUTPUTS : <tcga_dir>/TCGA_CRC_expr_clin.qs  (list: logCPM + meta)
# FIGURES : None directly; builds the TCGA object read by 12b (Figs 6H,
#           7B-E; Table S12).
# =============================================================================
if (!exists("PROJECT_ROOT")) source("config.R")
library(TCGAbiolinks)
library(SummarizedExperiment)
library(edgeR)
library(tidyverse)
library(qs)
source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)

tcga_dir  <- "./Results_paper/analyses/TCGA_validation/"
system(paste0("mkdir -p ", tcga_dir, "Tables"))
cbio_file <- file.path("./Results_paper/analyses/TCGA_validation/coadread_tcga_pan_can_atlas_2018_clinical_data.tsv")

# =============================================================================
# 1. Expression: STAR counts -> primary tumours -> gene symbols -> logCPM
# =============================================================================
query <- GDCquery(
  project       = c("TCGA-COAD", "TCGA-READ"),
  data.category = "Transcriptome Profiling",
  data.type     = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)
GDCdownload(query, directory = paste0(tcga_dir, "GDCdata"))
se <- GDCprepare(query, directory = paste0(tcga_dir, "GDCdata"))
qsave(se, paste0(tcga_dir, "TCGA_CRC_SE_raw.qs"))
se <- qread(paste0(tcga_dir, "TCGA_CRC_SE_raw.qs"))

se <- se[, se$sample_type == "Primary Tumor"]
se <- se[, !duplicated(se$patient)]

counts <- assay(se, "unstranded")
sym    <- rowData(se)$gene_name
keepg  <- !is.na(sym) & sym != ""
counts <- rowsum(counts[keepg, ], group = sym[keepg])   # collapse dup symbols

dge  <- DGEList(counts)
keep <- rowSums(cpm(counts) > 1) > 10                    # permissive (keeps subset-expressed genes)
dge  <- dge[keep, , keep.lib.sizes = FALSE]
dge  <- calcNormFactors(dge)
logCPM <- cpm(dge, log = TRUE)
colnames(logCPM) <- se$patient

# =============================================================================
# 2. Clinical + survival + MSI  (all from the cBioPortal table)
# =============================================================================
clin <- read_tsv(cbio_file, show_col_types = FALSE)
parse_status <- function(x) as.integer(sub(":.*", "", x))   # "1:PROGRESSION" -> 1

meta <- clin %>%
  transmute(
    patient   = `Patient ID`,
    tissue    = `TCGA PanCanAtlas Cancer Type Acronym`,      # COAD / READ
    age       = as.numeric(`Diagnosis Age`),
    sex       = Sex,
    stage     = `Neoplasm Disease Stage American Joint Committee on Cancer Code`,
    PFI       = parse_status(`Progression Free Status`),
    PFI.time  = as.numeric(`Progress Free Survival (Months)`),
    OS        = parse_status(`Overall Survival Status`),
    OS.time   = as.numeric(`Overall Survival (Months)`),
    MSIsensor = as.numeric(`MSIsensor Score`),
    site_code = `International Classification of Diseases for Oncology, Third Edition ICD-O-3 Site Code`
  ) %>%
  mutate(
    stage_grp = case_when(grepl("IV", stage) ~ "IV", grepl("III", stage) ~ "III",
                          grepl("II", stage) ~ "II", grepl("I", stage) ~ "I",
                          TRUE ~ NA_character_),
    stage_grp = factor(stage_grp, levels = c("I","II","III","IV")),
    # MSIsensor >= 3.5 = MSI-H (standard cutoff); missing kept as "Unknown"
    MSI_grp   = case_when(MSIsensor >= 3.5 ~ "MSI-H",
                          MSIsensor <  3.5 ~ "MSS/MSI-L",
                          TRUE ~ "Unknown"),
    # Tumour sidedness from ICD-O-3 site code (captures location AND colon/rectum).
    # C18.0-.4 = cecum..transverse (right); C18.5-.7 = splenic flex..sigmoid (left);
    # C19/C20 = rectum; C18.9 (colon NOS) and anything else = Unknown.
    location  = case_when(
      site_code %in% c("C18.0","C18.1","C18.2","C18.3","C18.4") ~ "Right",
      site_code %in% c("C18.5","C18.6","C18.7")                 ~ "Left",
      grepl("^C19|^C20", site_code)                            ~ "Rectum",
      TRUE                                                      ~ "Unknown"),
    location  = factor(location, levels = c("Left","Right","Rectum","Unknown"))
  )

# =============================================================================
# 3. Align expression + metadata to shared patients
# =============================================================================
common <- intersect(colnames(logCPM), meta$patient)
logCPM <- logCPM[, common]
meta   <- meta[match(common, meta$patient), ]
stopifnot(all(colnames(logCPM) == meta$patient))

message(length(common), " patients matched.")
print(table(meta$MSI_grp, useNA = "always"))
write_csv(meta, paste0(tcga_dir, "Tables/TCGA_CRC_clinical.csv"))
qsave(list(logCPM = logCPM, meta = meta),
      paste0(tcga_dir, "TCGA_CRC_expr_clin.qs"))


# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info",
                       format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

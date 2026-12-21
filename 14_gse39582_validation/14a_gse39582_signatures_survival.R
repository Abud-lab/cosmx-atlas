# =============================================================================
# 14_gse39582_validation/14a_gse39582_signatures_survival.R
# Stage 14 - GSE39582 validation: independent replication of the TCGA survival
#            analysis (stage 12) in the Marisa GSE39582 CRC microarray cohort.
# -----------------------------------------------------------------------------
# PAPER (final Cancer Research numbering; letters below are the code's own
# panel letters in GSE39582_summary_RFS.pdf, assembled in Illustrator):
#   Supp Fig S5A = a; S5B = c (stem / fetal); S5C, D = f, g. Panels b
#   (CMS-adjusted) and d, e (Kaplan-Meier) and the OS outputs are not used.
#
# This script produces ONLY the 180 mm summary figure (the independent-cohort
# analogue of TCGA Figure 7) and the tables behind its two forest panels.
# Everything not shown on that figure has been removed.
#
# SUMMARY FIGURE PANELS (GSE39582_summary_<ENDPOINT>.pdf)
#   a  adjusted forest ................ summary signatures, clinical covariates
#   b  CMS-adjusted forest ............ + CMS (sensitivity)
#   c  stem / foetal programmes ...... published + curated sets, by class
#   d  Kaplan-Meier .................. TLS response (epithelial)
#   e  Kaplan-Meier .................. granulocyte response (epithelial)
#   f  scatter ....................... granulocyte vs foetal reversion
#   g  scatter ....................... granulocyte vs stem reversion
#   + Cox_summary_adjusted_<E>.csv and Cox_summary_cms_adjusted_<E>.csv.
#
# WHY THIS EXISTS
#   A second, orthogonal-platform check on the TCGA result, using the IDENTICAL
#   atlas signatures / ssGSEA + Cox pipeline / figure layout as 12b. Differences:
#   expression + clinical come from GEO (Affymetrix U133 Plus 2 microarray);
#   endpoints are RFS (the PFI analogue) and OS; the TCGA-only mRNAsi (Malta) and
#   ABSOLUTE purity covariates are dropped, so panel b adjusts for CMS only.
#
# CMScaller ON MICROARRAY
#   CMScaller's core is rank-based Nearest Template Prediction, so it works on
#   microarray as well as RNA-seq. RNAseq = FALSE (used below) skips the count-
#   specific preprocessing; GSE39582 values are already RMA-normalised log2.
#
# HOW TO RUN
#   Source top-to-bottom (interactively). No command-line arguments. Signatures
#   are scored ONCE, then each endpoint (RFS, OS) is handled by one loop.
#
# STRUCTURE
#   A. config + libraries
#   B. helper functions
#   C. constants (covariate sets, displayed signatures, plot labels)
#   D. load GSE39582 (expression + clinical)
#   E. build + score signatures + directional indices + CMS  (done once)
#   F. ENDPOINT loop: build the six panels -> assemble + save the figure
# =============================================================================

# ----------------------------------------------------------------------------
# A. CONFIG + LIBRARIES
# ----------------------------------------------------------------------------
if (!exists("PROJECT_ROOT")) source("config.R")
library(tidyverse)
library(qs)
library(GSVA)        # ssGSEA / GSVA scoring
library(survival)    # Cox models, Kaplan-Meier
library(GSA)         # GMT reader
library(GEOquery)    # download the GSE39582 series matrix
library(limma)       # avereps() to collapse probes -> gene symbols
library(cowplot)     # multi-panel figure assembly
library(CMScaller)   # consensus molecular subtype (CMS) calls (panel b)
source(file.path(CODE_ROOT, "R/functions.R"))
setwd(PROJECT_ROOT)

# Seed the script. CMScaller() classifies by nearest-template prediction with
# permutation testing and is stochastic, so without this the CMS calls -- and
# therefore the hazard ratios, p-values and FDRs in the CMS-adjusted panel --
# move between runs.
set.seed(42)

# ---- run configuration (the only knobs) -------------------------------------
gse_dir      <- "./Results_paper/analyses/GSE39582_validation/"
for (d in c("Tables", "Plots")) dir.create(paste0(gse_dir, d), recursive = TRUE, showWarnings = FALSE)
ENDPOINTS    <- c("RFS", "OS")   # survival endpoints to plot; looped over below
SCORE_METHOD <- "ssgsea"         # "ssgsea" (standard) or "gsva"

# =============================================================================
# B. HELPER FUNCTIONS
#    The Cox / plotting helpers operate on the current endpoint's global `sdf`
#    (rebuilt each pass of the ENDPOINT loop) and on the constants in block C.
# =============================================================================

# --- score_sets(): score gene sets across all samples with the chosen method.
score_sets <- function(mat, sets) {
  if (SCORE_METHOD == "ssgsea") {
    param <- ssgseaParam(mat, sets)
  } else if (SCORE_METHOD == "gsva") {
    param <- gsvaParam(mat, sets, kcdf = "Gaussian")
  } else {
    stop("SCORE_METHOD must be 'ssgsea' or 'gsva'")
  }
  gsva(param)
}

# --- sig_from_tt(): pull up- or down-regulated genes (FDR < 0.05) from a limma
#     toptable; direction is the sign of the t-statistic.
sig_from_tt <- function(file, direction = c("up", "down"), fdr = 0.05, symbol_col = "SYMBOL") {
  direction <- match.arg(direction)
  tt <- read_csv(file, show_col_types = FALSE)
  tt <- filter(tt, adj.P.Val < fdr)
  if (direction == "up") {
    tt <- filter(tt, t > 0)      # up-regulated   = positive t
  } else {
    tt <- filter(tt, t < 0)      # down-regulated = negative t
  }
  tt[[symbol_col]]
}

# --- clean_gene_column(): tidy one column of the published-gene-set table
#     (drop NA / blanks, trim whitespace, de-duplicate).
clean_gene_column <- function(x) {
  x <- x[!is.na(x) & x != ""]
  x <- trimws(x)
  unique(x)
}

# --- pull_ch(): grab a GEO phenotype column by (case-insensitive) regex on its
#     name, returning a cleaned character vector (blanks / "N/A" -> NA).
pull_ch <- function(pat) {
  col <- grep(pat, colnames(pd), value = TRUE, ignore.case = TRUE)[1]
  if (is.na(col)) return(rep(NA_character_, nrow(pd)))
  v <- trimws(as.character(pd[[col]]))
  v[v %in% c("N/A", "NA", "")] <- NA
  v
}

# --- run_cox(): fit ONE signature (z-scored) under one covariate set and return
#     HR / 95% CI / p for the score term (HR is per SD).
run_cox <- function(s, covars, model_label) {
  d <- sdf                                     # work on a local copy
  # Restrict to the rows the model will actually fit BEFORE scaling. coxph drops
  # incomplete cases, so scaling over the full cohort first leaves the fitted SD
  # != 1 and "HR per SD" is only approximate -- which bites in the fully adjusted
  # model, where mRNAsi and purity are missing for some patients.
  vars <- intersect(all.vars(as.formula(paste0("~ ", covars))), colnames(d))
  d <- d[stats::complete.cases(d[, c(s, "time", "event", vars), drop = FALSE]), ,
         drop = FALSE]
  d$score <- as.numeric(scale(d[[s]]))         # z-score -> HR per SD
  form <- as.formula(paste0("Surv(time, event) ~ score + ", covars))
  cox  <- coxph(form, data = d)
  ci   <- summary(cox)$conf.int["score", ]
  tibble(signature = s, model = model_label,
         HR = ci["exp(coef)"], lo = ci["lower .95"], hi = ci["upper .95"],
         p  = summary(cox)$coefficients["score", "Pr(>|z|)"],
         n  = cox$n, nevent = cox$nevent)
}

# --- summary_forest(): forest plot of the summary signatures (panels a/b) under
#     a covariate set; BH-FDR shown on the plot is computed across just these
#     displayed signatures. Also writes the underlying table.
# level_order: pass the levels from the first panel so both forests use one row
# order and the second can drop its y-axis labels. show_y = FALSE strips them.
summary_forest <- function(covars, title, tag, level_order = NULL, show_y = TRUE) {
  res <- map_dfr(summary_vars, run_cox, covars = covars, model_label = "m")
  res <- mutate(res, fdr = p.adjust(p, "BH"))
  write_csv(res, paste0(gse_dir, "Tables/Cox_summary_", tag, "_", ENDPOINT, ".csv"))
  res <- res %>%
    mutate(label = str_wrap(recode(signature, !!!nice_labels), 24),
           class = factor(unname(summary_class[signature]), levels = SUMMARY_CLASS_LEVELS),
           label = if (is.null(level_order)) fct_reorder(label, HR)
                   else factor(label, levels = level_order))
  p <- ggplot(res, aes(HR, label)) +
    facet_grid(class ~ ., scales = "free_y", space = "free_y") +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, fatten = 2, colour = "grey20") +
    geom_text(aes(x = hi, label = paste0("FDR ", signif(fdr, 2))),
              hjust = -0.1, size = 1.6, colour = "grey30") +
    scale_x_log10(breaks = c(0.75, 1, 1.5), minor_breaks = NULL,
                  expand = expansion(mult = c(0.05, 0.85))) +
    labs(x = paste0("HR per SD (", ENDPOINT, ")"), y = NULL,
         title = str_wrap(title, 24),
         subtitle = "GSE39582 CRC") +
    blank_theme +
    theme(strip.background = element_rect(fill = "grey95", colour = "black"),
          strip.text.y = element_text(angle = 0, face = "bold", size = 5.5))
  if (!show_y) {
    # Extra left margin: without the y-axis labels the title starts at the panel
    # edge and runs into the cowplot panel letter.
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                   plot.margin = margin(2, 2, 2, 10))
  } else {
    # Strips are shown once, on the right-hand panel only.
    p <- p + theme(strip.background = element_blank(), strip.text.y = element_blank())
  }
  p
}

# --- km_ggplot(): tertile Kaplan-Meier curve for one signature (panels c/d).
km_ggplot <- function(s, title) {
  cuts <- quantile(sdf[[s]], c(0, 1/3, 2/3, 1), na.rm = TRUE)
  d  <- mutate(sdf, grp = cut(.data[[s]], cuts, labels = c("Low", "Mid", "High"),
                              include.lowest = TRUE))
  sf <- survfit(Surv(time, event) ~ grp, data = d)
  pv <- 1 - pchisq(survdiff(Surv(time, event) ~ grp, data = d)$chisq, df = 2)
  # step-function coordinates, forcing every stratum to start at (0, 1)
  kd <- tibble(time = sf$time, surv = sf$surv,
               strata = sub("grp=", "", rep(names(sf$strata), sf$strata)))
  kd <- bind_rows(tibble(time = 0, surv = 1, strata = c("Low", "Mid", "High")), kd) %>%
    mutate(strata = factor(strata, levels = c("Low", "Mid", "High"))) %>%
    arrange(strata, time)
  ggplot(kd, aes(time, surv, colour = strata)) +
    geom_step(linewidth = 0.5) +
    scale_colour_manual(values = c(Low = "#4575b4", Mid = "grey60", High = "#d73027")) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = paste0(ENDPOINT, " time (months)"), y = "Survival probability", colour = NULL,
         title = title, subtitle = paste0("log-rank p = ", signif(pv, 2))) +
    blank_theme +
    theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0),
          legend.key.size = unit(3, "mm"))
}

# --- corr_scatter(): scatter of the granulocyte response vs another directional
#     index (foetal or stem reversion), annotated with the Pearson r (panels f/g).
corr_scatter <- function(yvar, ylab) {
  r <- round(cor(sdf$Granulocyte_inflammation, sdf[[yvar]], use = "complete.obs"), 2)
  ggplot(sdf, aes(Granulocyte_inflammation, .data[[yvar]])) +
    geom_point(size = 0.5, alpha = 0.5, colour = "grey40") +
    geom_smooth(method = "lm", se = TRUE, colour = "#e08214", fill = "#e0821455", linewidth = 0.6) +
    labs(x = str_wrap("Epithelial response to granulocyte, up-down", 30) %>%
           paste0("\nssGSEA index, z(up) - z(down)"),
         y = paste0(str_wrap(ylab, 26), "\nssGSEA index, z(up) - z(down)"),
         title = str_wrap(paste0("Granulocyte response vs ", ylab), 30),
         subtitle = paste0("Pearson r = ", r)) +
    blank_theme + theme(aspect.ratio = 1)
}

# =============================================================================
# C. CONSTANTS: covariate sets, displayed signatures, plot labels
# =============================================================================
covars_adj <- "age + sex + stage_grp + location + MSI_grp"          # panel a
covars_cms <- "age + sex + stage_grp + location + MSI_grp + CMS"    # panel b (+ CMS sensitivity)

# Signatures shown in the forest panels (a/b)
# Grouped as in Figure 2: the four Gut Cell Atlas signatures, the Pelka
# cell-type marker sets, then the two epithelial response indices. The combined
# up-minus-down reversion indices (Fetal_reversion, Stem_reversion,
# GranuloTLS_balance) are no longer displayed -- the four signatures are shown
# directly instead. They are still computed, since the KM and scatter panels use
# the granulocyte and TLS response indices.
# Newline before the bracket so the facet strips wrap onto two short lines
# instead of one long one, which was eating panel width.
SUMMARY_CLASS_LEVELS <- c("Epithelial response", "Cell type\n(Pelka)")

# Panel c is a separate analysis over the stem/foetal programmes, with its own
# multiple-testing correction. The four derived signatures are shown there, so
# they are left out here and the BH correction in a/b runs across these six only.
summary_vars <- c("Granulocyte_inflammation", "TLS_reversion",
                  "Neutrophil_markers", "CD4_markers",
                  make.names("cE09 (Best4)"), make.names("cE07 (Goblet/Enterocyte)"))

summary_class <- c(
  Neutrophil_markers = "Cell type\n(Pelka)",   CD4_markers = "Cell type\n(Pelka)",
  Granulocyte_inflammation = "Epithelial response",
  TLS_reversion            = "Epithelial response")
summary_class[make.names("cE07 (Goblet/Enterocyte)")] <- "Cell type\n(Pelka)"
summary_class[make.names("cE09 (Best4)")]             <- "Cell type\n(Pelka)"

# Stem / foetal programmes shown in panel e, grouped by class
stem_sets  <- c("Moorman_Fetal", "Mzoughi_OnF", "Fetal_up", "Fetal_down",   # foetal / oncofoetal
                "Vasquez_RSC", "Regenerative_stem",                         # revival / regenerative
                "CBC_stem", "Stem_up", "Stem_down")                         # canonical CBC / LGR5
stem_class <- c(Moorman_Fetal = "Fetal / oncofetal", Mzoughi_OnF = "Fetal / oncofetal",
                Fetal_up = "Fetal / oncofetal", Fetal_down = "Adult / differentiated",
                Vasquez_RSC = "Revival / regenerative", Regenerative_stem = "Revival / regenerative",
                CBC_stem = "Adult / LGR5 stem",
                Stem_up = "Adult / LGR5 stem", Stem_down = "Adult / differentiated")
stem_pal   <- c("Fetal / oncofetal" = "#e08214", "Revival / regenerative" = "#8073ac",
                "Adult / LGR5 stem" = "grey45", "Adult / differentiated" = "#35978f")

# Reader-friendly display names (code name -> label used on the plots)
nice_labels <- c(
  Granulocyte_inflammation      = "Epithelial response to granulocyte, up-down",
  Granulocyte_inflammation_up   = "Epithelial response to granulocyte, up",
  Granulocyte_inflammation_down = "Epithelial response to granulocyte, down",
  TLS_sig_epi_up                = "Epithelial response to TLS, up",
  TLS_sig_epi_down              = "Epithelial response to TLS, down",
  GranuloTLS_balance       = "Granulocyte-vs-TLS response (epithelial)",
  Fetal_reversion          = "Fetal enterocyte, up-down",
  Stem_reversion           = "Adult intestinal stem cell, up-down",
  TLS_reversion            = "Epithelial response to TLS, up-down",
  # Named as in Figure 2
  Fetal_up                 = "Fetal enterocyte",
  Fetal_down               = "Adult enterocyte",
  Stem_up                  = "Adult intestinal stem cell",
  Stem_down                = "Adult enterocyte differentiation",
  Neutrophil_markers       = "cM10 (Granulocyte)",
  CD4_markers              = "cTNI02 (CD4+ IL7R+SELL+)",
  Moorman_Fetal            = "Fetal (Moorman)",
  Mzoughi_OnF              = "Oncofetal (Mzoughi)",
  Vasquez_RSC              = "Revival SC (Vasquez)",
  Regenerative_stem        = "Regenerative stem",
  CBC_stem                 = "CBC / LGR5 stem")
# Pelka low-level cell types shown in the forest panels (safe names as keys)
nice_labels[make.names("cE07 (Goblet/Enterocyte)")] <- "cE07 (Goblet/Enterocyte)"
nice_labels[make.names("cE09 (Best4)")]             <- "cE09 (Best4)"

# =============================================================================
# D. LOAD GSE39582 -> gene x sample log2 matrix + clinical table
# =============================================================================
# Download the series matrix once, then cache it as a .qs for fast re-runs.
cache <- paste0(gse_dir, "GSE39582_eset.qs")
if (file.exists(cache)) {
  eset <- qread(cache)
} else {
  eset <- getGEO("GSE39582", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
  qsave(eset, cache)
}
expr <- exprs(eset)   # probes x samples (RMA-normalised log2 intensities)
fd   <- fData(eset)   # probe annotation (contains the gene-symbol column)
pd   <- pData(eset)   # sample-level clinical / phenotype table

# collapse probes -> gene symbols: first symbol, drop blanks, average replicates
sym_col <- intersect(c("Gene symbol", "Gene Symbol", "GENE_SYMBOL"), colnames(fd))[1]
sym  <- trimws(gsub("///.*|//.*", "", as.character(fd[[sym_col]])))
keep <- sym != "" & !is.na(sym)
logExpr <- limma::avereps(expr[keep, ], ID = sym[keep])     # genes x samples

# clinical table: pull each variable out of GEO's characteristics columns
meta <- tibble(
  sample    = rownames(pd),
  os_event  = as.integer(pull_ch("os\\.event")),  os_time  = as.numeric(pull_ch("os\\.delay")),
  rfs_event = as.integer(pull_ch("rfs\\.event")), rfs_time = as.numeric(pull_ch("rfs\\.delay")),
  age       = as.numeric(pull_ch("age\\.at\\.diagnosis")), sex = pull_ch("^Sex"),
  stage     = pull_ch("tnm\\.stage"), location = pull_ch("tum(or|our)\\.location"),
  mmr       = pull_ch("mmr\\.status")
) %>%
  mutate(MSI_grp   = factor(case_when(grepl("dMMR", mmr) ~ "MSI",
                                      grepl("pMMR", mmr) ~ "MSS", TRUE ~ NA_character_)),
         stage_grp = factor(case_when(stage %in% c("0", "1", "2") ~ "0-II",
                                      stage %in% c("3", "4")       ~ "III-IV", TRUE ~ NA_character_)),
         sex = factor(sex), location = factor(location)) %>%
  filter(!is.na(os_time) | !is.na(rfs_time))   # keep tumours with any survival (endpoints looped later)
logExpr <- logExpr[, meta$sample]
message(nrow(meta), " tumours retained for scoring")

# =============================================================================
# E. BUILD + SCORE SIGNATURES + directional indices + CMS  (done once)
#    Signatures are identical to 12b.
# =============================================================================
# low-level marker controls (cM10 granulocyte, cTNI02 CD4) shown in the panels
lowlevel <- read_csv("./Results_paper/analyses/MMR_atlas_lowlevel_markers/Lowlevel_celltype_markers_pseudobulk.csv")
granulo <- filter(lowlevel, cell_type == "cM10 (Granulocyte)")
cd4     <- filter(lowlevel, cell_type == "cTNI02 (CD4+ IL7R+SELL+)")
# Same two displayed cell types as 12b, so the two survival figures show the
# same rows.
cell_shown <- list(
  `cE07 (Goblet/Enterocyte)` = filter(lowlevel, cell_type == "cE07 (Goblet/Enterocyte)")$gene,
  `cE09 (Best4)`             = filter(lowlevel, cell_type == "cE09 (Best4)")$gene)
names(cell_shown) <- make.names(names(cell_shown))   # formula-safe names for coxph

# atlas DE toptables + foetal/stem GMT (the signature building blocks)
neu_epi <- "./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Epi:log2_granulo.csv"
tls_epi <- "./Results_paper/analyses/MMR_atlas_TLS_numeric/toptables/Epi:log2_cTNI02.csv"
gmt <- quiet(GSA.read.gmt(file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt")))
gs  <- setNames(gmt$genesets, gmt$geneset.names)

# building blocks pooled into the directional indices below
blocks <- list(
  Granulocyte_inflammation_up   = sig_from_tt(neu_epi, "up"),
  Granulocyte_inflammation_down = sig_from_tt(neu_epi, "down"),
  Fetal_up = gs$Fetal_up, Fetal_down = gs$Fetal_down,
  Stem_up  = gs$Stem_up,  Stem_down  = gs$Stem_down,
  TLS_sig_epi_up   = sig_from_tt(tls_epi, "up"),
  TLS_sig_epi_down = sig_from_tt(tls_epi, "down"))

# published stem/foetal reference sets for panel e (human only)
published <- read_csv(file.path(dirname(MSIGDB_DIR), "Publsihed gene sets.csv"),
                      show_col_types = FALSE) %>%
  dplyr::rename(Merlos_Suarez_ISC = `Merlos-Suarez ISC`, Mzoughi_OnF = `Mzoughi (OnF)`,
                Vasquez_RSC = `Vasquez RSC`, Moorman_Fetal = Ganesh_trim1_vs_trim2) %>%
  # Merlos-Suarez dropped, as in Figure 2. ssGSEA scores each signature
  # independently, so removing it leaves every other score unchanged.
  dplyr::select(Mzoughi_OnF, Vasquez_RSC, Moorman_Fetal)
published <- lapply(published, clean_gene_column)

# curated stem programmes for panel e
curated <- list(
  Regenerative_stem = c("ANXA1","TIMP2","CLU","IL1RN","ANXA5","ARL4C","CNN2","CXCL16",
                        "EFEMP1","FLNA","GLIPR1","ICAM1","LAPTM5","PDZK1IP1","PLAUR","PLK2",
                        "PMEPA1","RBMS1","S100A4","TSPAN4","TUBB6","VAMP5","WFDC2"),
  CBC_stem = c("OLFM4","ASCL2","EPHB2","EPHB3","LGR5","MEX3A","SLCO3A1","SMOC2","PROM1"))

# marker controls shown in the forest panels
controls <- list(Neutrophil_markers = granulo$gene, CD4_markers = cd4$gene)

# combine, restrict to genes present on the array, sanity-check, then score once
signatures <- c(blocks, published, curated, controls, cell_shown)
signatures <- lapply(signatures, intersect, rownames(logExpr))
print(sapply(signatures, length))
scores <- score_sets(logExpr, signatures)

# per-sample table + directional indices (endpoint-invariant, so built once)
sdf0 <- meta %>%
  left_join(as.data.frame(t(scores)) %>% rownames_to_column("sample"), by = "sample")
sdf0$Granulocyte_inflammation <- as.numeric(scale(sdf0$Granulocyte_inflammation_up) -
                                              scale(sdf0$Granulocyte_inflammation_down))
sdf0$Fetal_reversion          <- as.numeric(scale(sdf0$Fetal_up) - scale(sdf0$Fetal_down))
sdf0$Stem_reversion           <- as.numeric(scale(sdf0$Stem_up)  - scale(sdf0$Stem_down))
sdf0$TLS_reversion            <- as.numeric(scale(sdf0$TLS_sig_epi_up) - scale(sdf0$TLS_sig_epi_down))
sdf0$GranuloTLS_balance       <- as.numeric(scale(sdf0$Granulocyte_inflammation) - scale(sdf0$TLS_reversion))

# CMS calls for panel b (RNAseq = FALSE: microarray is already log2 / normalised)
# Seeded immediately before the call so the CMS assignment is reproducible.
set.seed(42)
cms_res <- CMScaller(emat = logExpr, RNAseq = FALSE, rowNames = "symbol", doPlot = FALSE)
cms_vec <- setNames(as.character(cms_res$prediction), rownames(cms_res))
sdf0$CMS <- factor(cms_vec[sdf0$sample])

# =============================================================================
# F. ENDPOINT LOOP: build the six panels + assemble the figure, for RFS then OS
# =============================================================================
for (ENDPOINT in ENDPOINTS) {
  
  # ---- F1. restrict sdf0 to tumours with follow-up for THIS endpoint ------------
  sdf <- sdf0 %>%
    mutate(time  = if (ENDPOINT == "RFS") rfs_time  else os_time,
           event = if (ENDPOINT == "RFS") rfs_event else os_event) %>%
    filter(!is.na(time), !is.na(event), time > 0)
  message(nrow(sdf), " tumours with ", ENDPOINT, " follow-up; ", sum(sdf$event), " events.")
  
  # ---- F2. panels a/b: adjusted + CMS-adjusted forests --------------------------
  forest_adj <- summary_forest(covars_adj, "Adjusted (age, sex, stage, location, MSI)", "adjusted")
  forest_cms <- summary_forest(covars_cms, "Additionally adjusted for CMS", "cms_adjusted",
                               level_order = levels(forest_adj$data$label),
                               show_y = FALSE)
  
  # ---- F3. panel e: stem/foetal dissociation (published + curated sets, by class)
  # Panel c is its own analysis: BH is applied across these stem/foetal
  # programmes only, independently of the correction in panels a/b.
  stem_res <- map_dfr(stem_sets, run_cox, covars = covars_adj, model_label = "stage_adjusted") %>%
    mutate(fdr = p.adjust(p, "BH"))
  write_csv(stem_res, paste0(gse_dir, "Tables/Cox_stem_foetal_", ENDPOINT, ".csv"))

  stem_panel <- stem_res %>%
    mutate(class = factor(stem_class[signature], levels = names(stem_pal)),
           label = recode(signature, !!!nice_labels), label = fct_reorder(label, HR)) %>%
    ggplot(aes(HR, label, colour = class)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = 0.3) +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.3, fatten = 2) +
    geom_text(aes(x = hi, label = paste0("FDR ", signif(fdr, 2))),
              hjust = -0.1, size = 1.6, colour = "grey30", show.legend = FALSE) +
    scale_colour_manual(values = stem_pal) +
    scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5), minor_breaks = NULL,
                  expand = expansion(mult = c(0.05, 0.85))) +
    labs(x = paste0("HR per SD (", ENDPOINT, ", adj.)"), y = NULL, colour = NULL,
         title = "Stem / fetal programs") +
    guides(colour = guide_legend(nrow = 3)) +
    blank_theme + theme(legend.position = "bottom", legend.key.size = unit(2.5, "mm"),
                        legend.text = element_text(size = 5.5), plot.title = element_text(size = 8))
  
  # ---- F4. assemble the 180 mm summary figure -----------------------------------
  # a forest_adj | b forest_cms ; c TLS KM | d granulocyte KM ;
  # e stem/foetal | f granulo-vs-foetal | g granulo-vs-stem
  # Align f and g to each other first: aspect.ratio = 1 sizes each panel inside
  # whatever the axis labels leave, and their labels wrap to different numbers of
  # lines, so without this the two squares come out different sizes.
  fg <- plot_grid(corr_scatter("Fetal_reversion", nice_labels[["Fetal_reversion"]]),
                  corr_scatter("Stem_reversion",  nice_labels[["Stem_reversion"]]),
                  ncol = 2, align = "hv", axis = "tblr",
                  labels = c("f", "g"), label_size = 7)
  # a | b | c across the top; the KM pair, then the two scatters
  # a and b aligned to each other so their plotting areas match: a carries the
  # row labels for both, so without this its panel is narrower by the label
  # width. c is a separate analysis and is left to size itself.
  ab <- plot_grid(forest_adj, forest_cms, ncol = 2, align = "h", axis = "tb",
                  labels = c("a", "b"), label_size = 7, rel_widths = c(1.45, 1))
  # c has only nine rows, so it takes the top three quarters of the row height
  # rather than stretching to the height of a and b.
  top <- plot_grid(ab, plot_grid(stem_panel, NULL, ncol = 1, rel_heights = c(0.75, 0.25)),
                   ncol = 2, labels = c("", "c"), label_size = 7,
                   rel_widths = c(2.45, 1.35))
  summary_fig <- plot_grid(
    top,
    plot_grid(NULL,
              km_ggplot("TLS_reversion", nice_labels[["TLS_reversion"]]),
              km_ggplot("Granulocyte_inflammation", nice_labels[["Granulocyte_inflammation"]]),
              NULL,
              labels = c("", "d", "e", ""), label_size = 7, ncol = 4,
              rel_widths = c(0.12, 1, 1, 0.12)),
    fg, ncol = 1, rel_heights = c(1.35, 1, 1))
  ggsave(paste0(gse_dir, "Plots/GSE39582_summary_", ENDPOINT, ".pdf"),
         summary_fig, width = 180, height = 235, units = "mm")
  
  message("Done. Figure GSE39582_summary_", ENDPOINT, ".pdf ; panel tables in ", gse_dir, "Tables/")
}   # ---- end ENDPOINT loop (RFS, OS) ----

# ---- Session information for reproducibility (auto-appended) ----
try(writeLines(capture.output(sessionInfo()),
               paste0(gse_dir, format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt"))),
    silent = TRUE)
sessionInfo()

# =============================================================================
# 13_liver_met_validation/13a_gse50760_signature_progression.R
# Stage: 13 Liver-metastasis validation -- full GSE50760 pipeline
# -----------------------------------------------------------------------------
# PURPOSE : One script that regenerates ALL GSE50760 results at once:
#           (A) download + DE (normal / primary / liver-met, paired by donor),
#               Glimma diagnostics, MSigDB camera/fgsea GSEA, single-gene plots;
#           (B) the atlas-signature validation -- camera/fgsea on the same
#               signatures used for TCGA survival (stage 12), plus per-sample
#               ssGSEA scores tested across the normal -> primary -> met
#               progression (paired limma on the scores).
#           Prediction: foetal/stem reversion UP + enterocyte differentiation
#           DOWN normal -> primary; granulocyte/inflammation response UP and TLS
#           response DOWN with progression to metastasis.
# CAVEATS : bulk (cell-type-diluted); stage IV only; the met arm is confounded
#           by normal-liver (hepatocyte) contamination -- a hepatocyte marker set
#           is scored so its progression flags the confound; the clean
#           normal -> primary axis is the headline and met is supportive.
# INPUTS  : GSE50760 raw counts + GeneID->Symbol annotation (NCBI GEO);
#           atlas DE toptables + Stem/fetal GMT (as in 12b); MSigDB GMTs.
# OUTPUTS : annotation.csv ; Counts.rds ; Significant_genes_summary.csv ;
#           toptables/ ; GSE50760_combined_DE_toptable.csv (both contrasts side by side) ;
#           glimma/ ; gsea/{camera,fgsea}/ + Compiled_significant_gene_sets_{camera,fgsea}.csv ;
#           gsea/atlas/{camera,fgsea}/ + Compiled_atlas_gene_sets_{camera,fgsea}.csv ;
#           GSE50760_signature_scores.csv ; GSE50760_progression_stats.csv ;
#           GSE50760_signature_progression.pdf ; plots/<gene>.pdf ;
#           GSE50760_signature_cowplot.{pdf,png} (Supplementary Fig. S6)
# FIGURES : Supp Fig S6 (GSE50760_signature_cowplot.pdf); Table S13
#           (GSE50760_progression_stats.csv), Table S14
#           (Compiled_atlas_gene_sets_fgsea.csv), Table S15
#           (GSE50760_combined_DE_toptable.csv).
# =============================================================================

if (!exists("PROJECT_ROOT")) source("config.R")
setwd(PROJECT_ROOT)

library(tidyverse)   # 2.0.0
library(GEOquery)   # 2.72.0
library(edgeR)   # 4.2.1
library(limma)   # 3.60.4
library(Glimma)   # 2.14.0
library(GSA)   # 1.03.3
library(fgsea)   # 1.30.0
library(GSVA)   # 1.52.3
library(cowplot)   # 1.1.3

source(file.path(CODE_ROOT, "R/functions.R"))   # blank_theme, etc.

analysis_dir <- "./Results_paper/analyses/GSE50760_RNA-Seq/"
outdir       <- paste0(analysis_dir, "output/")
system(paste0("mkdir -p ", outdir, "plots/"))

quiet <- function(x) {
  sink(tempfile())
  on.exit(sink())
  invisible(force(x))
}

# =============================================================================
# PART A -- ORIGINAL GSE50760 PIPELINE (download, DE, MSigDB GSEA, gene plots)
# =============================================================================

# ---- GEO metadata / annotation ---------------------------------------------
GSE50760 <- getGEO("GSE50760", GSEMatrix = TRUE)

all_meta <- list()
for(i in 1:length(GSE50760)){
  all_meta[[i]] <- Biobase::pData(phenoData(GSE50760[[i]]))%>%
    data.frame()%>%
    mutate(Platform = names(GSE50760)[i])
}
GSE50760_anno <- bind_rows(all_meta)

key_anno <- GSE50760_anno %>%
  dplyr::select(title, geo_accession, source_name_ch1, characteristics_ch1.1, characteristics_ch1)%>%
  mutate(Donor = gsub(".* ", "", title))%>%
  mutate(Donor = gsub("-.*", "", Donor))%>%
  mutate(Source = gsub(" .*", "", source_name_ch1))%>%           # normal / primary / metastasized
  write_csv(paste0(analysis_dir, "annotation.csv"))

# ---- counts + gene annotation ----------------------------------------------
counts    <- read_tsv(paste0(analysis_dir, "GSE50760_raw_counts_GRCh38.p13_NCBI.tsv.gz"), show_col_types = FALSE)
gene_anno <- read_tsv(paste0(analysis_dir, "Human.GRCh38.p13.annot.tsv.gz"), show_col_types = FALSE)
stopifnot(sum(counts$GeneID == gene_anno$GeneID) == nrow(counts))

counts_mat <- counts[, 2:ncol(counts)]%>% as.matrix()
rownames(counts_mat) <- counts$GeneID
saveRDS(counts_mat, paste0(outdir, "Counts.rds"))

key_anno <- key_anno[match(colnames(counts_mat), key_anno$geo_accession), ]
key_anno$Source <- factor(key_anno$Source, levels = c("normal", "primary", "metastasized"))

rnaseq <- DGEList(counts_mat, genes = gene_anno)

# Paired design (donor as a blocking factor)
design <- model.matrix(~ 0 + Source + Donor, data = key_anno)
colnames(design) <- gsub("Source", "", colnames(design))
rownames(design) <- rownames(rnaseq$samples)

keep <- rowSums(cpm(rnaseq) > 1) > (0.1 * nrow(design))
rnaseq <- rnaseq[keep, , keep.lib.sizes = FALSE]
rnaseq <- calcNormFactors(rnaseq)                                # TMM
lcpm   <- cpm(rnaseq, log = TRUE, normalized.lib.sizes = TRUE)

# ---- Glimma MDS ------------------------------------------------------------
system(paste0("mkdir -p ", outdir, "glimma/mds/"))
htmlwidgets::saveWidget(glimmaMDS(rnaseq, groups = key_anno$Source, labels = key_anno),
                        paste0(outdir, "glimma/mds/MDS.html"))

# ---- contrasts + fit -------------------------------------------------------
cont.matrix <- makeContrasts(primary_vs_normal = primary - normal,
                             met_vs_primary    = metastasized - primary,
                             levels = colnames(design))

v   <- voomWithQualityWeights(rnaseq, design)                    # sample-quality weights
fit <- lmFit(v, design)
fit <- contrasts.fit(fit, contrasts = cont.matrix)
fit <- eBayes(fit)

summa.fit <- decideTests(fit)
data.frame(summary(summa.fit), check.names = FALSE)%>%
  dplyr::select(Contrast = 2, `Direction if significant` = 1, `Number of genes` = 3)%>%
  mutate(`Direction if significant` = factor(`Direction if significant`, levels = c("Up", "Down", "NotSig")))%>%
  arrange(`Direction if significant`, `Number of genes`)%>%
  write_csv(paste0(outdir, "Significant_genes_summary.csv"))

# ---- toptables + glimma volcano/MA -----------------------------------------
system(paste0("mkdir -p ", outdir, "toptables/"))
system(paste0("mkdir -p ", outdir, "glimma/volcano/"))
system(paste0("mkdir -p ", outdir, "glimma/MA/"))
for(contrast in colnames(cont.matrix)){
  # topTable already carries GeneID/Symbol columns (DGEList genes = gene_anno)
  topTable(fit, coef = contrast, sort.by = "p", number = Inf)%>%
    write_csv(paste0(outdir, "toptables/", contrast, "_toptable.csv"))
  
  htmlwidgets::saveWidget(glimmaVolcano(fit, coef = contrast, main = gsub("_", " ", contrast),
                                        counts = round(cpm(rnaseq)), dge = rnaseq, groups = key_anno$Source),
                          paste0(outdir, "glimma/volcano/", contrast, "_Volcano.html"))
  htmlwidgets::saveWidget(glimmaMA(fit, coef = contrast, main = gsub("_", " ", contrast),
                                   counts = round(cpm(rnaseq)), dge = rnaseq, groups = key_anno$Source),
                          paste0(outdir, "glimma/MA/", contrast, "_MA.html"))
}
system(paste0("rm -r ", outdir, "glimma/*/*_files"))

# ---- combined DE toptable (both contrasts side by side, one row per gene) ---
# Single supplementary table merging primary_vs_normal and met_vs_primary, so the
# two GSE50760 DE toptables are reported together rather than as separate files.
anno_cols <- c("GeneID", "Symbol", "Description", "GeneType", "EnsemblGeneID", "AveExpr")
combined_toptable <- NULL
for(contrast in colnames(cont.matrix)){
  tt <- topTable(fit, coef = contrast, number = Inf, sort.by = "none")
  stats <- tt %>%
    dplyr::select(GeneID, logFC, t, P.Value, adj.P.Val, B)%>%
    dplyr::rename_with(~ paste0(., ".", contrast), -GeneID)
  combined_toptable <- if(is.null(combined_toptable)){
    tt %>% dplyr::select(any_of(anno_cols)) %>% left_join(stats, by = "GeneID")
  } else {
    combined_toptable %>% left_join(stats, by = "GeneID")
  }
}
combined_toptable %>%
  arrange(adj.P.Val.primary_vs_normal)%>%
  write_csv(paste0(outdir, "GSE50760_combined_DE_toptable.csv"))

# ---- MSigDB camera / fgsea GSEA --------------------------------------------
# Wipe gsea/ first so the compile step only ever picks up THIS run's files.
system(paste0("rm -rf ", outdir, "gsea"))
system(paste0("mkdir -p ", outdir, "gsea/camera/"))
system(paste0("mkdir -p ", outdir, "gsea/fgsea/"))

collections <- list.files(MSIGDB_DIR, full.names = TRUE, pattern = "*.symbols.gmt")
collections <- collections[c(31, 20, 10)]                        # hallmark + C5 + C3

# Combine ALL collections into a single gene-set list so multiple-testing (FDR)
# is controlled across every set at once, not within each collection separately.
msigdb_sets <- list()
for(collection in collections){
  gs <- quiet(GSA.read.gmt(collection))
  named <- gs$genesets
  names(named) <- gs$geneset.names
  msigdb_sets <- c(msigdb_sets, named)
}
msigdb_sets <- msigdb_sets[!duplicated(names(msigdb_sets))]      # drop cross-collection name clashes
indexed <- ids2indices(gene.sets = msigdb_sets, identifiers = rnaseq$genes$Symbol, remove.empty = TRUE)

for(contrast in colnames(cont.matrix)){
  camera(y = v, index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`, "NGenes", "Direction", "PValue", "FDR")%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast = contrast)%>%
    write_csv(paste0(outdir, "gsea/camera/combined_", contrast, ".csv"))
  
  ranks <- topTable(fit, coef = contrast, number = Inf, sort.by = "none")%>%
    filter(!is.na(Symbol) & Symbol != "")%>%
    arrange(desc(abs(t)))%>%
    distinct(Symbol, .keep_all = TRUE)
  rank_vec <- ranks$t
  names(rank_vec) <- ranks$Symbol
  rank_vec <- sort(rank_vec, decreasing = TRUE)

  set.seed(42)                                                     # fgsea permutations are stochastic
  fgsea(pathways = msigdb_sets, stats = rank_vec, eps = 0, minSize = 5)%>%
    as_tibble()%>%
    mutate(Direction = ifelse(NES > 0, "Up", "Down"),
           leadingEdge = map_chr(leadingEdge, paste, collapse = ";"))%>%
    dplyr::select(`Gene set` = pathway, NGenes = size, Direction, PValue = pval, FDR = padj, NES, leadingEdge)%>%
    filter(FDR <= 0.05)%>%
    mutate(Contrast = contrast)%>%
    write_csv(paste0(outdir, "gsea/fgsea/combined_", contrast, ".csv"))
}

compile_gsea <- function(dir, out){
  files <- list.files(dir, full.names = TRUE)
  clist <- list()
  for(i in seq_along(files)){
    clist[[i]] <- read_csv(files[i], col_types = cols(.default = "c"))%>%
      mutate(contrast = gsub("\\.csv", "", basename(files[i])))%>%
      dplyr::select(-Contrast)
  }
  bind_rows(clist)%>%
    mutate(FDR = as.numeric(FDR))%>%
    arrange(FDR)%>%
    write_csv(out)
}
compile_gsea(paste0(outdir, "gsea/camera/"), paste0(outdir, "Compiled_significant_gene_sets_camera.csv"))
compile_gsea(paste0(outdir, "gsea/fgsea/"),  paste0(outdir, "Compiled_significant_gene_sets_fgsea.csv"))

# ---- single-gene progression plots -----------------------------------------
plot_gene <- function(symbol){
  gene <- as.character(gene_anno$GeneID[gene_anno$Symbol == symbol])
  single_gene <- lcpm[gene, ]%>%
    data.frame(check.rows = FALSE)%>%
    rownames_to_column("geo_accession")%>%
    dplyr::rename(CPM = 2)%>%
    left_join(key_anno, by = "geo_accession")%>%
    mutate(Source = factor(Source, levels = c("normal", "primary", "metastasized")))
  plt <- ggplot(single_gene, aes(x = Source, y = CPM, group = Donor, colour = Donor))+
    geom_point()+
    geom_line(linetype = 2, alpha = 0.5)+
    guides(colour = "none")+
    blank_theme+
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))+
    labs(x = "Sample type", y = expression('Log'[2]*' CPM'))+
    ggtitle(paste0("GSE50760 ", symbol))+
    theme(plot.title = element_text(face = "italic"))
  ggsave(plot = plt, filename = paste0(outdir, "plots/", symbol, ".pdf"), width = 5, height = 3)
}
for(g in c("FXYD5","IGFBP1","BEST4","NKX2-3","REG1A","FCGBP","CXCL5","CXCL8","LY6E")) plot_gene(g)

# =============================================================================
# PART B -- ATLAS-SIGNATURE VALIDATION (camera / fgsea + ssGSEA)
# =============================================================================

# ---- signatures (identical to 12b) -----------------------------------------
sig_from_tt <- function(file, direction = c("up", "down"), fdr = 0.05, symbol_col = "SYMBOL"){
  direction <- match.arg(direction)
  tt <- read_csv(file, show_col_types = FALSE)%>% filter(adj.P.Val < fdr)
  tt <- if(direction == "up") filter(tt, logFC > 0) else filter(tt, logFC < 0)
  unique(tt[[symbol_col]])
}
neu_epi   <- "./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Epi:log2_granulo.csv"
neu_fibro <- "./Results_paper/analyses/MMR_atlas_Neu_numeric/toptables/Fibro:log2_granulo.csv"
tls_epi   <- "./Results_paper/analyses/MMR_atlas_TLS_numeric/toptables/Epi:log2_cTNI02.csv"

gmt <- quiet(GSA.read.gmt(file.path(MSIGDB_DIR, "Stem_fetal_gene_sigs.gmt")))
gmt_list <- gmt$genesets
names(gmt_list) <- gmt$geneset.names
stopifnot(all(c("Fetal_up", "Fetal_down", "Stem_up", "Stem_down") %in% names(gmt_list)))

hep_markers <- c("ALB","APOA1","APOA2","APOB","TTR","SERPINC1","FGA","FGB","FGG",
                 "CYP2E1","CYP3A4","HP","TF","APOH","AHSG","ORM1","CPS1","ASGR1")

signatures <- list(Granulocyte_inflammation_up   = sig_from_tt(neu_epi,  "up"),
                   Granulocyte_inflammation_down = sig_from_tt(neu_epi,  "down"),
                   TLS_sig_epi_up                = sig_from_tt(tls_epi,  "up"),
                   TLS_sig_epi_down              = sig_from_tt(tls_epi,  "down"),
                   CXCL14_proDiff_fibro          = sig_from_tt(neu_fibro,"down"),
                   Fetal_up   = gmt_list[["Fetal_up"]],
                   Fetal_down = gmt_list[["Fetal_down"]],
                   Stem_up    = gmt_list[["Stem_up"]],
                   Stem_down  = gmt_list[["Stem_down"]],
                   Hepatocyte_contam = hep_markers)

# Cell-type / cell-ABUNDANCE marker sets (same as the TCGA controls in 12b).
# The key comparison: the epithelial granulocyte RESPONSE (above) vs the
# canonical neutrophil-ABUNDANCE markers (cM10) -- in TCGA the response was
# prognostic but abundance was not; here we ask whether the same dissociation
# holds along the progression. The full low-level cell-type panel is added too.
lowlevel <- read_csv("./Results_paper/analyses/MMR_atlas_lowlevel_markers/Lowlevel_celltype_markers_pseudobulk.csv",
                     show_col_types = FALSE)
celltype_list <- split(lowlevel$gene, lowlevel$cell_type)
names(celltype_list) <- make.names(names(celltype_list))
granulo_markers <- lowlevel$gene[lowlevel$cell_type == "cM10 (Granulocyte)"]
cd4_markers     <- lowlevel$gene[lowlevel$cell_type == "cTNI02 (CD4+ IL7R+SELL+)"]

signatures <- c(signatures,
                list(Neutrophil_markers = granulo_markers, CD4_markers = cd4_markers),
                celltype_list)

# ---- camera / fgsea on the atlas signatures --------------------------------
system(paste0("mkdir -p ", outdir, "gsea/atlas/camera/"))
system(paste0("mkdir -p ", outdir, "gsea/atlas/fgsea/"))

run_atlas_GSEA <- function(contrast, gene_sets, rnaseq, v, fit, design, cont.matrix, outdir){
  indexed <- ids2indices(gene.sets = gene_sets, identifiers = rnaseq$genes$Symbol, remove.empty = TRUE)
  
  camera(y = v, index = indexed, design = design, contrast = cont.matrix[,contrast])%>%
    rownames_to_column("Gene set")%>%
    dplyr::select(`Gene set`, "NGenes", "Direction", "PValue", "FDR")%>%
    mutate(Contrast = contrast)%>%
    write_csv(paste0(outdir, "gsea/atlas/camera/atlas_", contrast, ".csv"))
  
  # preranked fgsea on the moderated-t ranking (one gene per Symbol, most extreme t)
  ranks <- topTable(fit, coef = contrast, number = Inf, sort.by = "none")%>%
    filter(!is.na(Symbol) & Symbol != "")%>%
    arrange(desc(abs(t)))%>%
    distinct(Symbol, .keep_all = TRUE)
  rank_vec <- ranks$t
  names(rank_vec) <- ranks$Symbol
  rank_vec <- sort(rank_vec, decreasing = TRUE)

  set.seed(42)                                                     # same seed as the MSigDB run, so Table S13 is reproducible
  fg <- fgsea(pathways = gene_sets, stats = rank_vec, eps = 0, minSize = 5)%>%
    as_tibble()%>%
    mutate(Direction = ifelse(NES > 0, "Up", "Down"),
           leadingEdge = map_chr(leadingEdge, paste, collapse = ";"))%>%
    dplyr::select(`Gene set` = pathway, NGenes = size, Direction, PValue = pval, FDR = padj, NES, leadingEdge)%>%
    mutate(Contrast = contrast)
  write_csv(fg, paste0(outdir, "gsea/atlas/fgsea/atlas_", contrast, ".csv"))
  fg                                                              # return for downstream use
}
atlas_fgsea <- list()
for(contrast in colnames(cont.matrix)){
  atlas_fgsea[[contrast]] <- run_atlas_GSEA(contrast, signatures, rnaseq, v, fit, design, cont.matrix, outdir)
}
atlas_fgsea <- bind_rows(atlas_fgsea)                             # FDRs for the gene-set panels
for(method in c("camera", "fgsea")){
  compile_gsea(paste0(outdir, "gsea/atlas/", method, "/"),
               paste0(outdir, "Compiled_atlas_gene_sets_", method, ".csv"))
}

# ---- per-sample ssGSEA scores + derived indices ----------------------------
lcpm_sym <- lcpm
rownames(lcpm_sym) <- rnaseq$genes$Symbol
lcpm_sym <- lcpm_sym[!duplicated(rownames(lcpm_sym)) & !is.na(rownames(lcpm_sym)) & rownames(lcpm_sym) != "", ]
sets <- lapply(signatures, intersect, rownames(lcpm_sym))
print(sapply(sets, length))

z <- function(x) as.numeric(scale(x))
scores <- gsva(ssgseaParam(lcpm_sym, sets))%>%
  t()%>%
  as.data.frame()%>%
  rownames_to_column("geo_accession")%>%
  left_join(dplyr::select(key_anno, geo_accession, Source, Donor), by = "geo_accession")%>%
  # Granulocyte response = up minus down, as in TCGA (12b) and GSE39582.
  # CXCL14 fibroblast score is z-scored like the others. This matters for the
  # paired limma below: eBayes shrinks every row's variance towards one common
  # prior, so a row left on the raw ssGSEA scale (~100x smaller variance) had
  # its variance inflated and its FDR understated.
  mutate(Granulocyte_inflammation = z(Granulocyte_inflammation_up) - z(Granulocyte_inflammation_down),
         CXCL14_proDiff_fibro     = z(CXCL14_proDiff_fibro),
         Fetal_reversion          = z(Fetal_up) - z(Fetal_down),
         Stem_reversion           = z(Stem_up)  - z(Stem_down),
         FoetalStem_reversion     = z(Fetal_up) + z(Stem_up) - z(Fetal_down) - z(Stem_down),
         TLS_reversion            = z(TLS_sig_epi_up) - z(TLS_sig_epi_down),
         GranuloTLS_balance       = z(Granulocyte_inflammation) - z(TLS_reversion),
         Neutrophil_abundance     = z(Neutrophil_markers),   # cM10 marker score (cell abundance)
         CD4_abundance            = z(CD4_markers),          # cTNI02 marker score (cell abundance)
         Hepatocyte               = z(Hepatocyte_contam))%>%
  write_csv(paste0(outdir, "GSE50760_signature_scores.csv"))

# ---- progression test: paired limma on the score matrix (same design) ------
# Neutrophil_abundance / CD4_abundance are the cell-ABUNDANCE controls; compare
# Granulocyte_inflammation (epithelial response) vs Neutrophil_abundance to see
# if the response/abundance dissociation from TCGA is reproduced.
report_sigs <- c("FoetalStem_reversion", "Fetal_reversion", "Stem_reversion",
                 "Granulocyte_inflammation", "Neutrophil_abundance",
                 "TLS_reversion", "GranuloTLS_balance",
                 "CXCL14_proDiff_fibro", "CD4_abundance", "Hepatocyte")

score_mat <- scores %>%
  dplyr::select(geo_accession, all_of(report_sigs))%>%
  column_to_rownames("geo_accession")%>%
  t()
score_mat <- score_mat[, rownames(design)]                       # align samples to design

fit_s <- eBayes(contrasts.fit(lmFit(score_mat, design), cont.matrix))
prog_list <- list()
for(contrast in colnames(cont.matrix)){
  prog_list[[contrast]] <- topTable(fit_s, coef = contrast, number = Inf, sort.by = "none")%>%
    rownames_to_column("signature")%>%
    dplyr::select(signature, logFC, t, PValue = P.Value, FDR = adj.P.Val)%>%
    mutate(contrast = contrast)
}
prog <- bind_rows(prog_list)%>%
  arrange(contrast, FDR)
write_csv(prog, paste0(outdir, "GSE50760_progression_stats.csv"))

# ---- progression figure ----------------------------------------------------
# Readable labels matching the manuscript terminology.
sig_labels <- c(FoetalStem_reversion     = "Fetal/stem reversion",
                Fetal_reversion          = "Fetal reversion",
                Stem_reversion           = "Stem reversion",
                Granulocyte_inflammation = "Granulocyte response",
                Neutrophil_abundance     = "Neutrophil abundance",
                TLS_reversion            = "TLS response",
                GranuloTLS_balance       = "Granulocyte-TLS balance",
                CXCL14_proDiff_fibro     = "CXCL14+ fibroblasts",
                CD4_abundance            = "Naive CD4 abundance",
                Hepatocyte               = "Hepatocyte (contamination control)")

scores %>%
  pivot_longer(all_of(report_sigs), names_to = "signature", values_to = "score")%>%
  mutate(Tissue    = factor(recode(as.character(Source), normal = "Normal", primary = "Primary",
                                   metastasized = "Liver met"),
                            levels = c("Normal", "Primary", "Liver met")),
         signature = factor(sig_labels[signature], levels = sig_labels[report_sigs]))%>%
  ggplot(aes(Tissue, score))+
  geom_line(aes(group = Donor), colour = "grey80", linewidth = 0.3)+
  geom_boxplot(aes(fill = Tissue), outlier.shape = NA, alpha = 0.6, width = 0.6)+
  geom_point(size = 0.6)+
  facet_wrap(~ signature, scales = "free_y")+
  scale_fill_manual(values = c(Normal = "#009E73", Primary = "#D55E00", `Liver met` = "#CC79A7"))+
  labs(x = NULL, y = "ssGSEA signature score (z)")+
  theme_bw()+
  theme(legend.position = "none")
ggsave(paste0(outdir, "GSE50760_signature_progression.pdf"), width = 10, height = 6.5)

# ---- clean cowplot figure (signatures + key genes, FDRs for both contrasts) --
# Top block: per-sample ssGSEA score (z) per signature. Bottom block: log2 CPM of
# the key single genes underlying each axis. Every panel shows Normal -> Primary ->
# Liver-met joined by donor, with the FDR for BOTH contrasts (primary_vs_normal,
# met_vs_primary) -- paired limma on the plotted scores for signatures (the
# `prog` table, GSE50760_progression_stats.csv), voom-limma DE for genes.
# Okabe-Ito colours: green normal, vermillion primary, reddish purple liver met.
pal      <- c(Normal = "#009E73", Primary = "#D55E00", `Liver met` = "#CC79A7")
fmt_fdr  <- function(x) ifelse(x < 1e-3, formatC(x, format = "e", digits = 1),
                               formatC(x, format = "f", digits = 3))
panel_sigs <- c("Granulocyte_inflammation", "Neutrophil_abundance",
                "CXCL14_proDiff_fibro", "Fetal_reversion", "Stem_reversion",
                "TLS_reversion")

# Key genes underlying the axes (directions from the GSE50760 toptables):
#   CXCL14 (pro-differentiation fibroblasts, lower with granulocytes) and GREM1
#     (BMP antagonist, higher in fibroblasts with granulocytes; Pelka fibroblast
#     toptable);
#   CXCL8 (granulocyte chemokine) and IL1B (granulocyte-niche innate cytokine);
#   TACSTD2 (fetal / regenerative gene in the epithelial granulocyte-response
#     signature), FXYD5 (fetal) and ASCL2 (stemness); PIGR (enterocyte
#     differentiation, lower with granulocytes, higher with TLS T cells);
#   ALB, the contamination control: liver met samples carry normal liver, so
#     met vs primary differences in colon stroma / epithelium genes are partly
#     dilution by liver tissue.
panel_genes <- c("CXCL14", "GREM1", "CXCL8", "IL1B", "TACSTD2", "FXYD5", "ASCL2", "PIGR", "ALB")
panel_genes <- intersect(panel_genes, rownames(lcpm_sym))

# gene-level DE FDRs for annotation (both contrasts, one row per Symbol)
gene_fdr <- list()
for(contrast in colnames(cont.matrix)){
  gene_fdr[[contrast]] <- topTable(fit, coef = contrast, number = Inf, sort.by = "none")%>%
    dplyr::select(Symbol, adj.P.Val)%>%
    mutate(contrast = contrast)
}
gene_fdr <- bind_rows(gene_fdr)

# join the gene CPMs onto the per-sample plotting frame
gene_cpm <- lcpm_sym[panel_genes, , drop = FALSE]%>%
  t()%>%
  as.data.frame()%>%
  rownames_to_column("geo_accession")
plot_df <- scores %>%
  mutate(Tissue = factor(recode(as.character(Source), normal = "Normal", primary = "Primary",
                                metastasized = "Liver met"),
                         levels = c("Normal", "Primary", "Liver met")))%>%
  left_join(gene_cpm, by = "geo_accession")

# Significance brackets: Normal vs Primary and Primary vs Liver met, starred by
# the same FDRs as the subtitle (* < 0.05, ** < 0.01, *** < 0.001, ns otherwise).
fdr_stars <- function(x) ifelse(is.na(x), "", ifelse(x < 0.001, "***", ifelse(x < 0.01, "**",
                                                       ifelse(x < 0.05, "*", "ns"))))
base_panel <- function(yvar, title, sub, ylab, fdrs, italic = FALSE, bg = "white"){
  y_rng  <- range(plot_df[[yvar]], na.rm = TRUE)
  y_br   <- y_rng[2] + 0.07 * diff(y_rng)
  y_tick <- 0.025 * diff(y_rng)
  brackets <- tibble(x = c(1.05, 2.05), xend = c(1.95, 2.95), y = y_br,
                     label = fdr_stars(fdrs),
                     size  = ifelse(fdr_stars(fdrs) == "ns", 2.5, 3.5),
                     vjust = ifelse(fdr_stars(fdrs) == "ns", -0.4, 0.1))
  ggplot(plot_df, aes(Tissue, .data[[yvar]]))+
    geom_line(aes(group = Donor), colour = "grey85", linewidth = 0.3)+
    geom_boxplot(aes(fill = Tissue), outlier.shape = NA, alpha = 0.55, width = 0.6)+
    geom_point(size = 0.7, colour = "grey20")+
    geom_segment(data = brackets, aes(x = x, xend = xend, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.3)+
    geom_segment(data = brackets, aes(x = x, xend = x, y = y, yend = y - y_tick),
                 inherit.aes = FALSE, linewidth = 0.3)+
    geom_segment(data = brackets, aes(x = xend, xend = xend, y = y, yend = y - y_tick),
                 inherit.aes = FALSE, linewidth = 0.3)+
    geom_text(data = brackets, aes(x = (x + xend) / 2, y = y, label = label, size = size, vjust = vjust),
              inherit.aes = FALSE)+
    scale_size_identity()+
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.16)))+
    scale_fill_manual(values = pal)+
    labs(title = title, subtitle = sub, x = NULL, y = ylab)+
    theme_cowplot(font_size = 10)+
    theme(legend.position = "none",
          plot.title    = element_text(size = 10, face = if(italic) "italic" else "plain"),
          plot.subtitle = element_text(size = 7.5, colour = "grey30"),
          axis.text.x   = element_text(size = 8),
          plot.background = element_rect(fill = bg, colour = NA),
          plot.margin   = margin(4, 4, 4, 4))
}

# Signature panels: y = per-sample ssGSEA score (z); the two FDRs are the paired
# limma test of that same plotted score (`prog`), so each panel's FDR tests what
# is drawn. The set-level fgsea enrichments stay in Compiled_atlas_gene_sets_fgsea.csv
# (Table S13).
prog_fdr <- function(sig, contrast){
  prog$FDR[prog$signature == sig & prog$contrast == contrast][1]
}
make_panel <- function(sig){
  f_pn <- prog_fdr(sig, "primary_vs_normal")
  f_mp <- prog_fdr(sig, "met_vs_primary")
  sub  <- paste0("FDR N vs P ", fmt_fdr(f_pn), "; P vs M ", fmt_fdr(f_mp))
  base_panel(sig, sig_labels[sig], sub, "ssGSEA score (z)", fdrs = c(f_pn, f_mp), bg = "#EEF4FB")
}

# Gene panels: y = log2 CPM; the two FDRs come from the voom-limma DE fit on the
# COUNT data (object `fit` / the toptables), i.e. a different test to the scores.
make_gene_panel <- function(g){
  f_pn <- gene_fdr$adj.P.Val[gene_fdr$Symbol == g & gene_fdr$contrast == "primary_vs_normal"][1]
  f_mp <- gene_fdr$adj.P.Val[gene_fdr$Symbol == g & gene_fdr$contrast == "met_vs_primary"][1]
  sub  <- paste0("FDR N vs P ", fmt_fdr(f_pn), "; P vs M ", fmt_fdr(f_mp))
  base_panel(g, g, sub, expression(log[2]*" CPM"), fdrs = c(f_pn, f_mp), italic = TRUE, bg = "#FDF3EC")
}

# ---- assemble as two clearly labelled blocks -------------------------------
make_header <- function(txt, fill){
  ggdraw()+
    draw_grob(grid::rectGrob(gp = grid::gpar(fill = fill, col = NA)))+
    draw_label(txt, fontface = "bold", size = 10.5, x = 0.012, hjust = 0)
}
sig_hdr  <- make_header(
  "A   Gene-set signatures  |  ssGSEA score per sample  |  FDR from paired limma on the score",
  "#D6E4F5")
gene_hdr <- make_header(
  "B   Individual genes  |  log2 CPM per sample  |  FDR from paired voom-limma",
  "#FBE0CE")

sig_grid  <- plot_grid(plotlist = lapply(panel_sigs,  make_panel),      ncol = 3, align = "hv")
gene_grid <- plot_grid(plotlist = lapply(panel_genes, make_gene_panel), ncol = 3, align = "hv")

n_sig_rows  <- ceiling(length(panel_sigs)  / 3)
n_gene_rows <- ceiling(length(panel_genes) / 3)
cow <- plot_grid(sig_hdr, sig_grid, gene_hdr, gene_grid, ncol = 1,
                 rel_heights = c(0.22, n_sig_rows, 0.22, n_gene_rows))
for(ext in c("pdf", "png")){
  save_plot(paste0(outdir, "GSE50760_signature_cowplot.", ext), cow,
            base_width  = 2.7 * 3,
            base_height = 2.6 * (n_sig_rows + n_gene_rows) + 0.9,
            dpi = 300)
}

# ---- Session information for reproducibility (auto-appended) ----
local({
  dir.create("session_info", showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()),
             file.path("session_info", format(Sys.time(), "sessionInfo_%Y%m%d_%H%M%S.txt")))
})
sessionInfo()

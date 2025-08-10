# Arc_amoA analysis — cleaned & organized
# ------------------------------------------------------------
# Tips
# - Set ONLY one base directory and write files with file.path().
# - Toggle optional blocks with the flags below.
# - Figures/objects are written under ./figures and ./phyobjects.
# ------------------------------------------------------------

# ==== 0) Setup ===============================================================
options(stringsAsFactors = FALSE)

# ---- Paths
base_dir <- "/path/to/your/project"
work_dir <- file.path(base_dir, "publication")
fig_dir  <- file.path(work_dir, "figures")
obj_dir  <- file.path(work_dir, "phyobjects")

dir.create(fig_dir,  showWarnings = FALSE)
dir.create(obj_dir,  showWarnings = FALSE)

# ---- Libraries (load once)
library(phyloseq)
library(vegan)
library(microbiome)
library(ggplot2)
library(dplyr)
library(tidyr)
# For tree building
library(phangorn)
library(Biostrings)
library(DECIPHER)
# For stats/labels
library(ggpubr)
library(ggpmisc)

# ---- Feature toggles (set TRUE to run a block)
RUN_BUILD_PHYLOSEQ <- TRUE
RUN_BUILD_TREES    <- TRUE
RUN_RAREFACTION    <- TRUE
RUN_SLOAN_MODEL    <- TRUE
RUN_UNIFRAC_PCOA   <- TRUE
RUN_PH_CORR        <- TRUE
RUN_ALPHA_NTR      <- TRUE
RUN_PREDICTION     <- TRUE
RUN_CV             <- TRUE
RUN_CONET_EXPORT   <- TRUE
RUN_MODULE_PLOTS   <- TRUE
RUN_TREE_VIZ       <- TRUE
RUN_PHYLO_SIGNAL   <- TRUE

# ==== 1) Build phyloseq objects (95-OTU, 97-OTU, ASV) =======================
if (RUN_BUILD_PHYLOSEQ) {
  message("[1] Building phyloseq objects…")
  # Metadata
  map_df <- read.delim2(file.path(work_dir, "map.txt"))
  rownames(map_df) <- map_df[, 1]
  
  # 95% OTU table
  otu95 <- read.delim2(file.path(work_dir, "otutab_raw_95_cleaned.txt"))
  rownames(otu95) <- otu95[, 1]
  otu95 <- otu95[, -1]
  ps95 <- phyloseq(otu_table(otu95, taxa_are_rows = TRUE), sample_data(map_df))
  
  # 97% OTU table (optional downstream)
  otu97 <- read.delim2(file.path(work_dir, "../pipeline/otutab_raw.txt"))
  rownames(otu97) <- otu97[, 1]
  otu97 <- otu97[, -1]
  ps97 <- phyloseq(otu_table(otu97, taxa_are_rows = TRUE), sample_data(map_df))
  
  # ASV table
  asv  <- read.delim2(file.path(work_dir, "asvtab_raw.txt"))
  rownames(asv) <- asv[, 1]
  asv <- asv[, -1]
  psASV <- phyloseq(otu_table(asv, taxa_are_rows = TRUE), sample_data(map_df))
  
  saveRDS(ps95, file.path(obj_dir, "ps95.rds"))
  saveRDS(ps97, file.path(obj_dir, "ps97.rds"))
  saveRDS(psASV, file.path(obj_dir, "psASV.rds"))
}

# ==== 2) Build phylogenetic trees (DECIPHER + phangorn ML) ===================
build_ml_tree <- function(fasta_path) {
  seqs <- readDNAStringSet(fasta_path)
  aln  <- AlignSeqs(seqs, anchor = NA)
  phdat <- phyDat(as(aln, "matrix"), type = "DNA")
  dm <- dist.ml(phdat)
  treeNJ <- NJ(dm)
  fit <- pml(treeNJ, data = phdat)
  fitGTR <- update(fit, k = 4, inv = 0.2)
  fitGTR <- optim.pml(fitGTR, model = "GTR", optInv = TRUE, optGamma = TRUE,
                      rearrangement = "stochastic", control = pml.control(trace = 0))
  fitGTR$tree
}

if (RUN_BUILD_TREES) {
  message("[2] Building ML trees and merging into phyloseq…")
  ps95 <- readRDS(file.path(obj_dir, "ps95.rds"))
  psASV <- readRDS(file.path(obj_dir, "psASV.rds"))
  
  # 95% OTU tree
  tree95 <- build_ml_tree(file.path(work_dir, "otus95_cleaned.fa"))
  ps95@phy_tree <- NULL
  ps95 <- merge_phyloseq(ps95, phy_tree(tree95))
  saveRDS(ps95, file.path(obj_dir, "ps95_with_tree.rds"))
  
  # ASV tree
  treeASV <- build_ml_tree(file.path(work_dir, "zotus.fa"))
  psASV@phy_tree <- NULL
  psASV <- merge_phyloseq(psASV, phy_tree(treeASV))
  saveRDS(psASV, file.path(obj_dir, "psASV_with_tree.rds"))
}

# ==== 3) Rarefaction (set depths from rarecurve) ============================
rarefy_and_save <- function(ps, depth, tag) {
  message(sprintf("[3] Rarefying %s to depth %s…", tag, depth))
  # quick check curve (not saved):
  # vegan::rarecurve(t(abundances(ps)), step = 50, label = FALSE,
  #                  sample = min(rowSums(t(abundances(ps)))))
  set.seed(720)
  psr <- rarefy_even_depth(ps, sample.size = depth, rngseed = 720, verbose = FALSE)
  saveRDS(psr, file.path(obj_dir, sprintf("%s_rar.rds", tag)))
  psr
}

if (RUN_RAREFACTION) {
  ps95  <- readRDS(file.path(obj_dir, "ps95_with_tree.rds"))
  ps97  <- readRDS(file.path(obj_dir, "ps97.rds"))
  psASV <- readRDS(file.path(obj_dir, "psASV_with_tree.rds"))
  
  ps95_rar  <- rarefy_and_save(ps95,  15633, "ps95")
  ps97_rar  <- rarefy_and_save(ps97,  16919, "ps97")
  psASV_rar <- rarefy_and_save(psASV, 18242, "psASV")
}

# ==== 4) Sloan neutral model (example on Bulk or Rhizosphere) ===============
if (RUN_SLOAN_MODEL) {
  message("[4] Sloan neutral model…")
  library(minpack.lm)
  library(Hmisc)
  ps <- readRDS(file.path(obj_dir, "ps95_rar.rds"))
  
  # Choose compartment: set to "Bulk" or "Rhizosphere" present in metadata
  comp <- "Bulk"
  ps_sub <- subset_samples(ps, Habitat == comp)
  
  spp <- t(as.matrix(otu_table(ps_sub)))    # rows=samples, cols=OTUs
  N   <- mean(rowSums(spp))                 # mean library size
  p.m <- colMeans(spp) ; p.m <- p.m[p.m != 0]
  p   <- p.m / N
  
  freq <- colMeans(spp > 0)
  freq <- freq[freq != 0]
  
  C <- merge(p, freq, by = 0) |> as.data.frame()
  C <- C[!(apply(C, 1, function(y) any(y == 0))), ]
  p <- C[, 2]; names(p) <- C[, 1]
  freq <- C[, 3]; names(freq) <- C[, 1]
  
  d <- 1 / N
  m.fit <- nlsLM(freq ~ pbeta(d, N * m * p, N * m * (1 - p), lower.tail = FALSE),
                 start = list(m = 0.1))
  m_est <- coef(m.fit)["m"]
  m_ci  <- confint(m.fit, 'm', level = 0.95)
  message(sprintf("m = %.3f (95%% CI %.3f–%.3f)", m_est, m_ci[1], m_ci[2]))
  
  freq.pred <- pbeta(d, N * m_est * p, N * m_est * (1 - p), lower.tail = FALSE)
  pred.ci <- binconf(freq.pred * nrow(spp), nrow(spp), alpha = 0.05, method = "wilson", return.df = TRUE)
  
  A <- cbind(p, freq, freq.pred, pred.ci[, 2:3]) |> as.data.frame()
  colnames(A) <- c('p', 'freq', 'freq.pred', 'pred.lwr', 'pred.upr')
  
  p_sloan <- ggplot(A, aes(log10(p), freq)) +
    geom_point(shape = 1, size = 2, color = "green4") +
    geom_line(aes(y = freq.pred), linewidth = 1) +
    geom_line(aes(y = pred.upr), linetype = "twodash") +
    geom_line(aes(y = pred.lwr), linetype = "twodash") +
    labs(x = "log10(Mean Relative Abundance)", y = "Occupancy", title = paste0("Sloan model — ", comp)) +
    theme_minimal()
  ggsave(file.path(fig_dir, "sloan_null_model.pdf"), p_sloan, width = 6, height = 5)
}

# ==== 5) UniFrac PCoA and metadata joins ====================================
if (RUN_UNIFRAC_PCOA) {
  message("[5] UniFrac PCoA…")
  ps <- readRDS(file.path(obj_dir, "ps95_rar.rds"))
  
  map_md <- sample_data(ps) |> data.frame()
  map_md$Accession_ <- sub("_rep[0-9]+.*", "", map_md$Original_sample)
  
  ps_md <- ps
  sample_data(ps_md) <- sample_data(map_md)
  saveRDS(ps_md, file.path(obj_dir, "ps95_rar_md.rds"))
  
  ord <- ordinate(ps_md, method = "PCoA", distance = "Unifrac", weighted = TRUE)
  ord$vectors[, 1] <- -ord$vectors[, 1]  # flip PC1
  
  p_pcoa_acc <- plot_ordination(ps_md, ord, color = "Accession_") +
    ggtitle("Weighted UniFrac — AOA community") +
    geom_point(size = 2) + theme_classic() + stat_ellipse()
  ggsave(file.path(fig_dir, "pcoa_accession.pdf"), p_pcoa_acc, width = 6.5, height = 5)
  
  # Add nitrifier relative abundance if available
  ntrRel_path <- file.path(work_dir, "ntrRelAbun.csv")
  if (file.exists(ntrRel_path)) {
    ntrRel <- read.csv(ntrRel_path)
    map_md0 <- left_join(map_md, ntrRel[, c("sample_ID", "sumAbun")], by = "sample_ID")
    rownames(map_md0) <- map_md0$sampleNum
    sample_data(ps_md) <- sample_data(map_md0)
    
    p_pcoa_ntr <- plot_ordination(ps_md, ord, color = "sumAbun") +
      ggtitle("Weighted UniFrac — colored by nitrifier RA") +
      geom_point(size = 2) + theme_classic()
    ggsave(file.path(fig_dir, "pcoa_nitrifierRA.pdf"), p_pcoa_ntr, width = 6.3, height = 5)
  }
}

# ==== 6) Correlate PCoA axes with pH ========================================
if (RUN_PH_CORR) {
  message("[6] pH ~ PCoA axes…")
  ps_md <- readRDS(file.path(obj_dir, "ps95_rar_md.rds"))
  pdat <- plot_ordination(ps_md, ordinate(ps_md, "PCoA", "Unifrac", weighted = TRUE))$data
  pdat <- subset(pdat, Habitat != "Bulk")[, c("Axis.1", "Axis.2", "fieldRep", "Accession")]
  pdat$sampleID.p <- gsub("_", "-", paste(pdat$Accession, pdat$fieldRep))
  
  soil <- read.csv(file.path(work_dir, "soilProp.csv"))
  soil_r <- subset(soil, soil != "bulk")
  soil_m <- left_join(soil_r, pdat, by = c("sampleID.p" = "sampleID.p"))
  
  p_ph <- ggplot(soil_m) +
    geom_point(aes(x = pH2, y = Axis.1, color = "Axis 1")) +
    geom_point(aes(x = pH2, y = Axis.2, color = "Axis 2")) +
    geom_smooth(aes(x = pH2, y = Axis.1, color = "Axis 1"), method = "lm", se = FALSE) +
    geom_smooth(aes(x = pH2, y = Axis.2, color = "Axis 2"), method = "lm", se = FALSE) +
    stat_poly_eq(aes(x = pH2, y = Axis.1, label = paste(after_stat(rr.label), after_stat(p.value.label), sep = "~~~"),
                     color = "Axis 1"), formula = y ~ x, parse = TRUE, label.x = 0.1, label.y = 0.9) +
    stat_poly_eq(aes(x = pH2, y = Axis.2, label = paste(after_stat(rr.label), after_stat(p.value.label), sep = "~~~"),
                     color = "Axis 2"), formula = y ~ x, parse = TRUE, label.x = 0.1, label.y = 0.85) +
    labs(x = "pH", y = "PCoA axis value", color = "Axis") +
    theme_minimal()
  ggsave(file.path(fig_dir, "pH_vs_PCoA.pdf"), p_ph, width = 5.5, height = 4.5)
}

# ==== 7) Alpha diversity vs nitrification ===================================
if (RUN_ALPHA_NTR) {
  message("[7] Alpha diversity ~ nitrification…")
  ps_md <- readRDS(file.path(obj_dir, "ps95_rar_md.rds"))
  adiv <- estimate_richness(ps_md, measures = "Shannon") |> tibble::rownames_to_column("SampleID")
  samp <- sample_data(ps_md) |> data.frame() |> tibble::rownames_to_column("SampleID")
  merged <- left_join(adiv, samp, by = "SampleID")
  
  p_alpha <- ggplot(merged, aes(y = as.numeric(nitrification), x = Shannon)) +
    geom_point(size = 1.5) +
    geom_smooth(method = "lm", se = TRUE) +
    labs(y = "Potential nitrification", x = "Shannon (AOA)") + theme_minimal()
  ggsave(file.path(fig_dir, "alpha_vs_nitrification.pdf"), p_alpha, width = 5.5, height = 5.5)
}

# ==== 8) Simple prediction (PCs -> nitrification) ============================
if (RUN_PREDICTION) {
  message("[8] Prediction models (LM, RF)…")
  ps_md <- readRDS(file.path(obj_dir, "ps95_rar_md.rds"))
  ps_rel <- transform_sample_counts(ps_md, function(x) 100 * x / sum(x))
  ps_rel_rhizo <- subset_samples(ps_rel, Habitat != "Bulk")
  
  otu <- as(otu_table(ps_rel_rhizo), "matrix") |> as.data.frame()
  # 1) keep taxa present in >50% samples
  otu1 <- otu[rowSums(otu == 0) < ncol(otu) / 2, ]
  # 2) keep abundant taxa ( > 1/50 of max relative abundance share)
  rs <- rowSums(otu1)
  rel <- rs / sum(rs)
  thr <- max(rel) / 50
  otu2 <- otu1[rel > thr, ]
  
  # scale by column after transposing to samples x taxa
  X <- t(otu2) |> scale(center = TRUE, scale = TRUE) |> as.data.frame()
  
  # PCA
  pca <- prcomp(X, scale. = TRUE)
  df <- as.data.frame(pca$x[, 1:5])
  df$sampleNum <- rownames(df)
  sam <- sample_data(ps_rel_rhizo) |> data.frame()
  sam$nitrification <- as.numeric(sam$nitrification)
  df <- left_join(sam[, c("sampleNum", "Accession", "nitrification")], df, by = "sampleNum")
  df <- df[complete.cases(df$nitrification), ]
  
  y <- df$nitrification
  Xm <- as.matrix(df[, grep("^PC", names(df))])
  
  # Models
  lm_model <- lm(y ~ ., data = data.frame(Xm, y))
  library(randomForest)
  rf_model <- randomForest(Xm, y, ntree = 200, maxnodes = 5)
  
  # In-sample comparison
  library(Metrics)
  preds <- list(lm = predict(lm_model), rf = predict(rf_model))
  acc  <- sapply(preds, function(p) 100 - mean(100 * abs(p - y) / y, na.rm = TRUE))
  rmse <- sapply(preds, function(p) rmse(y, p))
  print(round(acc, 2))
  print(round(rmse, 3))
  
  # Plot measured vs predictions by accession/rep
  comp <- cbind(y = y, lm = preds$lm, rf = preds$rf) |> as.data.frame()
  comp$sampleNum <- rownames(df)
  sam2 <- sam[, c("sampleNum", "Accession_")] |> mutate(sampleNumber = as.numeric(gsub("sample", "", sampleNum)))
  comp <- left_join(comp, sam2, by = "sampleNum") |> arrange(Accession_, sampleNumber)
  comp$Type <- NA  # placeholder for pivot
  
  comp_long <- comp |> select(sampleNum, Accession_, y, lm, rf) |>
    pivot_longer(cols = c(y, lm, rf), names_to = "Type", values_to = "Value") |>
    mutate(Type = factor(Type, levels = c("y", "lm", "rf"), labels = c("Measured", "Linear model", "Random forest")))
  
  p_mod <- ggplot(comp_long, aes(x = sampleNum, y = Value, color = Type, group = Type)) +
    geom_line() + geom_point() +
    facet_wrap(~ Accession_, scales = "free_x") +
    labs(title = "Measured vs Predicted", x = "Sample", y = "Potential nitrification") +
    theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(fig_dir, "predictions_by_accession.pdf"), p_mod, width = 8, height = 5)
}

# ==== 9) Cross-validation (LM vs RF) ========================================
if (RUN_CV && RUN_PREDICTION) {
  message("[9] Cross-validation…")
  set.seed(1)
  X <- Xm; yv <- y
  K <- 5; REPS <- 30
  library(cvTools)
  
  acc_list <- list(rf = numeric(), lm = numeric())
  rmse_list <- list(rf = numeric(), lm = numeric())
  
  for (it in 1:REPS) {
    folds <- cvFolds(nrow(X), K = K, R = 1)
    for (i in 1:K) {
      idx <- folds$subset[folds$which == i]
      Xt <- X[-idx, , drop = FALSE]; yt <- yv[-idx]
      Xv <- X[idx, , drop = FALSE]; yv2 <- yv[idx]
      
      m_lm <- lm(yt ~ ., data = data.frame(Xt, yt))
      m_rf <- randomForest(Xt, yt, ntree = 200, maxnodes = 5)
      
      preds <- list(lm = predict(m_lm, Xv), rf = predict(m_rf, Xv))
      acc_list$lm <- c(acc_list$lm, 100 - mean(100 * abs(preds$lm - yv2) / yv2))
      acc_list$rf <- c(acc_list$rf, 100 - mean(100 * abs(preds$rf - yv2) / yv2))
      rmse_list$lm <- c(rmse_list$lm, sqrt(mean((preds$lm - yv2)^2)))
      rmse_list$rf <- c(rmse_list$rf, sqrt(mean((preds$rf - yv2)^2)))
    }
  }
  
  acc_df  <- data.frame(model = rep(c("lm", "rf"), each = length(acc_list$lm)), value = c(acc_list$lm, acc_list$rf))
  rmse_df <- data.frame(model = rep(c("lm", "rf"), each = length(rmse_list$lm)), value = c(rmse_list$lm, rmse_list$rf))
  
  p_acc  <- ggplot(acc_df, aes(model, value, fill = model)) + geom_boxplot() +
    labs(title = "CV Accuracy", y = "Accuracy (%)", x = NULL) + theme_minimal() + theme(legend.position = "none")
  p_rmse <- ggplot(rmse_df, aes(model, value, fill = model)) + geom_boxplot() +
    labs(title = "CV RMSE", y = "RMSE", x = NULL) + theme_minimal() + theme(legend.position = "none")
  
  ggsave(file.path(fig_dir, "cv_accuracy.pdf"), p_acc,  width = 4, height = 5.3)
  ggsave(file.path(fig_dir, "cv_rmse.pdf"),    p_rmse, width = 4, height = 5.3)
}

# ==== 10) Export tables for CoNet (Cytoscape) ===============================
if (RUN_CONET_EXPORT) {
  message("[10] Exporting tables for CoNet…")
  ps95_rar  <- readRDS(file.path(obj_dir, "ps95_rar.rds"))
  ps97_rar  <- readRDS(file.path(obj_dir, "ps97_rar.rds"))
  psASV_rar <- readRDS(file.path(obj_dir, "psASV_rar.rds"))
  
  write.csv(as.data.frame(otu_table(ps95_rar)),  file.path(work_dir, "aoa_otu95_rar_coNet.csv"))
  write.csv(as.data.frame(t(otu_table(ps97_rar))),  file.path(work_dir, "aoa_otu97_rar_coNet.csv"))
  write.csv(as.data.frame(t(otu_table(psASV_rar))), file.path(work_dir, "aoa_asv_rar_coNet.csv"))
}

# ==== 11) Module abundance & correlations ===================================
if (RUN_MODULE_PLOTS) {
  message("[11] Module abundance plots…")
  physeq <- readRDS(file.path(obj_dir, "ps95_rar.rds"))
  
  # Expect a file with columns: name, X__mclCluster
  mod <- read.csv(file.path(work_dir, "Network_95otu_pearson0.5bray0.3_mcl3.8.csv"))
  mod <- mod[, c("name", "X__mclCluster")] |> na.omit()
  colnames(mod) <- c("name", "module")
  mod$name <- gsub('"', '', mod$name)
  
  otu_df <- as.data.frame(otu_table(physeq)) |> tibble::rownames_to_column("name")
  merged <- merge(otu_df, mod, by = "name")
  
  long <- merged |> pivot_longer(-c(name, module), names_to = "Sample", values_to = "Abundance")
  module_abun <- long |>
    group_by(Sample, module) |>
    summarise(total_abundance = sum(Abundance), .groups = "drop")
  
  samp_md <- sample_data(physeq) |> data.frame() |> tibble::rownames_to_column("Sample")
  final <- merge(module_abun, samp_md, by = "Sample")
  df <- subset(final, Accession != "Bulk")
  df$Accession <- factor(df$Accession, levels = c("Illinois", "12UI_002_008", "64_1"))
  
  # Collapsed modules (example: 1->1, 4->2, others->"Others")
  df$modNew <- ifelse(df$module == 1, 1, ifelse(df$module == 4, 2, "Others"))
  
  p_mod_acc <- ggplot(df, aes(x = Accession, y = total_abundance / min(sample_sums(physeq)), fill = Accession)) +
    geom_boxplot() + facet_wrap(~ module) + theme_minimal() +
    labs(title = "Module abundance by accession", y = "Relative abundance") + theme(legend.position = "none")
  ggsave(file.path(fig_dir, "modules_by_accession.pdf"), p_mod_acc, width = 8, height = 5)
  
  p_mod_ntr <- ggplot(df, aes(x = total_abundance / min(sample_sums(physeq)), y = as.numeric(nitrification), color = as.character(modNew))) +
    geom_point(size = 2) + geom_smooth(method = "lm") + facet_wrap(~ modNew, scales = "free") + theme_minimal() +
    labs(x = "Module relative abundance", y = "Nitrification potential") +
    stat_poly_eq(aes(label = paste(after_stat(rr.label), after_stat(p.value.label), sep = "~~~")), formula = y ~ x, parse = TRUE) +
    theme(legend.position = "none")
  ggsave(file.path(fig_dir, "modules_vs_nitrification.pdf"), p_mod_ntr, width = 10, height = 3.5)
  
  # Stacked bars per accession (collapsed modules)
  long$modNew <- ifelse(long$module == 1, 1, ifelse(long$module == 4, 2, "Others"))
  long_meta <- merge(long, samp_md, by = "Sample")
  long_rhizo <- subset(long_meta, Accession != "Bulk")
  
  p_stack <- ggplot(long_rhizo, aes(x = Sample, y = Abundance / min(sample_sums(physeq)), fill = as.factor(modNew))) +
    geom_bar(stat = "identity", position = "stack") + facet_wrap(~ Accession, scales = "free_x") + theme_minimal() +
    labs(title = "Module composition by sample", x = "Sample", y = "Relative abundance", fill = "Module")
  ggsave(file.path(fig_dir, "modules_stacked_by_sample.pdf"), p_stack, width = 9, height = 4)
}

# ==== 12) Phylogenetic tree visualization with module colors =================
if (RUN_TREE_VIZ) {
  message("[12] Tree visualization…")
  library(ggtree)
  library(ape)
  
  net_info <- read.csv(file.path(work_dir, "Network_95otu_pearson0.5bray0.3_mcl3.8.csv")) |>
    dplyr::select(name, X__mclCluster) |>
    na.omit() |>
    dplyr::rename(module = X__mclCluster)
  net_info$name <- gsub('"', '', net_info$name)
  net_info$modNew <- ifelse(net_info$module == 1, 1, ifelse(net_info$module == 4, 2, "Others"))
  
  # Use 95% OTU tree object
  ps_tre <- readRDS(file.path(obj_dir, "ps95_with_tree.rds"))
  otu_ids <- taxa_names(ps_tre)
  net_f <- net_info[net_info$name %in% otu_ids, ]
  
  tax_data <- data.frame(OTU = otu_ids)
  rownames(tax_data) <- tax_data$OTU
  tax_data$modNew <- net_f$modNew[match(rownames(tax_data), net_f$name)]
  
  # attach to ps for saving convenience
  ps_tre_mod <- ps_tre
  tax_table(ps_tre_mod) <- tax_table(as.matrix(tax_data))
  saveRDS(ps_tre_mod, file.path(work_dir, "ps95_with_tree_mod.rds"))
  
  tree <- phy_tree(ps_tre_mod)
  p_tree <- ggtree(tree, layout = "circular") +
    geom_tiplab(size = 0) %<+% tax_data +
    geom_tippoint(aes(color = as.character(modNew)), size = 2) +
    scale_color_manual(values = c("#FF7F00", "#377EB8", "#4DAF4A")) +
    theme(legend.position = "right")
  ggsave(file.path(fig_dir, "tree_modules.pdf"), p_tree, width = 10, height = 10)
}

# ==== 13) Phylogenetic signal (permutation intra vs inter) ===================
if (RUN_PHYLO_SIGNAL) {
  message("[13] Phylogenetic signal test (permutation)…")
  library(ape)
  
  ps_mod <- readRDS(file.path(work_dir, "ps95_with_tree_mod.rds"))
  phylo_dist <- cophenetic(phy_tree(ps_mod))
  modules <- data.frame(tax_table(ps_mod))$modNew
  names(modules) <- rownames(data.frame(tax_table(ps_mod)))
  modules <- modules[!is.na(modules)]
  phylo_dist <- phylo_dist[names(modules), names(modules)]
  modules <- as.factor(modules)
  
  mean_dists <- function(dm, grp) {
    intra <- inter <- c()
    for (g in unique(grp)) {
      gi <- which(grp == g); oi <- which(grp != g)
      intra <- c(intra, as.vector(dm[gi, gi]))
      inter <- c(inter, as.vector(dm[gi, oi]))
    }
    list(mean_intra = mean(intra, na.rm = TRUE), mean_inter = mean(inter, na.rm = TRUE))
  }
  
  obs <- mean_dists(phylo_dist, modules)
  B <- 9999
  null_intra <- null_inter <- numeric(B)
  for (b in 1:B) {
    perm <- sample(modules)
    md <- mean_dists(phylo_dist, perm)
    null_intra[b] <- md$mean_intra
    null_inter[b] <- md$mean_inter
  }
  p_intra <- mean(null_intra <= obs$mean_intra)
  p_inter <- mean(null_inter <= obs$mean_inter)
  
  message(sprintf("Observed intra=%.3f inter=%.3f | p_intra=%.3f p_inter=%.3f", obs$mean_intra, obs$mean_inter, p_intra, p_inter))
  
  pdf(file.path(fig_dir, "null_intra_dist.pdf"), width = 7, height = 6)
  hist(null_intra, main = "Null: intra-module distances", xlab = "Mean intra distance", breaks = 50)
  abline(v = obs$mean_intra, col = 2, lwd = 2, lty = 2)
  dev.off()
  
  pdf(file.path(fig_dir, "null_inter_dist.pdf"), width = 7, height = 6)
  hist(null_inter, main = "Null: inter-module distances", xlab = "Mean inter distance", breaks = 50)
  abline(v = obs$mean_inter, col = 2, lwd = 2, lty = 2)
  dev.off()
}

message("Done.")

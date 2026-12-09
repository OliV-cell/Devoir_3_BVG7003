# ==============================================================================
# Pipeline GWAS collaboratif avec rMVP — Devoir 3 (BVG-7003)
# ==============================================================================
# Utilisation depuis la racine du dépôt (Devoir_3_BVG7003/) :
#   - Jeu de données complet : Rscript Script/Pipeline.r
#   - Données de test (Chr13): Rscript Script/Pipeline.r --test
# ==============================================================================

library(rMVP)
library(ggplot2)

# ------------------------------------------------------------------------------
# 0. Configuration du répertoire de travail et des paramètres
# ------------------------------------------------------------------------------
# Ajuster automatiquement le répertoire de travail à la racine du dépôt
args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- sub("^--file=", "", args_full[grep("^--file=", args_full)])
if (length(file_arg) > 0 && nzchar(file_arg[1])) {
  script_dir <- dirname(normalizePath(file_arg[1]))
  if (basename(script_dir) == "Script") setwd(dirname(script_dir))
} else if (!file.exists("data/Phenotype_African.txt") && file.exists("../data/Phenotype_African.txt")) {
  setwd("..")
}
if (!file.exists("data/Phenotype_African.txt")) {
  stop("Exécutez ce script depuis la racine du dépôt (dossier contenant 'data/'). Répertoire actuel : ", getwd())
}

# Choix du mode : jeu complet par défaut, ou sous-ensemble de test avec --test
cli_args <- commandArgs(trailingOnly = TRUE)
use_test_data <- "--test" %in% cli_args

if (use_test_data) {
  hmp_file <- "./data/test_data/African_SNPs_chr13.hmp.txt"
  pheno_file <- "./data/test_data/Phenotype_SDWi_SDWf_test.txt"
  trait_name <- "SDWi.SDWf"
  run_label <- "test_chr13"
  results_dir <- "./results/test_run"
} else {
  hmp_file <- "./data/African_SNPs.hmp.txt"
  pheno_file <- "./data/Phenotype_African.txt"
  trait_name <- "SDWi.SDWf"  # Trait de fixation symbiotique de l'azote (SDWi/SDWf)
  run_label <- "full_dataset"
  results_dir <- "./results"
}

out_dir <- "./output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Seuils de contrôle de qualité (QC)
max_missing <- 0.10  # Taux maximal de données manquantes par SNP / individu (10 %)
min_maf <- 0.05      # Fréquence minimale de l'allèle mineur (MAF >= 5 %)

cat("==============================================================\n")
cat("Mode d'exécution :", run_label, "| Trait analysé :", trait_name, "\n")
cat("Génotypes        :", hmp_file, "\n")
cat("Phénotypes       :", pheno_file, "\n")
cat("==============================================================\n")

# ------------------------------------------------------------------------------
# 1. Prétraitement : formatage des fichiers de génotype et de phénotype
# ------------------------------------------------------------------------------
# Lecture du fichier phénotypique brut (tabulé, en conservant les noms originaux)
pheno_raw <- read.table(
  pheno_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Harmonisation des identifiants d'échantillons :
# Les lignées dans Phenotype_African.txt portent le préfixe "TGx " (ex. "TGx 1951-9F"),
# absent de African_SNPs.hmp.txt ("1951-9F"). Sans ce nettoyage, seuls 18 individus
# correspondent au lieu de 281.
pheno_clean <- pheno_raw
pheno_clean$Sample <- sub("^TGx[[:space:]]+", "", trimws(pheno_clean$Sample))

# Normalisation des noms de colonnes (remplace espaces et "/" par ".")
colnames(pheno_clean) <- make.names(colnames(pheno_clean))

if (!(trait_name %in% colnames(pheno_clean))) {
  stop("Trait '", trait_name, "' introuvable. Colonnes disponibles : ",
       paste(colnames(pheno_clean), collapse = ", "))
}

pheno_clean_file <- file.path(out_dir, paste0("Phenotype_clean_", run_label, ".txt"))
write.table(pheno_clean, pheno_clean_file, sep = "\t", quote = FALSE, row.names = FALSE)

# Filtrage préliminaire des SNPs avec > 10 % de données manquantes dans le HapMap
hmp <- read.delim(hmp_file, check.names = FALSE, stringsAsFactors = FALSE)
geno_char <- as.matrix(hmp[, 12:ncol(hmp)])
snp_missing_hmp <- rowMeans(geno_char == "N" | geno_char == "NN" | is.na(geno_char))
hmp_filtered <- hmp[snp_missing_hmp <= max_missing, ]

cat(sprintf("SNPs HapMap avant filtre NA : %d\n", nrow(hmp)))
cat(sprintf("SNPs HapMap après filtre NA (<= %.0f%%) : %d\n", max_missing * 100, nrow(hmp_filtered)))

hmp_filtered_file <- file.path(out_dir, paste0("SNPs_na_filtered_", run_label, ".hmp.txt"))
write.table(hmp_filtered, file = hmp_filtered_file, sep = "\t", quote = FALSE, row.names = FALSE)

# Conversion HapMap + phénotype au format rMVP (imputation des NA résiduels par l'allèle majeur)
mvp_prefix <- file.path(out_dir, paste0("mvp_", run_label))
MVP.Data(
  fileHMP = hmp_filtered_file,
  filePhe = pheno_clean_file,
  out = mvp_prefix,
  sep.phe = "\t",
  SNP.impute = "Major",
  fileKin = FALSE,
  filePC = FALSE
)

# Chargement des objets préparés (toujours préciser sep = "\t")
genotype <- attach.big.matrix(paste0(mvp_prefix, ".geno.desc"))
phenotype <- read.table(paste0(mvp_prefix, ".phe"), header = TRUE, sep = "\t")
map <- read.table(paste0(mvp_prefix, ".geno.map"), header = TRUE, sep = "\t")

# ------------------------------------------------------------------------------
# 2. Contrôle de qualité (QC) : individus phénotypés et filtrage MAF < 0,05
# ------------------------------------------------------------------------------
geno_mat <- genotype[, ]
ind_missing <- rowMeans(is.na(geno_mat))
has_pheno <- !is.na(phenotype[[trait_name]])

# Retenir uniquement les individus avec phénotype non-NA pour le trait et <= 10 % de NA
keep_ind <- which(ind_missing <= max_missing & has_pheno)

# Calculer la MAF sur les individus retenus et filtrer MAF >= 0,05
af_kept <- colMeans(geno_mat[keep_ind, , drop = FALSE], na.rm = TRUE) / 2
maf_kept <- pmin(af_kept, 1 - af_kept)
keep_snp <- which(!is.na(maf_kept) & maf_kept >= min_maf)

cat(sprintf("QC individus conservés (trait %s non-NA) : %d / %d\n", trait_name, length(keep_ind), nrow(geno_mat)))
cat(sprintf("QC SNPs conservés (MAF >= %.2f)          : %d / %d\n", min_maf, length(keep_snp), ncol(geno_mat)))

# Construction de la big.matrix filtrée pour le calcul des covariables et le GWAS
qc_bin <- paste0("mvp_", run_label, "_qc.geno.bin")
qc_desc <- paste0("mvp_", run_label, "_qc.geno.desc")
unlink(file.path(out_dir, c(qc_bin, qc_desc)))

genotype_qc <- deepcopy(
  genotype,
  rows = keep_ind,
  cols = keep_snp,
  backingfile = qc_bin,
  backingpath = out_dir,
  descriptorfile = qc_desc
)
map_qc <- map[keep_snp, ]
phenotype_qc <- phenotype[keep_ind, c("Taxa", trait_name)]

# ------------------------------------------------------------------------------
# 3. Génération des covariables : matrice de parenté (Kinship) et ACP (PCA)
# ------------------------------------------------------------------------------
# Matrice de parenté génomique (méthode de VanRaden) sur les SNPs filtrés
K <- MVP.K.VanRaden(genotype_qc, verbose = TRUE)

# Décomposition spectrale de K pour obtenir les composantes principales (ACP)
eig_K <- eigen(K, symmetric = TRUE)
eig_vals <- pmax(eig_K$values, 0)
var_exp <- eig_vals / sum(eig_vals) * 100

# Sélection automatique du nombre optimal de PCs par la méthode du coude (scree elbow)
kmax <- min(20, length(eig_vals))
x_pc <- seq_len(kmax)
y_pc <- var_exp[x_pc]
dists <- abs((y_pc[kmax] - y_pc[1]) * x_pc - (x_pc[kmax] - x_pc[1]) * y_pc +
               x_pc[kmax] * y_pc[1] - y_pc[kmax] * x_pc[1]) /
  sqrt((y_pc[kmax] - y_pc[1])^2 + (x_pc[kmax] - x_pc[1])^2)
opt_pcs <- which.max(dists)

cat(sprintf("Nombre optimal de PCs (méthode du coude) : %d (%.2f%% de variance cumulée)\n",
            opt_pcs, sum(var_exp[seq_len(opt_pcs)])))

# Graphique 1 : Scree plot (variance expliquée par PC)
scree_df <- data.frame(PC = x_pc, VariancePct = y_pc)
scree_plot <- ggplot(scree_df, aes(x = PC, y = VariancePct)) +
  geom_line(color = "#2C3E50", linewidth = 0.9) +
  geom_point(color = "#2C3E50", size = 2.5) +
  geom_vline(xintercept = opt_pcs, linetype = "dashed", color = "#E74C3C", linewidth = 0.8) +
  annotate(
    "text", x = opt_pcs + 0.4, y = max(y_pc) * 0.9,
    label = paste0("Coude optimal : ", opt_pcs, " PCs"),
    hjust = 0, color = "#E74C3C", fontface = "bold"
  ) +
  scale_x_continuous(breaks = seq(1, kmax, by = 1)) +
  labs(
    title = paste0("Scree Plot — Sélection du nombre optimal de PCs (", run_label, ")"),
    x = "Composante principale (PC)",
    y = "Variance expliquée (%)"
  ) +
  theme_minimal(base_size = 12)

ggsave(
  filename = file.path(results_dir, "PCA_scree_plot.png"),
  plot = scree_plot, width = 7.5, height = 4.5, dpi = 300, bg = "white"
)

# Graphique 2 : Structure de population (PC1 vs PC2)
pca_df <- data.frame(
  Taxa = phenotype_qc$Taxa,
  PC1 = eig_K$vectors[, 1],
  PC2 = eig_K$vectors[, 2],
  Trait = phenotype_qc[[trait_name]]
)
pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Trait)) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_color_viridis_c(name = trait_name) +
  labs(
    title = paste0("Structure de population (ACP : PC1 vs PC2 — ", run_label, ")"),
    x = sprintf("PC1 (%.2f%%)", var_exp[1]),
    y = sprintf("PC2 (%.2f%%)", var_exp[2])
  ) +
  theme_minimal(base_size = 12)

ggsave(
  filename = file.path(results_dir, "PCA_PC1_PC2.png"),
  plot = pca_plot, width = 7, height = 5, dpi = 300, bg = "white"
)

# Matrice de covariables PC prête pour les modèles GWAS
PC_cov <- eig_K$vectors[, seq_len(opt_pcs), drop = FALSE]
colnames(PC_cov) <- paste0("PC", seq_len(opt_pcs))

# ------------------------------------------------------------------------------
# 4. Exécution de l'analyse GWAS avec rMVP (GLM + MLM)
# ------------------------------------------------------------------------------
# GLM : corrige la structure de population via PC_cov
# MLM : corrige la structure de population (PC_cov) ET l'apparentement (K)
results <- MVP(
  phe = phenotype_qc,
  geno = genotype_qc,
  map = map_qc,
  K = K,
  CV.GLM = PC_cov,
  CV.MLM = PC_cov,
  nPC.GLM = NULL,   # NULL car PC_cov est déjà fourni dans CV.GLM
  nPC.MLM = NULL,   # NULL car PC_cov est déjà fourni dans CV.MLM
  method = c("GLM", "MLM"),
  maf = min_maf,
  threshold = 0.05,
  file.output = FALSE
)

# Calcul du facteur d'inflation génomique (lambda) pour GLM et MLM
calc_lambda <- function(res_mat) {
  z <- res_mat[, 1] / res_mat[, 2]
  median(z^2, na.rm = TRUE) / qchisq(0.5, df = 1, lower.tail = FALSE)
}
lambda_glm <- calc_lambda(results$glm.results)
lambda_mlm <- calc_lambda(results$mlm.results)
cat(sprintf("Facteur d'inflation génomique (lambda) — GLM : %.4f | MLM : %.4f\n",
            lambda_glm, lambda_mlm))

# Assemblage des résultats complets
map_res <- results$map
glm_df <- as.data.frame(results$glm.results)
colnames(glm_df) <- c("GLM_Effect", "GLM_SE", "GLM_Pvalue")
mlm_df <- as.data.frame(results$mlm.results)
colnames(mlm_df) <- c("MLM_Effect", "MLM_SE", "MLM_Pvalue")

combined_results <- cbind(map_res, glm_df, mlm_df)

# Sauvegarde du tableau complet (output/) et des SNPs significatifs (results/)
write.table(
  combined_results,
  file = file.path(out_dir, paste0("GWAS_results_", trait_name, "_", run_label, ".txt")),
  sep = "\t", row.names = FALSE, quote = FALSE
)

bonf_threshold <- 0.05 / nrow(combined_results)
cat(sprintf("Seuil de Bonferroni (0.05 / %d SNPs) : %.3e\n", nrow(combined_results), bonf_threshold))

sig_snps <- combined_results[
  (!is.na(combined_results$GLM_Pvalue) & combined_results$GLM_Pvalue < bonf_threshold) |
  (!is.na(combined_results$MLM_Pvalue) & combined_results$MLM_Pvalue < bonf_threshold),
]
sig_snps <- sig_snps[order(sig_snps$MLM_Pvalue), ]

write.table(
  sig_snps,
  file = file.path(results_dir, paste0("Significant_SNPs_", trait_name, ".txt")),
  sep = "\t", row.names = FALSE, quote = FALSE
)
cat(sprintf("SNPs significatifs (< Bonferroni) — GLM : %d | MLM : %d | Union exportée : %d\n",
            sum(combined_results$GLM_Pvalue < bonf_threshold, na.rm = TRUE),
            sum(combined_results$MLM_Pvalue < bonf_threshold, na.rm = TRUE),
            nrow(sig_snps)))

# ------------------------------------------------------------------------------
# 5. Visualisation : diagrammes de Manhattan et QQ-plots (MVP.Report)
# ------------------------------------------------------------------------------
vis_data <- combined_results[, c("SNP", "CHROM", "POS", "GLM_Pvalue", "MLM_Pvalue")]
colnames(vis_data) <- c("SNP", "Chromosome", "Position", paste0(trait_name, "_GLM"), paste0(trait_name, "_MLM"))

# Manhattan plot (MLM) et QQ-plot comparatif (GLM vs MLM)
MVP.Report(
  vis_data[, c("SNP", "Chromosome", "Position", paste0(trait_name, "_MLM"))],
  plot.type = "m",
  threshold = bonf_threshold,
  amplify = TRUE,
  signal.cex = 1.2,
  file.type = "jpg",
  dpi = 300,
  file.output = TRUE,
  outpath = results_dir,
  memo = paste0(trait_name, "_MLM")
)

MVP.Report(
  vis_data,
  plot.type = "q",
  multracks = TRUE,
  conf.int = TRUE,
  file.type = "jpg",
  dpi = 300,
  file.output = TRUE,
  outpath = results_dir,
  memo = paste0(trait_name, "_GLM_vs_MLM")
)

cat("Pipeline terminé avec succès ! Résultats de référence enregistrés dans :", results_dir, "\n")

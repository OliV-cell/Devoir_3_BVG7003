library(rMVP)
library(ggplot2)
library(ggrepel)

# Étape 1 : Préparation des données (jeu de test - Chromosome 13)
# Chemins d'entrée et de sortie
hmp_file <- "./data/test_data/African_SNPs_chr13.hmp.txt"
pheno_file <- "./data/test_data/Phenotype_SDWi_SDWf_test.txt"
gff_file <- "./data/glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz"
trait <- "SDWi.SDWf"

out_dir <- "./output/test_run"
results_dir <- "./results/test_run"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# Nettoyage des IDs ("TGx " -> "") et des noms de colonnes du phénotype
pheno <- read.table(pheno_file, header = TRUE, sep = "\t", check.names = FALSE)
pheno$Sample <- sub("^TGx ", "", trimws(pheno$Sample))
colnames(pheno) <- make.names(colnames(pheno))

pheno_clean_file <- file.path(out_dir, "Phenotype_clean.txt")
write.table(pheno, pheno_clean_file, sep = "\t", quote = FALSE, row.names = FALSE)

# Filtrage des SNPs avec > 10 % de données manquantes avant conversion
hmp <- read.delim(hmp_file, check.names = FALSE, stringsAsFactors = FALSE)
geno_mat <- as.matrix(hmp[, 12:ncol(hmp)])
missing_rate <- rowMeans(geno_mat == "N" | geno_mat == "NN" | is.na(geno_mat))

max_missing <- 0.10
hmp_filtered <- hmp[missing_rate <= max_missing, ]
cat("SNPs avant filtre :", nrow(hmp), "\n")
cat("SNPs après filtre (<= 10 % manquants) :", nrow(hmp_filtered), "\n")

if (nrow(hmp_filtered) < nrow(hmp)) {
  hmp_filtered_file <- file.path(out_dir, "African_SNPs_chr13_filtered.hmp.txt")
  write.table(hmp_filtered, file = hmp_filtered_file, sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  hmp_filtered_file <- hmp_file
}

# Conversion HapMap vers le format rMVP (imputation des données manquantes restantes)
MVP.Data(
  fileHMP = hmp_filtered_file,
  filePhe = pheno_clean_file,
  out = file.path(out_dir, "mvp_test"),
  sep.phe = "\t",
  SNP.impute = "Major"
)

# Étape 2 : Chargement des données et choix des covariables (ACP + Kinship)
genotype <- attach.big.matrix(file.path(out_dir, "mvp_test.geno.desc"))
phenotype <- read.table(file.path(out_dir, "mvp_test.phe"), header = TRUE, sep = "\t")
map <- read.table(file.path(out_dir, "mvp_test.geno.map"), header = TRUE, sep = "\t")

# Calcul de la matrice de parenté (VanRaden) et des valeurs propres
K <- MVP.K.VanRaden(genotype)
eig <- eigen(K, only.values = TRUE)$values
var_exp <- eig / sum(eig) * 100

# Scree plot des 15 premières PCs pour repérer le coude (5 PCs)
png(file.path(results_dir, "PCA_scree_plot.png"), width = 1800, height = 1200, res = 250)
plot(
  1:15, var_exp[1:15],
  type = "b", pch = 19,
  xlab = "Composante principale (PC)",
  ylab = "Variance expliquée (%)",
  main = "Scree plot - choix du nombre de PCs (test Chr 13)"
)
abline(v = 5, col = "red", lty = 2)
dev.off()

# Étape 3 : Exécution du GWAS (GLM, MAF >= 0,05)
results <- MVP(
  phe = phenotype[, c("Taxa", trait)],
  geno = genotype,
  map = map,
  method = c("GLM"),
  nPC.GLM = 5,
  maf = 0.05,
  threshold = 0.05,
  file.output = FALSE
)

# Extraire les résultats GLM
glm_df <- as.data.frame(results$glm.results)
colnames(glm_df) <- c("Effect", "SE", "P.value")
combined_glm <- cbind(results$map, glm_df)

# Sauvegarder les résultats complets et les SNPs significatifs (< Bonferroni)
write.table(combined_glm, file.path(out_dir, "GWAS_results_GLM_test.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

bonf <- 0.05 / nrow(combined_glm)
sig_snps_glm <- subset(combined_glm, P.value < bonf)

write.table(sig_snps_glm, file.path(results_dir, "Significant_SNPs_SDWi.SDWf.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Facteur d'inflation génomique (lambda GC)
p_valid <- combined_glm$P.value[!is.na(combined_glm$P.value) & combined_glm$P.value > 0 & combined_glm$P.value <= 1]
lambda_glm <- median(qchisq(1 - p_valid, df = 1)) / qchisq(0.5, df = 1)
cat(sprintf("GLM (test Chr 13) : lambda_GC = %.3f | SNPs significatifs = %d\n", lambda_glm, nrow(sig_snps_glm)))

# Étape 4 : Annotation des SNPs significatifs avec le GFF3 (Glycine max Wm82.a1.v1)
gff <- read.delim(
  gzfile(gff_file),
  header = FALSE,
  comment.char = "#",
  quote = "",
  stringsAsFactors = FALSE
)
genes <- gff[gff$V3 == "gene" & grepl("Gm\\d+$", gff$V1), c("V1", "V4", "V5", "V9")]
colnames(genes) <- c("seqid", "start", "end", "attr")
genes$CHROM <- as.integer(sub(".*Gm", "", genes$seqid))
genes$Gene <- sub(".*Name=([^;]+).*", "\\1", genes$attr)
genes$Note <- ifelse(
  grepl("Note=", genes$attr),
  sapply(sub(".*Note=([^;]+).*", "\\1", genes$attr), URLdecode),
  NA
)

# Associer chaque SNP significatif au gène qui le contient (distance = 0) ou au plus proche
if (nrow(sig_snps_glm) > 0) {
  annot_list <- lapply(seq_len(nrow(sig_snps_glm)), function(i) {
    chr_i <- sig_snps_glm$CHROM[i]
    pos_i <- sig_snps_glm$POS[i]
    sub_g <- genes[genes$CHROM == chr_i, ]
    dist_bp <- ifelse(pos_i >= sub_g$start & pos_i <= sub_g$end, 0,
                      pmin(abs(pos_i - sub_g$start), abs(pos_i - sub_g$end)))
    best <- which.min(dist_bp)
    data.frame(
      Gene = sub_g$Gene[best],
      Distance_bp = dist_bp[best],
      Gene_Note = sub_g$Note[best],
      stringsAsFactors = FALSE
    )
  })
  sig_snps_glm <- cbind(sig_snps_glm, do.call(rbind, annot_list))
}

write.table(sig_snps_glm, file.path(results_dir, "Significant_SNPs_SDWi.SDWf.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Étape 5 : Visualisation (Manhattan annoté + QQ-plot GLM)
vis_glm <- combined_glm[, c("SNP", "CHROM", "POS", "P.value")]
colnames(vis_glm) <- c("SNP", "Chromosome", "Position", "P.value")

# QQ-plot et Manhattan standard via rMVP
MVP.Report(
  vis_glm,
  plot.type = c("m", "q"),
  threshold = bonf,
  amplify = TRUE,
  file.type = "jpg",
  dpi = 300,
  outpath = results_dir,
  memo = "SDWi.SDWf_GLM_test"
)

# Manhattan plot ggplot2 + ggrepel avec les noms des gènes significatifs
manh_df <- combined_glm[, c("SNP", "CHROM", "POS", "P.value")]
manh_df <- manh_df[!is.na(manh_df$P.value) & manh_df$P.value > 0, ]
manh_df$CHROM <- as.integer(manh_df$CHROM)
manh_df <- manh_df[order(manh_df$CHROM, manh_df$POS), ]

chr_len <- tapply(manh_df$POS, manh_df$CHROM, max)
chr_offset <- c(0, cumsum(as.numeric(chr_len))[-length(chr_len)])
names(chr_offset) <- names(chr_len)

manh_df$BPcum <- manh_df$POS + chr_offset[as.character(manh_df$CHROM)]
manh_df$neglog10P <- -log10(manh_df$P.value)
manh_df$is_sig <- manh_df$P.value < bonf

axis_df <- data.frame(
  CHROM = as.integer(names(chr_len)),
  center = chr_offset + as.numeric(chr_len) / 2
)

label_df <- merge(
  manh_df[manh_df$is_sig, ],
  sig_snps_glm[, c("SNP", "CHROM", "POS", "Gene", "Distance_bp")],
  by = c("SNP", "CHROM", "POS")
)

p_manh <- ggplot(manh_df, aes(x = BPcum, y = neglog10P)) +
  geom_point(aes(color = as.factor(CHROM %% 2)), alpha = 0.8, size = 1.0) +
  scale_color_manual(values = c("0" = "#fcbcbcff", "1" = "#fe0202ff"), guide = "none") +
  geom_point(data = label_df, color = "#e00b76ff", size = 2.6) +
  geom_hline(yintercept = -log10(bonf), color = "red", linetype = "dashed", linewidth = 0.6) +
  geom_text_repel(
    data = label_df,
    aes(label = Gene),
    size = 3.5,
    fontface = "bold",
    color = "black",
    box.padding = 0.5,
    point.padding = 0.3,
    min.segment.length = 0,
    segment.color = "grey40"
  ) +
  scale_x_continuous(breaks = axis_df$center, labels = axis_df$CHROM, expand = c(0.01, 0.01)) +
  labs(
    title = paste0("Manhattan plot annoté (", trait, " - test Chr 13)"),
    subtitle = sprintf("Seuil de Bonferroni (p < %.2e) | Gènes annotés via Wm82.a1.v1", bonf),
    x = "Chromosome",
    y = expression(-log[10](italic(p)))
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

ggsave(
  file.path(results_dir, "Manhattan_SDWi.SDWf_GLM_test_annotated.png"),
  plot = p_manh,
  width = 9.5, height = 6, dpi = 800
)

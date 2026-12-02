library(rMVP)
library(ggplot2)

# Step 1: Prepare the Data
# Input & output paths
hmp_file <- "./data/African_SNPs.hmp.txt"
pheno_file <- "./data/Phenotype_African.txt"
out_dir <- "./output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

#filtration ID

# Load phenotype data
pheno <- read.table(pheno_file, header = TRUE, sep = "\t")

# Filtrage des SNPs avec > 10 % de données manquantes avant conversion
hmp <- read.delim(hmp_file, check.names = FALSE, stringsAsFactors = FALSE)
geno_mat <- as.matrix(hmp[, 12:ncol(hmp)])
missing_rate <- rowMeans(geno_mat == "N" | geno_mat == "NN" | is.na(geno_mat))

max_missing <- 0.10
hmp_filtered <- hmp[missing_rate <= max_missing, ]
cat("SNPs avant filtre :", nrow(hmp), "\n")
cat("SNPs après filtre (<= 10 % manquants) :", nrow(hmp_filtered), "\n")

hmp_filtered_file <- "./data/African_SNPs_filtered.hmp.txt"
write.table(
  hmp_filtered,
  file = hmp_filtered_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Conversion HapMap filtré vers format rMVP (imputation des données manquantes restantes par l'allèle majoritaire)
MVP.Data(
  fileHMP = hmp_filtered_file,
  filePhe = pheno_file,
  out = file.path(out_dir, "mvp_hmp"),
  sep.phe = "\t",
  SNP.impute = "Major"
)

# Step 2: Perform GWAS
# Load the prepared data
genotype <- attach.big.matrix(file.path(out_dir, "mvp_hmp.geno.desc"))
phenotype <- read.table(file.path(out_dir, "mvp_hmp.phe"), header = TRUE)
map <- read.table(file.path(out_dir, "mvp_hmp.geno.map"), header = TRUE)

#détermination du nombre de covariable optimal 

# Calcul des valeurs propres via la matrice de parenté
K <- MVP.K.VanRaden(genotype)
eig <- eigen(K, only.values = TRUE)$values
var_exp <- eig / sum(eig) * 100

# Scree plot des 15 premières PCs pour repérer le coude
plot(
  1:15, var_exp[1:15],
  type = "b", pch = 19,
  xlab = "Composante principale (PC)",
  ylab = "Variance expliquée (%)",
  main = "Scree plot - choix du nombre de PCs"
) # le graphique semble indiquer un applatissement à 6

# Run a simple GWAS using the GLM model
results <- MVP(
  phe = phenotype,
  geno = genotype,
  map = map,
  method = c("GLM"),
  nPC.GLM = 6,  # Number of principal components for GLM
  maf = 0.05, # filtration of SNPs for MAF < 0.05
  threshold = 0.05,
  outpath = out_dir
) # les données manquantes sont gérées par le logiciel

# Extract map and glm results
map <- results$map
glm_results <- as.data.frame(results$glm.results)

# Ensure column names for glm_results
colnames(glm_results) <- c("Effect", "SE", "P.value")

# Combine SNP info with GWAS results
combined_results <- cbind(map, glm_results)

# Save to a tab-delimited file
write.table(combined_results, file.path(out_dir, "Test_GWAS_results.txt"), sep = "\t", row.names = FALSE, col.names = TRUE)

#### Preparing data for visualization ####

# Extract necessary columns
vis_data <- combined_results[, c("SNP", "CHROM", "POS", "P.value")]

# Rename columns to match MVP.Report expectations
colnames(vis_data) <- c("SNP", "Chromosome", "Position", "P.value")

# Run visualization
MVP.Report(
  vis_data,
  plot.type = c("qq", "manhattan"),  # Generate QQ and Manhattan plots
  threshold = 0.05 / nrow(vis_data), # Bonferroni threshold
  outpath = out_dir
)


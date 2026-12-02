library(rMVP)

print(full_path)
getwd()

# Step 1: Prepare the Data
# Input file paths
hmp_file <- "/Users/olivier_v/Desktop/Test_bioinfo/demo_gwas/geno.hmp.txt"
vcf_file <- "/Users/olivier_v/Desktop/Test_bioinfo/demo_gwas/geno.vcf"
pheno_file <- "/Users/olivier_v/Desktop/Test_bioinfo/demo_gwas/pheno.txt"

# Load phenotype data
pheno <- read.table(pheno_file, header = TRUE)

# Convert VCF to MVP format
MVP.Data(fileVCF = vcf_file, filePhe = pheno_file, out = "mvp_vcf")

# OR Convert HapMap to MVP format
MVP.Data(fileHMP = hmp_file, filePhe = pheno_file, out = "mvp_hmp")

# The output files will be saved with the "mvp_vcf" or "mvp_hmp" prefix.

# Step 2: Perform GWAS
# Load the prepared data
genotype <- attach.big.matrix("mvp_vcf.geno.desc") # Change to "mvp_hmp.geno.desc" if using HapMap
phenotype <- read.table("mvp_vcf.phe", header = TRUE)
map <- read.table("mvp_vcf.geno.map", header = TRUE)

# Run a simple GWAS using the GLM model
results <- MVP(
  phe = phenotype,
  geno = genotype,
  map = map,
  method = c("GLM"),
  nPC.GLM = 4,  # Number of principal components for GLM
  threshold = 0.05
)

# Extract map and glm results
map <- results$map
glm_results <- as.data.frame(results$glm.results)

# Ensure column names for glm_results
colnames(glm_results) <- c("Effect", "SE", "P.value")

# Combine SNP info with GWAS results
combined_results <- cbind(map, glm_results)

# Save to a tab-delimited file
write.table(combined_results, "Test_GWAS_results.txt", sep = "\t", row.names = FALSE, col.names = TRUE)

#### Preparing data for visualization ####

# Extract necessary columns
vis_data <- combined_results[, c("SNP", "CHROM", "POS", "P.value")]

# Rename columns to match MVP.Report expectations
colnames(vis_data) <- c("SNP", "Chromosome", "Position", "P.value")

# Run visualization
MVP.Report(
  vis_data,
  plot.type = c("qq", "manhattan"),  # Generate QQ and Manhattan plots
  threshold = 0.05 / nrow(vis_data)  # Bonferroni threshold
)


# =============================================================
# 02_run_gwas.R
# Load data into rMVP, kinship + PCA covariates, run GLM / MLM /
# FarmCPU, Manhattan + QQ plots
#
# Usage:  Rscript scripts/02_run_gwas.R          # full dataset
#         Rscript scripts/02_run_gwas.R test     # test data
# =============================================================

suppressPackageStartupMessages({ library(rMVP); library(bigmemory) })

mode    <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "full"
in_dir  <- if (mode == "test") "data/processed_test" else "data/processed"
out_dir <- if (mode == "test") "results/test" else "results/full"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
in_abs  <- normalizePath(in_dir)
root    <- getwd()
setwd(out_dir)

# -------------------------------------------------------------
# 1. Convert to rMVP format (big.matrix on disk) and compute
#    covariates: kinship (VanRaden) and principal components
# -------------------------------------------------------------
MVP.Data(fileNum    = file.path(in_abs, "geno_qc.num"),
         fileMap    = file.path(in_abs, "geno_qc.map"),
         fileInd    = file.path(in_abs, "geno_qc.ind"),
         filePhe    = file.path(in_abs, "phenotype.txt"),
         sep.num    = "\t", sep.map = "\t", sep.phe = "\t",
         SNP.impute = "Major",   # fill remaining missing calls with the major allele
         fileKin    = TRUE,
         filePC     = TRUE,
         pcs.keep   = 5,
         out        = "mvp")

# -------------------------------------------------------------
# 2. Load the rMVP files
# -------------------------------------------------------------
genotype  <- attach.big.matrix("mvp.geno.desc")
phenotype <- read.table("mvp.phe", header = TRUE)
map       <- read.table("mvp.geno.map", header = TRUE)
Kinship   <- attach.big.matrix("mvp.kin.desc")
PCs       <- bigmemory::as.matrix(attach.big.matrix("mvp.pc.desc"))
cat("Genotype:", nrow(genotype), "individuals x", ncol(genotype), "SNPs\n")

# Population structure: PCA plot + variance explained
write.csv(data.frame(Taxa = phenotype[, 1], PCs), "PCA_covariates.csv", row.names = FALSE)
png("PCA_population_structure.png", width = 1600, height = 1400, res = 250)
plot(PCs[, 1], PCs[, 2], pch = 19, col = adjustcolor("steelblue", 0.7),
     xlab = "PC1", ylab = "PC2", main = "Population structure (PCA of SNPs)")
dev.off()

# -------------------------------------------------------------
# 3. GWAS, one trait at a time
#    GLM     : 3 PCs as fixed covariates
#    MLM     : 3 PCs fixed + kinship as random effect
#    FarmCPU : 3 PCs, iterative fixed/random model
#    threshold = 0.05 -> Bonferroni line at 0.05 / number of SNPs
# -------------------------------------------------------------
for (i in 2:ncol(phenotype)) {
  MVP(phe         = phenotype[, c(1, i)],
      geno        = genotype,
      map         = map,
      K           = Kinship,
      CV.GLM      = PCs,
      CV.MLM      = PCs,
      CV.FarmCPU  = PCs,
      nPC.GLM     = 3,
      nPC.MLM     = 3,
      nPC.FarmCPU = 3,
      vc.method   = "BRENT",
      maxLoop     = 10,
      method.bin  = "static",
      threshold   = 0.05,
      method      = c("GLM", "MLM", "FarmCPU"),
      file.output = c("pmap", "pmap.signal", "plot", "log"),
      file.type   = "jpg",
      dpi         = 300,
      ncpus       = 2)
}

# remove the large intermediate rMVP binaries (re-created on each run)
unlink(c(list.files(pattern = "\\.bin$"), list.files(pattern = "\\.desc$")))
setwd(root)
cat("Done. Results in", out_dir, "\n")

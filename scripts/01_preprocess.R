# =============================================================
# 01_preprocess.R
# Format genotype + phenotype files, quality control, test data
#
# Usage (from the repository root):
#   Rscript scripts/01_preprocess.R                      # full dataset
#   Rscript scripts/01_preprocess.R test                 # test data
# =============================================================

suppressPackageStartupMessages({ library(data.table); library(dplyr) })

mode <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "full"

if (mode == "test") {
  hmp_file   <- "test_data/African_SNPs_chr18_hmp.txt"
  pheno_file <- "test_data/Phenotype_test.txt"
  out_dir    <- "data/processed_test"
} else {
  hmp_file   <- "data/raw/African_SNPs_hmp.txt"
  pheno_file <- "data/raw/Phenotype_African.txt"
  out_dir    <- "data/processed"
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

MAF_MIN  <- 0.05   # remove SNPs with minor allele frequency < 5 %
SNP_MISS <- 0.10   # remove SNPs missing in > 10 % of individuals
IND_MISS <- 0.10   # remove individuals missing > 10 % of SNPs

# -------------------------------------------------------------
# 1. Phenotype
#    - IDs in the phenotype file carry a "TGx " prefix that the
#      genotype file does not have -> remove it so they match
#    - column names like "NDW/SDW ratio" are made file-name safe
# -------------------------------------------------------------
phe <- fread(pheno_file, sep = "\t", header = TRUE, na.strings = c("NA", ""))
setnames(phe, 1, "Taxa")
phe[, Taxa := trimws(sub("^TGx ", "", Taxa))]
setnames(phe, names(phe), gsub("[^A-Za-z0-9]+", "_", trimws(names(phe))))
setnames(phe, names(phe), sub("_$", "", names(phe)))
traits <- setdiff(names(phe), "Taxa")
phe[, (traits) := lapply(.SD, as.numeric), .SDcols = traits]
cat("Phenotype:", nrow(phe), "lines,", length(traits), "traits:",
    paste(traits, collapse = ", "), "\n")

# -------------------------------------------------------------
# 2. Genotype: HapMap -> numeric 0/1/2
#    HapMap here uses one letter per call: A, C, G, T = homozygous,
#    IUPAC codes (R, Y, S, W, K, M) = heterozygous, N/-/? = missing.
#    Code = number of copies of the 2nd allele in the "alleles" column.
# -------------------------------------------------------------
hmp <- fread(hmp_file, sep = "\t", header = TRUE, colClasses = "character")
setnames(hmp, 1:4, c("rs", "alleles", "chrom", "pos"))
G  <- as.matrix(hmp[, -(1:11)])
a1 <- substr(hmp$alleles, 1, 1)
a2 <- substr(hmp$alleles, 3, 3)

num <- matrix(NA_integer_, nrow(G), ncol(G), dimnames = list(hmp$rs, colnames(G)))
num[G == a1] <- 0L            # comparison recycles a1 down each column = per SNP
num[G == a2] <- 2L
num[G %in% c("R", "Y", "S", "W", "K", "M")] <- 1L
cat("Raw genotype:", nrow(num), "SNPs x", ncol(num), "individuals\n")

# keep individuals that have both genotype and phenotype data
common <- intersect(colnames(num), phe$Taxa)
cat("Individuals with genotype AND phenotype:", length(common), "\n")
num <- num[, common, drop = FALSE]
phe <- phe[match(common, Taxa)]

# -------------------------------------------------------------
# 3. Quality control
# -------------------------------------------------------------
ind_miss <- colMeans(is.na(num))
num <- num[, ind_miss <= IND_MISS, drop = FALSE]
phe <- phe[Taxa %in% colnames(num)]

snp_miss <- rowMeans(is.na(num))
p        <- rowMeans(num, na.rm = TRUE) / 2
maf      <- pmin(p, 1 - p)
keep     <- snp_miss <= SNP_MISS & !is.na(maf) & maf >= MAF_MIN

qc <- data.table(step = c("raw SNPs", "SNPs missing > 10%", "SNPs with MAF < 0.05",
                          "SNPs kept", "individuals kept"),
                 n = c(length(keep), sum(snp_miss > SNP_MISS),
                       sum(snp_miss <= SNP_MISS & (is.na(maf) | maf < MAF_MIN)),
                       sum(keep), ncol(num)))
print(qc)
fwrite(qc, file.path(out_dir, "QC_summary.csv"))

num <- num[keep, , drop = FALSE]
map <- data.table(SNP = rownames(num),
                  CHROM = as.integer(hmp$chrom[keep]),
                  POS = as.integer(hmp$pos[keep]))

# MAF histogram (after QC)
png(file.path(out_dir, "MAF_after_QC.png"), width = 1600, height = 1200, res = 250)
hist(maf[keep], breaks = 40, col = "grey70", border = "white",
     main = "Minor allele frequency after QC", xlab = "MAF")
dev.off()

# -------------------------------------------------------------
# 4. Write rMVP "numeric" input files
#    .num : SNPs in rows, individuals in columns, 0/1/2, NA = missing
#    .map : SNP, CHROM, POS
#    .ind : one individual ID per line (same order as .num columns)
#    Remaining missing genotypes are imputed by rMVP (SNP.impute = "Major").
# -------------------------------------------------------------
fwrite(as.data.table(num), file.path(out_dir, "geno_qc.num"), sep = "\t",
       col.names = FALSE, na = "NA")
fwrite(map, file.path(out_dir, "geno_qc.map"), sep = "\t")
writeLines(colnames(num), file.path(out_dir, "geno_qc.ind"))
fwrite(phe, file.path(out_dir, "phenotype.txt"), sep = "\t", na = "NA")
cat("Files written to", out_dir, "\n")

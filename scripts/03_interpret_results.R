# =============================================================
# 03_interpret_results.R
# Significant SNPs, genomic inflation (lambda), comparison with the
# paper's significant SNPs, candidate genes (bonus)
#
# Usage:  Rscript scripts/03_interpret_results.R          # results/full
#         Rscript scripts/03_interpret_results.R test     # results/test
# =============================================================

suppressPackageStartupMessages({ library(data.table); library(dplyr) })

mode    <- if (length(commandArgs(TRUE)) > 0) commandArgs(TRUE)[1] else "full"
res_dir <- if (mode == "test") "results/test" else "results/full"
mss_file <- "data/raw/African_GWAS_MSS.txt"      # paper's significant SNPs (optional)
# Soybean gene annotation for Williams 82 ASSEMBLY 1 (the SNP positions use a1:
# chr18 reaches 62.3 Mb, which only exists in a1). Download both files from
# https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm1.ann1.DvBy/
gff      <- "data/annotation/glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz"
info     <- "data/annotation/glyma.Wm82.gnm1.ann1.DvBy.info_annot.txt.gz"
WINDOW   <- 100000                               # +/- bp around a SNP for candidate genes

# rMVP writes one file per trait and model: <trait>.<GLM|MLM|FarmCPU>.csv
res_files <- list.files(res_dir, pattern = "\\.(GLM|MLM|FarmCPU)\\.csv$", full.names = TRUE)
res_files <- res_files[!grepl("signal", res_files)]
stopifnot(length(res_files) > 0)

summ <- list(); sig <- list(); top <- list()
for (f in res_files) {
  d      <- fread(f)
  key    <- sub("\\.csv$", "", basename(f))           # e.g. NN.FarmCPU
  pcol   <- names(d)[ncol(d)]                         # last column holds the p-values
  p      <- d[[pcol]]
  m      <- sum(!is.na(p))
  bonf   <- 0.05 / m
  # genomic inflation factor: ~1 good, >1.1 inflated (structure not controlled),
  # <1 deflated / over-corrected
  lambda <- median(qchisq(p, df = 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
  trait  <- sub("\\.(GLM|MLM|FarmCPU)$", "", key)
  model  <- sub(".*\\.", "", key)

  s <- d[p < bonf, .(SNP, CHROM, POS, MAF, Effect, P = get(pcol))]
  if (nrow(s)) sig[[key]] <- cbind(Trait = trait, Model = model, s)
  top[[key]] <- cbind(Trait = trait, Model = model,
                      d[order(p)][1, .(SNP, CHROM, POS, P = get(pcol))])

  summ[[key]] <- data.table(Trait = trait, Model = model, n_SNPs = m,
                            Bonferroni = signif(bonf, 3),
                            lambda = round(lambda, 3),
                            n_significant = nrow(s),
                            min_P = signif(min(p, na.rm = TRUE), 3))
}

summ <- rbindlist(summ)[order(Trait, Model)]
sig  <- rbindlist(sig, fill = TRUE)
print(summ)
fwrite(summ, file.path(res_dir, "summary_lambda_significant.csv"))
fwrite(sig,  file.path(res_dir, "significant_SNPs.csv"))
fwrite(rbindlist(top)[order(P)], file.path(res_dir, "top_SNP_per_trait_model.csv"))
cat("\n", nrow(sig), "trait x model x SNP hits pass Bonferroni\n")

# -------------------------------------------------------------
# Compare with the significant SNPs reported in the paper
# (first three rows of African_GWAS_MSS.txt: rs#, alleles, chrom)
# -------------------------------------------------------------
if (file.exists(mss_file) && nrow(sig)) {
  mss_head <- readLines(mss_file, n = 3)
  f3 <- function(l) { x <- strsplit(l, "\t")[[1]]; x[(which(x %in% c("rs#", "chrom")) + 1):length(x)] }
  paper <- data.table(SNP = f3(mss_head[1]), CHROM = as.integer(f3(mss_head[3])))
  paper[, POS := as.integer(SNP)]
  # a hit "matches" the paper if it is within WINDOW bp of a reported SNP
  sig[, near_paper_SNP := mapply(function(ch, ps) {
    hit <- paper[CHROM == ch & abs(POS - ps) <= WINDOW]
    if (nrow(hit)) paste(hit$SNP, collapse = ";") else NA_character_
  }, CHROM, POS)]
  fwrite(sig, file.path(res_dir, "significant_SNPs.csv"))
  cat("Hits within", WINDOW / 1000, "kb of a SNP reported in the paper:",
      sum(!is.na(sig$near_paper_SNP)), "of", nrow(sig), "\n")
}

# -------------------------------------------------------------
# Bonus: candidate genes within +/- WINDOW of each significant SNP
# Needs the two annotation files named at the top of this script in
# data/annotation/ (gene positions = GFF3, gene functions = info_annot).
# Works on Windows too: R reads the .gz files directly.
# -------------------------------------------------------------
if (file.exists(gff) && nrow(sig)) {
  g_raw <- read.delim(gzfile(gff), header = FALSE, comment.char = "#",
                      quote = "", stringsAsFactors = FALSE)
  genes <- as.data.table(g_raw)[V3 == "gene"]
  # chromosome names look like "glyma.Wm82.gnm1.Gm18" or "Gm18" -> 18
  genes[, CHROM := suppressWarnings(as.integer(sub(".*Gm0*([0-9]+)$", "\\1", V1)))]
  genes <- genes[!is.na(CHROM)]
  genes[, gene_id := sub(".*(Glyma[0-9]+[gs][0-9]+).*", "\\1", V9)]   # e.g. Glyma18g05960
  # the GFF "Note=" field holds a short description of the gene
  genes[, gff_note := ifelse(grepl("Note=", V9), sub(".*Note=([^;]*).*", "\\1", V9), NA_character_)]
  dec <- c("%2C" = ",", "%3B" = ";", "%3D" = "=", "%26" = "&", "%2F" = "/", "%25" = "%")
  for (k in names(dec)) genes[, gff_note := gsub(k, dec[[k]], gff_note, fixed = TRUE)]

  loci <- unique(sig[, .(SNP, CHROM, POS)])
  cand <- rbindlist(lapply(seq_len(nrow(loci)), function(k) {
    s <- loci[k]
    g <- genes[CHROM == s$CHROM & V5 >= s$POS - WINDOW & V4 <= s$POS + WINDOW]
    if (!nrow(g)) return(NULL)
    data.table(SNP = s$SNP, CHROM = s$CHROM, POS = s$POS, gene_id = g$gene_id,
               gene_start = g$V4, gene_end = g$V5, gff_note = g$gff_note,
               distance_bp = pmax(0L, pmax(g$V4 - s$POS, s$POS - g$V5)))
  }))

  # add functional descriptions (Arabidopsis best hit, Pfam, GO) if available
  if (!file.exists(info)) cat("NOTE:", info, "not found -> no gene descriptions added\n")
  if (!is.null(cand) && nrow(cand) && file.exists(info)) {
    # the file may or may not have a header line (Phytozome style starts with "#pacId")
    first <- readLines(gzfile(info), n = 1)
    has_header <- grepl("locus|pacId|Pfam|defline", first, ignore.case = TRUE)
    ann <- read.delim(gzfile(info), header = has_header, quote = "", comment.char = "",
                      stringsAsFactors = FALSE, check.names = FALSE)
    names(ann) <- sub("^#", "", names(ann))
    # standard Phytozome "annotation_info" layout (13 columns, often without header)
    if (!has_header && ncol(ann) == 13)
      names(ann) <- c("pacId", "locusName", "transcriptName", "peptideName", "Pfam",
                      "Panther", "KOG", "ec", "KO", "GO", "Best-hit-arabi-name",
                      "arabi-symbol", "arabi-defline")
    # the gene-ID column is the one containing IDs like Glyma18g06435
    id_col <- which(sapply(ann, function(x) any(grepl("Glyma[0-9]+[gs][0-9]+", head(x, 500)))))[1]
    loc_col <- grep("locus", names(ann), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(loc_col)) id_col <- match(loc_col, names(ann))
    ann$gene_id <- sub(".*(Glyma[0-9]+[gs][0-9]+).*", "\\1", ann[[id_col]])
    keep <- intersect(c("gene_id", "Pfam", "Panther", "GO", "Best-hit-arabi-name",
                        "arabi-symbol", "arabi-defline"), names(ann))
    if (length(keep) == 1) keep <- names(ann)          # unknown layout: keep every column
    ann <- unique(as.data.table(ann)[, ..keep], by = "gene_id")
    cat("Gene descriptions read for", nrow(ann), "genes;",
        sum(cand$gene_id %in% ann$gene_id), "of", nrow(cand), "candidates matched\n")
    cand <- merge(cand, ann, by = "gene_id", all.x = TRUE, sort = FALSE)
  }

  if (is.null(cand) || !nrow(cand)) {
    cat("No genes within", WINDOW / 1000, "kb of the significant SNPs\n")
  } else {
    setorder(cand, CHROM, POS, distance_bp)
    fwrite(cand, file.path(res_dir, "candidate_genes.csv"))
    cat(nrow(cand), "candidate genes near", nrow(loci),
        "significant SNPs written to candidate_genes.csv\n")
  }
} else {
  cat("No annotation file in data/annotation/ -> candidate gene step skipped\n")
}
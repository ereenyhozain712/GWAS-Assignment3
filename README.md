# GWAS walkthrough with rMVP: symbiotic nitrogen fixation in African soybean

**BVG-7003, Assignment 3.** This is a step-by-step, reproducible genome-wide association study (GWAS) using the
data from *"Genome-Wide Association Analyses Reveal the Genetic Basis of Symbiotic
Nitrogen Fixation in African Soybean"*. It covers everything from installing the tools to Manhattan/QQ plots,
significant SNPs and candidate loci.

**Short version:** the whole pipeline runs in under a minute on the test data (soybean chromosome 18, one trait)
and in about two minutes on the full data (35,944 SNPs × 281 lines × 9 traits).

---

## Repository layout

```
├── README.md
├── scripts/
│   ├── 00_install.R             # install R packages
│   ├── 01_preprocess.R          # HapMap -> 0/1/2, phenotype formatting, QC (MAF, missingness)
│   ├── 02_run_gwas.R            # rMVP: kinship + PCA, GLM / MLM / FarmCPU, Manhattan + QQ plots
│   └── 03_interpret_results.R   # significant SNPs, lambda, comparison with the paper, candidate genes
├── test_data/                   # small subset for testing the workflow
│   ├── African_SNPs_chr18_hmp.txt   # chromosome 18 only (6,533 SNPs x 298 lines)
│   └── Phenotype_test.txt           # one trait: SDWi/SDWf
├── data/
│   ├── raw/                     # full data (from the paper's Figshare project)
│   │   ├── African_SNPs_hmp.txt     # genotypes, HapMap (78,453 SNPs x 298 lines)
│   │   ├── Phenotype_African.txt    # 9 traits x 281 lines
│   │   └── African_GWAS_MSS.txt     # significant SNPs reported in the paper
│   └── annotation/              # soybean gene annotation, Wm82.a1 (for candidate genes)
│       ├── glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz   # gene positions
│       └── glyma.Wm82.gnm1.ann1.DvBy.info_annot.txt.gz          # gene functions
└── results/
    ├── qc/                      # QC summaries + MAF histogram
    ├── test/                    # expected output for the test data
    └── full/                    # summary of the full analysis (all 9 traits)
```

---

## 1. Dataset setup

The data come from the paper's Figshare project. All three files are included in this repository in `data/raw/`:

| File | Content |
|---|---|
| `African_SNPs_hmp.txt` | Genotypes in HapMap format: 78,453 SNPs × 298 soybean lines, 20 chromosomes (~50 MB) |
| `Phenotype_African.txt` | 281 lines × 9 traits (SDW, RDW, NDW/SDW ratio, NN, NDW, SDWi/SDWf, RDWi/RDWf, nNDW, NDW/RDW ratio) |
| `African_GWAS_MSS.txt` | Genotypes of the significant SNPs reported in the paper (used to check our hits) |

**Gene annotation (for the bonus candidate-gene step)**: downloaded from the SoyBase / LegumeInfo data store,
https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm1.ann1.DvBy/, and stored in `data/annotation/`:

| File | Content |
|---|---|
| `glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz` | Positions of all genes on the Williams 82 assembly 1 genome (17 MB) |
| `glyma.Wm82.gnm1.ann1.DvBy.info_annot.txt.gz` | Function of each gene: Pfam, Panther, GO terms, best Arabidopsis hit (2.5 MB) |

Assembly 1 was chosen because it matches the SNP positions (see section 6.3).

**Test data** (`test_data/`) is small enough for GitHub:
- **Genotype:** chromosome 18 only, in the same HapMap format as the full file.
- **Phenotype:** one trait, SDWi/SDWf.

Chromosome 18 was chosen because it carries a SNP that the paper reports as significant for this trait.

The test data was made with:

```bash
awk -F'\t' 'NR==1 || $3=="18"' data/raw/African_SNPs_hmp.txt > test_data/African_SNPs_chr18_hmp.txt
awk -F'\t' 'BEGIN{OFS="\t"} {print $1,$7}' data/raw/Phenotype_African.txt > test_data/Phenotype_test.txt
```

## 2. Tools and environment setup

1. **R (≥ 4.2):** download it from https://cran.r-project.org (Windows / macOS / Linux) and run the installer.
2. **RStudio:** download RStudio Desktop from https://posit.co/download/rstudio-desktop/ and install it *after* R.
3. **R packages:** open RStudio in the repository folder (or use a terminal) and run:
   ```bash
   Rscript scripts/00_install.R
   ```
   This installs:
   - `rMVP`: GWAS
   - `bigmemory`: on-disk genotype matrices used by rMVP
   - `data.table`: fast file reading
   - `dplyr`: data handling
   - `ggplot2`: plotting

   If `rMVP` fails to compile on your system, use conda:
   `conda install -c conda-forge r-rmvp r-data.table r-dplyr r-ggplot2`.
4. **Check:** in R, run `library(rMVP)`. It should print the MVP banner.

Tested with R 4.5.3 and rMVP 1.4.6. Always run scripts **from the repository root**.

## 3. Data preprocessing

```bash
Rscript scripts/01_preprocess.R test    # test data  -> data/processed_test/
Rscript scripts/01_preprocess.R         # full data  -> data/processed/
```

### 3.1 Formatting the phenotype file
- Sample IDs in the phenotype file have a `TGx ` prefix (`TGx 1991-11F`) that the genotype file doesn't have
  (`1991-11F`). The script removes the prefix so the two files match.
- Trait names with `/` or spaces are made file-name safe, e.g. `NDW/SDW ratio` → `NDW_SDW_ratio` and `SDWi/SDWf` → `SDWi_SDWf`.
- Output format: tab-separated, with the ID in the first column, one column per trait, and `NA` for missing values.

### 3.2 Formatting the genotype file (HapMap → numeric)
The HapMap file stores one letter per genotype call:

| Call | Meaning | Numeric code |
|---|---|---|
| first allele of `alleles` (e.g. `A` for `A/C`) | homozygous | 0 |
| second allele (e.g. `C`) | homozygous | 2 |
| IUPAC code (`R Y S W K M`) | heterozygous | 1 |
| `N`, `-` | missing | NA |

Heterozygous calls are very rare (110 of 23 million calls) because the lines are inbred.
The script writes rMVP's *numeric* format:
- `geno_qc.num`: 0/1/2, with SNPs in rows and lines in columns
- `geno_qc.map`: SNP, CHROM, POS
- `geno_qc.ind`: line IDs

### 3.3 Quality control
- **Individuals:** keep only lines with both genotype *and* phenotype data (298 → 281), then remove lines missing > 10 % of SNPs.
- **SNPs:** remove SNPs missing in > 10 % of lines, and SNPs with **MAF < 0.05**.
- **Remaining missing calls:** imputed with the major allele inside rMVP (`SNP.impute = "Major"`). This file has none.

| Step | Full data | Test data (chr 18) |
|---|---:|---:|
| Raw SNPs | 78,453 | 6,533 |
| SNPs missing > 10 % | 0 | 0 |
| SNPs with MAF < 0.05 (removed) | 42,509 | 3,319 |
| **SNPs kept** | **35,944** | **3,214** |
| Individuals kept | 281 | 281 |

More than half the SNPs are rare (MAF < 0.05) in this panel. Rare SNPs have too few
carriers for reliable tests, so they are removed.

![MAF](results/qc/MAF_after_QC.png)

**Where to find the preprocessed data:** step 1 writes its output inside the repository folder, to
`data/processed_test/` (test data) or `data/processed/` (full data):

| File | Content |
|---|---|
| `geno_qc.num` | Genotypes after QC, coded 0/1/2 (SNPs in rows, lines in columns) |
| `geno_qc.map` | SNP name, chromosome and position of each SNP kept |
| `geno_qc.ind` | IDs of the lines kept, in the same order as the `.num` columns |
| `phenotype.txt` | Formatted phenotype file ("TGx " prefix removed, file-safe trait names) |
| `QC_summary.csv` | Number of SNPs removed and kept at each QC step |
| `MAF_after_QC.png` | Histogram of minor allele frequencies after filtering |

These files are regenerated every time step 1 runs, so they are not stored in the repository. Copies of the QC summaries
and the MAF histogram are kept in `results/qc/`.

### 3.4 Covariates: population structure and relatedness
These are computed by `MVP.Data()` in step 4:
- **PCA** (`filePC = TRUE`, 5 PCs kept; the first 3 are used in the models): the PCs capture population structure,
  for example groups of related breeding lines. Not correcting for structure produces false positives.
- **Kinship matrix** (`fileKin = TRUE`, VanRaden method): the genetic relationship between every pair of lines,
  used as a random effect in the MLM model.

![PCA](results/full/PCA_population_structure.png)

## 4. Running the GWAS with rMVP

```bash
Rscript scripts/02_run_gwas.R test      # -> results/test/
Rscript scripts/02_run_gwas.R           # -> results/full/
```

The script does the following:

**1. Load the data into rMVP.** `MVP.Data()` converts the numeric files into rMVP's memory-efficient
`big.matrix` files (`mvp.geno.*`). It also computes the kinship matrix (`mvp.kin.*`) and the PCs (`mvp.pc.*`).

```r
MVP.Data(fileNum = "geno_qc.num", fileMap = "geno_qc.map", fileInd = "geno_qc.ind",
         filePhe = "phenotype.txt", sep.num = "\t", sep.map = "\t", sep.phe = "\t",
         SNP.impute = "Major", fileKin = TRUE, filePC = TRUE, pcs.keep = 5, out = "mvp")
genotype  <- attach.big.matrix("mvp.geno.desc")
phenotype <- read.table("mvp.phe", header = TRUE)
map       <- read.table("mvp.geno.map", header = TRUE)
Kinship   <- attach.big.matrix("mvp.kin.desc")
PCs       <- bigmemory::as.matrix(attach.big.matrix("mvp.pc.desc"))
```

**2. Run three models for each trait, with the covariates included:**

| Model | Covariates | Idea |
|---|---|---|
| GLM | 3 PCs (fixed) | Fast, but ignores relatedness, so it is prone to false positives |
| MLM | 3 PCs (fixed) + kinship (random) | Controls structure and relatedness. Can be conservative |
| FarmCPU | 3 PCs + pseudo-QTNs, iterating fixed/random models | Good balance of power and false-positive control |

```r
MVP(phe = phenotype[, c(1, i)], geno = genotype, map = map, K = Kinship,
    CV.GLM = PCs, CV.MLM = PCs, CV.FarmCPU = PCs,
    nPC.GLM = 3, nPC.MLM = 3, nPC.FarmCPU = 3,
    vc.method = "BRENT", maxLoop = 10, method.bin = "static",
    threshold = 0.05, method = c("GLM", "MLM", "FarmCPU"),
    file.output = c("pmap", "pmap.signal", "plot", "log"))
```

**3. Significance threshold:** Bonferroni, 0.05 / number of SNPs.
- Full data: 0.05 / 35,944 = **1.39 × 10⁻⁶** (−log10 = 5.86)
- Test data: 0.05 / 3,214 = **1.56 × 10⁻⁵**

rMVP drops lines with a missing value for the trait being analysed. For SDWi/SDWf, 22 lines have `NA`, which leaves 259.

**Output for each trait and model:**
- `<trait>.<model>.csv`: all SNPs, with MAF, effect, SE and p-value
- `*_signals.csv`: SNPs above the threshold
- Manhattan plots, QQ plots, PCA plot and phenotype distribution (`.jpg`)

## 5. Expected results

```bash
Rscript scripts/03_interpret_results.R test
Rscript scripts/03_interpret_results.R
```

### 5.1 Test data: chromosome 18, SDWi/SDWf

Manhattan plots (GLM / MLM / FarmCPU):

![Manhattan test](results/test/SDWi_SDWf.GLM.SDWi_SDWf.MLM.SDWi_SDWf.FarmCPU.Multracks-Manhattan.jpg)

QQ plot:

![QQ test](results/test/SDWi_SDWf.GLM.SDWi_SDWf.MLM.SDWi_SDWf.FarmCPU.Multraits-QQplot.jpg)

Significant SNPs (`results/test/significant_SNPs.csv`):

| Model | SNP (chr:pos) | MAF | p-value | Reported in paper? |
|---|---|---:|---:|---|
| FarmCPU | 18:4,999,836 | 0.124 | 4.6 × 10⁻¹¹ | **yes** |
| FarmCPU | 18:5,007,811 | 0.112 | 1.8 × 10⁻⁸ | 8 kb from the paper's SNP |
| FarmCPU | 18:20,163,046 | 0.452 | 1.2 × 10⁻⁷ | no |
| FarmCPU | 18:54,387,061 | 0.046 | 2.6 × 10⁻⁹ | no |
| GLM | 18:54,387,061 | 0.046 | 2.6 × 10⁻⁸ | no |
| MLM | 18:54,387,061 | 0.046 | 2.3 × 10⁻⁷ | no |

### 5.2 Full data: all 9 traits (`results/full/summary_lambda_significant.csv`)

Only two traits have SNPs above the Bonferroni line:

| Trait | Model | SNP (chr:pos) | p-value |
|---|---|---|---:|
| SDWi/SDWf | FarmCPU | 15:17,567,577 | 2.0 × 10⁻⁸ |
| SDWi/SDWf | FarmCPU | **18:4,999,836** (reported in paper) | 4.7 × 10⁻⁸ |
| SDWi/SDWf | FarmCPU | 17:4,062,322 | 3.6 × 10⁻⁷ |
| SDWi/SDWf | FarmCPU | 13:32,628,970 | 5.3 × 10⁻⁷ |
| SDWi/SDWf | GLM, MLM | 13:32,628,970 | 2.0 × 10⁻⁸ / 7.9 × 10⁻⁸ |
| SDWi/SDWf | GLM, MLM | 18:54,387,061 | 5.7 × 10⁻⁸ / 2.6 × 10⁻⁷ |
| SDWi/SDWf | GLM | 13:20,778,711 | 6.2 × 10⁻⁷ |
| RDWi/RDWf | FarmCPU, GLM | 2:30,198,553 | 4.9 × 10⁻⁷ |

The other 7 traits have no SNP passing Bonferroni. Their strongest p-values are between 10⁻⁶ and 10⁻⁴
(see `top_SNP_per_trait_model.csv`).

![Manhattan full](results/full/SDWi_SDWf.GLM.SDWi_SDWf.MLM.SDWi_SDWf.FarmCPU.Multracks-Manhattan.jpg)
![QQ full](results/full/SDWi_SDWf.GLM.SDWi_SDWf.MLM.SDWi_SDWf.FarmCPU.Multraits-QQplot.jpg)

## 6. Interpretation of results

### 6.1 Reading a Manhattan plot
- Each dot is one SNP. The x-axis is its position along the 20 soybean chromosomes and the y-axis is −log10(p).
- The dashed horizontal line is the Bonferroni threshold. **SNPs above the line are significant.**
- A true locus usually appears as a **peak of several neighbouring SNPs**, because nearby SNPs are in linkage
  disequilibrium. A single isolated dot is weaker evidence, especially if its MAF is low.
  - Example: chr 18:54,387,061 has MAF 0.046. It is significant in all three models, but its signal comes from only about 12 lines,
    so it should be treated with caution.
- **Agreement between models strengthens a hit.** Two SDWi/SDWf hits are found by GLM, MLM and FarmCPU:
  - chr 13:32.6 Mb
  - chr 18:54.4 Mb

  FarmCPU also finds chr 18:5.0 Mb, which is the SNP reported in the paper.
- FarmCPU often gives sharper, single-SNP peaks. This is because each significant SNP is added as a covariate
  (a pseudo-QTN), which removes the neighbouring SNPs it is correlated with.

### 6.2 Reading a QQ plot and the inflation factor λ
- A QQ plot compares the observed p-values with the p-values expected if no SNP had an effect (the red diagonal).
- **Good model, real signal:** points follow the diagonal for most SNPs and only lift off at the top right.
  This is what the SDWi/SDWf QQ plot shows.
- **Inflation:** the whole curve lies above the diagonal early on, so λ > 1.1. This means population structure or relatedness
  is not controlled and many results are false positives.
- **Deflation / over-correction:** the curve lies below the diagonal, so λ < 1. The model is too conservative and loses power.
- λ = median observed χ² / 0.455:

  | Model | λ across the 9 traits | Interpretation |
  |---|---|---|
  | GLM | 0.99 – 1.41 | Mostly inflated: PCs alone don't fully correct for relatedness |
  | MLM | 0.79 – 1.15 | Mostly < 1: the kinship term over-corrects with only 281 lines |
  | FarmCPU | 0.90 – 1.39 | In between |

  This is the usual pattern. It is why FarmCPU is often preferred, and why hits supported by more than one model are the most trustworthy.
- Caution: SDWi/SDWf and RDWi/RDWf are ratios with a few extreme values (up to 6.1 and 10.2, while most are near 1).
  Look at `*.Phe_Dist.jpg`. Outliers can create spurious associations, so a log transformation of these traits
  would be a sensible extra check.

### 6.3 Linking significant loci to candidate genes (bonus)
1. **Find the reference assembly.** SNP positions only make sense on the genome they were called on.
   In this file, chromosome 18 reaches 62.3 Mb and chromosome 20 reaches 46.8 Mb. That matches
   **Williams 82 assembly 1 (Wm82.a1, Glyma1.01)**, whose chr18 is 62.3 Mb, and not the later assemblies, whose chr18 is about 58 Mb.
2. **Get the matching annotation.** We downloaded the Wm82.a1 annotation from the SoyBase / LegumeInfo data store
   (https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm1.ann1.DvBy/). Both files are included in this repo,
   still compressed, in `data/annotation/`:
   - `glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz`: gene positions (GFF3)
   - `glyma.Wm82.gnm1.ann1.DvBy.info_annot.txt.gz`: gene functions (Pfam, Panther, GO, best Arabidopsis hit)
3. **Run** `Rscript scripts/03_interpret_results.R` (and/or with `test`). For every significant SNP, the script
   writes the genes within ± 100 kb to `results/<test|full>/candidate_genes.csv`, with their distance to the SNP and their
   functional description (columns `gff_note`, `Pfam`, `Panther`, `GO`, `arabi-symbol`, `arabi-defline`). Set `WINDOW` at the top of the script to the LD-decay distance reported in the paper, if it differs.
4. **Prioritise genes** whose function fits the trait: nodulation, nitrogen fixation or transport, nodule
   development, hormone signalling, and the genes discussed in the paper. Genes closest to the peak SNP come first.
5. **Check against the paper:** `03_interpret_results.R` checks every hit against the SNPs in
   `African_GWAS_MSS.txt`. Our strongest test-data hit, **chr 18:4,999,836**, is one of the SNPs the authors report.
   This confirms that the pipeline reproduces the published result.

### 6.4 Candidate genes found (full data, `results/full/candidate_genes.csv`)

The script lists 125 genes within ± 100 kb of the 7 significant loci. These are the genes that **contain** the significant SNP
(distance 0), or lie closest to it when no gene contains it:

| Locus (trait, models) | Gene | Annotation (Wm82.a1 / Arabidopsis best hit) |
|---|---|---|
| 18:4,999,836 (SDWi/SDWf, FarmCPU; **reported in the paper**) | **Glyma18g06435** | Tetratricopeptide repeat (TPR)-like superfamily protein |
| 18:54,387,061 (SDWi/SDWf, GLM + MLM) | **Glyma18g44640** | RING-H2 finger protein 2B (RING/U-box E3 ubiquitin ligase) |
| 13:32,628,970 (SDWi/SDWf, GLM + MLM + FarmCPU) | **Glyma13g29780** | U-box domain-containing protein 17-like (plant U-box 17) |
| 13:20,778,711 (SDWi/SDWf, GLM) | Glyma13g16924 | Growth-regulating factor 5 (GRF5) |
| 17:4,062,322 (SDWi/SDWf, FarmCPU) | Glyma17g05780 | 12-oxophytodienoate reductase 3 (OPR3), jasmonic acid biosynthesis |
| 15:17,567,577 (SDWi/SDWf, FarmCPU) | Glyma15g20000 (15 kb away) | DEAD-box ATP-dependent RNA helicase-like protein |
| 2:30,198,553 (RDWi/RDWf, GLM + FarmCPU) | Glyma02g28910 (6 kb away) | CLEC16A-like protein |

How to read this:
- **Glyma18g06435** is the strongest candidate. Two separate significant SNPs fall inside it (4,999,836 and
  5,007,811 in the test run), and the paper reports the same SNP.
- Two loci contain **RING/U-box ubiquitin-ligase genes** (chr18 and chr13). Protein turnover by E3 ligases is one of the
  mechanisms known to regulate signalling in the plant–rhizobium symbiosis, so these are reasonable candidates.
- **OPR3** on chr17 makes a precursor of jasmonic acid. Plant hormones, jasmonates included, influence nodulation.
- Nearby genes on chr18:54.4 Mb include a dirigent-like disease-resistance protein and a lipid-transfer protein. Both gene families
  have members linked to plant–microbe interactions.

These are *candidates* based on position and annotation only. Confirming them would need fine mapping (looking at
linkage disequilibrium around each peak), expression data (e.g. whether the gene is expressed in nodules), or
functional tests such as mutants or gene editing.

### 6.5 Comparison with the paper

`African_GWAS_MSS.txt` lists the 24 SNPs the authors report as significant. We looked up each of them in our
full-data results, taking the best p-value across GLM / MLM / FarmCPU for the traits SDW, NDW/SDW ratio, SDWi/SDWf and RDWi/RDWf:

| What happened to the paper's 24 SNPs | Number | Details |
|---|---:|---|
| Significant in our analysis (Bonferroni, p < 1.39 × 10⁻⁶) | 1 | **chr18:4,999,836**, SDWi/SDWf, FarmCPU, p = 4.7 × 10⁻⁸ |
| Close to significant (p < 10⁻⁴) | 2 | chr19:39,939,106 (SDW, p = 1.6 × 10⁻⁶); chr7:32,115,284 (SDWi/SDWf, p = 1.1 × 10⁻⁵) |
| Tested, but weak in our analysis | 12 | p between 10⁻³ and 0.44 |
| Removed by our QC | 9 | MAF between about 2 % and 4.5 %, below the MAF ≥ 0.05 filter |

**Why the results differ only partly:**
1. **MAF filter.** This is the largest effect. More than a third of the paper's SNPs are rare variants that the MAF ≥ 0.05 filter
   required by this assignment removes, so the authors must have used a lower cut-off. These SNPs cannot be found with our settings.
2. **Significance threshold.** Bonferroni (0.05 / 35,944 SNPs) is very strict. GWAS papers often use a looser
   threshold (e.g. −log10(p) > 4 or FDR). With −log10(p) > 4, two more of the paper's SNPs would count as hits here.
3. **Software and models.** Differences in the GWAS software, models and number of PCs change p-values,
   especially for SNPs near the threshold.
4. **Phenotype processing.** The paper may have analysed adjusted means or transformed traits. It also refers to a trait
   called "SDWi" that is not in the phenotype file used here (we used SDW).

**Conclusion.** Our strongest hit (chr18:4,999,836) is one of the SNPs reported in the paper, and two other reported SNPs lie
just below our threshold. The remaining differences come from the analysis choices above, mainly the MAF filter and the
stricter threshold. They do not indicate an error in the pipeline. This shows that GWAS results depend on QC and
model choices, which is why those choices are documented in this walkthrough.

---

## Reproduce everything

All data needed (genotypes, phenotypes, the paper's SNP list and the gene annotation) are included in this repository.
There are two ways to run the workflow. Both use the same scripts and give identical results.

> **Note:** `results/` already contains the expected outputs of this workflow, so the plots and tables can be viewed
> without running anything. Running the scripts regenerates them and overwrites these files with identical results.
> `results/full/` in the repository contains only the summary files and one Manhattan and one QQ plot per trait;
> the full per-SNP result tables are recreated when the full analysis is run. To compare a new run with the stored
> results, first copy the `results/` folder (e.g. to `results_expected/`).

### Way 1: R Console in RStudio (recommended)

**Requirements:** R (≥ 4.2) and RStudio, plus an internet connection the first time (to download the repository
and install the packages). No git and no terminal needed.

Paste this into the RStudio **Console**:

```r
# 1. download the repository from GitHub and unzip it
download.file("https://github.com/ereenyhozain712/GWAS-Assignment3/archive/refs/heads/main.zip",
              "GWAS-Assignment3.zip", mode = "wb")
unzip("GWAS-Assignment3.zip")
setwd("GWAS-Assignment3-main")

# 2. install the R packages (only needed once)
source("scripts/00_install.R")

# 3. run the workflow on the TEST data  -> results/test/
commandArgs <- function(...) "test"
source("scripts/01_preprocess.R")
source("scripts/02_run_gwas.R")
source("scripts/03_interpret_results.R")

# 4. run the workflow on the FULL data  -> results/full/
commandArgs <- function(...) "full"
source("scripts/01_preprocess.R")
source("scripts/02_run_gwas.R")
source("scripts/03_interpret_results.R")

rm(commandArgs)
```

How it works:
- The scripts normally read `test` or `full` from the terminal command line. The line
  `commandArgs <- function(...) "test"` supplies that value inside R instead.
- `rm(commandArgs)` removes this setting at the end.

Instead of step 1, you can also click **Code → Download ZIP** on the GitHub page, unzip it, and in RStudio choose
*Session → Set Working Directory → Choose Directory…* to select the unzipped folder.

### Way 2: Terminal (cmd, PowerShell, MobaXterm, macOS / Linux terminal)

**Requirements:** the terminal must have:
1. **git**, to clone the repository. Check with `git --version`; install it from https://git-scm.com.
   Alternatively, download the ZIP from GitHub (*Code → Download ZIP*) and `cd` into the unzipped folder.
2. **R with `Rscript` on the PATH**, so the terminal can find R. Check with `Rscript --version`.
   - On Windows this often fails even when R is installed. Add R's `bin` folder (e.g. `C:\Program Files\R\R-4.5.x\bin`)
     to the PATH, or use Way 1.
   - In MobaXterm / WSL, the terminal uses a separate Linux R, which needs its own installation of the packages.
3. **The R packages** rMVP, bigmemory, data.table, dplyr and ggplot2, installed by `scripts/00_install.R`.
4. **An internet connection** the first time, for cloning and package installation.

```bash
git clone https://github.com/ereenyhozain712/GWAS-Assignment3.git
cd GWAS-Assignment3
Rscript scripts/00_install.R

# test data  -> results/test/
Rscript scripts/01_preprocess.R test
Rscript scripts/02_run_gwas.R test
Rscript scripts/03_interpret_results.R test

# full data  -> results/full/
Rscript scripts/01_preprocess.R
Rscript scripts/02_run_gwas.R
Rscript scripts/03_interpret_results.R
```

### Where to find the results

Results are written inside the repository folder:
- **Test run:** `results/test/`
- **Full run:** `results/full/`

The key files are:

| File | Content |
|---|---|
| `significant_SNPs.csv` | SNPs passing the Bonferroni threshold |
| `summary_lambda_significant.csv` | λ, threshold and number of hits for each trait and model |
| `candidate_genes.csv` | Genes within ± 100 kb of each hit, with their functions (bonus) |
| `*.Multracks-Manhattan.jpg`, `*.Multraits-QQplot.jpg` | Manhattan and QQ plots |

In RStudio, open them from the **Files** pane (*More → Go To Working Directory*), or with
`View(read.csv("results/test/significant_SNPs.csv"))`.

## References
- Genome-Wide Association Analyses Reveal the Genetic Basis of Symbiotic Nitrogen Fixation in African Soybean.
  Data: Figshare (link in the paper).
- Yin L. et al. (2021). rMVP: a memory-efficient, visualization-enhanced, and parallel-accelerated tool for
  genome-wide association study. *Genomics, Proteomics & Bioinformatics* 19(4): 619–628.
- Liu X. et al. (2016). Iterative usage of fixed and random effect models for powerful and efficient genome-wide
  association studies (FarmCPU). *PLoS Genetics* 12(2): e1005767.

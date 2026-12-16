# =============================================================
# 00_install.R  -  install all R packages used in this workflow
# Run once:  Rscript scripts/00_install.R
# =============================================================
pkgs <- c("rMVP", "bigmemory", "ggplot2", "data.table", "dplyr")
new  <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")

# Check
for (p in pkgs) cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))

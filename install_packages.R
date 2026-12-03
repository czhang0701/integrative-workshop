# Installs everything the workshop needs (about 10-15 minutes the first time).
#   source("install_packages.R")
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (getRversion() < "4.2.0") stop("Please install R 4.2 or newer: https://cran.r-project.org")

cran <- c("BiocManager", "igraph", "ggplot2", "rmarkdown", "knitr")
missing <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing)

bioc <- c("DESeq2", "piano")
missing <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) BiocManager::install(missing, update = FALSE, ask = FALSE)

ok <- vapply(c(cran, bioc), requireNamespace, logical(1), quietly = TRUE)
print(ok)
if (all(ok)) cat("\nAll packages installed. Open Integrative_workshop.Rmd and run the first chunk.\n") else
  cat("\nSome packages failed: see the messages above, or ask a demonstrator.\n")

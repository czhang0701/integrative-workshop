# =====================================================================================================
#  From RNA-seq to reporter metabolites: integrative analysis in practice  (STUDENT SCRIPT)
#  Systems Biology (7BBG1004) and MSc Microbiome in Health and Disease, King's College London
# -----------------------------------------------------------------------------------------------------
#  The same workshop as Integrative_workshop.Rmd, as a plain R script. Use whichever you prefer.
#
#  HOW TO USE
#   * Open this file in RStudio from the workshop folder. Run it line by line or block by block with
#     Ctrl+Enter (Cmd+Enter on a Mac). Do NOT click "Source": the TODO lines stop with an error until you
#     complete them.
#   * The document outline (Ctrl+Shift+O) lists every part and step.
#   * Lines marked TODO contain "...": replace each "..." with your own code.
#   * Every TODO comes with a HINT and a small EXAMPLE on toy data. The examples run on their own and only
#     create objects called toy_*, so you can try them safely.
#   * Questions marked >>> Q are on the worksheet: write a number and one or two sentences.
#   * Read R/workshop_functions.R: the helper functions are short and explained there.
#
#  FUNCTIONS YOU WILL USE (type ?name for the help page)
#   DESeqDataSetFromMatrix(countData, colData, design)  build a DESeq2 data set          (DESeq2)
#   DESeq(dds) / results(dds, contrast = c(col, a, b))  fit the model / extract a comparison  (DESeq2)
#   loadGSC(file) / runGSA(pvals, directions, gsc, ...)  gene sets / gene set analysis    (piano)
#   met_gene_matrix(model), met_neighbours(model, id, mg)  metabolite-gene links          (workshop)
#   gene_z(p)                                             p-values -> z-scores             (workshop)
#   reporter_three_tests(model, genes, p, lfc)           reporter metabolites, 3 tests     (workshop)
#   cor(t(x), method = "spearman"), quantile(v, 0.9)     correlations, percentiles         (base R)
#   graph_from_data_frame(), cluster_louvain(), degree()  network and modules              (igraph)
#   overrepresentation(genes, universe, gsc)             hypergeometric enrichment         (workshop)
# =====================================================================================================

# ---- find the workshop folder (the one containing data/ and R/) ----
# works with source("path/to/this/file.R"), RStudio's Source button, or when already in the right folder
.here <- c(getwd(), unlist(lapply(rev(sys.frames()), function(f) if (!is.null(f$ofile)) dirname(normalizePath(f$ofile)))))
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
  .here <- c(.here, dirname(tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) ".")))
.here <- unique(c(.here, file.path(.here, "..")))
.ok <- .here[file.exists(file.path(.here, "data", "patients.txt"))]
if (length(.ok)) setwd(.ok[1]) else
  stop("Cannot find the data/ folder: use Session > Set Working Directory to the workshop folder, then run again")
cat("Working in", getwd(), "\n")

# This morning's lecture showed two routes from omics data to biology: a data-driven route (statistics,
# networks, factor models) and a model-driven route that reads the data in the light of a genome-scale
# metabolic model (GEM). This afternoon you take both routes on the same real data set, in R.
#
# The question: how does tumour metabolism change between early-stage and late-stage liver cancer? The
# data: RNA-seq counts from TCGA (hepatocellular carcinoma), 25 early-stage and 25 late-stage tumours,
# about 18,000 genes. The model: a human GEM (HMR2, 8,181 reactions, 6,007 metabolites, 3,765 genes).
#
# | Part | Question | Method | Time |
# |---|---|---|---|
# | A | Which genes change between early and late tumours? | DESeq2 | 35 min |
# | B | Which processes change, and in which direction? | gene set analysis with PIANO | 30 min |
# | – | break | | 15 min |
# | C | Around which metabolites is the change concentrated? | reporter metabolites | 45 min |
# | D | Which genes change together, and does that agree with C? | co-expression network, modules | 35 min |
# | – | report | | 20 min |

library(DESeq2)
library(piano)
library(igraph)
library(ggplot2)
source("R/workshop_functions.R")      # helper functions: read them, they are short

counts   <- read.table("data/Counts_selected.txt", header = TRUE, row.names = 1, check.names = FALSE)
patients <- read.table("data/patients.txt", header = TRUE, row.names = 1)
id2sym   <- read.table("data/Ensembl2gene.tsv", header = TRUE, sep = "\t")
cat("DESeq2", as.character(packageVersion("DESeq2")), "| piano", as.character(packageVersion("piano")), "\n")
cat(nrow(counts), "genes x", ncol(counts), "tumours\n")
table(patients$Type)

# If this prints the package versions, 17995 genes x 50 tumours and 25 Early / 25 Late, you are ready.


# Part A · Which genes change? Differential expression with DESeq2 ====================================

# RNA-seq counts are not normally distributed: they are integers, and their variance grows faster than
# their mean. DESeq2 fits a negative binomial model to each gene, shares information between genes to
# estimate the dispersion (important with 25 samples per group), and tests the log2 fold change between
# groups.


# Step A1 ---------------------------------------------------------------------------------------------
# A1. Build the DESeq2 data set. The design formula says which column of `patients` defines the groups.
# Make `Early` the reference level, so that a positive log2 fold change means *higher in late-stage
# tumours*.

# HINT (A1): factor(x, levels = c(...)) sets the order of the groups; the FIRST level is the reference. The
# design formula is ~ followed by the column of `patients` that holds the groups (look at
# head(patients)).
# EXAMPLE on toy data (safe to run):
toy_group <- factor(c("b", "a", "b", "a"), levels = c("a", "b"))   # "a" is now the reference
levels(toy_group)
toy_counts <- matrix(c(10, 12, 50, 55, 3, 4, 2, 6, 100, 90, 95, 110), nrow = 3, byrow = TRUE,
                     dimnames = list(paste0("gene", 1:3), paste0("s", 1:4)))
toy_info <- data.frame(group = toy_group, row.names = colnames(toy_counts))
toy_dds <- DESeqDataSetFromMatrix(countData = toy_counts, colData = toy_info, design = ~ group)
toy_dds

# TODO: your code

patients <- patients[colnames(counts), , drop = FALSE]       # same order as the count columns
stopifnot(all(rownames(patients) == colnames(counts)))
patients$Type <- factor(patients$Type, levels = c(..., ...))  # TODO: reference level first
dds <- DESeqDataSetFromMatrix(countData = counts, colData = patients, design = ~ ...)   # TODO
dds <- dds[rowSums(counts(dds)) >= 10, ]                    # drop genes with almost no reads
cat(nrow(dds), "genes kept\n")

dds <- DESeq(dds)      # size factors, dispersions, tests: about 1 minute


# Step A2 ---------------------------------------------------------------------------------------------
# A2. Extract the results for Late versus Early and count the significant genes at an adjusted p-value
# (FDR) below 0.05, then below 0.01, and finally with the extra requirement |log2 fold change| > 1.

# HINT (A2): results(dds, contrast = c(<column>, <numerator>, <denominator>)): the numerator is the group you
# compare. A gene is 'up in late' when it is significant AND its log2FoldChange is positive. sum() of
# a TRUE/FALSE vector counts the TRUEs.
# EXAMPLE on toy data (safe to run):
toy_lfc  <- c(2.1, -1.5, 0.3, -3.0)
toy_padj <- c(0.001, 0.02, 0.40, NA)
toy_sig  <- !is.na(toy_padj) & toy_padj < 0.05      # significant?
sum(toy_sig)                                         # 2 significant
sum(toy_sig & toy_lfc > 0)                           # 1 up
sum(toy_sig & toy_lfc < 0)                           # 1 down

# TODO: your code

res <- results(dds, contrast = c("Type", ..., ...), alpha = 0.05)     # TODO: Late versus Early
res$symbol <- id2sym$Gene[match(rownames(res), id2sym$Ensembl)]
count_de <- function(fdr, min_lfc = 0) {
  sig <- !is.na(res$padj) & res$padj < fdr & abs(res$log2FoldChange) > min_lfc
  c(significant = sum(sig), up = sum(sig & ...), down = sum(sig & ...))   # TODO
}
rbind("FDR < 0.05" = count_de(0.05), "FDR < 0.01" = count_de(0.01), "FDR < 0.05, |LFC| > 1" = count_de(0.05, 1))

top <- as.data.frame(res[order(res$padj), ])[1:10, c("symbol", "baseMean", "log2FoldChange", "padj")]
top$baseMean <- round(top$baseMean); top$log2FoldChange <- round(top$log2FoldChange, 2)
top

vol <- as.data.frame(res)
vol$class <- ifelse(is.na(vol$padj) | vol$padj >= 0.05, "not significant",
                    ifelse(vol$log2FoldChange > 0, "up in late", "down in late"))
ggplot(vol, aes(log2FoldChange, -log10(padj), colour = class)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = c("up in late" = "firebrick", "down in late" = "steelblue", "not significant" = "grey70")) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) + theme_minimal() +
  labs(x = "log2 fold change (late vs early)", y = "-log10 adjusted p-value", colour = NULL)


# >>> QUESTIONS (answer on the worksheet) ----------------------------------------------------------
# >>> Q A1. How do the numbers change with the stricter thresholds? Which threshold would you use, and why?
# >>> Q A2. In the volcano plot, some genes have a large fold change but are not significant. Pick one and
# explain why (look at `baseMean` and `lfcSE`).
# >>> Q A3. What does FDR < 0.05 promise about your list of genes?


# Part B · Which processes change, and in which direction? Gene set analysis with PIANO ===============

# Single genes are noisy; processes are easier to interpret. PIANO combines the gene-level statistics of
# every gene in a set (here GO biological processes from MSigDB) and asks whether the set as a whole
# changes. Its key idea is directionality:
#
# - *non-directional*: did the genes in the set change at all, regardless of sign?
# - *distinct-directional*: did they change consistently in one direction (up and down cancel)?
# - *mixed-directional*: is the up-regulated part (or the down-regulated part) of the set significant on its own?
#
# A toy example: for gene scores −4, −3, 2 and 3.5 the mean is −0.4 (distinct-directional: nothing), but
# the mean of the absolute values is 3.1 (non-directional: a lot).


# Step B1 ---------------------------------------------------------------------------------------------
# B1. PIANO wants two named vectors with one value per gene symbol: the p-values and the directions (log2
# fold changes). Remove genes without a symbol or p-value, and keep one entry per symbol.

# HINT (B1): setNames(values, names) attaches names to a vector. The values are columns of `res` (res$pvalue,
# res$log2FoldChange), subset with the same `ok` filter as the names.
# EXAMPLE on toy data (safe to run):
toy_p <- setNames(c(0.01, 0.50, 0.003), c("ESR1", "TP53", "NTS"))
toy_p["NTS"]                   # look up by gene symbol
head(sort(toy_p))

# TODO: your code

ok <- !is.na(res$symbol) & !is.na(res$pvalue) & !duplicated(res$symbol)
pvals <- setNames(..., res$symbol[ok])      # TODO: the p-values of the kept genes
dirs  <- setNames(..., res$symbol[ok])      # TODO: their log2 fold changes
length(pvals)

gsc <- loadGSC("data/c5.bp.v6.2.symbols.gmt")
set.seed(1)
gsa <- runGSA(pvals, directions = dirs, gsc = gsc, geneSetStat = "reporter",
              signifMethod = "geneSampling", nPerm = 1000, gsSizeLim = c(10, 500), adjMethod = "fdr")
gs <- GSAsummaryTable(gsa)       # about 2 minutes
dim(gs)


# Step B2 ---------------------------------------------------------------------------------------------
# B2. Count the gene sets with an adjusted p-value below 0.05 in each of the five classes. The columns are
# called `p adj (dist.dir.up)`, `p adj (dist.dir.dn)`, `p adj (non-dir.)`, `p adj (mix.dir.up)` and `p adj
# (mix.dir.dn)`. Then count, in the two distinct-directional classes, the gene sets whose *unadjusted*
# p-value is the smallest possible with 1,000 permutations, 1/1001.

# HINT (B2): A column whose name has spaces or brackets is read with gs[["p adj (dist.dir.up)"]] or gs$`p adj
# (dist.dir.up)`. With 1,000 permutations the smallest possible p-value is 1/1001.
# EXAMPLE on toy data (safe to run):
toy_gs <- data.frame(check.names = FALSE, Name = c("set1", "set2", "set3"),
                     `p adj (dist.dir.up)` = c(0.01, 0.30, 0.04), `p (dist.dir.up)` = c(1/1001, 0.20, 1/1001))
sum(toy_gs[["p adj (dist.dir.up)"]] < 0.05, na.rm = TRUE)     # 2 sets below 0.05
sum(toy_gs$`p (dist.dir.up)` <= 1/1001)                       # 2 sets at the minimum p

# TODO: your code

classes <- c("p adj (dist.dir.up)", "p adj (dist.dir.dn)", "p adj (non-dir.)", "p adj (mix.dir.up)", "p adj (mix.dir.dn)")
sapply(classes, function(col) sum(... < 0.05, na.rm = TRUE))      # TODO
c(up_at_minimum = sum(gs$`p (dist.dir.up)` <= ...), down_at_minimum = sum(gs$`p (dist.dir.dn)` <= ...))   # TODO

# rank by the unadjusted p-value, then by the statistic, so that ties at the minimum p are ordered
show_top <- function(col, n = 8) {
  stat <- sub("p adj", "Stat", col); praw <- sub("p adj", "p", col)
  t <- gs[order(gs[[praw]], -gs[[stat]]), c("Name", "Genes (tot)", praw, col)]
  t$Name <- tolower(sub("^GO_", "", t$Name)); head(t, n)
}
show_top("p adj (dist.dir.up)")
show_top("p adj (dist.dir.dn)")

# metabolic processes only
met <- gs[grepl("METABOL|OXIDATION|FATTY_ACID|LIPID|AMINO_ACID|GLYCOLY|RESPIRAT", gs$Name), ]
met <- met[order(met$`p adj (dist.dir.dn)`), c("Name", "Genes (tot)", "p adj (dist.dir.up)", "p adj (dist.dir.dn)")]
met$Name <- tolower(sub("^GO_", "", met$Name)); head(met, 10)


# >>> QUESTIONS (answer on the worksheet) ----------------------------------------------------------
# >>> Q B1. Explain the difference between distinct-directional and mixed-directional with one of your own
# gene sets.
# >>> Q B2. Which metabolic processes change, and in which direction?
# >>> Q B3. Many sets have the smallest possible p-value, yet none is significantly *up* at FDR < 0.05. Why
# can 1,000 permutations not give an adjusted p-value below 0.05 here, and what would you change?
# >>> Q B4. A highly significant gene from Part A may not appear in any significant process. Give two reasons.


# Part C · Around which metabolites is the change concentrated? Reporter metabolites ==================

# Gene set analysis needs someone to have defined the sets. A GEM defines them for us: every metabolite
# has a neighbourhood, the genes encoding enzymes of the reactions that make or use it. Reporter
# metabolites (Patil and Nielsen, *PNAS* 2005) are metabolites whose neighbourhood changes more than
# expected by chance:
#
# 1. turn each gene's p-value into a z-score, z_i = qnorm(1 - p_i);
# 2. for a metabolite with k neighbouring genes, Z = sum(z_i) / sqrt(k);
# 3. correct for the background: compare $Z$ with the scores of many random sets of k genes from the same data,
#    Z_corr = (Z - mu_k) / sigma_k, and take p = 1 - pnorm(Z_corr).
#
# The model uses Ensembl gene IDs, so we use the DESeq2 results by row name.

model <- readRDS("data/parsed_model.rds")
mg <- met_gene_matrix(model)                    # metabolites x genes: TRUE = neighbour
cat(length(model$mets), "metabolites,", length(model$genes), "genes\n")
genes <- rownames(res); p <- res$pvalue; lfc <- res$log2FoldChange
cat(sum(genes %in% model$genes & !is.na(p)), "of our genes are in the model\n")


# Step C1 ---------------------------------------------------------------------------------------------
# C1. One metabolite by hand. Take cytosolic citrulline (`M_m01588c`), an intermediate of the urea cycle.
# Find its neighbouring genes that we measured, compute the naive score and p-value, then the background-
# corrected ones from 10,000 random sets of the same size.

# HINT (C1): The reporter score of k neighbouring genes is sum(z) / sqrt(k). The corrected score subtracts the
# mean of the random scores and divides by their standard deviation: (Z - mean(rnd)) / sd(rnd).
# EXAMPLE on toy data (safe to run):
toy_z <- c(1.2, 0.8, 2.1, 1.5)                    # z-scores of 4 neighbouring genes
toy_Z <- sum(toy_z) / sqrt(length(toy_z)); toy_Z
toy_rnd <- rnorm(1000, mean = 1, sd = 1.2)          # pretend these are 1,000 random-set scores
(toy_Z - mean(toy_rnd)) / sd(toy_rnd)              # corrected score
pnorm(toy_Z, lower.tail = FALSE)                   # z-score -> one-sided p-value

# TODO: your code

nb <- intersect(met_neighbours(model, "M_m01588c", mg), genes[!is.na(p)])
z_all <- gene_z(p[!is.na(p)])                      # z-scores of all measured genes (the background)
z_nb  <- gene_z(p[match(nb, genes)])
k <- length(nb)
Z <- ...                                           # TODO: aggregate the neighbours' z-scores
set.seed(1)
rnd <- replicate(10000, sum(sample(z_all, k)) / sqrt(k))
Z_corr <- ...                                      # TODO: correct with the mean and sd of rnd
round(c(k = k, Z = Z, p_naive = pnorm(Z, lower.tail = FALSE), mu = mean(rnd), sigma = sd(rnd),
        Z_corr = Z_corr, p_corrected = pnorm(Z_corr, lower.tail = FALSE)), 4)


# Step C2 ---------------------------------------------------------------------------------------------
# C2. All metabolites, three tests. The helper `reporter_three_tests()` does the same for every
# metabolite, once with all genes, once with only the up-regulated genes and once with only the down-
# regulated genes (about 1 minute). Then list the top 10 of each test.

rm3 <- reporter_three_tests(model, genes, p, lfc)
sapply(rm3, function(t) sum(t$p < 0.05))         # significant metabolites (p < 0.05) per test

# HINT (C2): rm3 is a list of three tables: names(rm3) shows them (all, up, down). Each table is already sorted
# by p, so head(table, 10) gives the top 10.
# EXAMPLE on toy data (safe to run):
toy_res <- list(all = data.frame(name = c("A", "B", "C"), p = c(0.001, 0.01, 0.2)),
                up  = data.frame(name = c("B", "C"), p = c(0.02, 0.5)))
names(toy_res)
head(toy_res$all, 2)

# TODO: your code

top10 <- function(t) head(t[, c("name", "compartment", "n_genes", "z", "p")], ...)   # TODO
top10(rm3$all); top10(...); top10(...)                                                # TODO: the up and down tests


# Step C3 ---------------------------------------------------------------------------------------------
# C3. Two pitfalls. Large neighbourhoods belong to *currency* metabolites (H2O, ATP, NADPH, O2) that touch
# hundreds of reactions; tiny neighbourhoods can be carried by one strong gene. Repeat the top 10 of the
# down test keeping only metabolites with 5 to 100 neighbouring genes, and find metabolites that are
# significant (p < 0.05) in both the up and the down test.

# HINT (C3): Keep rows with a logical condition on n_genes (>= and <= combined with &). intersect(a, b) returns
# the elements present in both vectors: use the IDs of significant metabolites in the up test and in
# the down test.
# EXAMPLE on toy data (safe to run):
toy_d <- data.frame(id = c("m1", "m2", "m3"), n_genes = c(3, 40, 250))
toy_d[toy_d$n_genes >= 5 & toy_d$n_genes <= 100, ]     # only m2 is kept
intersect(c("m1", "m2", "m5"), c("m2", "m5", "m9"))    # "m2" "m5"

# TODO: your code

d <- rm3$down; head(d[d$n_genes >= ... & d$n_genes <= ..., c("name", "compartment", "n_genes", "z", "p")], 10)   # TODO
both <- intersect(rm3$up$id[rm3$up$p < 0.05], ...)                                                            # TODO
rm3$all[rm3$all$id %in% both, c("name", "compartment", "n_genes")]

bar <- head(rm3$down[rm3$down$n_genes >= 5 & rm3$down$n_genes <= 100, ], 15)
bar$label <- paste0(bar$name, " [", bar$compartment, "] (", bar$n_genes, ")")
ggplot(bar, aes(z, reorder(label, z))) + geom_col(fill = "steelblue") + theme_minimal() +
  labs(x = "corrected reporter z-score (down-regulated genes)", y = NULL)


# >>> QUESTIONS (answer on the worksheet) ----------------------------------------------------------
# >>> Q C1. Why are the random scores not centred on zero in this data set, and what does the correction do to
# the answer?
# >>> Q C2. What story do the top reporter metabolites tell about late-stage tumours? Think of what a healthy
# hepatocyte does.
# >>> Q C3. Why can a metabolite be significant in both the up and the down test? Use one of your examples.
# >>> Q C4. Where do the reporter metabolites agree with Part B, and what does the model add?


# Part D · Which genes change together? Co-expression modules =========================================

# Parts A–C compared two groups. Part D uses the variation *between the 50 tumours*: genes that rise and
# fall together are likely to share regulation or function. We take the 500 most variable differentially
# expressed genes, correlate them, keep the strongest positive correlations, and let a community-detection
# algorithm (Louvain) split the network into modules.

fpkm <- read.table("data/FPKM_selected.txt", header = TRUE, row.names = 1, check.names = FALSE)
de <- rownames(res)[!is.na(res$padj) & res$padj < 0.05]
x <- log2(as.matrix(fpkm[intersect(de, rownames(fpkm)), ]) + 1)
x <- x[order(apply(x, 1, var), decreasing = TRUE)[1:500], ]
rownames(x) <- ifelse(is.na(id2sym$Gene[match(rownames(x), id2sym$Ensembl)]), rownames(x),
                      id2sym$Gene[match(rownames(x), id2sym$Ensembl)])
dim(x)


# Step D1 ---------------------------------------------------------------------------------------------
# D1. Compute the Spearman correlation between genes (genes are rows, so transpose), keep pairs in the top
# 10% of positive correlations, build the network and find modules. Keep modules with at least 20 genes.

# HINT (D1): cor() correlates COLUMNS. Our genes are rows of x, so transpose with t(x). The 90th percentile of a
# vector is quantile(v, 0.9).
# EXAMPLE on toy data (safe to run):
toy_x <- matrix(c(1, 2, 3, 4,  2, 4, 6, 9,  4, 3, 2, 1), nrow = 3, byrow = TRUE,
                dimnames = list(c("g1", "g2", "g3"), paste0("s", 1:4)))   # 3 genes x 4 samples
cor(t(toy_x), method = "spearman")      # 3 x 3 gene-gene correlations
quantile(c(0.1, 0.5, 0.7, 0.9, 0.95), 0.9)

# TODO: your code

r <- cor(..., method = "spearman")            # TODO: correlation between genes
r[lower.tri(r, diag = TRUE)] <- NA
edges <- as.data.frame(as.table(r)); edges <- edges[!is.na(edges$Freq) & edges$Freq > 0, ]
cut <- quantile(edges$Freq, ...)               # TODO: the 90th percentile
edges <- edges[edges$Freq > cut, ]
g <- graph_from_data_frame(edges, directed = FALSE)
E(g)$weight <- edges$Freq
set.seed(1)
cl <- cluster_louvain(g)
sizes <- sort(table(membership(cl)), decreasing = TRUE)
c(correlation_cutoff = round(unname(cut), 3), genes = vcount(g), edges = ecount(g),
  modularity = round(modularity(cl), 3), modules_20plus = sum(sizes >= 20))
sizes


# Step D2 ---------------------------------------------------------------------------------------------
# D2. For each large module: is it mostly up or down in late tumours, which are its hub genes (most
# connections), and which GO processes are over-represented (helper `overrepresentation()`, universe = the
# 500 network genes)?

# HINT (D2): overrepresentation(genes, universe, gsc): the universe is every gene that COULD have been in a
# module, i.e. the genes of the network (rownames(x)). degree(g) gives the connections of every gene;
# deg[genes] keeps those of one module.
# EXAMPLE on toy data (safe to run):
toy_g <- igraph::graph_from_literal(A - B, A - C, A - D, B - C)
toy_deg <- igraph::degree(toy_g); toy_deg
sort(toy_deg[c("A", "C", "D")], decreasing = TRUE)      # hubs first

# TODO: your code

mods <- names(sizes)[sizes >= 20]
lfc_sym <- setNames(res$log2FoldChange, res$symbol)
deg <- degree(g)
for (m in mods) {
  mg_genes <- names(membership(cl))[membership(cl) == m]
  ora <- overrepresentation(mg_genes, ..., gsc)          # TODO: the universe
  cat("\nModule", m, ":", length(mg_genes), "genes,", sum(lfc_sym[mg_genes] > 0, na.rm = TRUE), "up /",
      sum(lfc_sym[mg_genes] < 0, na.rm = TRUE), "down in late tumours\n")
  cat("  hubs:", paste(names(sort(deg[...], decreasing = TRUE))[1:5], collapse = ", "), "\n")   # TODO
  cat("  top processes:", paste(tolower(sub("^GO_", "", head(ora$gene_set[ora$FDR < 0.05], 3))), collapse = "; "), "\n")
}


# Step D3 ---------------------------------------------------------------------------------------------
# D3. Back to the model. Do the modules contain the genes around your reporter metabolites? Take the five
# top reporter metabolites of the down test (5–100 genes) and count how many of their neighbouring genes
# fall in each module.

# HINT (D3): top5 is a table; the metabolite ID of row i is top5$id[i]. met_neighbours(model, id, mg) returns the
# Ensembl IDs of its neighbouring genes.
# EXAMPLE on toy data (safe to run):
toy_top <- data.frame(id = c("M_a", "M_b"), name = c("alpha", "beta"))
toy_top$id[2]                        # the ID in row 2

# TODO: your code

sym_of <- function(ids) na.omit(id2sym$Gene[match(ids, id2sym$Ensembl)])
top5 <- head(d[d$n_genes >= 5 & d$n_genes <= 100, ], 5)
memb <- membership(cl)
t(sapply(seq_len(nrow(top5)), function(i) {
  nb_sym <- sym_of(met_neighbours(model, ..., mg))      # TODO: the metabolite ID of row i
  c(metabolite = paste0(top5$name[i], " [", top5$compartment[i], "]"),
    in_network = sum(nb_sym %in% names(memb)),
    sapply(mods, function(m) sum(memb[intersect(nb_sym, names(memb))] == m)))
}))


# >>> QUESTIONS (answer on the worksheet) ----------------------------------------------------------
# >>> Q D1. Is there a clear module structure? Use your modularity value.
# >>> Q D2. Do the modules agree with Parts B and C? Which module carries the lost liver functions?
# >>> Q D3. Why keep only the top 10% of correlations, and why only positive ones here?


# Report (about 250 words) ============================================================================

# Write one or two sentences per part, using your numbers from the worksheet:
#
# - A. How many genes change, and in which direction?
# - B. Which processes go up and which go down?
# - C. Your top reporter metabolites, with the two pitfalls in mind.
# - D. The module structure, and whether it agrees with C.
# - Next step. How would you test one finding: with a context-specific model (as in the constraint-based
#   workshop), with metabolomics, or with an experiment?
#
# Include one figure (the volcano plot or the reporter-metabolite bar chart).
#
# *Bonus for fast pairs:* the lecture's data-driven route, MOFA2, needs several omics layers measured on
# the same samples. Read the MOFA2 vignette (biofam.github.io/MOFA2) and write down which second layer you
# would add to these tumours, and what you would expect a shared factor to capture.

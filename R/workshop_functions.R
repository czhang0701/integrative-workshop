# Helper functions for the integrative analysis workshop.
# You do not need to edit this file, but it is short and worth reading: the reporter-metabolite
# algorithm (Patil & Nielsen, PNAS 2005) is the 25 lines of reporter_metabolites() below.

# Metabolite x gene matrix: TRUE if the gene encodes an enzyme of a reaction that uses or makes the metabolite.
met_gene_matrix <- function(model) {
  touches <- (model$S != 0) * 1                        # metabolites x reactions
  mg <- (touches %*% model$rxnGeneMat) > 0              # metabolites x genes
  dimnames(mg) <- list(model$mets, model$genes)
  mg
}

# The genes around one metabolite (all of its compartments if you give a name instead of an ID).
met_neighbours <- function(model, met, mg = met_gene_matrix(model)) {
  rows <- if (met %in% model$mets) met else model$mets[tolower(model$metNames) == tolower(met)]
  if (length(rows) == 0) stop("metabolite not found: ", met)
  colnames(mg)[colSums(mg[rows, , drop = FALSE]) > 0]
}

# From a gene p-value to a z-score: small p -> large positive z.
gene_z <- function(p) pmin(pmax(qnorm(p, lower.tail = FALSE), -15), 15)

# Reporter metabolites for one gene list.
#   genes:  gene IDs as in the model (Ensembl); pvalues: one p-value per gene
#   n_random: random gene sets drawn per neighbourhood size for the background correction
reporter_metabolites <- function(model, genes, pvalues, n_random = 10000, seed = 1,
                                 mg = met_gene_matrix(model)) {
  keep <- !is.na(pvalues) & genes %in% colnames(mg) & !duplicated(genes)
  genes <- genes[keep]; z <- gene_z(pvalues[keep])
  A <- mg[, genes, drop = FALSE]                        # metabolites x measured genes
  k <- rowSums(A)                                       # number of neighbouring genes
  ok <- k > 0
  z_raw <- as.vector(A[ok, , drop = FALSE] %*% z) / sqrt(k[ok])   # step 1: aggregate
  set.seed(seed)
  z_corr <- z_raw
  for (size in unique(k[ok])) {                         # step 2: background for each set size
    rnd <- colSums(matrix(sample(z, size * n_random, replace = TRUE), nrow = size)) / sqrt(size)
    idx <- which(k[ok] == size)
    z_corr[idx] <- (z_raw[idx] - mean(rnd)) / sd(rnd)
  }
  out <- data.frame(id = model$mets[ok], name = model$metNames[ok],
                    compartment = sub(".*(.)$", "\\1", model$mets[ok]),
                    n_genes = k[ok], z_raw = round(z_raw, 3), p_naive = pnorm(z_raw, lower.tail = FALSE),
                    z = round(z_corr, 3), p = pnorm(z_corr, lower.tail = FALSE), stringsAsFactors = FALSE)
  out[order(out$p), ]
}

# The three standard tests: all genes, only up-regulated genes, only down-regulated genes.
reporter_three_tests <- function(model, genes, pvalues, log2fc, ...) {
  mg <- met_gene_matrix(model)
  list(all  = reporter_metabolites(model, genes, pvalues, mg = mg, ...),
       up   = reporter_metabolites(model, genes[log2fc > 0], pvalues[log2fc > 0], mg = mg, ...),
       down = reporter_metabolites(model, genes[log2fc < 0], pvalues[log2fc < 0], mg = mg, ...))
}

# Over-representation of gene sets in one gene list (hypergeometric test, Benjamini-Hochberg).
#   genes: the list (e.g. one network module); universe: all genes that could have been in it
#   gsc: a piano gene-set collection (loadGSC(...)) or a named list of gene vectors
overrepresentation <- function(genes, universe, gsc, min_size = 10, max_size = 500) {
  sets <- if (!is.null(gsc$gsc)) gsc$gsc else gsc
  sets <- lapply(sets, intersect, universe)
  sets <- sets[lengths(sets) >= min_size & lengths(sets) <= max_size]
  hits <- vapply(sets, function(s) sum(genes %in% s), numeric(1))
  p <- phyper(hits - 1, lengths(sets), length(universe) - lengths(sets), length(genes), lower.tail = FALSE)
  out <- data.frame(gene_set = names(sets), set_size = lengths(sets), in_list = hits,
                    expected = round(length(genes) * lengths(sets) / length(universe), 2),
                    p = p, FDR = p.adjust(p, "BH"), row.names = NULL)
  out[order(out$p), ]
}

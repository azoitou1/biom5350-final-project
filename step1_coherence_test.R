# =============================================================================
# step1_coherence_test.R
# =============================================================================
#
# QUESTION
#   Do the core de novo pyrimidine synthesis genes (CAD, DHODH, UMPS) have
#   dependency profiles that are more similar to each other than you would
#   expect for any three genes picked at random?
#
# IDEA
#   Each gene has a "dependency profile": its CRISPR knockout effect (Chronos
#   score) in every DepMap cell line. If three genes work in the same pathway,
#   cell lines that need one should also need the others, so their profiles
#   should be correlated. We measure that correlation, then compare it with
#   thousands of random 3-gene sets to see whether it is unusually high.
#
# PIPELINE
#   1. Load Chronos gene effects (CRISPRGeneEffect.csv) and cell-line
#      annotations (Model.csv)
#   2. Clean: drop cell lines/genes with many missing values, fill the rest,
#      drop genes whose scores barely vary (core genes are always kept)
#   3. Remove lineage effects (subtract each lineage's average, gene by gene)
#   4. Remove the top k principal components (k = 0, 3, 5, 10), i.e. the broad
#      genome-wide trends such as mitochondrial dependence and screen quality
#   5. Observed statistic: mean pairwise Pearson r among the core genes
#   6. Null distribution: n_perm random gene sets of the same size, each random
#      gene drawn from the same variance bin as the core gene it replaces
#   7. Empirical p-value = (# random sets with mean r >= observed + 1) / (n_perm + 1)
#
# USAGE
#   Rscript step1_coherence_test.R --effect CRISPRGeneEffect.csv --model Model.csv
#   Rscript step1_coherence_test.R --effect ... --model ... --genes CAD DHODH UMPS CTPS1
#   Options: --k 0 3 5 10  --n-perm 10000  --sd-min 0.1  --n-bins 20
#            --seed 1  --no-lineage  --out step1_results
#
# OUTPUT (in the --out folder)
#   coherence_summary.csv      one row per k: observed mean r, null mean,
#                              null 95th/99th percentiles, empirical p-value
#   core_pairwise_r.csv        the correlation of each core gene pair, per k
#   null_distributions.csv     all random-set values (one column per k), for
#                              plotting a histogram with the observed value
#   pc_variance_explained.csv  share of variance explained by each removed PC
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Load the shared helper functions
# -----------------------------------------------------------------------------
# common.R holds the functions used by all three steps (loading, cleaning,
# lineage and PC correction), so every step processes the data identically.
# These two lines find the folder this script is in and load common.R from it,
# so the script works no matter which folder you run it from.
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "common.R"))


# -----------------------------------------------------------------------------
# 1. Read the command-line options
# -----------------------------------------------------------------------------
# Each entry is an option with its default value. Anything given on the
# command line (e.g. --n-perm 5000) replaces the default.
#   effect, model : paths to the two DepMap files (required)
#   genes         : the gene set to test (default: the three core genes)
#   k             : how many top principal components to remove; the test is
#                   repeated for each value so you can see how much the result
#                   depends on this correction
#   n_perm        : number of random gene sets in the null distribution
#   sd_min        : genes with a standard deviation below this are dropped
#   n_bins        : number of variance bins used to match random genes
#   seed          : random seed, so the random sets are the same every run
#   no_lineage    : set this flag to skip the lineage correction
#   out           : output folder
opt <- parse_args(list(
  effect = "", model = "", genes = c("CAD", "DHODH", "UMPS"),
  k = c(0, 3, 5, 10), n_perm = 10000, sd_min = 0.1, n_bins = 20,
  seed = 1, no_lineage = FALSE, out = "step1_results"))
if (opt$effect == "" || opt$model == "") stop("--effect and --model are required")
set.seed(opt$seed)                                   # reproducible random draws
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
core <- opt$genes


# -----------------------------------------------------------------------------
# 2. Load, clean and correct the data (functions in common.R)
# -----------------------------------------------------------------------------
# prepare_data() does, in order:
#   - loads the gene-effect matrix (rows = cell lines, columns = genes)
#   - removes cell lines and genes with > 10% missing values, fills the rest
#     with each gene's mean, and drops low-variance genes
#   - subtracts each lineage's average from its cell lines (lineage correction)
#   - z-scores every gene (mean 0, SD 1), so correlations are simple averages
#     of products
#   - computes the top principal components once, so they can be removed for
#     each k without recomputing
# It returns a list `d` with:
#   d$X      the corrected, z-scored matrix (cell lines x genes)
#   d$svd    the principal components
#   d$raw_sd each gene's standard deviation BEFORE correction
#   d$genes  gene names (column order of d$X)
#   d$n      number of cell lines
d <- prepare_data(opt$effect, opt$model, core, sd_min = opt$sd_min,
                  lineage = !opt$no_lineage, k_max = max(opt$k))

# Column positions of the core genes in the matrix
core_idx <- match(core, d$genes)

# All pairs of core genes, as a 2-row matrix of positions within `core`.
# For 3 genes this gives the 3 pairs: (1,2), (1,3), (2,3)
pairs <- combn(seq_along(core), 2)


# -----------------------------------------------------------------------------
# 3. Build variance-matched pools for the random gene sets
# -----------------------------------------------------------------------------
# Genes whose scores vary a lot across cell lines tend to produce larger
# correlations than genes that barely vary. To make a fair comparison, each
# random gene must have a similar variability to the core gene it replaces.
#
# How: rank all genes by their raw standard deviation and split them into
# n_bins equal-sized bins (default 20, i.e. 5% of genes per bin). For each core
# gene, its "pool" is all other genes in the same bin. The core genes
# themselves are excluded from every pool.
# The bins use the raw SD (before correction) and are the same for every k.
bins <- cut(rank(d$raw_sd, ties.method = "first"),
            breaks = opt$n_bins, labels = FALSE)
pools <- lapply(core_idx, function(i) setdiff(which(bins == bins[i]), core_idx))


# -----------------------------------------------------------------------------
# 4. Draw the random gene sets
# -----------------------------------------------------------------------------
# Result: a matrix with n_perm rows and one column per core gene. Row p is one
# random gene set; column j holds a random gene drawn from core gene j's pool.
# All sets are drawn at once (faster than one at a time). If a row happens to
# contain the same gene twice, that row is redrawn until all genes differ.
draw_random_sets <- function(n_perm) {
  pick <- sapply(pools, function(p) p[sample.int(length(p), n_perm, replace = TRUE)])
  dup <- apply(pick, 1, anyDuplicated) > 0          # rows with a repeated gene
  while (any(dup)) {
    pick[dup, ] <- sapply(pools, function(p) p[sample.int(length(p), sum(dup), replace = TRUE)])
    dup <- apply(pick, 1, anyDuplicated) > 0
  }
  pick
}
# The same random sets are reused for every k, so differences between k values
# come from the correction, not from different random draws.
random_sets <- draw_random_sets(opt$n_perm)


# -----------------------------------------------------------------------------
# 5. Run the test for each number of removed principal components (k)
# -----------------------------------------------------------------------------
summary_rows <- list(); pair_rows <- list(); null_cols <- list()

for (k in opt$k) {
  message(sprintf("\nRemoving top %d PCs ...", k))

  # 5a. Remove the top k principal components (k = 0 removes none) and
  #     re-z-score each gene. Z has the same shape as d$X.
  Z <- remove_top_pcs(d$X, d$svd, k)

  # 5b. Observed correlations among the core genes.
  #     Because every column of Z is z-scored, the Pearson correlation between
  #     two genes is just the sum of their element-wise products divided by
  #     the number of cell lines.
  rs <- apply(pairs, 2, function(p) sum(Z[, core_idx[p[1]]] * Z[, core_idx[p[2]]]) / d$n)
  obs <- mean(rs)                                   # the test statistic

  # 5c. Null distribution: the same statistic for every random gene set.
  #     For each pair position (e.g. gene 1 vs gene 2), compute the correlation
  #     for all n_perm random sets in one step (colSums over all sets at once),
  #     then average the pair correlations within each set (rowMeans).
  null <- rowMeans(apply(pairs, 2, function(p)
    colSums(Z[, random_sets[, p[1]], drop = FALSE] *
            Z[, random_sets[, p[2]], drop = FALSE]) / d$n))

  # 5d. Empirical p-value: the fraction of random sets that are at least as
  #     correlated as the core genes. The +1 in numerator and denominator
  #     counts the observed set itself, so p is never exactly 0; its smallest
  #     possible value is 1 / (n_perm + 1).
  p_emp <- (sum(null >= obs) + 1) / (opt$n_perm + 1)

  # 5e. Print a summary to the screen
  message(sprintf("  observed mean r = %.3f | null mean = %.3f, 99th pct = %.3f | p = %.2g",
                  obs, mean(null), quantile(null, 0.99), p_emp))

  # 5f. Store each pair's correlation (and print it)
  for (j in seq_len(ncol(pairs))) {
    a <- core[pairs[1, j]]; b <- core[pairs[2, j]]
    message(sprintf("    %s-%s: r = %.3f", a, b, rs[j]))
    pair_rows[[length(pair_rows) + 1]] <-
      data.frame(k_pcs_removed = k, gene_a = a, gene_b = b, r = rs[j])
  }

  # 5g. Store the summary row and the full null distribution for this k
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    k_pcs_removed = k, observed_mean_r = obs, null_mean = mean(null),
    null_95th = unname(quantile(null, 0.95)), null_99th = unname(quantile(null, 0.99)),
    empirical_p = p_emp)
  null_cols[[paste0("k", k)]] <- null
}


# -----------------------------------------------------------------------------
# 6. Save the results
# -----------------------------------------------------------------------------
# do.call(rbind, ...) stacks the stored one-row tables into a single table.
write.csv(do.call(rbind, summary_rows), file.path(opt$out, "coherence_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, pair_rows), file.path(opt$out, "core_pairwise_r.csv"), row.names = FALSE)
write.csv(as.data.frame(null_cols), file.path(opt$out, "null_distributions.csv"), row.names = FALSE)

# Variance explained by each principal component (only if any were computed).
# Useful when interpreting what the removed components represent.
if (!is.null(d$svd))
  write.csv(data.frame(PC = seq_along(d$svd$var_explained),
                       variance_explained = d$svd$var_explained),
            file.path(opt$out, "pc_variance_explained.csv"), row.names = FALSE)

message("\nResults written to ", opt$out, "/")

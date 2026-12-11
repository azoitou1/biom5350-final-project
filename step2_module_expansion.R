# =============================================================================
# step2_module_expansion.R
# =============================================================================
#
# QUESTION
#   Which genes outside the annotated pathway share the dependency profile of
#   the core de novo pyrimidine module (CAD, DHODH, UMPS)?
#
# IDEA
#   Step 1 showed whether the three core genes behave as a unit. Here we
#   summarize that unit as one "module profile" (the average of the three core
#   profiles) and ask which of the ~18,000 other genes follow it most closely.
#   A gene is kept only if it correlates strongly with the module as a whole
#   AND is among the closest neighbours of at least two core genes separately,
#   so a gene linked to just one core gene is not mistaken for a module partner.
#   Genes already known to be in the pathway are labelled, and the rest are
#   the candidates.
#
# PIPELINE (repeated for each k = number of top principal components removed)
#   1. Module profile = mean of the core genes' corrected, z-scored profiles
#   2. Correlate every gene with the module profile (Pearson r); convert to
#      p-values and Benjamini-Hochberg false discovery rate (FDR)
#   3. Correlate every gene with each core gene separately; count how many core
#      genes have it among their top-N neighbours (recurrence)
#   4. Pass = FDR < fdr_max AND r >= r_min AND recurrence >= min_recur
# Then:
#   5. Label each gene: core / known pathway / expected positive control
#      (CoQ synthesis, complex III) / candidate
#   6. Flag poorly characterized genes (by name pattern, or from an optional
#      annotation file you supply)
#   7. Combine across k: candidates that pass at every corrected k (k > 0) are
#      the most robust
#
# USAGE
#   Rscript step2_module_expansion.R --effect CRISPRGeneEffect.csv --model Model.csv
#   Options: --genes CAD DHODH UMPS   --k 0 3 5 10   --primary-k 5
#            --r-min 0.3  --fdr-max 0.05  --top-n 20  --min-recur 2
#            --known known_genes.txt   (one symbol per line; replaces built-in list)
#            --controls controls.txt   (one symbol per line; replaces built-in list)
#            --annotation annot.csv    (columns: gene, n_go_terms  OR  gene, n_pubmed)
#            --poor-max 5              (genes with <= this many terms/papers = poorly characterized)
#            --no-lineage  --sd-min 0.1  --out step2_results
#
# OUTPUT (in the --out folder)
#   module_correlations_k<k>.csv  every gene's statistics for that k
#   top50_positive_k<k>.csv       50 genes most positively correlated with the module
#   top50_negative_k<k>.csv       50 genes most negatively correlated with the module
#   shortlist_across_k.csv        every gene passing at >= 1 k, with its r and
#                                 pass/fail at each k (the main result; used by step 3)
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Load the shared helper functions
# -----------------------------------------------------------------------------
# common.R holds the functions used by all three steps (loading, cleaning,
# lineage and PC correction), so every step processes the data identically.
# These lines find this script's folder and load common.R from it.
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "common.R"))


# -----------------------------------------------------------------------------
# 1. Read the command-line options
# -----------------------------------------------------------------------------
# Each entry is an option with its default; anything given on the command line
# replaces the default.
#   effect, model : paths to the two DepMap files (required)
#   genes         : the core module (default: CAD, DHODH, UMPS)
#   k             : numbers of top principal components to remove; the
#                   analysis is repeated for each value
#   primary_k     : the main setting, used to rank genes in the shortlist
#   r_min         : minimum correlation with the module profile
#   fdr_max       : maximum false discovery rate
#   top_n         : size of each core gene's neighbour list (top-N)
#   min_recur     : minimum number of core genes that must have the gene in
#                   their top-N list
#   known         : optional file of known pathway genes (replaces built-in list)
#   controls      : optional file of positive-control genes (replaces built-in list)
#   annotation    : optional table of annotation counts per gene
#   poor_max      : genes with <= this many annotations count as poorly characterized
#   sd_min, no_lineage, out : as in step 1
opt <- parse_args(list(
  effect = "", model = "", genes = c("CAD", "DHODH", "UMPS"),
  k = c(0, 3, 5, 10), primary_k = 5, r_min = 0.3, fdr_max = 0.05,
  top_n = 20, min_recur = 2, known = "", controls = "", annotation = "",
  poor_max = 5, sd_min = 0.1, no_lineage = FALSE, out = "step2_results"))
if (opt$effect == "" || opt$model == "") stop("--effect and --model are required")
# make sure the primary k is among the k values that are run
if (!opt$primary_k %in% opt$k) opt$k <- sort(unique(c(opt$k, opt$primary_k)))
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
core <- opt$genes


# -----------------------------------------------------------------------------
# 2. Reference gene lists
# -----------------------------------------------------------------------------
# known_default: genes already annotated to pyrimidine metabolism (downstream
#   nucleotide synthesis, salvage, related enzymes). They are labelled
#   "known_pathway" rather than "candidate", because finding them is expected.
# controls_default: genes we EXPECT to correlate with DHODH without being in the
#   pathway: DHODH passes electrons to ubiquinone (coenzyme Q), so CoQ
#   synthesis genes and respiratory complex III genes are positive controls.
#   Recovering them shows the method detects real dependency relationships.

known_default <- c("CAD", "DHODH", "UMPS", "CMPK1", "CMPK2", "CTPS1", "CTPS2",
                   "NME1", "NME2", "NME4", "NME6", "TYMS", "DTYMK",
                   "RRM1", "RRM2", "UCK1", "UCK2")
controls_default <- c("COQ2", "COQ3", "COQ4", "COQ5", "COQ6", "COQ7", "COQ8A",
                      "COQ8B", "COQ9")

# Read a gene list from a text file (one symbol per line, blank lines ignored),
# or return the built-in default if no file was given.
read_list <- function(path, default) {
  if (path == "") return(default)
  x <- trimws(readLines(path))
  x[nzchar(x)]
}
known <- union(read_list(opt$known, known_default), core)   # core genes count as known
controls <- read_list(opt$controls, controls_default)


# -----------------------------------------------------------------------------
# 3. Load, clean and correct the data (functions in common.R)
# -----------------------------------------------------------------------------
# Same processing as step 1: filtering, missing-value filling, lineage
# correction, z-scoring, and computing principal components once.
# d$X = corrected z-scored matrix (cell lines x genes), d$svd = principal
# components, d$genes = gene names, d$n = number of cell lines.
d <- prepare_data(opt$effect, opt$model, core, sd_min = opt$sd_min,
                  lineage = !opt$no_lineage, k_max = max(opt$k))
core_idx <- match(core, d$genes)   # column positions of the core genes
n <- d$n                           # number of cell lines


# -----------------------------------------------------------------------------
# 4. Module expansion for one corrected matrix Z
# -----------------------------------------------------------------------------
# Input: Z, the z-scored matrix after removing k principal components.
# Output: one row per gene with its correlation statistics and pass/fail.
expand_module <- function(Z) {

  # 4a. Module profile: average the core genes' profiles in each cell line,
  #     then standardize (mean 0, SD 1) so it can be correlated like a gene.
  mod <- rowMeans(Z[, core_idx, drop = FALSE])
  mod <- (mod - mean(mod)) / sqrt(mean((mod - mean(mod))^2))

  # 4b. Correlation of every gene with the module profile.
  #     With z-scored columns, Pearson r = (column . module) / n, and
  #     crossprod() computes this for all genes at once.
  r_mod <- as.vector(crossprod(Z, mod)) / n
  # keep r just inside (-1, 1) so the t-statistic below never divides by zero
  r_mod <- pmin(pmax(r_mod, -0.999999), 0.999999)

  # 4c. Significance: convert r to a t-statistic with n - 2 degrees of
  #     freedom, take the two-sided p-value, then correct for testing every
  #     gene with the Benjamini-Hochberg false discovery rate.
  t_stat <- r_mod * sqrt((n - 2) / (1 - r_mod^2))
  p <- 2 * pt(-abs(t_stat), df = n - 2)
  fdr <- p.adjust(p, method = "BH")

  # 4d. Correlation of every gene with EACH core gene separately
  #     (a genes x core-genes matrix). Core genes' own rows are set to NA so a
  #     core gene is never counted as another core gene's neighbour.
  R_core <- crossprod(Z, Z[, core_idx, drop = FALSE]) / n
  R_core[core_idx, ] <- NA

  # 4e. Recurrence: for each core gene, find its top_n most correlated genes,
  #     and count for every gene how many core genes' lists it appears in
  #     (0 to 3 for three core genes).
  recur <- integer(nrow(R_core))
  for (j in seq_along(core)) {
    top <- order(R_core[, j], decreasing = TRUE, na.last = NA)[seq_len(opt$top_n)]
    recur[top] <- recur[top] + 1L
  }

  # 4f. Collect the results in one table
  out <- data.frame(gene = d$genes, r_module = r_mod, p = p, fdr = fdr,
                    mean_r_core = rowMeans(R_core), n_topN = recur)
  for (j in seq_along(core)) out[[paste0("r_", core[j])]] <- R_core[, j]   # e.g. r_DHODH

  # 4g. Apply the three filters; a gene passes only if it meets all of them
  out$pass <- out$fdr < opt$fdr_max & out$r_module >= opt$r_min &
              out$n_topN >= opt$min_recur
  out
}


# -----------------------------------------------------------------------------
# 5. Label each gene and flag poorly characterized genes
# -----------------------------------------------------------------------------
# Category, checked in this order: core > known pathway > positive control >
# candidate (everything else).
category <- ifelse(d$genes %in% core, "core",
            ifelse(d$genes %in% known, "known_pathway",
            ifelse(d$genes %in% controls, "positive_control", "candidate")))

# Default flag for poorly characterized genes, based on naming conventions for
# genes named before their function was known: open reading frames (C1orf..),
# families with sequence similarity (FAM..), transmembrane proteins (TMEM..),
# KIAA clones, coiled-coil domains (CCDC..), LOC IDs, proline-rich (PRR..),
# zinc fingers (ZNF..). This is only a rough heuristic.
name_flag <- grepl("^C[0-9XY]+orf[0-9]+|^FAM[0-9]+|^TMEM[0-9]+|^KIAA[0-9]+|^CCDC[0-9]+|^LOC[0-9]+|^PRR[0-9]+|^ZNF[0-9]+",
                   d$genes)

# Better flag, if an annotation file is given: column 1 = gene symbol,
# column 2 = a count (e.g. number of GO terms or PubMed papers). Genes with a
# count <= poor_max are flagged. Genes missing from the file fall back to the
# name-based flag.
annot_value <- rep(NA_real_, length(d$genes))
if (opt$annotation != "") {
  a <- read.csv(opt$annotation, stringsAsFactors = FALSE)
  annot_value <- as.numeric(a[[2]][match(d$genes, a[[1]])])
}
poorly_characterized <- ifelse(!is.na(annot_value), annot_value <= opt$poor_max, name_flag)


# -----------------------------------------------------------------------------
# 6. Run the module expansion for each k and save per-k results
# -----------------------------------------------------------------------------
per_k <- list()
for (k in opt$k) {
  message(sprintf("\nModule expansion with top %d PCs removed ...", k))

  # 6a. Remove the top k principal components, then run the expansion
  Z <- remove_top_pcs(d$X, d$svd, k)
  res <- expand_module(Z)

  # 6b. Add the labels from section 5 and sort by correlation with the module
  res$category <- category
  res$poorly_characterized <- poorly_characterized
  res$annotation_value <- annot_value
  res <- res[order(-res$r_module), ]
  per_k[[as.character(k)]] <- res

  # 6c. Print a summary: how many genes passed, by category, and the top 10
  passed <- res[res$pass & res$category != "core", ]
  message(sprintf("  genes passing filters: %d (candidates %d, known pathway %d, positive controls %d)",
                  nrow(passed), sum(passed$category == "candidate"),
                  sum(passed$category == "known_pathway"),
                  sum(passed$category == "positive_control")))
  show <- head(passed, 10)
  if (nrow(show)) for (i in seq_len(nrow(show)))
    message(sprintf("    %-10s r = %.3f  FDR = %.1e  top-%d of %d core genes  [%s%s]",
                    show$gene[i], show$r_module[i], show$fdr[i], opt$top_n,
                    show$n_topN[i], show$category[i],
                    if (show$poorly_characterized[i]) ", poorly characterized" else ""))

  # 6d. Save the full table, plus the 50 most positively and 50 most
  #     negatively correlated genes (core genes excluded). Negative correlates
  #     can point to opposing pathways or compensating processes.
  write.csv(res, file.path(opt$out, sprintf("module_correlations_k%d.csv", k)), row.names = FALSE)
  write.csv(head(res[res$category != "core", ], 50)[, c("gene", "r_module", "fdr", "category")],
            file.path(opt$out, sprintf("top50_positive_k%d.csv", k)), row.names = FALSE)
  neg <- res[res$category != "core", ]
  neg <- head(neg[order(neg$r_module), ], 50)
  write.csv(neg[, c("gene", "r_module", "fdr", "category")],
            file.path(opt$out, sprintf("top50_negative_k%d.csv", k)), row.names = FALSE)
}


# -----------------------------------------------------------------------------
# 7. Robustness across k: build the shortlist
# -----------------------------------------------------------------------------
# One row per gene, with its correlation (r_k<k>) and pass/fail (pass_k<k>)
# side by side for every k.
all_genes <- d$genes
robust <- data.frame(gene = all_genes, category = category,
                     poorly_characterized = poorly_characterized)
for (k in names(per_k)) {
  r <- per_k[[k]][match(all_genes, per_k[[k]]$gene), ]   # align rows by gene
  robust[[paste0("r_k", k)]] <- r$r_module
  robust[[paste0("pass_k", k)]] <- r$pass
}

# n_k_pass: at how many k values the gene passed
pass_cols <- grep("^pass_k", names(robust))
robust$n_k_pass <- rowSums(robust[, pass_cols, drop = FALSE])

# pass_primary: whether it passed at the main setting (primary_k)
robust$pass_primary <- robust[[paste0("pass_k", opt$primary_k)]]

# pass_all_corrected: whether it passed at EVERY k > 0. k = 0 is the
# uncorrected baseline, which is expected to be noisy, so it is not required.
# This is the main robustness criterion (and step 3's default).
corrected_cols <- grep("^pass_k([1-9][0-9]*)$", names(robust))
robust$pass_all_corrected <- if (length(corrected_cols))
  rowSums(robust[, corrected_cols, drop = FALSE]) == length(corrected_cols) else robust$pass_primary

# Shortlist: every non-core gene that passed at least once, most robust first
# (passes at all corrected k, then number of k passed, then r at primary_k)
shortlist <- robust[robust$category != "core" & robust$n_k_pass > 0, ]
shortlist <- shortlist[order(-shortlist$pass_all_corrected, -shortlist$n_k_pass,
                             -shortlist[[paste0("r_k", opt$primary_k)]]), ]
write.csv(shortlist, file.path(opt$out, "shortlist_across_k.csv"), row.names = FALSE)


# -----------------------------------------------------------------------------
# 8. Print the final summary
# -----------------------------------------------------------------------------
cands <- shortlist[shortlist$category == "candidate", ]
message(sprintf("\nShortlist: %d genes pass at >= 1 k; %d are candidates (not known pathway or control)",
                nrow(shortlist), nrow(cands)))
message(sprintf("  candidates passing at every corrected k (k > 0): %d",
                sum(cands$pass_all_corrected)))
message(sprintf("  of those, poorly characterized: %d",
                sum(cands$pass_all_corrected & cands$poorly_characterized)))
top <- head(cands[cands$pass_all_corrected, ], 10)
if (nrow(top)) for (i in seq_len(nrow(top)))
  message(sprintf("    %-10s r(k=%d) = %.3f  passes at %d/%d k%s", top$gene[i], opt$primary_k,
                  top[[paste0("r_k", opt$primary_k)]][i], top$n_k_pass[i], length(per_k),
                  if (top$poorly_characterized[i]) "  [poorly characterized]" else ""))
message("\nResults written to ", opt$out, "/")

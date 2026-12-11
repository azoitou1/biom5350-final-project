# common.R - shared functions for the DepMap pyrimidine co-essentiality project.
# Sourced by step1_coherence_test.R and step2_module_expansion.R so both steps
# use identical loading, cleaning and confounder correction.

# ------------------------------------------------------------- arguments ---

# Minimal command-line parser (no extra packages needed).
# Flags given as --name value [value ...]; --flag alone sets TRUE.
parse_args <- function(defaults) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- defaults
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    key <- gsub("-", "_", key)
    if (!key %in% names(defaults)) stop("Unknown option: --", key)
    j <- i + 1
    vals <- character(0)
    while (j <= length(args) && !startsWith(args[j], "--")) {
      vals <- c(vals, args[j]); j <- j + 1
    }
    d <- defaults[[key]]
    out[[key]] <- if (length(vals) == 0) TRUE
                  else if (is.numeric(d)) as.numeric(vals)
                  else vals
    i <- j
  }
  out
}

# --------------------------------------------------------------- loading ---

# Cell lines x genes matrix. DepMap columns look like "CAD (790)": keep the symbol.
load_gene_effect <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    df <- data.table::fread(path, data.table = FALSE)
  } else {
    df <- read.csv(path, check.names = FALSE)
  }
  rownames(df) <- df[[1]]
  m <- as.matrix(df[, -1, drop = FALSE])
  colnames(m) <- sub(" \\(.*$", "", colnames(m))
  m[, !duplicated(colnames(m)), drop = FALSE]
}

# Lineage label per cell line; lineages with < min_lines lines become "Other".
load_lineage <- function(path, lines, min_lines = 10) {
  model <- read.csv(path, stringsAsFactors = FALSE)
  id_col <- if ("ModelID" %in% names(model)) "ModelID" else names(model)[1]
  lin <- model$OncotreeLineage[match(lines, model[[id_col]])]
  lin[is.na(lin) | lin == ""] <- "Unknown"
  counts <- table(lin)
  lin[lin %in% names(counts)[counts < min_lines]] <- "Other"
  setNames(lin, lines)
}

# -------------------------------------------------------------- cleaning ---

# `keep`: extra genes to retain regardless of missingness/variance (if present).
clean_matrix <- function(m, core, max_missing = 0.1, sd_min = 0.1, keep = character(0)) {
  keep <- union(core, intersect(keep, colnames(m)))
  missing <- setdiff(core, colnames(m))
  if (length(missing)) stop("Core genes not in gene-effect file: ",
                            paste(missing, collapse = ", "))

  # drop cell lines, then genes, with too many missing values
  m <- m[rowMeans(is.na(m)) <= max_missing, , drop = FALSE]
  ok <- colMeans(is.na(m)) <= max_missing | colnames(m) %in% keep
  m <- m[, ok, drop = FALSE]

  # impute remaining gaps with each gene's mean
  mu <- colMeans(m, na.rm = TRUE)
  idx <- which(is.na(m), arr.ind = TRUE)
  m[idx] <- mu[idx[, 2]]

  # drop low-variance genes, always keeping the core genes
  sds <- apply(m, 2, sd)
  for (g in core) if (sds[g] < sd_min)
    message(sprintf("  warning: %s has SD %.3f < %.2f (kept anyway)", g, sds[g], sd_min))
  m[, sds >= sd_min | colnames(m) %in% keep, drop = FALSE]
}

# ----------------------------------------------------------- confounders ---

# Subtract each lineage's mean from its lines (= regressing out lineage dummies).
remove_lineage <- function(m, lineage) {
  lineage <- lineage[rownames(m)]
  for (l in unique(lineage)) {
    rows <- which(lineage == l)
    m[rows, ] <- sweep(m[rows, , drop = FALSE], 2, colMeans(m[rows, , drop = FALSE]))
  }
  m
}

zscore <- function(m) {
  m <- sweep(m, 2, colMeans(m))
  s <- sqrt(colSums(m^2) / nrow(m))
  s[s == 0] <- 1
  sweep(m, 2, s, "/")
}

# SVD of the z-scored matrix, computed once and reused for every k.
# Uses irlba (fast, top components only) when installed.
compute_svd <- function(X, k_max) {
  if (k_max == 0) return(NULL)
  total_var <- sum(X^2)
  if (requireNamespace("irlba", quietly = TRUE)) {
    s <- irlba::irlba(X, nv = k_max)
  } else {
    s <- svd(X, nu = k_max, nv = k_max)
    s$d <- s$d[seq_len(k_max)]
  }
  s$var_explained <- s$d^2 / total_var
  s
}

# Remove the top k principal components; returns re-z-scored residuals.
remove_top_pcs <- function(X, s, k) {
  if (k == 0) return(zscore(X))
  ks <- seq_len(k)
  zscore(X - s$u[, ks, drop = FALSE] %*% (s$d[ks] * t(s$v[, ks, drop = FALSE])))
}

# Full preprocessing: load, clean, remove lineage, z-score, SVD.
# Returns everything both steps need.
prepare_data <- function(effect, model, core, sd_min = 0.1, lineage = TRUE,
                         k_max = 10, min_lineage_lines = 10, keep = character(0)) {
  message("Loading data ...")
  m <- load_gene_effect(effect)
  message(sprintf("  raw matrix: %d cell lines x %d genes", nrow(m), ncol(m)))
  m <- clean_matrix(m, core, sd_min = sd_min, keep = keep)
  message(sprintf("  after cleaning/filtering: %d lines x %d genes", nrow(m), ncol(m)))
  raw_sd <- apply(m, 2, sd)

  if (lineage) {
    lin <- load_lineage(model, rownames(m), min_lineage_lines)
    message(sprintf("  lineages used: %d (%d lines grouped as 'Other')",
                    length(unique(lin)), sum(lin == "Other")))
    m <- remove_lineage(m, lin)
  }
  X <- zscore(m)
  message("Computing principal components ...")
  s <- compute_svd(X, k_max)
  if (!is.null(s))
    message("  variance explained: ",
            paste(sprintf("PC%d %.1f%%", seq_along(s$var_explained),
                          100 * s$var_explained), collapse = ", "))
  list(X = X, svd = s, raw_sd = raw_sd, genes = colnames(X), n = nrow(X))
}

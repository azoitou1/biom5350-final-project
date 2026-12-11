# =============================================================================
# step3_heatmaps.R
# =============================================================================
#
# QUESTION
#   How are the pyrimidine pathway genes, their related gene groups, and the
#   step 2 candidates organized relative to each other? In particular, does
#   each candidate group with the core enzymes (CAD, DHODH, UMPS) or with
#   DHODH's mitochondrial electron-acceptor (CoQ) genes?
#
# IDEA
#   A heatmap shows every pairwise correlation at once. Ordering genes by
#   hierarchical clustering puts genes with similar dependency profiles next to
#   each other, so groups of co-dependent genes appear as red blocks, and the
#   tree (dendrogram) shows which groups join first. The clustering is a
#   descriptive tool for structure and placement; the evidence for each link
#   is the correlation itself (steps 1 and 2).
#
# WHAT IT DRAWS (for each k = number of top principal components removed)
#   Heatmap 1: core de novo pyrimidine genes + nucleotide, salvage and CoQ genes
#   Heatmap 2: the same genes + the top candidate genes from step 2
#   Correlations use the same cleaning and confounder correction as steps 1-2.
#   Genes are ordered by average-linkage hierarchical clustering on 1 - r.
#
# USAGE
#   Rscript step3_heatmaps.R --effect CRISPRGeneEffect.csv --model Model.csv \
#                            --step2 step2_results
#   Options: --k 5            (PCs removed; give several, e.g. --k 0 5, for one pair per k)
#            --n-candidates 10
#            --rank-k 5       (step 2 PC setting used to rank and select candidates)
#            --candidate-rule all_corrected   (pass at every corrected k; strictest, default)
#                             primary         (pass at --rank-k)
#                             any             (pass at any k in step 2)
#            --no-lineage  --sd-min 0.1  --out step3_results
#
# OUTPUT (in the --out folder, for each k)
#   heatmap1_pathway_k<k>.png/.pdf/.csv          pathway heatmap + its correlation matrix
#   heatmap2_with_candidates_k<k>.png/.pdf/.csv  pathway + candidates heatmap + matrix
#   pc_loading_check_k<k>.csv                    how strongly each plotted gene drives
#                                                each removed PC (see section 6)
#
# Requires the pheatmap package: install.packages("pheatmap")
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Load the shared helper functions and check for pheatmap
# -----------------------------------------------------------------------------
# common.R holds the loading, cleaning and correction functions shared by all
# steps. These lines find this script's folder and load common.R from it.
script_dir <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "common.R"))
if (!requireNamespace("pheatmap", quietly = TRUE))
  stop("Please install pheatmap: install.packages(\"pheatmap\")")


# -----------------------------------------------------------------------------
# 1. Read the command-line options
# -----------------------------------------------------------------------------
#   effect, model  : paths to the two DepMap files (required)
#   step2          : folder with step 2's output (needs shortlist_across_k.csv)
#   k              : number(s) of top principal components to remove; one pair
#                    of heatmaps is drawn per value
#   n_candidates   : maximum number of candidates added to heatmap 2
#   rank_k         : which step 2 setting to use when ranking candidates
#   candidate_rule : which step 2 result a candidate must meet (see USAGE)
#   sd_min, no_lineage, out : as in steps 1 and 2
opt <- parse_args(list(
  effect = "", model = "", step2 = "step2_results", k = 5,
  n_candidates = 10, rank_k = 5, candidate_rule = "all_corrected", sd_min = 0.1, no_lineage = FALSE, out = "step3_results"))
if (opt$effect == "" || opt$model == "") stop("--effect and --model are required")
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 2. Gene groups to plot
# -----------------------------------------------------------------------------
# Each group gets its own colour in the annotation bars beside the heatmap.
#   Core (de novo)          : the three enzymes that make UMP from scratch
#   Nucleotide              : convert UMP into the other pyrimidine nucleotides
#                             (CTP, dTTP) and deoxynucleotides
#   Salvage                 : recycle uridine/cytidine, an alternative to de novo
#   Electron acceptor (CoQ) : coenzyme Q synthesis; DHODH passes electrons to CoQ
#                             (there is no human COQ1; that step is PDSS1/PDSS2)
#   Candidate               : filled in from step 2 in section 3
groups <- list(
  "Core (de novo)"          = c("DHODH", "CAD", "UMPS"),
  "Nucleotide"              = c("CTPS1", "CTPS2", "CMPK1", "CMPK2", "NME1", "NME2",
                                "NME4", "NME6", "TYMS", "DTYMK", "RRM1", "RRM2"),
  "Salvage"                 = c("UCK1", "UCK2"),
  "Electron acceptor (CoQ)" = c("COQ2", "COQ3", "COQ4", "COQ5", "COQ6", "COQ7",
                                "COQ8A", "COQ8B", "COQ9"),
  "Candidate"               = character(0))
core <- groups[["Core (de novo)"]]

# One colour per group, always in this order, so a group keeps its colour in
# every figure. The colours were checked to stay distinguishable for common
# forms of colour blindness.
group_colours <- c("Core (de novo)"          = "#257de0",   # blue
                   "Nucleotide"              = "#f47230",   # orange
                   "Salvage"                 = "#00b894",   # green
                   "Electron acceptor (CoQ)" = "#f2a600",   # yellow
                   "Candidate"               = "#ee7fac")   # pink


# -----------------------------------------------------------------------------
# 3. Select the candidates from step 2
# -----------------------------------------------------------------------------
shortlist_path <- file.path(opt$step2, "shortlist_across_k.csv")
if (!file.exists(shortlist_path))
  stop("Step 2 output not found: ", shortlist_path,
       "\nRun step2_module_expansion.R first, or point --step2 to its output folder.")
sl <- read.csv(shortlist_path, stringsAsFactors = FALSE)

# 3a. Choose which step 2 correlation column to rank by. The shortlist has one
#     column per k (r_k0, r_k3, r_k5, ...); use the one closest to --rank-k.
primary_col <- grep("^r_k", names(sl), value = TRUE)
ks_avail <- as.numeric(sub("r_k", "", primary_col))
rank_col <- primary_col[which.min(abs(ks_avail - opt$rank_k))]

# 3b. Decide which genes count as passing, according to --candidate-rule:
#     all_corrected = passed the step 2 filters at every k > 0 (strictest)
#     primary       = passed at the --rank-k setting only
#     any           = passed at least once, at any k (most lenient)
rule_pass <- switch(opt$candidate_rule,
  all_corrected = sl$pass_all_corrected,
  primary = { pc <- paste0("pass_", sub("^r_", "", rank_col)); sl[[pc]] },
  any = sl$n_k_pass > 0,
  stop("--candidate-rule must be all_corrected, primary or any"))

# 3c. Keep only genes labelled "candidate" (not known pathway genes or
#     positive controls) that pass the rule, sort by correlation with the
#     module, and take the top n_candidates. Genes already in a plotted group
#     are removed so no gene appears twice.
cands <- sl[sl$category == "candidate" & rule_pass, ]
cands <- cands[order(-cands[[rank_col]]), ]
cands <- setdiff(head(cands$gene, opt$n_candidates), unlist(groups))
if (length(cands) == 0) {
  message("No candidate passed the step 2 filters under rule '", opt$candidate_rule,
          "'. Heatmap 2 will not be drawn. Try --candidate-rule any, or relax step 2 filters.")
} else {
  message(sprintf("Top %d candidates from step 2 (rule '%s', ranked by %s): %s",
                  length(cands), opt$candidate_rule, rank_col, paste(cands, collapse = ", ")))
}
groups[["Candidate"]] <- cands


# -----------------------------------------------------------------------------
# 4. Load, clean and correct the data (functions in common.R)
# -----------------------------------------------------------------------------
# Same processing as steps 1-2. The difference: `keep = all_genes` makes sure
# every gene we want to plot stays in the matrix even if its scores vary little
# (low-variance genes would otherwise be filtered out).
all_genes <- unique(unlist(groups))
d <- prepare_data(opt$effect, opt$model, core, sd_min = opt$sd_min,
                  lineage = !opt$no_lineage, k_max = max(opt$k), keep = all_genes)

# Report genes that are not in the DepMap file at all (e.g. not screened),
# and drop them from the groups so they are not plotted.
absent <- setdiff(all_genes, d$genes)
if (length(absent))
  message("  not in the gene-effect data (left out): ", paste(absent, collapse = ", "))
groups <- lapply(groups, intersect, d$genes)


# -----------------------------------------------------------------------------
# 5. Function that computes one correlation matrix and draws its heatmap
# -----------------------------------------------------------------------------
# Inputs: Z (corrected z-scored matrix), the genes to plot, k, the title, and
# the output file name without extension. Writes .csv, .png and .pdf.
draw_heatmap <- function(Z, genes, k, title, file_stem) {

  # 5a. Gene-by-gene Pearson correlation matrix. With z-scored columns,
  #     crossprod(Z) / n gives all pairwise correlations at once.
  idx <- match(genes, d$genes)
  R <- crossprod(Z[, idx, drop = FALSE]) / d$n
  dimnames(R) <- list(genes, genes)
  write.csv(round(R, 4), paste0(file_stem, ".csv"))   # exact values for the write-up

  # 5b. Hierarchical clustering. Distance = 1 - r, so strongly positively
  #     correlated genes are close (distance near 0) and negatively correlated
  #     genes are far apart (up to 2). Average linkage: the distance between
  #     two groups is the mean distance over all gene pairs between them.
  hc <- hclust(as.dist(1 - R), method = "average")

  # 5c. Annotation bars: look up each gene's group, keep only the groups that
  #     are actually present, and match them to their colours.
  group_of <- setNames(rep(names(groups), lengths(groups)), unlist(groups))[genes]
  used <- names(group_colours)[names(group_colours) %in% group_of]
  ann <- data.frame(Group = factor(group_of, levels = used), row.names = genes)
  ann_colours <- list(Group = group_colours[used])

  # 5d. Colour scale: blue (negative) - light grey (0) - red (positive),
  #     symmetric around 0. The limit is the largest off-diagonal |r|, rounded
  #     up to the next 0.1 (at least 0.2). The diagonal (each gene with itself,
  #     r = 1) is blanked (NA, drawn white) so it does not stretch the scale.
  Rplot <- R; diag(Rplot) <- NA
  lim <- max(0.2, ceiling(max(abs(Rplot), na.rm = TRUE) * 10) / 10)
  breaks <- seq(-lim, lim, length.out = 101)
  pal <- colorRampPalette(c("#1b64be", "#efefef", "#d63a3b"))(100)

  # 5e. Draw and save as PNG (for viewing) and PDF (for the write-up).
  #     The figure size grows with the number of genes so labels stay readable.
  #     cluster_rows/cluster_cols = hc uses our own clustering (from 5b) rather
  #     than pheatmap's default, so the method is exactly as described.
  size <- 2.2 + 0.22 * length(genes)
  for (dev in c("png", "pdf")) {
    f <- paste0(file_stem, ".", dev)
    pheatmap::pheatmap(
      Rplot, cluster_rows = hc, cluster_cols = hc,
      color = pal, breaks = breaks, na_col = "#ffffff",
      annotation_row = ann, annotation_col = ann,
      annotation_colors = ann_colours, annotation_names_row = FALSE,
      annotation_names_col = FALSE, border_color = "#ffffff",
      treeheight_row = 40, treeheight_col = 40,
      fontsize = 9, fontsize_row = 8, fontsize_col = 8,
      main = title, legend_breaks = round(seq(-lim, lim, length.out = 5), 2),
      filename = f, width = size + 2.6, height = size, silent = TRUE)
  }
  message("  wrote ", file_stem, ".png / .pdf / .csv")
  invisible(R)
}


# -----------------------------------------------------------------------------
# 6. Function that checks whether pathway genes drive a removed PC
# -----------------------------------------------------------------------------
# Principal-component removal is meant to subtract broad genome-wide trends.
# But if a removed component is itself driven by the pathway genes, removing
# it subtracts part of the pathway signal, which can weaken or even reverse
# real correlations (e.g. turn positive core-vs-nucleotide correlations
# negative). This function measures, for each removed PC, how strongly each
# plotted gene contributes to it (its loading), as a percentile among all
# genes (1 = the largest contribution). Genes in the top 1% trigger a warning;
# in that case compare with the uncorrected heatmap (--k 0).
check_pc_loadings <- function(genes, k) {
  if (k == 0) return(invisible(NULL))                 # nothing removed
  idx <- match(genes, d$genes)
  pct <- apply(abs(d$svd$v[, seq_len(k), drop = FALSE]), 2,
               function(v) rank(v) / length(v))       # 1 = largest |loading|
  tab <- data.frame(gene = genes, round(pct[idx, , drop = FALSE], 4))
  names(tab)[-1] <- paste0("PC", seq_len(k), "_loading_percentile")
  write.csv(tab, file.path(opt$out, sprintf("pc_loading_check_k%d.csv", k)), row.names = FALSE)
  for (j in seq_len(k)) {
    hits <- genes[pct[idx, j] >= 0.99]
    if (length(hits))
      message(sprintf("  WARNING: PC%d is driven partly by pathway genes (top 1%% of loadings): %s",
                      j, paste(hits, collapse = ", ")),
              "\n           Removing it may erase or reverse real pathway correlations; compare with --k 0.")
  }
}


# -----------------------------------------------------------------------------
# 7. Draw both heatmaps for each k
# -----------------------------------------------------------------------------
# ext_genes = all pathway groups (core, nucleotide, salvage, CoQ), no candidates
ext_genes <- unlist(groups[names(groups) != "Candidate"], use.names = FALSE)

for (k in opt$k) {
  message(sprintf("\nHeatmaps with lineage and top %d PCs removed ...", k))

  # 7a. Remove the top k principal components (k = 0 removes none)
  Z <- remove_top_pcs(d$X, d$svd, k)

  # 7b. Warn if the removed components are driven by the genes we plot
  check_pc_loadings(unique(c(ext_genes, groups[["Candidate"]])), k)

  # 7c. Subtitle text stating which corrections were applied
  corr_note <- if (opt$no_lineage) sprintf("top %d PCs removed", k)
               else sprintf("lineage + top %d PCs removed", k)

  # 7d. Heatmap 1: pathway genes only
  draw_heatmap(Z, ext_genes, k,
    sprintf("Pyrimidine synthesis: dependency correlation (Pearson r)\n%s, %d cell lines",
            corr_note, d$n),
    file.path(opt$out, sprintf("heatmap1_pathway_k%d", k)))

  # 7e. Heatmap 2: pathway genes + candidates (skipped if there are none)
  if (length(groups[["Candidate"]]))
    draw_heatmap(Z, c(ext_genes, groups[["Candidate"]]), k,
      sprintf("Pathway genes + top step 2 candidates (Pearson r)\n%s, %d cell lines",
              corr_note, d$n),
      file.path(opt$out, sprintf("heatmap2_with_candidates_k%d", k)))
}
message("\nResults written to ", opt$out, "/")

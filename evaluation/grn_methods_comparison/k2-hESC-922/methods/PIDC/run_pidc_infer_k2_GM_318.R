#!/usr/bin/env Rscript
# Standalone PIDC inference for k2-GM-318 (embedded from hmutpw/PIDC source).

suppressPackageStartupMessages({
  library(purrr)
  library(pbapply)
})

.discretizeGene <- function(x, method = c("uniform_width", "uniform_frequency")) {
  method <- match.arg(method)
  if (method == "uniform_width") {
    numBins <- floor(sqrt(length(x)))
    r <- range(x)
    b <- seq(from = r[1], to = r[2], length.out = (numBins + 1))
    X <- cut(x, breaks = b, include.lowest = TRUE)
  } else {
    numBins <- floor(sqrt(length(x)))
    nrepl <- floor(length(x) / numBins)
    nplus <- sample(seq_len(numBins), length(x) - nrepl * numBins)
    nrep <- rep(nrepl, numBins)
    nrep[nplus] <- nrepl + 1
    X <- x[order(x)] <- rep(seq.int(numBins), nrep)
  }
  X
}

.freqTable <- function(x, y, method = c("ML", "Jeffreys", "Laplace", "SG", "minimax")) {
  method <- match.arg(method)
  if (is.list(x) || is.list(y)) {
    x <- unlist(x)
    y <- unlist(y)
  }
  tab <- table(x, y)
  if (method == "ML") {
    probs <- tab / sum(tab)
  } else if (method == "Jeffreys") {
    probs <- (tab + 0.5) / sum(tab + 0.5)
  } else if (method == "Laplace") {
    probs <- (tab + 1) / sum(tab + 1)
  } else if (method == "SG") {
    probs <- (tab + length(tab)) / sum(tab + length(tab))
  } else {
    probs <- (tab + sqrt(sum(tab)) / length(tab)) / sum(tab + sqrt(sum(tab)) / length(tab))
  }
  probs
}

.H <- function(freqs, unit = c("log", "log2", "log10")) {
  unit <- match.arg(unit)
  H <- -sum(ifelse(freqs > 0, freqs * log(freqs), 0))
  if (unit == "log2") H <- H / log(2)
  if (unit == "log10") H <- H / log(10)
  H
}

.MI <- function(freqs, p_i, p_z, unit = c("log", "log2", "log10")) {
  if (length(dim(freqs)) != 2) stop("The dims of freqs must be 2!")
  unit <- match.arg(unit)
  .H(p_i, unit = unit) + .H(p_z, unit = unit) - .H(freqs, unit = unit)
}

.specific.information <- function(p_iz, p_i, p_z, unit = c("log", "log2", "log10")) {
  unit <- match.arg(unit)
  p_i_z <- t(t(p_iz) / p_z)
  p_z_i <- t(p_iz / p_i)
  tmp <- t((log(1 / p_z)) - (log(1 / p_z_i))) * p_i_z
  if (unit == "log2") tmp <- t((log(1 / p_z, 2)) - (log(1 / p_z_i, 2))) * p_i_z
  if (unit == "log10") tmp <- t((log(1 / p_z, 10)) - (log(1 / p_z_i, 10))) * p_i_z
  colSums(tmp, na.rm = TRUE)
}

.puc_per_target <- function(I_XiZ, Ispec_XiZ, p_Z) {
  gene_names <- names(Ispec_XiZ)
  Ispec_XiZ_bins <- lapply(transpose(Ispec_XiZ), unlist)
  Ispec_XiZ_bins_pos <- which(sapply(Ispec_XiZ_bins, sum) > 0)
  p_Z_bins <- lapply(transpose(p_Z), unlist)
  p_Z_bins_pos <- which(sapply(p_Z_bins, sum) > 0)
  overlap_bins_pos <- union(Ispec_XiZ_bins_pos, p_Z_bins_pos)
  Ispec_XiZ_bins_filter <- Ispec_XiZ_bins[overlap_bins_pos]
  p_Z_bins_filter <- p_Z_bins[overlap_bins_pos]
  per_bin_redundancy <- map2(
    Ispec_XiZ_bins_filter, p_Z_bins_filter,
    function(x, y) {
      x_sort <- sort(x)
      n_gene <- length(x_sort)
      x_cumsum <- cumsum(x_sort)
      x_over_num <- n_gene - order(x_sort) - 1
      names(x_over_num) <- names(x_sort)
      x_over_sum <- x_sort * x_over_num
      x_value <- x_cumsum + x_over_sum
      y_value <- y[names(x_value)]
      out <- x_value * y_value
      out[names(x)]
    }
  )
  per_gene_redundancy <- sapply(transpose(per_bin_redundancy), function(x) sum(unlist(x)))
  per_gene_puc <- length(gene_names) - 1 - per_gene_redundancy / unlist(I_XiZ)[names(per_gene_redundancy)]
  per_gene_puc
}

.getPUC <- function(target, discret_list, regulators = names(discret_list)) {
  Z <- discret_list[target]
  Xi <- discret_list[regulators]
  p_XiZ <- map2(Xi, Z, .freqTable)
  p_Xi <- map(p_XiZ, rowSums)
  p_Z <- map(p_XiZ, colSums)
  I_XiZ <- pmap(list(freqs = p_XiZ, p_i = p_Xi, p_z = p_Z), .MI)
  Ispec_XiZ <- pmap(list(p_iz = p_XiZ, p_i = p_Xi, p_z = p_Z), .specific.information)
  .puc_per_target(I_XiZ = I_XiZ, Ispec_XiZ = Ispec_XiZ, p_Z = p_Z)
}

.FUxy <- function(Uxy_mat) {
  mat <- as.matrix(Uxy_mat)
  if (identical(rownames(mat), colnames(mat))) {
    mat <- mat + t(mat)
  } else if (nrow(mat) != ncol(mat)) {
    overlap_genes <- intersect(rownames(mat), colnames(mat))
    if (length(overlap_genes) > 0) {
      mat[overlap_genes, overlap_genes] <- (mat[overlap_genes, overlap_genes] + t(mat[overlap_genes, overlap_genes])) * 0.5
    }
  } else {
    stop("The row names and column names of mat is not identical!")
  }
  F_x <- t(apply(mat, 1, function(x) stats::ecdf(x)(x)))
  colnames(F_x) <- colnames(mat)
  F_y <- apply(mat, 2, function(x) stats::ecdf(x)(x))
  rownames(F_y) <- rownames(mat)
  (F_x + F_y) * 0.5
}

PIDC <- function(expMat, regulators = NULL, targets = NULL, logScale = FALSE, ncores = 1, diag = c("auto", "zero", "one"), verbose = TRUE) {
  diag <- match.arg(diag)
  expMat <- as.matrix(expMat)
  if (logScale) expMat <- log2(expMat + 1)
  if (is.null(regulators)) regulators <- rownames(expMat)
  if (is.null(targets)) targets <- rownames(expMat)

  if (verbose) message("[1] Discretizing expression matrix...")
  exp_list <- as.list(as.data.frame(t(expMat), check.names = FALSE))
  discret_list <- pblapply(exp_list, .discretizeGene)
  regulators <- intersect(regulators, names(discret_list))
  targets <- intersect(targets, names(discret_list))

  if (verbose) message("[2] Calculating PUC matrix (", length(regulators), " regulators x ", length(targets), " targets)...")
  cl <- parallel::makeCluster(max(1, ncores), type = "PSOCK")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, { library(purrr); library(dplyr); library(pbapply) })
  parallel::clusterExport(
    cl,
    varlist = c(".getPUC", ".freqTable", ".puc_per_target", ".specific.information", ".MI", ".H"),
    envir = environment()
  )
  PUC_list <- pblapply(targets, .getPUC, regulators = regulators, discret_list = discret_list, cl = cl)
  names(PUC_list) <- targets
  PUC_mat <- do.call(cbind, PUC_list)

  if (verbose) message("[3] Summarizing Uxy...")
  out_res <- .FUxy(PUC_mat)
  if (diag == "auto") {
    return(out_res)
  } else if (diag == "zero") {
    diag(out_res) <- 0
  } else {
    diag(out_res) <- 1
  }
  out_res
}

here <- if (length(grep("--file=", commandArgs(trailingOnly = FALSE))) > 0) {
  dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
} else {
  getwd()
}

expr_file <- file.path(here, "expr-k2-rectime.csv")
out_file <- file.path(here, "inferred_network-k2-GM-318.txt")

input_expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)
exp_mat <- as.matrix(input_expr)
rownames(exp_mat) <- trimws(rownames(exp_mat))

cat(sprintf("Running PIDC on %d genes x %d cells...\n", nrow(exp_mat), ncol(exp_mat)))
pidc_res <- PIDC(exp_mat, logScale = FALSE, ncores = 1, diag = "zero", verbose = TRUE)
pidc_res <- as.matrix(pidc_res)
storage.mode(pidc_res) <- "double"
diag(pidc_res) <- 0

genes <- rownames(pidc_res)
con <- file(out_file, open = "wt")
edge_count <- 0L
for (i in seq_along(genes)) {
  for (j in seq_along(genes)) {
    if (i == j) next
    w <- pidc_res[i, j]
    if (is.na(w) || w == 0) next
    writeLines(sprintf("%s\t%s\t%s", genes[i], genes[j], format(w, scientific = FALSE, trim = TRUE)), con)
    edge_count <- edge_count + 1L
  }
}
close(con)
cat(sprintf("Saved %s (%d edges)\n", out_file, edge_count))

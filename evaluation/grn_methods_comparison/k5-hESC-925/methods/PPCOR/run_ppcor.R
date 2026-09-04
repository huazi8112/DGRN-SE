#!/usr/bin/env Rscript
# Reproduce the legacy PPCOR adjacency matrix from wavelet-smoothed Rec_time.
#
# Usage:
#   Rscript run_ppcor.R <ExpressionData.csv> <output.xlsx> [reference.xlsx]
#
# Input : CSV with genes in rows (first column = gene names) and
#         cells / pseudotime points in columns, i.e. the file written by
#         generate_ppcor_matrix('ExportExpressionCsv', ...).
# Output: For .xlsx, an absolute Pearson partial-correlation matrix with no
#         headers and a zero diagonal. For other extensions, a tab-separated
#         edge list is written for compatibility with generate_ppcor_matrix.m.
#
# The legacy workbook used ppcor's default method ("pearson"), not BEELINE's
# current Spearman setting. Because Rec_time is rank deficient, ppcor falls
# back to MASS::ginv; using a different pseudoinverse implementation does not
# reproduce the legacy values.

library(ppcor)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript run_ppcor.R <ExpressionData.csv> <output.xlsx> [reference.xlsx]")
}
inFile <- args[1]
outFile <- args[2]
referenceFile <- if (length(args) >= 3) args[3] else ""

inputExpr <- read.table(inFile, sep = ",", header = TRUE, row.names = 1)
geneNames <- rownames(inputExpr)

pcorResults <- pcor(x = t(as.matrix(inputExpr)), method = "pearson")
adjacency <- abs(pcorResults$estimate)
diag(adjacency) <- 0

if (grepl("\\.xlsx$", outFile, ignore.case = TRUE)) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required to write .xlsx output")
  }
  openxlsx::write.xlsx(
    adjacency,
    outFile,
    colNames = FALSE,
    rowNames = FALSE,
    overwrite = TRUE
  )
  cat(sprintf("Wrote %d x %d adjacency matrix to %s\n",
              nrow(adjacency), ncol(adjacency), outFile))
} else {
  DF <- data.frame(
    Gene1  = geneNames[c(row(pcorResults$estimate))],
    Gene2  = geneNames[c(col(pcorResults$estimate))],
    corVal = c(pcorResults$estimate),
    pValue = c(pcorResults$p.value)
  )
  outDF <- DF[order(DF$corVal, decreasing = TRUE), ]

  write.table(outDF, outFile, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("Wrote %d edges to %s\n", nrow(outDF), outFile))
}

if (nzchar(referenceFile)) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("Package 'openxlsx' is required to read the reference workbook")
  }
  reference <- as.matrix(openxlsx::read.xlsx(referenceFile, colNames = FALSE))
  if (!identical(dim(reference), dim(adjacency))) {
    stop(sprintf(
      "Reference dimensions are %d x %d; expected %d x %d",
      nrow(reference), ncol(reference), nrow(adjacency), ncol(adjacency)
    ))
  }

  offDiagonal <- row(adjacency) != col(adjacency)
  difference <- abs(adjacency[offDiagonal] - reference[offDiagonal])
  cat(sprintf("Reference: %s\n", referenceFile))
  cat(sprintf("Max absolute difference: %.12g\n", max(difference)))
  cat(sprintf("Mean absolute difference: %.12g\n", mean(difference)))
  cat(sprintf("Pearson correlation: %.12g\n",
              cor(adjacency[offDiagonal], reference[offDiagonal])))
}

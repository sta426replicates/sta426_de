# Shared input/output handling for the DE entrypoints.
#
# Every entrypoint receives raw counts and writes:
#   de_results.tsv  gene, logFC, pvalue, padj  (all input genes, input order;
#                   genes a method did not test have NA pvalue/padj)
#   de_info.json    method, package, versions, runtime, gene and sample counts
#
# logFC is log2(case / control). padj is Benjamini-Hochberg over the tested genes.

suppressPackageStartupMessages({
  library(optparse)
  library(jsonlite)
})

parse_de_args <- function(method) {
  opt <- parse_args(OptionParser(option_list = list(
    make_option("--sub.counts", dest = "counts", type = "character"),
    make_option("--sub.coldata", dest = "coldata", type = "character"),
    make_option("--output_dir", type = "character"),
    make_option("--output", type = "character", action = "append",
                help = "ID=PATH, one per stage output (omnibenchmark api >= 0.8.0)"),
    make_option("--name", type = "character", default = method)
  )))
  for (a in c("counts", "coldata", "output_dir")) {
    if (is.null(opt[[a]])) stop("Missing required argument: ", a)
  }
  dir.create(opt$output_dir, recursive = TRUE, showWarnings = FALSE)
  opt
}

# Path for output `id`: the one given as --output id=path (api >= 0.8.0), else
# `file` in --output_dir. `--output` must stay declared: optparse would otherwise
# read it as an abbreviation of --output_dir.
output_path <- function(opt, id, file) {
  hit <- opt$output[startsWith(as.character(opt$output), paste0(id, "="))]
  if (length(hit) > 1) stop("--output given more than once for ", id)
  path <- if (length(hit)) substring(hit, nchar(id) + 2) else file.path(opt$output_dir, file)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

read_de_inputs <- function(opt) {
  tab <- read.delim(gzfile(opt$counts), check.names = FALSE)
  stopifnot(identical(colnames(tab)[1], "gene"))
  counts <- as.matrix(tab[, -1, drop = FALSE])
  rownames(counts) <- tab$gene
  storage.mode(counts) <- "integer"

  coldata <- read.delim(opt$coldata, colClasses = c(sample = "character", condition = "character"))
  coldata <- coldata[match(colnames(counts), coldata$sample), , drop = FALSE]
  if (anyNA(coldata$sample)) stop("Count columns and coldata samples do not match")
  if (!all(coldata$condition %in% c("control", "case"))) stop("Unexpected condition labels")
  coldata$condition <- factor(coldata$condition, levels = c("control", "case"))
  rownames(coldata) <- coldata$sample
  if (any(table(coldata$condition) < 1)) stop("Each condition needs at least one sample")

  list(counts = counts, coldata = coldata,
       design = model.matrix(~ condition, data = coldata))
}

# res: data.frame with columns gene, logFC, pvalue, padj (any subset of genes)
write_de_outputs <- function(opt, inputs, res, method, packages, runtime, notes = NULL) {
  out <- data.frame(gene = rownames(inputs$counts))
  res <- res[match(out$gene, res$gene), , drop = FALSE]
  out$logFC <- res$logFC
  out$pvalue <- res$pvalue
  out$padj <- res$padj
  write.table(out, output_path(opt, "de.results", "de_results.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

  versions <- lapply(setNames(packages, packages), function(p) as.character(packageVersion(p)))
  info <- list(
    method = method,
    module = opt$name,
    packages = versions,
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    runtime_seconds = round(unname(runtime[["elapsed"]]), 3),
    n_genes = nrow(out),
    n_tested = sum(!is.na(out$pvalue)),
    n_samples = as.list(table(inputs$coldata$condition)),
    notes = notes
  )
  write_json(info, output_path(opt, "de.info", "de_info.json"),
             auto_unbox = TRUE, pretty = TRUE, null = "null")
  message(sprintf("%s: %d/%d genes tested, %d with padj < 0.05", method,
                  info$n_tested, info$n_genes, sum(out$padj < 0.05, na.rm = TRUE)))
}

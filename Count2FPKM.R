#!/usr/bin/env Rscript

# Install required packages (run once):
# install.packages("optparse")
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install(c("biomaRt", "IRanges"))

suppressPackageStartupMessages({
  library(optparse)
})

# 1) Define command-line arguments with optparse
option_list <- list(
  make_option(
    c("-i", "--input"),
    type = "character",
    default = NULL,
    help = "Path to input count matrix text/TSV file (genes in rows, samples in columns)",
    metavar = "FILE"
  ),
  make_option(
    c("-g", "--gene_id"),
    type = "character",
    default = NULL,
    help = "Gene ID type in first column: 'ensembl' or 'symbol'",
    metavar = "TYPE"
  ),
  make_option(
    c("-o", "--output_prefix"),
    type = "character",
    default = NULL,
    help = paste(
      "Output prefix or directory.",
      "File prefix (e.g. ./results/mycount) -> ./results/mycount.FPKM.tsv;",
      "directory (existing path or trailing slash, e.g. ./results/) -> ./results/FPKM.tsv"
    ),
    metavar = "PREFIX_OR_DIR"
  )
)

opt_parser <- OptionParser(
  usage = "Rscript %prog -i <count_matrix> -g <ensembl|symbol> -o <output_prefix_or_dir>",
  option_list = option_list
)
opt <- parse_args(opt_parser)

# 2) Validate arguments
if (is.null(opt$input) || is.null(opt$gene_id) || is.null(opt$output_prefix)) {
  print_help(opt_parser)
  stop("All three arguments (--input, --gene_id, --output_prefix) are required.", call. = FALSE)
}

if (!file.exists(opt$input)) {
  stop(sprintf("Input file not found: %s", opt$input), call. = FALSE)
}

prefix <- trimws(opt$output_prefix)
if (prefix == "") {
  stop("--output_prefix cannot be empty.", call. = FALSE)
}

gene_id_type <- tolower(trimws(opt$gene_id))
if (gene_id_type %in% c("ensembl", "ensembl_gene_id", "ensg")) {
  gene_id_type <- "ensembl"
} else if (gene_id_type %in% c("symbol", "gene_symbol", "hgnc", "hgnc_symbol")) {
  gene_id_type <- "symbol"
} else {
  stop(sprintf("Invalid --gene_id '%s'. Use 'ensembl' or 'symbol'.", opt$gene_id), call. = FALSE)
}

message("Loading required packages...")
suppressPackageStartupMessages({
  library(biomaRt)
  library(IRanges)
})

# Resolve output file path: directory-only vs. directory + file prefix
if (grepl("[/\\\\]$", prefix) || dir.exists(prefix)) {
  out_dir <- prefix
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(out_dir)) {
    stop(sprintf("Failed to create output directory: %s", out_dir), call. = FALSE)
  }
  clean_dir <- sub("[/\\\\]+$", "", out_dir)
  output_file <- if (clean_dir == "") "/FPKM.tsv" else file.path(clean_dir, "FPKM.tsv")
} else {
  out_dir <- dirname(prefix)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(out_dir)) {
    stop(sprintf("Failed to create output directory: %s", out_dir), call. = FALSE)
  }
  output_file <- paste0(prefix, ".FPKM.tsv")
}

# 3) Read count matrix (first column = gene ID, remaining columns = samples)
counts_raw <- read.delim(opt$input, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE , 
                         row.names = NULL)
if (ncol(counts_raw) < 2) {
  stop("Input count matrix must have at least 2 columns (gene ID + at least 1 sample).", call. = FALSE)
}

gene_ids_raw <- trimws(as.character(counts_raw[[1]]))
counts_mat <- as.matrix(counts_raw[, -1, drop = FALSE])
storage.mode(counts_mat) <- "numeric"

# Clean and filter rows based on gene ID type
if (gene_id_type == "ensembl") {
  # Strip version suffix (e.g. ENSG00000290825.2 -> ENSG00000290825)
  clean_ids <- sub("\\..*$", "", gene_ids_raw)
  keep <- !is.na(clean_ids) & grepl("^ENSG", clean_ids)
  if (!any(keep)) {
    stop("No Ensembl IDs starting with 'ENSG' found. Check --gene_id.", call. = FALSE)
  }
} else {
  clean_ids <- gene_ids_raw
  # Drop empty entries and STAR summary rows (e.g. N_unmapped)
  keep <- !is.na(clean_ids) & clean_ids != "" & !grepl("^N_", clean_ids)
  if (!any(keep)) {
    stop("No valid gene symbols found. Check --gene_id.", call. = FALSE)
  }
}

counts_kept <- counts_mat[keep, , drop = FALSE]
if (anyNA(counts_kept) || any(counts_kept < 0)) {
  stop("Count matrix contains NA, non-numeric, or negative values in gene rows.", call. = FALSE)
}

# Sum counts for duplicate gene IDs (e.g. after stripping Ensembl version suffixes)
counts_clean <- rowsum(counts_kept, group = clean_ids[keep], reorder = FALSE)
query_ids <- rownames(counts_clean)
message(sprintf("Loaded %d unique genes across %d samples (%s).", nrow(counts_clean), ncol(counts_clean), gene_id_type))

# 4) Connect to Ensembl BioMart
# If the main server times out, add mirror = "useast" or mirror = "asia"
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Build mapping table: input_id -> ensembl_gene_id
# Query symbols separately because hgnc_symbol and exon coordinates sit on different BioMart pages
if (gene_id_type == "ensembl") {
  id_map <- data.frame(
    input_id = query_ids,
    ensembl_gene_id = query_ids,
    stringsAsFactors = FALSE
  )
} else {
  sym_chunks <- split(query_ids, ceiling(seq_along(query_ids) / 5000))
  map_list <- lapply(seq_along(sym_chunks), function(i) {
    message(sprintf("Mapping gene symbols to Ensembl IDs: chunk %d/%d", i, length(sym_chunks)))
    getBM(
      attributes = c("hgnc_symbol", "ensembl_gene_id", "chromosome_name"),
      filters    = "hgnc_symbol",
      values     = sym_chunks[[i]],
      mart       = ensembl
    )
  })
  map_list <- Filter(function(df) !is.null(df) && nrow(df) > 0, map_list)
  if (length(map_list) == 0) {
    stop("No gene symbols could be mapped in Ensembl BioMart.", call. = FALSE)
  }
  map_df <- unique(do.call(rbind, map_list))
  
  # Restrict to canonical chromosomes to avoid alternate scaffolds/patches duplicating genes
  canonical_chr <- c(as.character(1:22), "X", "Y", "MT")
  map_df_canon <- map_df[map_df$chromosome_name %in% canonical_chr, , drop = FALSE]
  if (nrow(map_df_canon) > 0) {
    map_df <- map_df_canon
  }
  
  id_map <- data.frame(
    input_id = map_df$hgnc_symbol,
    ensembl_gene_id = map_df$ensembl_gene_id,
    stringsAsFactors = FALSE
  )
}

# 5) Fetch exon coordinates in chunks of 5000 genes to avoid timeouts
ens_ids <- unique(id_map$ensembl_gene_id)
chunks <- split(ens_ids, ceiling(seq_along(ens_ids) / 5000))
exon_list <- lapply(seq_along(chunks), function(i) {
  message(sprintf("Fetching exon coordinates: chunk %d/%d", i, length(chunks)))
  getBM(
    attributes = c("ensembl_gene_id", "exon_chrom_start", "exon_chrom_end"),
    filters    = "ensembl_gene_id",
    values     = chunks[[i]],
    mart       = ensembl
  )
})
exon_list <- Filter(function(df) !is.null(df) && nrow(df) > 0, exon_list)
if (length(exon_list) == 0) {
  stop("No exon coordinates returned from Ensembl BioMart.", call. = FALSE)
}

exons_df <- unique(do.call(rbind, exon_list))
exons_df <- exons_df[!is.na(exons_df$exon_chrom_start) & !is.na(exons_df$exon_chrom_end), , drop = FALSE]

# 6) Compute union exonic length (in bp) per Ensembl gene
starts <- pmin(exons_df$exon_chrom_start, exons_df$exon_chrom_end)
ends   <- pmax(exons_df$exon_chrom_start, exons_df$exon_chrom_end)

ir_by_gene <- split(IRanges(start = starts, end = ends), exons_df$ensembl_gene_id)
ensembl_lengths <- sum(width(reduce(ir_by_gene)))

# Map exonic lengths back to input IDs (keep longest if a symbol maps to multiple Ensembl IDs)
id_map$gene_length_bp <- as.numeric(ensembl_lengths[id_map$ensembl_gene_id])
id_map <- id_map[!is.na(id_map$gene_length_bp) & id_map$gene_length_bp > 0, , drop = FALSE]
if (nrow(id_map) == 0) {
  stop("Could not retrieve valid exon lengths from BioMart.", call. = FALSE)
}

n_dups <- sum(duplicated(id_map$input_id))
if (n_dups > 0) {
  message(sprintf("Resolved %d duplicate gene ID mappings by keeping the longest canonical exonic length.", n_dups))
}

len_df <- aggregate(gene_length_bp ~ input_id, data = id_map, FUN = max)
gene_lengths_bp <- setNames(len_df$gene_length_bp, len_df$input_id)

# 7) Align common genes and compute linear (non-log) FPKM
common_genes <- intersect(rownames(counts_clean), names(gene_lengths_bp))
message(sprintf("Matched genes: %d out of %d", length(common_genes), nrow(counts_clean)))
if (length(common_genes) == 0) {
  stop("No overlapping genes between count matrix and BioMart lengths.", call. = FALSE)
}

counts_aligned  <- counts_clean[common_genes, , drop = FALSE]
lengths_aligned <- gene_lengths_bp[common_genes]

lib_sizes <- colSums(counts_aligned)
if (any(lib_sizes <= 0)) {
  stop("One or more samples have total counts <= 0 after matching genes.", call. = FALSE)
}

fpkm_mat <- sweep(counts_aligned / lengths_aligned, 2, lib_sizes, "/") * 1e9
message(sprintf("FPKM range: %.4f to %.4f", min(fpkm_mat), max(fpkm_mat)))

# 8) Write FPKM matrix to TSV
output_df <- data.frame(
  gene_id = rownames(fpkm_mat),
  fpkm_mat,
  check.names = FALSE
)
write.table(
  output_df,
  file      = output_file,
  sep       = "\t",
  quote     = FALSE,
  row.names = FALSE
)

message(sprintf("Saved output to: %s", output_file))
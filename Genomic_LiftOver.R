
args <- commandArgs(T)

input_tsv <- args[1]    
chain_file <- args[2]
output_tsv <- args[3]

if(length(args) != 3){
  if(length(args) != 2){
    stop("The following inputs are requiered:
             A file contains at least three columns: chr,start,end
             An unzipped chain file
             The output file prefix (optional)") 
  }
}

message("loading requiered packages...")
suppressPackageStartupMessages({
  library(rtracklayer)
  library(GenomicRanges)
  library(data.table)
})

parse_offset <- function(coord_vec) {
  
  base_num <- as.numeric(gsub("[+-].*$", "", coord_vec))
  
  has_modifier <- grepl("[+-]", coord_vec)
  modifier_str <- rep("0", length(coord_vec))
  modifier_str[has_modifier] <- gsub("^.*([+-]\\d+)$", "\\1", coord_vec[has_modifier])
  modifier <- as.numeric(modifier_str)
  
  return(base_num + modifier)
}


if(output_tsv ==""){
  output_tsv <- "./"
}

dir.create(dirname(output_tsv) , recursive = T)

message("Reading input data...")
df_old <- fread(input_tsv,stringsAsFactors = FALSE,data.table = TRUE)

chain <- import.chain(chain_file)

if(!all(c("chr","start","end") %in% colnames(df_old))){
  stop("The input files must contain the following three columns (NOT case sensitive):
       \n      chr: chromosome\n      start: start position\n      end: end position")
}

colnames(df_old)[tolower(colnames(df_old)) == "chr"] <- "chr_old"
colnames(df_old)[tolower(colnames(df_old)) == "start"] <- "start_old"
colnames(df_old)[tolower(colnames(df_old)) == "end"] <- "end_old"

df_old$chr_old <- as.character(df_old$chr_old)
df_old$start_old <- parse_offset(df_old$start_old)
df_old$end_old <- parse_offset(df_old$end_old)

df_old <- df_old[complete.cases(df_old)]

df_old$chr_old <- ifelse(
  grepl("^chr", df_old$chr_old), 
  df_old$chr_old, 
  paste0("chr", df_old$chr_old)
)
df_old$chr_old <- gsub("chrMT", "chrM", df_old$chr_old)


gr_old <- GRanges(
  seqnames = df_old$chr_old,
  ranges = IRanges(start = df_old$start_old, end = df_old$end_old)
)

message("Running lifover...")
lifted_over <- liftOver(gr_old, chain)

mapping_counts <- elementNROWS(lifted_over)

df_old_expanded <- df_old[rep(seq_len(nrow(df_old)), mapping_counts), , drop = FALSE]

gr_new <- unlist(lifted_over)

df_new <- data.table(
  chr_new = as.character(seqnames(gr_new)),
  start_new = start(gr_new),
  end_new = end(gr_new),
  stringsAsFactors = FALSE
)

other_cols <- setdiff(colnames(df_old_expanded), c("chr_old", "start_old", "end_old"))

final_df <- cbind.data.frame(
  df_old_expanded[, c("chr_old", "start_old", "end_old")], 
  df_new, 
  df_old_expanded[, ..other_cols]
)

message("Writing the results...")
write.table(final_df, file = paste0(output_tsv,".LiftOver.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)


#!/usr/bin/env Rscript

## Script to convert sintaxer classification results into a per-OTU taxonomy table

## Check time
start_time <- Sys.time()

cat("Parsing input options and arguments:\n")

suppressPackageStartupMessages(require(optparse))

## Parse arguments
option_list <- list(
  make_option("--raw",      action = "store", default = NA, type = "character", help = "sintaxer output (TSV)"),
  make_option("--info",     action = "store", default = NA, type = "character", help = "Metadata of the sintaxer index (output of `sintaxer inspect`)"),
  make_option("--lulu",     action = "store", default = NA, type = "character", help = "LULU-curated OTU table (optional)"),
  make_option("--out",      action = "store", default = "OTU_taxonomy.txt.gz", type = "character", help = "Output table (all OTUs)"),
  make_option("--lulu-out", action = "store", default = "OTU_taxonomy_LULU.txt.gz", type = "character", help = "Output table (LULU-curated OTUs)"),
  make_option(c("-t", "--threads"), action = "store", default = 1L, type = "integer", help = "Number of CPU threads, default 1")
)
opt <- parse_args(OptionParser(option_list = option_list))

## Function to convert text "NA"s to NA
to_na <- function(x){
  if(x %in% c("NA", "null", "Null")){ x <- NA }
  return(x)
}

## Replaces "null"s from Nextflow with NA
opt <- lapply(X = opt, FUN = to_na)

## Validation of the required arguments
if(is.na(opt$raw)){
  cat("Input file is not specified: sintaxer output.\n", file = stderr())
  stop()
}
if(!file.exists(opt$raw)){
  cat("sintaxer output not found: ", opt$raw, "\n", file = stderr(), sep = "")
  stop()
}

## Assign variables
RAW        <- opt$raw
INFO       <- opt$info
LULU       <- opt$lulu
OUT        <- opt$out
LULU_OUT   <- opt$`lulu-out`
CPUTHREADS <- as.numeric(opt$threads)

## Log assigned variables
cat(paste("sintaxer output: ",               RAW,        "\n", sep = ""))
cat(paste("sintaxer index metadata: ",       INFO,       "\n", sep = ""))
cat(paste("LULU-curated OTU table: ",        LULU,       "\n", sep = ""))
cat(paste("Output table: ",                  OUT,        "\n", sep = ""))
cat(paste("Output table (LULU): ",           LULU_OUT,   "\n", sep = ""))
cat(paste("Number of CPU threads to use: ",  CPUTHREADS, "\n", sep = ""))

cat("\n")


############################################## Data for debugging

# RAW        <- "sintaxer.tsv"
# INFO       <- "index_info.txt"
# LULU       <- "OTU_table_LULU.txt.gz"
# OUT        <- "OTU_taxonomy.txt.gz"
# LULU_OUT   <- "OTU_taxonomy_LULU.txt.gz"
# CPUTHREADS <- 1


############################################## Load packages and helpers

cat("Loading R packages:\n")

load_pckg <- function(pkg = "data.table"){
  suppressPackageStartupMessages(library(package = pkg, character.only = TRUE))
  cat(paste(pkg, packageVersion(pkg), "\n"))
}

load_pckg("data.table")

cat("\n")

setDTthreads(threads = CPUTHREADS)

## Rank codes used by sintaxer (in the order from the highest to the lowest rank) and column names
RANKS <- c(
  d = "Domain", k = "Kingdom", p = "Phylum", c = "Class",
  o = "Order",  f = "Family",  g = "Genus",  s = "Species")

## Column name for a rank code (unknown codes get a generic name)
rank_name <- function(x){
  res <- unname(RANKS[x])
  res[ is.na(res) ] <- paste0("Rank_", x[ is.na(res) ])
  res
}

## Split comma-separated `r:Name` items into a long table (row index, rank code, rest of the item)
split_items <- function(x){
  items <- strsplit(x, ",", fixed = TRUE)
  res <- data.table(
    idx  = rep(seq_along(items), lengths(items)),
    item = as.character(unlist(items, use.names = FALSE)))
  res <- res[ nzchar(item) ]
  res[ , rank := sub("^([^:]*):.*$", "\\1", item) ]
  res[ , rest := sub("^[^:]*:", "", item) ]
  res
}

## Write a gzip-compressed table
## (fwrite leaves a header-only gzip file incomplete, so it is written with a connection)
write_table <- function(x, file){
  if(nrow(x) > 0){
    fwrite(x = x, file = file, sep = "\t", na = "", quote = FALSE, compress = "gzip")
  } else {
    con <- gzfile(file, open = "wt")
    writeLines(paste(names(x), collapse = "\t"), con)
    close(con)
  }
}


############################################## Ranks of the reference database

## Ranks with annotated references (`annotated=d:0,k:1786570,p:1769226,...`)
db_ranks <- character(0)
if(!is.na(INFO) && file.exists(INFO)){
  info <- readLines(INFO, warn = FALSE)
  ann  <- grep("^annotated=", info, value = TRUE)
  if(length(ann) > 0){
    ann <- strsplit(sub("^annotated=", "", ann[1]), ",", fixed = TRUE)[[1]]
    ann <- data.table(
      rank = sub(":.*$", "", ann),
      num  = suppressWarnings(as.numeric(sub("^.*:", "", ann))))
    db_ranks <- ann[ !is.na(num) & num > 0 ]$rank
  }
}

if(length(db_ranks) > 0){
  cat("Ranks annotated in the reference database: ", paste(rank_name(db_ranks), collapse = ", "), "\n", sep = "")
} else {
  cat("WARNING: ranks of the reference database are unknown (no `annotated=` line in the index metadata), using the ranks found in the predictions\n")
}


############################################## Load sintaxer output

cat("\n..Loading sintaxer output\n")

if(file.size(RAW) > 0){
  raw <- fread(
    file = RAW, sep = "\t", header = FALSE, quote = "",
    colClasses = "character", fill = TRUE, na.strings = NULL)
} else {
  cat("sintaxer output is empty\n")
  raw <- data.table(V1 = character(0))
}

## Unclassified rows (`label\t\t\t`) should still have 4 columns, but pad just in case
if(ncol(raw) > 4){
  cat("WARNING: sintaxer output has more than 4 columns, extra columns are ignored\n")
  raw <- raw[ , 1:4 ]
}
for(j in seq_len(4 - ncol(raw))){
  raw[ , paste0("pad", j) := "" ]
}
setnames(raw, c("OTU", "Prediction", "Strand", "Passed"))
for(j in names(raw)){
  set(raw, i = which(is.na(raw[[j]])), j = j, value = "")
}

cat("Number of sequences: ", nrow(raw), "\n", sep = "")

if(anyDuplicated(raw$OTU)){
  cat("WARNING: ", sum(duplicated(raw$OTU)), " duplicated sequence ID(s) in the sintaxer output\n", sep = "")
}


############################################## Parse predictions

cat("\n..Parsing predictions\n")

## Full prediction: `r:Name(conf)`; the confidence is the last `(number)` group
pred <- split_items(raw$Prediction)
conf_re <- "^(.*)\\(([0-9.eE+-]+)\\)$"
pred[ , ok := grepl(conf_re, rest) ]
if(any(!pred$ok)){
  cat("WARNING: ", sum(!pred$ok), " prediction item(s) without a confidence value, e.g. `",
    pred[ ok == FALSE ]$item[1], "`\n", sep = "")
}
pred[ , name := ifelse(ok, sub(conf_re, "\\1", rest), rest) ]
pred[ , conf := suppressWarnings(as.numeric(ifelse(ok, sub(conf_re, "\\2", rest), NA))) ]

## Ranks that passed the cutoff: `r:Name`
passed <- split_items(raw$Passed)
setnames(passed, "rest", "name")

## A rank should occur once per sequence
if(anyDuplicated(pred, by = c("idx", "rank")) || anyDuplicated(passed, by = c("idx", "rank"))){
  cat("WARNING: some ranks occur more than once per sequence, the first occurrence is used\n")
  pred   <- unique(pred,   by = c("idx", "rank"))
  passed <- unique(passed, by = c("idx", "rank"))
}

## Names that passed the cutoff should match the predicted ones
chk <- merge(
  x = passed[ , .(idx, rank, name_passed = name) ],
  y = pred[ , .(idx, rank, name) ],
  by = c("idx", "rank"), all.x = TRUE)
nmis <- chk[ is.na(name) | name != name_passed, .N ]
if(nmis > 0){
  cat("WARNING: ", nmis, " assigned name(s) do not match the full prediction\n", sep = "")
}

## Rank columns: ranks of the database, plus any other rank found in the predictions
found <- unique(c(pred$rank, passed$rank))
extra <- setdiff(found, db_ranks)
if(length(db_ranks) > 0 && length(extra) > 0){
  cat("WARNING: rank(s) not annotated in the reference database found in the predictions: ",
    paste(extra, collapse = ", "), "\n", sep = "")
}
ranks <- c(db_ranks, extra)
ranks <- ranks[ order(match(ranks, names(RANKS), nomatch = length(RANKS) + 1)) ]
rcols <- rank_name(ranks)

cat("Rank columns: ", paste(rcols, collapse = ", "), "\n", sep = "")


############################################## Assemble the table

cat("\n..Preparing the taxonomy table\n")

res <- raw[ , .(OTU) ]

## Names (ranks that passed the cutoff)
for(i in seq_along(ranks)){
  res[ , (rcols[i]) := "" ]
  sel <- passed[ rank == ranks[i] ]
  if(nrow(sel) > 0){
    set(res, i = sel$idx, j = rcols[i], value = sel$name)
  }
}

## Confidences (best taxon at the rank, also below the cutoff)
for(i in seq_along(ranks)){
  cc <- paste0(rcols[i], "_conf")
  res[ , (cc) := NA_real_ ]
  sel <- pred[ rank == ranks[i] ]
  if(nrow(sel) > 0){
    set(res, i = sel$idx, j = cc, value = sel$conf)
  }
}

res[ , Prediction := raw$Prediction ]
res[ , Strand     := raw$Strand ]


############################################## Summary

cat("\n..Summary\n")

nseq <- nrow(res)
pct  <- function(x){ if(nseq > 0){ round(x / nseq * 100, 1) } else { 0 } }

cat("Sequences: ", nseq, "\n", sep = "")
cat("Not classified: ", sum(!nzchar(res$Prediction)), "\n", sep = "")
cat("No rank passed the cutoff: ", sum(!nzchar(raw$Passed)), "\n", sep = "")
cat("Assigned at each rank (confidence >= cutoff):\n")
for(rc in rcols){
  n <- sum(nzchar(res[[rc]]))
  cat("  ", formatC(rc, width = -8), " ", n, " (", pct(n), "%)\n", sep = "")
}

## Non-target categories of the database (top-level names starting with `_`, e.g. `_Bacteria`, `_Unispike1`)
top <- intersect(c("Domain", "Kingdom"), rcols)
if(length(top) > 0){
  ndec <- sum(Reduce(`|`, lapply(top, function(rc){ startsWith(res[[rc]], "_") })))
  cat("Assigned to non-target (decoy) categories: ", ndec, "\n", sep = "")
}


############################################## Export

cat("\n..Exporting the taxonomy table\n")

write_table(res, OUT)

## Subset for LULU-curated OTUs
if(!is.na(LULU) && file.exists(LULU)){

  cat("..Subsetting LULU-curated OTUs\n")

  lulu_ids <- character(0)
  if(file.size(LULU) > 0){
    lulu <- fread(file = LULU, sep = "\t", select = 1L, colClasses = "character", na.strings = NULL)
    lulu_ids <- lulu[[1]]
  }
  cat("Number of LULU-curated OTUs: ", length(lulu_ids), "\n", sep = "")

  nmiss <- sum(!lulu_ids %chin% res$OTU)
  if(nmiss > 0){
    cat("WARNING: ", nmiss, " LULU-curated OTU(s) are not present in the sintaxer output\n", sep = "")
  }

  write_table(res[ OTU %chin% lulu_ids ], LULU_OUT)
}


cat("\nAll done.\n")


##################### Session info

## Check time
end_time <- Sys.time()

tmm <- as.numeric(difftime(end_time, start_time, units = "min"))
cat("\nElapsed time: ", tmm, " minutes\n")

cat("\n")
cat("Session info:\n")
sessionInfo()
cat("\n")

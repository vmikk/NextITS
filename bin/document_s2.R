#!/usr/bin/env Rscript

## Script to document the Step-2 workflow of the NextITS pipeline.

## Usage:
##   Rscript document_s2.R <software_versions.yml> <params.csv_or_tsv> [output_path]



## Function to load packages
load_pckg <- function(pkg = "data.table"){
  suppressPackageStartupMessages( library(package = pkg, character.only = TRUE) )
  cat(paste(pkg, packageVersion(pkg), "\n"))
}

load_pckg("glue")
load_pckg("data.table")
load_pckg("yaml")

## Parse arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  cat("Usage: document_s2.R <software_versions.yml> <params_table.csv/tsv> [output_path]\n")
  stop()
}

versions_path <- args[[1]]
params_path   <- args[[2]]
output_path   <- ifelse(length(args) >= 3, args[[3]], "README_Step2_Methods.txt")


## Validation
if(is.null(versions_path) || versions_path == ""){
  stop("Versions YAML not specified")
}
if(is.null(params_path) || params_path == ""){
  stop("Params table not specified")
}

if(!file.exists(versions_path)){
  stop(glue("Versions YAML not found: {versions_path}"))
}
if(!file.exists(params_path)){
  stop(glue("Params table not found: {params_path}"))
}


##################################
################################## Data for debugging
##################################

# versions_path <- "software_versions.yml"
# params_path   <- "pipeline_params.tsv"
# output_path   <- "README_Step2_Methods.txt"

##################################
################################## References
##################################

## Citation registry
citation_db <- list(
  nextits   = "Mikryukov V, Anslan S, Tedersoo L (2025) NextITS - A pipeline for metabarcoding fungi and other eukaryotes with full-length ITS sequenced with PacBio. DOI:10.5281/zenodo.15074882",
  nextflow  = "Di Tommaso P, et al. (2017) Nextflow enables reproducible computational workflows. Nat Biotechnol 35, 316-319, DOI:10.1038/nbt.3820",
  vsearch   = "Rognes T, Flouri T, Nichols B, Quince C, Mahé F (2016) VSEARCH: a versatile open source tool for metagenomics. PeerJ 4:e2584. DOI:10.7717/peerj.2584",
  dada2     = "Callahan BJ, et al. (2016) DADA2: High-resolution sample inference from Illumina amplicon data. Nat Methods 13:581-583. DOI:10.1038/nmeth.3869",
  unoise    = "Edgar RC (2016) UNOISE2: improved error-correction for Illumina 16S and ITS amplicon sequencing. bioRxiv 081257. DOI:10.1101/081257",
  swarm     = "Mahé F, Czech L, Stamatakis A, Quince C, de Vargas C, Dunthorn M, Rognes T. (2021) Swarm v3: towards tera-scale amplicon clustering. Bioinformatics 38(1), 267-269. DOI:10.1093/bioinformatics/btab493",
  lulu      = "Frøslev TG, et al. (2017) Algorithm for post-clustering curation of DNA amplicon data yields reliable biodiversity estimates. Nat Commun 8:1188. DOI:10.1038/s41467-017-01312-x",
  mumu      = "Mahé F (2025) MUMU: C++ implementation of LULU, a R package for post-clustering curation of metabarcoding data. URL: https://github.com/frederic-mahe/mumu",
  ucs       = "Mikryukov V (2025) ucs - USEARCH cluster file parser. URL: https://github.com/vmikk/ucs",
  duckdb    = "Raasveldt M, Mühleisen H (2019) DuckDB: an Embeddable Analytical Database. SIGMOD '19: Proceedings of the 2019 International Conference on Management of Data, 1981-1984. DOI:10.1145/3299869.332021",
  R         = "R Core Team (2025) R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing, Vienna, Austria. URL: https://www.R-project.org/",
  arrow     = "Richardson N, Cook I, Crane N, Dunnington D, François R, Keane J, Moldovan-Grünfeld D, Ooms J, Wujciak-Jens J, and Apache Arrow (2025) arrow: Integration to Apache Arrow. URL: https://github.com/apache/arrow/",
  biostrings= "Pagès H, Aboyoun P, Gentleman R, DebRoy S (2025) Biostrings: Efficient manipulation of biological strings. DOI:10.18129/B9.bioc.Biostrings",
  datatable = "Barrett T, Dowle M, Srinivasan A, Gorecki J, Chirico M, Hocking T, Schwendinger B, Krylov I (2025) data.table: Extension of data.frame. URL: <https://r-datatable.com>",
  optimotu  = "Furneaux B, Anslan S, Somervuo P, Hultman J, Abrego N, Roslin T, Ovaskainen O (2025) OptimOTU: Taxonomically aware OTU clustering with optimized thresholds and a bioinformatics workflow for metabarcoding data. arXiv:2502.10350. DOI:10.48550/arXiv.2502.10350",
  sintaxer  = "Mikryukov V (2026) sintaxer: deterministic SINTAX-style taxonomy classifier. URL: https://github.com/vmikk/sintaxer",
  sintax    = "Edgar RC (2016) SINTAX: a simple non-Bayesian taxonomy classifier for 16S and ITS sequences. bioRxiv 074161. DOI:10.1101/074161"
)


##################################
################################## Helpers
##################################

## Get version number
getv <- function(v, process, tool){
  # v       = list (from YAML file)
  # process = process name
  # tool    = tool name

  if(is.null(v[[process]]) || is.null(v[[process]][[tool]])){ return("") }
  as.character( v[[process]][[tool]] )
}
# E.g., getv(versions, "dereplication", "vsearch")


## Get parameter
getp <- function(p, pname, default = NA){
  # p       =  table with parameters (two columns: name and value)
  # pname   = parameter name
  # default = default value if parameter is not found

  # Parameters not set in Nextflow are dumped as "null"

  pp <- p[ name == pname ]$value
  if(length(pp) == 0 || is.na(pp[1]) || pp[1] %in% c("null", "")){ return(default) }
  return(pp[1])
}
# E.g., getp(params, "otu_id", 0.98)


## Remove NAs and empty strings (to curate the citations)
trim_na <- function(x){
  x[ !is.na(x) & nzchar(x) ]
}

##################################
################################## Body builders
##################################

emit_nextits <- function(v) {
  nextits_v <- if(!is.null(v$NextITS$version)){ as.character(v$NextITS$version) } else { "" }
  glue("Bioinformatic processing was performed using the \\
    NextITS pipeline v.{nextits_v} (Mikryukov et al., 2025).")
}

emit_nextflow <- function(v) {
  nextflow_v <- if(!is.null(v$Nextflow$version)){ as.character(v$Nextflow$version) } else { "" }
  glue("Workflow management was performed using \\
    Nextflow v.{nextflow_v} (Di Tommaso et al., 2017).")
}

emit_aggregation <- function(p, v) {
  glue("Sequences from all sequencing runs were aggregated and \\
    de novo chimeric sequences with chimera score >= {getp(p,'max_ChimeraScore',0.6)} were removed.")
}

emit_dereplication <- function(p, v) {
  minlen <- getp(p, "ampliconlen_min", NA)
  maxlen <- getp(p, "ampliconlen_max", NA)
  
  length_filter <- ""
  if(!is.na(minlen) && !is.na(maxlen)){
    length_filter <- glue(" Sequences shorter than {minlen} nt or longer than {maxlen} nt were excluded.")
  } else if(!is.na(minlen)){
    length_filter <- glue(" Sequences shorter than {minlen} nt were excluded.")
  } else if(!is.na(maxlen)){
    length_filter <- glue(" Sequences longer than {maxlen} nt were excluded.")
  }
  
  glue("Global sequence dereplication was performed using \\
    VSEARCH v.{getv(v,'dereplication','vsearch')} (Rognes et al., 2016).\\
    {length_filter}")
}

emit_preclustering <- function(p, v) {
  preclustering_method <- getp(p, "preclustering", "none")
  
  res <- switch(preclustering_method,
    
    "none" = "", # No pre-clustering or denoising was performed
    
    "homopolymer" = glue(
        "Global homopolymer correction was performed using an algorithm implemented in NextITS \\
        with support of VSEARCH v.{getv(v,'homopolymer','vsearch')} (Rognes et al., 2016)."),

    "unoise" = glue(
        "Sequence denoising was performed using the UNOISE3 algorithm (Edgar, 2016) \\
        implemented in VSEARCH v.{getv(v,'unoise','vsearch')} (Rognes et al., 2016) \\
        with alpha parameter {getp(p,'unoise_alpha',6.0)} and minimum size {getp(p,'unoise_minsize',1)}."),

    "dada2" = {
      dada_txt <- glue(
        "Sequence denoising was performed using \\
        DADA2 v.{getv(v,'dada2','dada2')} (Callahan et al., 2016).")
        # using {getp(p,'dada2_pooling','global')} pooling strategy."
      if(as.numeric(getp(p, "dada2_minsize", 2)) > 1){
        unmapped_txt <- ifelse(getp(p, "dada2_mapback_unmapped", "keep") == "keep",
          yes = "retained as separate sequences", no = "discarded")
        dada_txt <- glue(
          "{dada_txt} Sequences with fewer than {getp(p,'dada2_minsize',2)} reads \\
          or with ambiguous nucleotides were excluded from denoising \\
          and mapped to the inferred ASVs using VSEARCH (similarity threshold {getp(p,'dada2_mapback_id',0.99)}); \\
          sequences without a match were {unmapped_txt}.")
      }
      dada_txt
    },

    "swarm_d1" = glue(
        "Pre-clustering was performed using \\
        SWARM v.{getv(v,'precluster_swarm','swarm')} (Mahé et al., 2021) \\
        with d=1 and fastidious option enabled.")
    )
    
  return(res)
}

emit_clustering <- function(p, v) {
  clustering_method    <- getp(p, "clustering", "vsearch")
  preclustering_method <- getp(p, "preclustering", "none")
  
  ## Handle special case where SWARM pre-clustering = SWARM clustering with same d
  # if(preclustering_method == "swarm_d1" && clustering_method == "swarm" && getp(p, "swarm_d", 1) == 1){
  #   return("No additional clustering was performed (SWARM pre-clustering with d=1 was used as final clustering).")
  # }
  
  cls <- switch(clustering_method,

    "vsearch" = glue(
        "VSEARCH v.{getv(v,'cluster_vsearch','vsearch')} (Rognes et al., 2016) \\
        with { as.numeric(getp(p,'otu_id',0.98))*100}% similarity threshold."),

    "swarm" = {
      fastidious_text <- if(as.logical(getp(p, "swarm_fastidious", TRUE)) && getp(p, "swarm_d", 1) == 1) {
        " and fastidious option enabled"
      } else {
        ""
      }
      glue("SWARM v.{getv(v,'cluster_swarm','swarm')} (Mahé et al., 2021) \\
        with parameter d={getp(p,'swarm_d',1)}{fastidious_text}.")
    },

    "optimotu" = glue(
        "OptimOTU v.{getv(v,'OPTIMOTU_CLUSTER','optimotu')} (Furneaux et al., 2025) \\
        with taxon-specific thresholds. \\
        Sequences were classified using sintaxer v.{getv(v,'CLASSIFY','sintaxer')} (Mikryukov, 2026) \\
        against the reference set {getp(p,'optimotu_refset.id','')} \\
        (minimum classification confidence {getp(p,'optimotu_confidence',0.5)}) \\
        and clustered with thresholds optimized for the {getp(p,'optimotu_metric','FM')} measure. \
        Sequences not classified at a rank were attached to classified sequences of the same parent taxon \
        (closed-reference) at the rank of {getp(p,'optimotu_closed_ref_from','kingdom')} and below, \
        and otherwise clustered de novo.")
    )

  res <- glue("OTU clustering was performed using {cls}")
  return(res)
}

emit_uc_merging <- function(p, v) {
  glue("UC files from dereplication, pre-clustering, and clustering steps were merged using \\
    ucs v.{getv(v,'merge_uc','ucs')} (Mikryukov, 2025) and \\
    DuckDB v.{getv(v,'merge_uc','duckdb')} (Raasveldt & Mühleisen, 2019) \\
    to track sequence membership through all processing steps.")
}

emit_lulu <- function(p, v) {
  glue("Post-clustering curation was performed using \\
    LULU algorithm (Frøslev et al., 2017) \\
    as implemented in MUMU v.{getv(v,'lulu','mumu')} (Mahé, 2025) \\
    with {getp(p,'lulu_match',97.0)}% minimum similarity, \\
    {getp(p,'lulu_ratio',1.0)} minimum abundance ratio, \\
    and {getp(p,'lulu_relcooc',0.95)} minimum relative co-occurrence. \\
    Pairwise sequence similarities were calculated using \\
    VSEARCH v.{getv(v,'lulu','vsearch')} (Rognes et al., 2016).")
}

emit_rrna_parts <- function(p, v) {
  glue("rRNA parts (SSU, ITS1, 5.8S, ITS2, LSU) extracted by ITSx in Step-1 \\
    and full-length primer-trimmed sequences were linked to OTU representative sequences \\
    via sequence hashes using DuckDB v.{getv(v,'rrna_parts','duckdb')} (Raasveldt & Mühleisen, 2019); \\
    if a part was not detected in the representative sequence, \\
    it was taken from the most abundant OTU member.")
}

emit_taxonomy <- function(p, v) {
  title   <- getp(p, "tax_db.title", "")
  version <- getp(p, "tax_db.version", "")
  if(!nzchar(title)){ title <- getp(p, "tax_db.id", getp(p, "tax_db", "")) }

  ## Database name (a FASTA file given with `--tax_db` is titled "User-supplied database (<file name>)")
  if(grepl("^User-supplied", title)){
    db_txt <- paste0("a u", substring(title, 2))
  } else {
    db_txt <- if(grepl("database", title, ignore.case = TRUE)){ glue("the {title}") } else { glue("the {title} reference database") }
    if(nzchar(version) && !grepl(version, title, fixed = TRUE)){
      db_txt <- glue("{db_txt} (version {version})")
    }
  }

  strand_txt <- ""
  if(getp(p, "tax_strand", "plus") == "both"){
    strand_txt <- " Both strands of each sequence were scored, and the better-scoring strand was used."
  }

  glue("OTU representative sequences were taxonomically annotated using \\
    sintaxer v.{getv(v,'tax_classify','sintaxer')} (Mikryukov, 2026), \\
    an implementation of the SINTAX algorithm (Edgar, 2016), \\
    against {db_txt}. \\
    Ranks with bootstrap support of at least {getp(p,'tax_cutoff',0.8)} were assigned \\
    (100 bootstrap replicates).{strand_txt}")
}


##################################
################################## Workflow-dependent method descriptions
##################################

## Function to assembly the workflow description and references
build_docs <- function(versions, params){
  body <- character()
  tools_used <- character()

  ## Pipeline version
  body <- c(body, emit_nextits(versions))
  tools_used <- c(tools_used, "nextits")

  ## Nextflow version
  body <- c(body, emit_nextflow(versions))
  tools_used <- c(tools_used, "nextflow")

  ## Sequence aggregation
  body <- c(body, emit_aggregation(params, versions))

  ## Sequence dereplication and amplicon length filtering
  body <- c(body, emit_dereplication(params, versions))
  tools_used <- c(tools_used, "vsearch")

  ## Conditional: pre-clustering/denoising
  preclustering_method <- getp(params, "preclustering", "none")
  if(preclustering_method != "none" && !is.na(preclustering_method)){
    body <- c(body, emit_preclustering(params, versions))
    
    switch(preclustering_method,
      "homopolymer" = {
        tools_used <- c(tools_used, "vsearch")
      },
      "unoise" = {
        tools_used <- c(tools_used, c("vsearch", "unoise"))
      },
      "dada2" = {
        tools_used <- c(tools_used, "dada2")
      },
      "swarm_d1" = {
        tools_used <- c(tools_used, "swarm")
      }
    )
  }

  ## Conditional: clustering
  clustering_method <- getp(params, "clustering", "vsearch")
  if(clustering_method != "none" && !is.na(clustering_method)){
    ## Skip clustering description if it's redundant with pre-clustering
    if(!(preclustering_method == "swarm_d1" && clustering_method == "swarm" && getp(params, "swarm_d", 1) == 1)){
      body <- c(body, emit_clustering(params, versions))
      
      switch(clustering_method,
        "vsearch" = {
          tools_used <- c(tools_used, "vsearch")
        },
        "swarm" = {
          tools_used <- c(tools_used, "swarm")
        },
        "optimotu" = {
          tools_used <- c(tools_used, c("optimotu", "sintaxer", "optimotu_refset"))
        }
      )
    }
  }

  ## UC file merging
  body <- c(body, emit_uc_merging(params, versions))
  tools_used <- c(tools_used, c("ucs", "duckdb"))

  ## Conditional: LULU post-clustering curation
  lulu_enabled <- tolower(as.character(getp(params, "lulu", "true"))) %in% c("true", "t", "1")
  if(lulu_enabled){
    body <- c(body, emit_lulu(params, versions))
    tools_used <- c(tools_used, c("mumu", "lulu", "vsearch"))
  }

  ## Conditional: export of rRNA parts of OTU representatives
  rrna_parts_enabled <- tolower(as.character(getp(params, "rrna_parts", "true"))) %in% c("true", "t", "1")
  if(rrna_parts_enabled){
    body <- c(body, emit_rrna_parts(params, versions))
    tools_used <- c(tools_used, "duckdb")
  }

  ## Conditional: taxonomic annotation of OTUs
  if(!is.na(getp(params, "tax_db"))){
    body <- c(body, emit_taxonomy(params, versions))
    tools_used <- c(tools_used, c("sintaxer", "sintax", "tax_db"))
  }

  ## Generate citations
  tools_used <- unique(tools_used)
  citations <- trim_na( unlist(citation_db[tools_used]) )
  citations <- sort(unique(citations))

  res <- list(
    body = body,
    citations = citations)
  
  return(res)
}


##################################
################################## Assemble body and citations
##################################

## Load inputs
cat("Loading versions YAML...\n")
versions <- yaml::read_yaml(versions_path)

cat("Loading params table...\n")
## `pipeline_params.tsv` has no header (one `name<TAB>value` row per parameter)
params <- data.table::fread(
  params_path, sep = "\t", header = FALSE, quote = "",
  colClasses = "character", na.strings = c("", "NA"))
setnames(params, new = c("name", "value"))

## Reference set used for OptimOTU clustering (citation comes from the set's manifest; NA if absent)
citation_db$optimotu_refset <- params[ name == "optimotu_refset.citation" ]$value[1]

## Taxonomy database (citations come from the database manifest, several are separated by " | "; NA if absent)
tax_db_citation <- params[ name == "tax_db.citation" ]$value[1]
if(!is.na(tax_db_citation)){
  citation_db$tax_db <- trimws(strsplit(tax_db_citation, " | ", fixed = TRUE)[[1]])
} else {
  citation_db$tax_db <- NA_character_
}

## Build body and citations
res <- build_docs(versions, params)

## Write output
con <- file(output_path, open = "wt")

writeLines("Methods:", con)
writeLines(res$body, con)

writeLines("", con)

writeLines("References:", con)
writeLines(paste0("- ", res$citations), con)

close(con)

cat("All done.\n")


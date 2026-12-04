#!/usr/bin/env nextflow
/*
============================================================================
  NextITS: Pipeline to process eukaryotic ITS amplicons
============================================================================
  License: Apache-2.0
  Github : https://github.com/vmikk/NextITS
  Website: https://Next-ITS.github.io/
----------------------------------------------------------------------------
*/

// NB!!:
// - provide absolute paths to the input data (e.g. --input and --barcodes)
// - File names should not contain period (.) characters (except for extensions)

/*
 * Typed pipeline parameters (Nextflow 26+)
 * Config-time defaults (outdir, tracedir, primers, chunking_n, storagemode,
 * its_region, pe_merger, qc_polyglen, preclustering, clustering)
 * are in conf/params.config and must not be duplicated here
 * (trace_timestamp is computed in nextflow.config)
 */
params {
    // Config-time parameters (defaults in conf/params.config)
    outdir: String
    tracedir: String
    trace_timestamp: String

    // Step selection
    step: String = "Step1"

    // ~~~~~~~~~~~~~~ Step-1 params

    // Inputs
    // (String, not Path: may be file or directory; chimera_db may be a bare filename)
    input: String? = null               // FASTQ file or directory
    input_R1: String? = null
    input_R2: String? = null
    barcodes: String? = null            // FASTA file

    seqplatform: String = "PacBio"      // "PacBio" or "Illumina"
    
    // ITS part selector
    its_region: String   // default in conf/params.config ("full")
    //   "full" = default (full-length ITS sequence, after trimming SSU and LSU regions by ITSx)
    //   "ITS1" or "ITS2"
    //   "none" = just trim primers
    //   "ITS1_5.8S_ITS2" = assemble near-full-length ITS from ITSx output (useful in the case if primers are too close to SSU or LSU, and ITSx is not able to detect full-length sequence)
    //   "SSU" or "LSU"

    // Quality control
    qc_maxee: Float? = null             // only for single-end reads
    qc_maxeerate: Float = 0.01          // only for single-end reads
    qc_maxhomopolymerlen: Integer = 25  // max len of homopolymer regions (if >=, sequence will be removed)
    qc_maxn: Integer = 4

    // QC for Illumina reads
    qc_polyglen: Integer?               // default in conf/params.config (10); trim 3' poly-G tails of at least this length prior to read merging (null = no trimming)
    qc_binned: Boolean? = null          // expected type of Phred scores (set by `-profile miseq` or `-profile novaseq`; used only for a warning)


    // Is data demultiplexed?
    // If false (default), input = 1 fastq file and 1 fasta file
    // If true,            input = multiple fastq files
    demultiplexed: Boolean = false

    // Demultiplexing - PacBio & LIMA
    lima_barcodetype: String = "dual_symmetric"  // "single", "dual", "dual_symmetric", "dual_asymmetric"
    lima_minscore: Integer = 93           // minimum barcode score (93 is for 12bp-long barcodes)
    lima_minendscore: Integer = 50        // only useful for asymmetric barcoding schemes with different barcodes in a pair
    lima_minrefspan: Float = 0.75         // min read span relative to the barcode length
    lima_minscoringregions: Integer = 2   // for dual barcodes only (2 = requires both barcodes)
    lima_windowsize: Integer = 70         // window size (in base pairs)
    lima_minlen: Integer = 40             // minimum sequence length after clipping
    lima_remove_unknown: Boolean = false  // remove unknown barcode combinations (in dual-barcoding modes)

    // Demultiplexing Illumina paired-end reads with cutadapt
    illumina_barcodetype: String = "dual_symmetric"   // "dual_symmetric", "dual_asymmetric", "single"
    illumina_demux_rescue: Boolean = false            // rescue read pairs with a single readable tag
    illumina_revtag_orient: String = "auto"           // orientation of reverse tags in `fwd...rev` format: "auto", "forward", "revcomp"
    illumina_demux_orient: String = "primers"         // dual_asymmetric: orient read pairs by primers before tag assignment ("primers") or use tags only ("tags")
    illumina_pe_pattern: String = "*_R{1,2}*.{fastq,fq}.gz"   // file pattern of per-sample read pairs (with `--demultiplexed true`)
    barcode_window: Integer = 30        // tag search window at the 5' end of reads (0 = tag is anchored at the read start)
    barcode_errors: Integer = 2         // max number of mismatches in a tag
    barcode_overlap: Integer = 11       // min overlap of a read with a tag
    barcode_minlen: Integer = 50        // min read length after tag removal

    // Illumina paired-end read merging
    pe_merger: String                   // "usearch" (default in conf/params.config) or "vsearch"
    pe_maxdiffs: Integer = 10           // max number of mismatches in the overlap
    pe_pctid: Integer = 80              // min percent identity in the overlap
    pe_minoverlap: Integer = 16         // min overlap length
    pe_minlen: Integer = 50             // min length of a merged read
    pe_maxlen: Integer? = null          // max length of a merged read

    // What to do with not merged reads (Illumina-only)
    illumina_keep_notmerged: Boolean = false
    illumina_joinpadgap: String = "NNNNNNNNNN"
    illumina_joinpadqual: String = "IIIIIIIIII"   // quality score of 40

    // Primer trimming
    primer_forward: String
    primer_reverse: String
    primer_foverlap: Integer   // if not specified, will be derived automatically
    primer_roverlap: Integer   // if not specified, will be derived automatically

    primer_mismatches: Integer = 2

    // ITS extraction
    // Which extractor to use:
    //   "ITSx"  = ITSx v1.x (HMMER-based; supports taxonomic profiles and partial regions)
    //   "ITSx2" = ITSx2     (Infernal covariance models; much faster, pan-eukaryotic)
    itsx_tool: String = "ITSx"

    // NB! The five options below apply to ITSx v1.x only
    ITSx_evalue: Float = 0.1            // E-value
    ITSx_partial: Integer = 0           // parital ITS; off, otherwise specify min length cutoff for partial ITS sequences to keep
    ITSx_tax: String = "all"            // taxonomic profile
    ITSx_complement: String = "F"       // "F" (check single strand) or "T" (check both DNA strands for matches to HMM-profiles)
    ITSx_heuristics: Boolean = false    // use HMM heuristics for ITSx extraction
    /// ITSx_singledomain = true ....  optional arguments

    // Applicable to both extractors
    ITSx_to_parquet: Boolean = true     // pool the extracted rRNA regions of all samples into a single Parquet table (`03_ITSx_PooledParts/rRNA_parts.parquet`, used by Step-2 to export rRNA parts of OTUs)
    ITSx_chunk_size: Integer = 9999     // chunk size (number of dereplicated sequences per sample) for distributed ITS extraction; set to 0 to put all sequences of a sample into a single chunk

    // Long-chimera removal (after primer trimming, before ITS extraction)
    // Sequences with rRNA in both orientations (inverted duplicates or chimeras)
    // or with repeated rRNA regions (e.g., two copies of 5.8S) are removed
    long_chimera: Boolean = false
    long_chimera_minbits: Float = 50    // min bit score of an rRNA hit (cmsearch, HMM-only mode)
    long_chimera_mincov: Float = 0.4    // min fraction of the rRNA model covered by a hit


    // Primer trimming (for Illumina)
    trim_minlen: Integer = 10

    // Homopolymer compression
    hp: Boolean = true
    hp_similarity: Float = 0.999
    hp_iddef: Integer = 2

    // Which chimera removal methods to use
    chimera_methods: String = "ref,denovo"   // null or "none" also supported

    // Reference-based chimera removal
    chimera_db: String = "Eukaryome_1.9.3_241222_FullITS_100-800.udb"
    chimera_rescueoccurrence: Integer = 2

    // De novo chimera identification (UCHIME1)
    chimeranov_abskew: Float = 2.0
    chimeranov_dn: Float = 1.4
    chimeranov_mindiffs: Integer = 3
    chimeranov_mindiv: Float = 0.8
    chimeranov_minh: Float = 0.28
    chimeranov_xn: Float = 8.0

    // Tag-jump removal
    tj: Boolean = true        // run tag-jump removal
    tj_id: Float = 1          // depreplicate or pre-cluster: 1 = just dereplicate, < 1 (e.g., 0.99) = cluster at 99% similarity
    tj_iddef: Integer = 2
    tj_f: Float = 0.01        // UNCROSS parameter f
    tj_p: Float = 1

    // Singleton removal
    // singleton_minrelabundance = 1   // % of sample abundance   // not implemented yet - TODO

    // Collapsing similar sequences
    // coverage



    // ~~~~~~~~~~~~~~ Step-2 params

    data_path: String = "${launchDir}/Step1_Results"
    
    // Pool sample replicates (e.g., re-sequenced samples) in the final OTU
    merge_replicates: Boolean = false
    
    // Filtering sequences (trimmed amplicons) by length
    ampliconlen_min: Integer? = null
    ampliconlen_max: Integer? = null
    
    // Singleton and de novo chimera removal 
    max_MEEP: Float = 0.5
    max_ChimeraScore: Float = 0.6
    recover_lowqsingletons: Boolean = true
    recover_denovochimeras: Boolean = true
    
    // Number of chunks to split the dataset into prior clustering
    chunking_n: Integer?       // number of chunks
    chunking_id: Float = 0.9   // minimum sequence identity for linking sequences into the same chunk

    // Sequence denoising or pre-clustering ("none", "unoise", "dada2", "swarm_d1", "homopolymer")
    preclustering: String   // default in conf/params.config ("none")
    
    // Denoising with UNOISE
    unoise_alpha: Float = 6.0
    unoise_minsize: Integer = 1

    // Denoising with DADA2
    dada2_engine: String = "papa2"             // "dada2" (original R-based implementation) or "papa2" (Python-based implementation)
    dada2_pooling: String = "global"           // "global" or "byrun" (not implemented yet)
    dada2_error_estimation: String = "shared"  // "per_bucket" or "shared" (independent model for each chunk or shared model for all chunks)
    dada2_nbases: Float = 5e8                  // target number of read bases for error rate learning
    dada2_bandsize: Integer = 16
    dada2_detectsingletons: Boolean = true
    dada2_omegaA: Float = 1e-20                // algorithm sensitivity (sets the p-value threshold at which new ASVs are inferred; reduce to increase sensitivity at the cost of more spurious ASVs)
    dada2_omegaC: Float = 1e-40                // controls the balance between correcting errors and throwing away errors
    dada2_omegaP: Float = 1e-4
    dada2_maxconsist: Integer = 10
    dada2_match: Integer = 4
    dada2_mismatch: Integer = -5
    dada2_gappenalty: Integer = -8
    dada2_minsize: Integer = 2                 // sequences with lower abundance (and with ambiguous bases) are not denoised, but mapped to ASVs
    dada2_mapback_id: Float = 0.99             // minimum similarity for mapping sequences excluded from denoising to ASVs
    dada2_mapback_unmapped: String = "keep"    // "keep" or "discard" excluded sequences that do not match any ASV

    // Sequence clustering method ("none" / "vsearch" / "swarm" / "optimotu" / "shmatching")
    clustering: String   // default in conf/params.config ("vsearch")
    
    // VSEARCH clustering
    otu_id: Float = 0.98
    otu_iddef: Integer = 2
    otu_qmask: String = "dust"

    // SWARM clustering
    swarm_d: Integer = 1
    swarm_fastidious: Boolean = true
    swarm_d1boundary: Integer = 3

    // OptimOTU clustering with taxon-specific thresholds (--clustering optimotu; full-length ITS only)
    optimotu_db: String = "eukaryome_its_v2.2"   // reference-set id (folder in <db_dir>/optimotu/) or path to a reference-set folder
    optimotu_confidence: Float = 0.5             // minimum sintaxer bootstrap support to accept a rank
    optimotu_metric: String = "FM"               // threshold-optimization measure
    optimotu_split_rank: String = "family"       // cluster each taxon of this rank as a separate task ("none" = one task per bucket)
    optimotu_closed_ref_from: String = "order"   // attach unclassified sequences to classified ones only from this rank down; above it they are clustered de novo ("kingdom" = at every rank)

    // Reference databases
    db_dir: String? = null                       // folder with reference databases; falls back to env NEXTITS_DB_DIR

    // Taxonomic annotation of OTUs with sintaxer (skipped if `tax_db` is not set)
    tax_db: String? = null                       // database id (folder in <db_dir>/taxonomy/), path to a database folder, or path to a SINTAX-formatted FASTA
    tax_cutoff: Float = 0.8                      // minimum bootstrap support to assign a rank
    tax_strand: String = "plus"                  // "plus" (sequences in forward orientation) or "both"

    // Alternative dereplication as in UNITE:
    // Allow query sequences to vary 4% in length at 100% similarity
    // These are only used when alignment_penalties == "UNITE"
    alignment_penalties: String = "default"   // "default" or "UNITE"
    unite_querycov: Float = 0.96
    unite_targetcov: Float = 0.96

    // VSEARCH alignment penalties
    // "default" mode: vsearch_gapopen = "20I/2E"
    // "UNITE"   mode: vsearch_gapopen = "0I/0E"   (usearch equivalent: "0.0/0.0E")
    // Override with --vsearch_gapopen / --vsearch_gapext when using UNITE mode
    vsearch_gapopen: String = "20I/2E"   // penalties for gap opening
    vsearch_gapext: String = "2I/1E"     // penalties for gap extension

    // LULU
    lulu: Boolean = true
    lulu_match: Float = 97.0
    lulu_ratio: Float = 1.0
    lulu_ratiotype: String = "min"
    lulu_relcooc: Float = 0.95
    lulu_maxhits: Integer = 0

    // Export of rRNA parts (SSU, ITS1, 5.8S, ITS2, LSU) and full-length sequences of OTU representatives
    rrna_parts: Boolean = true

    // Species-hypothesis (SH) matching
    sh: Boolean = true
    sh_thresholds: String = ""
    sh_coveragevariation: Float = 0.96


    // ~~~~~~~~~~~~~~ Generic params

    gzip_compression: Integer = 7
    storagemode: String

    // help supports --help and --help <paramName>
    help: String? = null        // nf-schema-based help message
    helpFull: Boolean = false   // nf-schema-based full help message
    helpMsg: Boolean = false    // custom help message

    // nf-schema configuration
    validate_params: Boolean = true
    showHidden: Boolean = false  // wired to validation.help.showHiddenParameter
    
    version: Boolean = false
    email: String? = null
    email_on_fail: String? = null
    plaintext_email: Boolean = false

    // Max Job request parameters
    max_cpus: Integer = 80
    max_memory: String = "132.GB"
    max_time: String = "240.h"

    monochrome_logs: Boolean = false // use ANSI color output in pipeline messages

}

// nf-schema functions for parameter validation
// --help / --helpFull / --help <param> are handled by nf-schema HelpObserver
include { validateParameters } from 'plugin/nf-schema'

// Include custom help message function
include { helpMsg } from './modules/help_message.nf'

// Include custom parameter summary function
include { paramSummary; completionSummary } from './modules/parameter_summary'

// Include color utilities
include { getColors; colorize; colorizeMultiple; errorMsg; warningMsg; infoMsg; successMsg } from './modules/colors'

// Include step-specific parameter schema
include { stepSchema } from './modules/param_utils.nf'

// Include OptimOTU reference-set resolver
include { resolveOptimotuRefset } from './modules/optimotu_refset'
include { resolveTaxDb; taxDbRegionWarnings } from './modules/tax_db'
include { step1Runs } from './modules/step1_results.nf'

// Include workflows
// NB! `include` statements are static, meaning they are resolved at compile time rather than at runtime!
include { S1 } from './workflows/STEP1.nf'
include { S2 } from './workflows/STEP2.nf'
include { seqstats } from './workflows/STEP1.nf'


// Entry workflow
workflow {

  // nf-schema HelpObserver prints --help / --helpFull
  if (params.help || params.helpFull) {
    exit 0
  }

  // Print the version and exit
  if (params.version) {
    def ver = "NextITS " + workflow.manifest.version
    if (workflow.commitId) { ver += " revision " + workflow.commitId.substring(0, 7) }
    println "${ver}\n"
    exit(0)
  }

  // Show a custom help message and exit
  if (params.helpMsg) {
    helpMsg()
    exit(0)
  }

  //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~  VALIDATE INPUTS

  // Print NextITS logo
  def logoColors = getColors(params.monochrome_logs)

  def workflow_version = workflow.manifest.version ?: "unknown"
  if (workflow.commitId) { workflow_version += " (${workflow.commitId.substring(0, 7)})" }

  def logo = """
${logoColors.dim}----------------------------------------------------${logoColors.reset}
                    ${colorizeMultiple("Next", ['green', 'bold'], params.monochrome_logs)}${colorizeMultiple("ITS", ['purple', 'bold'], params.monochrome_logs)} ${logoColors.cyan}${workflow_version}${logoColors.reset}
${logoColors.green}        SSU     ${logoColors.purple}ITS1    ${logoColors.green}5.8S   ${logoColors.purple}ITS2     ${logoColors.green}LSU      ${logoColors.reset}
${logoColors.green}     ▒▒▒▒▒▒▒▒▒${logoColors.purple}░░░░░░░░░${logoColors.green}▒▒▒▒▒${logoColors.purple}░░░░░░░░░░${logoColors.green}▒▒▒▒▒▒▒▒▒▒▒▒${logoColors.reset}
${logoColors.dim}----------------------------------------------------${logoColors.reset}
"""

  log.info logo

  // Print all parameters using nf-schema plugin
  // include { paramsSummaryLog } from 'plugin/nf-schema'
  // log.info paramsSummaryLog(workflow)  // will print params from Step-1 and Step-2 simultaneously

  // Print step-specific parameter summary
  paramSummary(workflow, params)
  // Parameters of the other step are recognized, but their values are not validated
  if (params.validate_params) {
    validateParameters(
      parameters_schema: stepSchema("${projectDir}/nextflow_schema.json", params.step),
      monochrome_logs:   params.monochrome_logs)
  }

  def is_demultiplexed = false
  def run_hp = true
  def keep_notmerged = false

  // Additional runtime parameter validation
  // These checks are performed after schema validation and handle
  // conditional logic and file existence checks that cannot be expressed in JSON Schema

  // Additional parameter validation for Step-1
  if (params.step == "Step1" || params.step == "seqstats") {
    is_demultiplexed = params.demultiplexed

    if (!params.input && params.seqplatform == "PacBio") {
        println( errorMsg("Please provide the input file with sequences in FASTQ.gz or BAM format with `--input` parameter.", params.monochrome_logs))
        exit(1)
    }
    if (params.seqplatform == "Illumina" && !is_demultiplexed) {
        if (!params.input_R1 || !params.input_R2) {
            println( errorMsg("Please provide input files with multiplexed paired-end reads in FASTQ.gz format with `--input_R1` and `--input_R2` parameters.", params.monochrome_logs))
            exit(1)
        }
        [params.input_R1, params.input_R2].each { f ->
            if (!file(f).exists()) {
                println( errorMsg("Input file not found: ${f}", params.monochrome_logs))
                exit(1)
            }
        }
    }
    if (params.seqplatform == "Illumina" && is_demultiplexed && !params.input) {
        println( errorMsg("Please provide the directory with per-sample paired-end reads with `--input` parameter.", params.monochrome_logs))
        exit(1)
    }
    if (!params.barcodes && !is_demultiplexed) {
        println( errorMsg("Please provide the file with sample barcodes in FASTA format with `--barcodes` parameter.", params.monochrome_logs))
        exit(1)
    }

    // Illumina-specific validation (shared by Step-1 and `seqstats`)
    if (params.seqplatform == "Illumina") {
        if (!(params.illumina_barcodetype in ["dual_symmetric", "dual_asymmetric", "single"])) {
            println( errorMsg("Parameter --illumina_barcodetype must be 'dual_symmetric', 'dual_asymmetric', or 'single' (got: '${params.illumina_barcodetype}').", params.monochrome_logs) )
            exit(1)
        }
        if (!(params.illumina_revtag_orient in ["auto", "forward", "revcomp"])) {
            println( errorMsg("Parameter --illumina_revtag_orient must be 'auto', 'forward', or 'revcomp' (got: '${params.illumina_revtag_orient}').", params.monochrome_logs) )
            exit(1)
        }
        if (!(params.illumina_demux_orient in ["primers", "tags"])) {
            println( errorMsg("Parameter --illumina_demux_orient must be 'primers' or 'tags' (got: '${params.illumina_demux_orient}').", params.monochrome_logs) )
            exit(1)
        }
        if (!(params.pe_merger in ["usearch", "vsearch"])) {
            println( errorMsg("Parameter --pe_merger must be 'usearch' or 'vsearch' (got: '${params.pe_merger}').", params.monochrome_logs) )
            exit(1)
        }
    }
  }

  if (params.step == "Step1") {
    run_hp = params.hp
    keep_notmerged = params.illumina_keep_notmerged

    // Reference-based chimera removal
    if (params.chimera_methods && params.chimera_methods.toLowerCase().split(',').contains('ref')) {
      if (!params.chimera_db || !file(params.chimera_db).exists()) {
          println( errorMsg("For reference-based chimera removal, please provide the database in UDB format with `--chimera_db` parameter.", params.monochrome_logs))
          println( colorize("       See https://Next-ITS.github.io/installation/#databases for more information.", 'red', params.monochrome_logs))
          println( colorize("Alternatively, you can disable reference-based chimera removal with `--chimera_methods` parameter (set it to `none` or `denovo`).", 'red', params.monochrome_logs))
          exit(1)
      }
      if (!(params.chimera_db.toLowerCase().endsWith('.udb'))) {
          println( errorMsg("The reference database file specified with `--chimera_db` parameter must be in UDB format.", params.monochrome_logs))
          println( colorize("       See https://Next-ITS.github.io/installation/#databases for more information.", 'red', params.monochrome_logs))
          exit(1)
      }
    }

    // Illumina-specific validation
    if (params.seqplatform == "Illumina") {
        if (keep_notmerged && run_hp) {
            println( errorMsg("Homopolymer compression is not implemented for joined (non-merged) Illumina reads. Add `--hp false` or `--illumina_keep_notmerged false` to your command.", params.monochrome_logs))
            exit(1)
        }
        if (keep_notmerged && params.its_region != "none") {
            println( errorMsg("Joined (non-merged) Illumina reads contain an N-pad and are not compatible with ITS extraction. Add `--its_region none` or `--illumina_keep_notmerged false` to your command.", params.monochrome_logs))
            exit(1)
        }
    }

    // ITSx extractor validation
    if (params.its_region != "none" && !(params.itsx_tool in ["ITSx", "ITSx2"])) {
        println( errorMsg("Parameter --itsx_tool must be either 'ITSx' or 'ITSx2' (got: '${params.itsx_tool}').", params.monochrome_logs) )
        exit(1)
    }

    // Long-chimera removal validation
    if (params.long_chimera) {
        if (params.long_chimera_minbits < 0) {
            println( errorMsg("Parameter --long_chimera_minbits must be non-negative (got: ${params.long_chimera_minbits}).", params.monochrome_logs) )
            exit(1)
        }
        if (params.long_chimera_mincov <= 0 || params.long_chimera_mincov > 1) {
            println( errorMsg("Parameter --long_chimera_mincov must be in the range (0, 1] (got: ${params.long_chimera_mincov}).", params.monochrome_logs) )
            exit(1)
        }
    }

    // ITSx profiles validation
    // NB. taxonomic profiles are an ITSx v1.x feature; ITSx2 delimits pan-eukaryotically
    if (params.its_region != "none" && params.itsx_tool == "ITSx") {

      /*
      Currently, the following regex pattern is used to pre-validate the `ITSx_tax` parameter (in schema):
      "^(?:all|
      (?:alveolata|bryophyta|bacillariophyta|amoebozoa|euglenozoa|fungi|chlorophyta|rhodophyta|phaeophyceae|marchantiophyta|metazoa|oomycota|haptophyceae|raphidophyceae|rhizaria|synurophyceae|tracheophyta|eustigmatophyceae|apusozoa|parabasalia)
      (?:,(?:alveolata|bryophyta|bacillariophyta|amoebozoa|euglenozoa|fungi|chlorophyta|rhodophyta|phaeophyceae|marchantiophyta|metazoa|oomycota|haptophyceae|raphidophyceae|rhizaria|synurophyceae|tracheophyta|eustigmatophyceae|apusozoa|parabasalia))*)$"

      this forbids:
      - mixing `all` with other values
      - empty elements and trailing commas
      - whitespace (the value is passed to ITSx unquoted, so `fungi, tracheophyta` would be split by the shell)
      - invalid values
      */

      def itsx_profiles = params.ITSx_tax

      // `ITSx_tax` must be a non-empty string (if specifying `--ITSx_tax ""`, Nextflow may coerce empty/flag to boolean)
      if (itsx_profiles == null || itsx_profiles instanceof Boolean) {
        println( errorMsg("Parameter --ITSx_tax must have a value (e.g. 'all' or 'fungi,rhizaria').", params.monochrome_logs) )
        exit(1)
      }
      if (itsx_profiles.toString().trim().isEmpty()) {
        println( errorMsg("Parameter --ITSx_tax cannot be empty. Use 'all' or a comma-separated list of taxa.", params.monochrome_logs) )
        exit(1)
      }

      // Disallow whitespace (ITSx would silently use only the profiles before the first space)
      if (itsx_profiles.toString() =~ /\s/) {
        println( errorMsg("Parameter --ITSx_tax: whitespace is not allowed (got '${itsx_profiles}'). Use a comma-separated list without spaces, e.g. '${itsx_profiles.toString().replaceAll(/\s+/, '')}'.", params.monochrome_logs) )
        exit(1)
      }

      // Allowed profiles
      def ITSX_ALLOWED = [
          'alveolata','bryophyta','bacillariophyta','amoebozoa','euglenozoa','fungi',
          'chlorophyta','rhodophyta','phaeophyceae','marchantiophyta','metazoa','oomycota',
          'haptophyceae','raphidophyceae','rhizaria','synurophyceae','tracheophyta',
          'eustigmatophyceae','apusozoa','parabasalia'
      ] as Set

      // Parse the specified profile string
      def itsx_items = itsx_profiles.toString().split(',', -1) as List<String>

      // Empty-item validation (empty or whitespace-only tokens, incl. ",," and trailing commas)
      def emptyIdx = []
      itsx_items.eachWithIndex { s, i ->
        if (s == null || s.trim().isEmpty()) emptyIdx << i
      }
      if (emptyIdx) {
        println( errorMsg("Parameter --ITSx_tax: empty entries are not allowed (check commas at positions: ${emptyIdx.join(', ')}).", params.monochrome_logs) )
        exit(1)
      }

      // Detect duplicates
      itsx_items = itsx_items.collect { s -> s.trim() }
      def dups = itsx_items.countBy { s -> s }.findAll { k, v -> v > 1 }.keySet().toList()
      if (dups) {
        println( errorMsg("Parameter --ITSx_tax: duplicated profile names are not allowed: ${dups.join(', ')}", params.monochrome_logs) )
        exit(1)
      }

      // Disallow mixing 'all' with specific profile names
      if (itsx_items.size() > 1 && itsx_items.contains('all')) {
        println( errorMsg("Parameter --ITSx_tax: do not combine 'all' with taxon-specific profile names.", params.monochrome_logs))
        exit(1)
      }

      // Validate values against the allow-list (skip when it's exactly ['all'])
      if (!(itsx_items.size() == 1 && itsx_items[0] == 'all')) {
        def invalid_profiles = (itsx_items as Set) - ITSX_ALLOWED
        if (invalid_profiles) {
            println( errorMsg("Parameter --ITSx_tax: invalid profile names - ${invalid_profiles.join(', ')}", params.monochrome_logs) )
            println( colorize("       Supported profiles: `all` OR a comma-separated list of the following: ${ITSX_ALLOWED.join(', ')}", 'red', params.monochrome_logs))
            exit(1)
        }
      }

      // Currently, there is no X.hmm profile (Apusozoa)
      if (itsx_items.contains('apusozoa')) {
        println( errorMsg("Parameter --ITSx_tax: Apusozoa profile is not yet supported in ITSx.", params.monochrome_logs))
        exit(1)
      }

    } // end of ITSx profiles validation

  }  // end of Step-1 parameter validation


  // Additional parameter validation for Step-2
  if (params.step == "Step2") {
    if (params.preclustering == "none" && params.clustering == "none" && params.lulu) {
      println errorMsg("LULU can not be applied when pre-clustering and clustering are set to 'none'", params.monochrome_logs)
      exit(1)
    }

    if (params.preclustering == "dada2" && params.dada2_pooling == "byrun" &&
        params.chunking_n != null && params.chunking_n > 1) {
      println errorMsg("By-sequencing-run pooling in DADA2 is not compatible with chunking.", params.monochrome_logs)
      println( colorize("Set `--chunking_n` to 1 to disable chunking OR use `--dada2_pooling global`.", 'red', params.monochrome_logs))
      exit(1)
    }

    // Chunks are connected components, so low identity thresholds can chain most sequences into a single chunk
    if (params.chunking_n != null && params.chunking_n > 1 && params.chunking_id < 0.85) {
      println warningMsg("`--chunking_id ${params.chunking_id}` is low; sequences can chain into a few very large chunks (recommended: 0.9).", params.monochrome_logs)
    }

    // OptimOTU: the reference set must exist, and the input must be full-length ITS
    if (params.clustering == "optimotu") {
      def refset = resolveOptimotuRefset(params)
      if (refset.error) {
        println errorMsg(refset.error, params.monochrome_logs)
        exit(1)
      }

      // Split rank must lie strictly between the first (root) and the last rank of the reference set
      def refset_ranks = refset.options.ranks ? refset.options.ranks.tokenize(',') : []
      def split_ranks  = refset_ranks.size() > 2 ? refset_ranks[1..-2] : []
      if (params.optimotu_split_rank != "none" && !(params.optimotu_split_rank in split_ranks)) {
        println errorMsg("`--optimotu_split_rank ${params.optimotu_split_rank}` can not be used with the reference set ${refset.id} (use `none` or one of: ${split_ranks.join(', ')}).", params.monochrome_logs)
        exit(1)
      }
      def attach_ranks = refset_ranks.drop(1)
      if (!(params.optimotu_closed_ref_from in attach_ranks)) {
        println errorMsg("`--optimotu_closed_ref_from ${params.optimotu_closed_ref_from}` can not be used with the reference set ${refset.id} (use one of: ${attach_ranks.join(', ')}).", params.monochrome_logs)
        exit(1)
      }

      // ITS region used in Step-1 (pipeline_params.tsv, headerless `key<TAB>value`); no check if the files are missing
      def s1_params = (files("${params.data_path}/pipeline_info/pipeline_params.tsv") + files("${params.data_path}/*/pipeline_info/pipeline_params.tsv"))
        .findAll { f -> f.exists() }
      def s1_regions = s1_params.collectEntries { f ->
        [f, f.readLines().find { line -> line.startsWith("its_region\t") }?.tokenize('\t')?.getAt(1)]
      }
      def bad_region = s1_regions.find { _f, region -> region && !(region in ["full", "ITS1_5.8S_ITS2"]) }
      if (bad_region) {
        println errorMsg("OptimOTU clustering requires full-length ITS, but Step-1 was run with `--its_region ${bad_region.value}` (${bad_region.key}).", params.monochrome_logs)
        exit(1)
      }
    }

    // Taxonomic annotation: the database must exist; warn if it is for a different rRNA region than used in Step-1
    if (params.tax_db) {
      def taxdb = resolveTaxDb(params)
      if (taxdb.error) {
        println errorMsg(taxdb.error, params.monochrome_logs)
        exit(1)
      }
      taxDbRegionWarnings(taxdb, step1Runs(params.data_path.toString())).each { msg ->
        println warningMsg(msg, params.monochrome_logs)
      }
    }

  }  // end of Step-2 parameter validation


  // Run the selected step
  if (params.step == "Step1") {
    S1()
  }

  if (params.step == "Step2") {
    S2()
  }

  if (params.step == "seqstats") {
    seqstats()
  }

  // Nextflow may print its own summary after this one (see `completionSummary`)
  workflow.onComplete = {
    log.info completionSummary(workflow, params)
  }

  workflow.onError = {
    println "Pipeline execution stopped with the following message: ${workflow.errorMessage}"
  }

}

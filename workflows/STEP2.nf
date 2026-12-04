/*
============================================================================
  NextITS: Pipeline to process eukaryotic ITS amplicons
============================================================================
  License: Apache-2.0
  Github : https://github.com/vmikk/NextITS
  Website: https://Next-ITS.github.io/
----------------------------------------------------------------------------
*/

// ---- Step-2 workflow ----


// Step-2 workflow:
// - Dereplicate sequences
// - (optionally) Denoize with UNOISE or DADA2
// - (optionally) Cluster:
//   * SWARM
//   * VSEARCH
//   * OptimOTU (taxon-specific thresholds)
// - LULU (via MUMU implementation)
// - Prepare OTU table (wide, aggregate sequence abundance by ASV/OTU/Swarm cluster)
// - (optionally) Taxonomic annotation of OTUs with sintaxer

include { software_versions_to_yaml } from '../modules/version_parser.nf'
include { CLUSTERING }                from '../subworkflows/clustering_subworkflow.nf'
include { dumpParamsTsv }             from '../modules/dump_parameters.nf'
include { chunkingEnabled }           from '../modules/param_utils.nf'
include { optimotuRefset }            from '../modules/optimotu_refset.nf'
include { step1Runs; step1RunsWarnings; step1RunsInfo; step1RunsDebug } from '../modules/step1_results.nf'
include { taxDb; taxDbParamsRows }    from '../modules/tax_db.nf'
include { TAXONOMY }                  from '../subworkflows/taxonomy.nf'

// DADA2 with shared error estimation module
include { dada2_error_est; papa2_error_est } from '../subworkflows/clustering_subworkflow.nf'





// Aggregate sequences from all sequencing runs, remove de novo chimeras
process aggregate_sequences {

    label "main_container"

    // cpus 6

    input:
      path(inputs, stageAs: "?/*")

    output:
      path "Seqs.fa.gz",   emit: seqs
      path "Seqs.parquet", emit: seqs_parquet
      tuple val("${task.process}"), val('duckdb'), eval('duckdb --version | cut -d" " -f1 | sed "s/^v//"'), topic: versions
      tuple val("${task.process}"), val('pigz'), eval('pigz --version 2>&1 | head -n 1 | sed "s/pigz //" | cut -d"," -f1'), topic: versions

    script:
    """
    echo -e "Aggregating sequences\\n"
    
    aggregate_sequences.sh \
      --seqtabs       . \
      --maxchim       ${params.max_ChimeraScore} \
      --recoverdenovo ${params.recover_denovochimeras} \
      --output        Seqs \
      --threads       ${task.cpus}

    """
}

// Pool and dereplicate sequences from all sequencing runs
process dereplication {

    label "main_container"

    publishDir "${params.outdir}/01.Dereplicated", mode: "${params.storagemode}"
    // cpus 8

    input:
      path seqs

    output:
      path "Dereplicated.fa.gz", emit: derep
      path "Dereplicated.uc.gz", emit: derep_uc
      tuple val("${task.process}"), val('vsearch'), eval('vsearch --version 2>&1 | head -n 1 | sed "s/vsearch //g" | sed "s/,.*//g" | sed "s/^v//" | sed "s/_.*//"'), topic: versions

    script:
    def minlen = params.ampliconlen_min ? "--minseqlength ${params.ampliconlen_min}" : ""
    def maxlen = params.ampliconlen_max ? "--maxseqlength ${params.ampliconlen_max}" : ""

    // Calculate optimal number of threads
    def maxPigzThreads = 8  // Maximum threads per pigz instance
    def totalCPUs = task.cpus
    
    // Try to maximize CPUs per pigz while ensuring full CPU utilization
    def pigzCPUs = Math.min(maxPigzThreads, Math.ceil(Math.sqrt(totalCPUs * 2)).intValue())
    def parallelJobs = Math.max(1, Math.floor(totalCPUs / pigzCPUs).intValue())
    
    // Recalculate pigzCPUs to use all available CPUs
    pigzCPUs = Math.min(maxPigzThreads, Math.floor(totalCPUs / parallelJobs).intValue())

    """
    echo -e "Dereplicating sequences\\n"

    vsearch \
      --derep_fulllength ${seqs} \
      --output Dereplicated.fa \
      --strand both \
      ${minlen} ${maxlen} \
      --fasta_width 0 \
      --threads 1 \
      --sizein --sizeout \
      --uc Dereplicated.uc

    echo -e "..Dereplication finished\\n"

    ## Check that each sequence ID belongs to only one dereplicated sequence
    ## (downstream steps map records to clusters by ID; see harmonization in `aggregate_sequences.sh`)
    echo -e "Checking sequence IDs"
    awk -F'\\t' '
      \$1 == "S" || \$1 == "H" {
        q = substr(\$9, 1, index(\$9 ";", ";") - 1)
        t = (\$1 == "S") ? q : substr(\$10, 1, index(\$10 ";", ";") - 1)
        bad = ((q in target) && target[q] != t) || (\$1 == "S" && (q in centroid))
        if (bad) { n++; if (n <= 5) print "..ID in more than one dereplicated sequence: " q > "/dev/stderr" }
        if (\$1 == "S") centroid[q] = 1
        target[q] = t
      }
      END { if (n > 0) { print "Error: " n " records have an ID that labels more than one sequence" > "/dev/stderr"; exit 1 } }
    ' Dereplicated.uc
    echo -e "..Done\\n"

    ## Compress results
    echo -e "\\nCompressing results"
    parallel -j ${parallelJobs} \
      "pigz -p ${pigzCPUs} -${params.gzip_compression} {}" \
      ::: "Dereplicated.uc" "Dereplicated.fa"

    """
}


// Pool sequences from all sequencing runs,
// Dereplicate allowing query sequences to vary in length at 100% similarity (by default, 4% length variation allowed)
process dereplication_unite {

    label "main_container"

    publishDir "${params.outdir}/01.Dereplicated", mode: "${params.storagemode}"
    // cpus 8

    input:
      path(inputs, stageAs: "?/*")

    output:
      path "Dereplicated.fa.gz", emit: derep
      path "Dereplicated.uc.gz", emit: derep_uc

    script:
    """
    echo -e "Dereplicating sequences\\n"

    ## NB. by default, UNITE uses `cluster_fast`, which sorts sequences by length
    ## Here, we use `cluster_size`, which sorts by abundance

    find . -name "*.fa.gz" | parallel -j1 \
      "zcat {}" \
      | sed '/^>/ s/;sample=.*;/;/' \
      | vsearch \
        --cluster_size - \
        --id         1 \
        --iddef      2 \
        --query_cov  ${params.unite_querycov} \
        --target_cov ${params.unite_targetcov} \
        --strand both \
        --sizein --sizeout \
        --threads ${task.cpus} \
        --uc Dereplicated.uc \
        --centroids Dereplicated.fa
    
    echo -e "..Dereplication finished"

    ## Compress results
    echo -e "\\nCompressing results"
    parallel -j ${task.cpus} "gzip -${params.gzip_compression} {}" \
      ::: "Dereplicated.uc" "Dereplicated.fa"

    """
}


// Fast pre-clustering of the dataset (to split into chunks prior processing)
process linclust {

    label "main_container"

    input:
      path input

    output:
      path "DB_clu.tsv", emit: db_clu
      tuple val("${task.process}"), val('mmseqs'), eval('mmseqs version'), topic: versions

    script:
    """

    ## Create DB
    echo -e "..DB creation\\n"
  
    mmseqs createdb \
      --dbtype 2 \
      --createdb-mode 0 \
      --shuffle 0 \
      ${input} \
      mmseqs_db

    ## Sequence weights = abundance (from `;size=`), scaled to stay below `--cluster-weight-threshold`
    ## By default, linclust uses the longest sequence of each k-mer group as its center,
    ## which in amplicon data is often a low-abundance artifact (e.g., a chimera),
    ## so similar abundant sequences might end up in different clusters
    ## With weights, the most abundant sequence becomes the center
    ## NB! sequences with weight > threshold are never assigned to a center,
    ## and thresholds >= 1e6 are not accepted (they are passed to kmermatcher as `1e+06`)
    echo -e "..Preparing sequence weights\\n"
    awk -F'\\t' \
      '{ n = split(\$2, a, ";size="); printf "%s\\t%.10g\\n", \$1, (n > 1 ? a[2] + 0 : 1) * 1e-10 }' \
      mmseqs_db.lookup \
      > mmseqs_weights.tsv

    ## Run clustering
    ## Connected components keep transitively linked sequences together
    ## (set cover splits groups of similar sequences between different representatives)
    echo -e "..Lin-Clustering\\n"

    mmseqs linclust \
      mmseqs_db \
      linclusters_db \
      tmplc \
      --min-seq-id ${params.chunking_id} \
      --cluster-mode 1 \
      --similarity-type 2 \
      --alignment-mode 3 \
      -c 0.7 --cov-mode 0 \
      -k 15 \
      --kmer-per-seq 21 \
      --kmer-per-seq-scale 0.2 \
      --spaced-kmer-mode 0 \
      --mask 0 \
      --weights mmseqs_weights.tsv \
      --cluster-weight-threshold 0.9 \
      --split-memory-limit 100G \
      --remove-tmp-files 1 \
      --threads ${task.cpus}

    ## Generate a TSV-formatted output of clustering
    echo -e "..Generating TSV-formatted output of clustering\\n"

    mmseqs createtsv \
      mmseqs_db mmseqs_db \
      linclusters_db \
      DB_clu.tsv \
      --threads ${task.cpus}

    """
}

// Bucketize sequences into clusters
process bucketize {

    label "main_container"

    input:
      path sequences
      path clusters

    output:
      path "bucket_*.fa.gz", emit: buckets
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'),  topic: versions
      tuple val("${task.process}"), val('data.table'), eval('Rscript -e "cat(as.character(packageVersion(\'data.table\')))"'),  topic: versions
      tuple val("${task.process}"), val('Biostrings'), eval('Rscript -e "cat(as.character(packageVersion(\'Biostrings\')))"'),  topic: versions

    script:
    numchunks = params.chunking_n ? "--numbuckets ${params.chunking_n}" : ""
    // Size check for R-based DADA2 (`num_seq * len_seq` must be < 2^31)
    dada2size = (params.preclustering == "dada2" && params.dada2_engine == "dada2") ? "--dada2_minsize ${params.dada2_minsize}" : ""
    """
    echo -e "..Bucketizing sequences\\n"

    bucketize_db.R \
      --db      ${clusters} \
      --fasta   ${sequences} \
      ${numchunks} \
      ${dada2size} \
      --summary bucket_summary.txt \
      --threads ${task.cpus}
  
  """
}


// Prepare a cross-bucket sequences subset for shared DADA2 error estimation
// Buckets are taken in random order until the number of read bases reaches `dada2_nbases`
// Each bucket contributes at most 1/5 of the target
// (reads of larger buckets are subsampled uniformly, which preserves the ratio between parent sequences and their error variants)
// Sequence clusters are packed into groups, which are used as separate samples for error learning
process prepare_dada2_error_subset {

    label "main_container"

    input:
      path(bucket_fastas, stageAs: "buckets/*")

    output:
      path "DADA2_error_subset.fa.gz", emit: subset
      path "DADA2_error_subset_buckets.tsv", emit: stats
      tuple val("${task.process}"), val('Python'), eval('python --version | sed "s/Python //"'),  topic: versions
      tuple val("${task.process}"), val('vsearch'), eval('vsearch --version 2>&1 | head -n 1 | sed "s/vsearch //g" | sed "s/,.*//g" | sed "s/^v//" | sed "s/_.*//"'), topic: versions

    script:
    """
    echo -e "Preparing shared DADA2 error-estimation subset\\n"

    dada2_error_subset.py \
      --buckets         ./buckets/* \
      --nbases          ${params.dada2_nbases} \
      --minbuckets      5 \
      --clusterid       0.97 \
      --groupsize       2000 \
      --seed            111 \
      --threads         ${task.cpus} \
      --output          DADA2_error_subset.fa.gz \
      --stats           DADA2_error_subset_buckets.tsv

    echo -e "\\n..Shared DADA2 subset prepared\\n"
    """
}




// Merge processed buckets (e.g., clustered sequences)
process merge_buckets {

    label "main_container"

    // Conditional publishing to match non-chunked directory structure
    // (only enabled when chunking is used)
    
    // Homopolymer correction (pre-clustering) with clustering
    publishDir "${params.outdir}/02.Homopolymer", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "homopolymer" && params.clustering != "none",
               pattern: "PreClustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "PreClustered.fa.gz") return "HomopolymerCompressed.fa.gz"
                   else if (filename == "PreClustered.uc.gz") return "HomopolymerCompressed.uc.gz"
                   else return null
               }
    // Homopolymer correction (pre-clustering) without clustering
    publishDir "${params.outdir}/02.Homopolymer", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "homopolymer" && params.clustering == "none",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "Clustered.fa.gz") return "HomopolymerCompressed.fa.gz"
                   else if (filename == "Clustered.uc.gz") return "HomopolymerCompressed.uc.gz"
                   else return null
               }

    // UNOISE with clustering
    publishDir "${params.outdir}/02.UNOISE", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "unoise" && params.clustering != "none",
               pattern: "PreClustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "PreClustered.fa.gz") return "UNOISE.fa.gz"
                   else if (filename == "PreClustered.uc.gz") return "UNOISE.uc.gz"
                   else return null
               }
    // UNOISE without clustering
    publishDir "${params.outdir}/02.UNOISE", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "unoise" && params.clustering == "none",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "Clustered.fa.gz") return "UNOISE.fa.gz"
                   else if (filename == "Clustered.uc.gz") return "UNOISE.uc.gz"
                   else return null
               }

    // DADA2 with clustering               
    publishDir "${params.outdir}/02.DADA2", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "dada2" && params.clustering != "none",
               pattern: "PreClustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "PreClustered.fa.gz") return "DADA2_denoised.fa.gz"
                   else if (filename == "PreClustered.uc.gz") return "DADA2_denoised.uc.gz"
                   else return null
               }
    // DADA2 with clustering               
    publishDir "${params.outdir}/02.DADA2", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "dada2" && params.clustering == "none",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "Clustered.fa.gz") return "DADA2_denoised.fa.gz"
                   else if (filename == "Clustered.uc.gz") return "DADA2_denoised.uc.gz"
                   else return null
               }

    // SWARM with clustering           
    publishDir "${params.outdir}/02.Preclustered_SWARM_d1", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "swarm_d1" && params.clustering != "none",
               pattern: "PreClustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "PreClustered.fa.gz") return "SWARM.fa.gz"
                   else if (filename == "PreClustered.uc.gz") return "SWARM.uc.gz"
                   else return null
               }
    // SWARM without clustering           
    publishDir "${params.outdir}/02.Preclustered_SWARM_d1", 
               mode: "${params.storagemode}",
               enabled: params.preclustering == "swarm_d1" && params.clustering == "none",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "Clustered.fa.gz") return "SWARM.fa.gz"
                   else if (filename == "Clustered.uc.gz") return "SWARM.uc.gz"
                   else return null
               }


    // Final clustering results - publish to clustering directory if clustering != "none"
    publishDir "${params.outdir}/03.Clustered_VSEARCH", 
               mode: "${params.storagemode}",
               enabled: params.clustering == "vsearch",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename -> chunkingEnabled(params.chunking_n) ? filename : null }
               
    publishDir "${params.outdir}/03.Clustered_SWARM", 
               mode: "${params.storagemode}",
               enabled: params.clustering == "swarm",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename ->
                   if (!chunkingEnabled(params.chunking_n)) return null
                   if      (filename == "Clustered.fa.gz") return "SWARM_representatives.fa.gz"
                   else if (filename == "Clustered.uc.gz") return "SWARM.uc.gz"
                   else return null
               }

    publishDir "${params.outdir}/03.Clustered_OptimOTU",
               mode: "${params.storagemode}",
               enabled: params.clustering == "optimotu",
               pattern: "Clustered.{fa,uc}.gz",
               saveAs: { filename -> chunkingEnabled(params.chunking_n) ? filename : null }


    // Since there are name collisions, we need to stage files with unique names
    input:
      path(preclustuc_chunks, stageAs: "pre/?/*")  // UC files for pre-clustering (optional)
      path(preclustaf_chunks, stageAs: "pre/?/*")  // FASTA files for pre-clustering (optional)
      path(cluster_chunks, stageAs:    "cls/?/*")  // Sequence representatives
      path(clustuc_chunks, stageAs:    "ucs/?/*")  // UC files for clustering

    output:
      path "PreClustered.uc.gz", emit: preclustuc_ch, optional: true
      path "PreClustered.fa.gz", emit: preclustaf_ch, optional: true
      path "Clustered.fa.gz",    emit: cluster_ch
      path "Clustered.uc.gz",    emit: clustuc_ch


    script:
    """
    echo -e "Merging buckets\\n"

    ## Pool sequence representatives
    echo -e "..Pooling sequence representatives\\n"
    find cls -name "*.fa.gz" \
      | parallel -j 1 "cat {}" \
      | vsearch \
          --sortbysize - \
          --sizein --sizeout \
          --gzip_decompress \
          --threads 1 \
          --fasta_width 0 \
          --output - \
      | pigz -p ${task.cpus} -${params.gzip_compression} \
      > Clustered.fa.gz

    ## Pool UC files
    echo -e "..Pooling UC files\\n"
    find ucs -name "*.uc.gz" \
      | parallel -j 1 "cat {}" \
      > Clustered.uc.gz

    ## Check if pre-clustering was performed
    if [[ -e pre/1/NoPrecluster || -L "pre/1/NoPrecluster" ]]; then
      echo -e "..Pre-clustering was not performed. Skipping pooling these data\\n"
    else
      echo -e "..Pre-clustering was performed\\n"
      
      echo -e "..Pooling pre-clustered UC files\\n"
      find pre -name "*.uc.gz" \
        | parallel -j 1 "cat {}" \
        > PreClustered.uc.gz

      echo -e "..Pooling pre-clustered FASTA files\\n"
      find pre -name "*.fa.gz" \
        | parallel -j 1 "cat {}" \
        | vsearch \
            --sortbysize - \
            --sizein --sizeout \
            --gzip_decompress \
            --threads 1 \
            --fasta_width 0 \
            --output - \
        | pigz -p ${task.cpus} -${params.gzip_compression} \
        > PreClustered.fa.gz
    fi

    echo -e "..Done\\n"
    """
}



// Merge OTU taxonomy tables from OptimOTU buckets (only when chunking is used)
process merge_optimotu_taxonomy {

    label "main_container"

    publishDir "${params.outdir}/03.Clustered_OptimOTU", mode: "${params.storagemode}"

    input:
      path(tax_chunks, stageAs: "tax/?/*")

    output:
      path "OptimOTU_otu_taxonomy.tsv.gz", emit: otu_tax

    script:
    """
    echo -e "Merging OptimOTU taxonomy tables\\n"

    ## Keep the header of the first table only
    find tax -name "*.tsv.gz" \
      | sort \
      | xargs zcat \
      | awk 'NR == 1 { header = \$0; print; next } \$0 != header' \
      | gzip -${params.gzip_compression} \
      > OptimOTU_otu_taxonomy.tsv.gz

    echo -e "..Done\\n"
    """
}


// Merge UC files
process merge_uc {

    label "main_container"
    
    publishDir "${params.outdir}/04.PooledResults", mode: "${params.storagemode}"
    // cpus 4

    input:
      path(uc_derep)
      path(uc_preclust)
      path(uc_clust)

    output:
      path "UC_Pooled.parquet", emit: uc
      tuple val("${task.process}"), val('ucs'), eval('ucs --version | sed "s/ucs //"'), topic: versions
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'),  topic: versions
      tuple val("${task.process}"), val('duckdb'), eval('Rscript -e "cat(as.character(packageVersion(\'duckdb\')))"'),  topic: versions

    script:
    """
    echo -e "Merging UC files\\n"

    ## Parse UC files from different steps, convert to parquet format
    echo -e "..Parsing dereplicated UC file\\n"
    ucs --input ${uc_derep} --output UC_derep.parquet

    if [ -f ${uc_preclust} ] && [ "${uc_preclust}" != "NoPrecluster" ]; then
      echo -e "..Parsing pre-clustered UC file\\n"
      ucs --input ${uc_preclust} --output UC_preclust.parquet
      UCPRECLUST="UC_preclust.parquet"
    else
      UCPRECLUST="NoPrecluster"
    fi

    if [ -f ${uc_clust} ]; then
      echo -e "..Parsing clustered UC file\\n"
      ucs --input ${uc_clust} --output UC_clust.parquet
    fi

    ## Merge UC files into a single file
    echo -e "..Merging UC files\\n"
    merge_uc_files.R \
      --ucderep    UC_derep.parquet \
      --ucpreclust \${UCPRECLUST} \
      --ucclust    UC_clust.parquet \
      --output     UC_Pooled.parquet

    """
}


// Summarize sequence abundance by OTU
process summarize {

    label "main_container"

    publishDir "${params.outdir}/04.PooledResults", mode: "${params.storagemode}"
    // cpus 4

    input:
      path(seqtab)
      path(uc_parquet)
      path(otus_fasta)

    output:
      path "OTU_table_wide.txt.gz", emit: otutabwide
      path "OTU_table_long.txt.gz", emit: otutablong
      path "OTU_table_wide.RData",  emit: otutabwider
      path "OTU_table_long.RData",  emit: otutablongr
      path "OTUs.fa.gz",            emit: seqs
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'),  topic: versions
      tuple val("${task.process}"), val('data.table'), eval('Rscript -e "cat(as.character(packageVersion(\'data.table\')))"'),  topic: versions
      tuple val("${task.process}"), val('duckdb'), eval('duckdb --version | cut -d" " -f1 | sed "s/^v//"'), topic: versions
      tuple val("${task.process}"), val('seqkit'), eval('seqkit version | sed "s/seqkit v//"'), topic: versions

    script:
    """
    echo -e "Summarizing clustered data\\n"

    echo -e "..Converting OTU FASTA file to parquet format\\n"
    seqkit fx2tab -i -Q "${otus_fasta}" \
      | duckdb -c "
    COPY (
      SELECT
        regexp_replace(column0, ';size=.*\$', '') AS SeqID,
        TRY_CAST(regexp_extract(column0, ';size=([0-9]+)', 1) AS INTEGER) AS Abundance,
        column1 AS Sequence
      FROM read_csv(
        '/dev/stdin',
        header = false, delim = '\t',
        columns = {
          'column0': 'VARCHAR',
          'column1': 'VARCHAR'
        }
      )
    ) TO 'tmp_OTUs.parquet' (FORMAT PARQUET, COMPRESSION 'ZSTD', COMPRESSION_LEVEL 5);"

    echo -e "..Preparing OTU tables\\n"
    summarize_clustered_data.R \
      --seqtab         ${seqtab} \
      --uc             ${uc_parquet} \
      --otus           tmp_OTUs.parquet \
      --maxmeep        ${params.max_MEEP} \
      --recoversinglet ${params.recover_lowqsingletons} \
      --mergesamples   ${params.merge_replicates} \
      --threads        ${task.cpus}

    echo -e "..Removing temporary files\\n"
    rm tmp_OTUs.parquet
    """
}


// Summarize dereplicated data
process summarize_dereplicated_data {

    label "main_container"
    publishDir "${params.outdir}/04.PooledResults", mode: "${params.storagemode}"
    // cpus 4
  
    input:
      path(seqtab)          // Sequence tables in long format, parquet
      path(uc_derep)        // UC file from dereplication
      path(seqs_fasta)      // FASTA file with dereplicated sequences

    output:
      path "UC_Pooled.parquet", emit: uc
      path "OTU_table_wide.txt.gz", emit: otutabwide
      path "OTU_table_long.txt.gz", emit: otutablong
      path "OTU_table_wide.RData",  emit: otutabwider
      path "OTU_table_long.RData",  emit: otutablongr
      path "OTUs.fa.gz",            emit: seqs
      tuple val("${task.process}"), val('ucs'), eval('ucs --version | sed "s/ucs //"'), topic: versions
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'),  topic: versions
      tuple val("${task.process}"), val('data.table'), eval('Rscript -e "cat(as.character(packageVersion(\'data.table\')))"'),  topic: versions
      tuple val("${task.process}"), val('duckdb'), eval('duckdb --version | cut -d" " -f1 | sed "s/^v//"'), topic: versions
      tuple val("${task.process}"), val('seqkit'), eval('seqkit version | sed "s/seqkit v//"'), topic: versions

    script:
    """
    echo -e "Summarizing dereplicated data\\n"

    ## Parse UC file from dereplication
    echo -e "..Parsing dereplicated UC file"
    ucs --input ${uc_derep} --output UC_Pooled.parquet

    echo -e "..Converting dereplicated FASTA file to parquet format\\n"
    seqkit fx2tab -i -Q "${seqs_fasta}" \
      | duckdb -c "
    COPY (
      SELECT
        regexp_replace(column0, ';size=.*\$', '') AS SeqID,
        TRY_CAST(regexp_extract(column0, ';size=([0-9]+)', 1) AS INTEGER) AS Abundance,
        column1 AS Sequence
      FROM read_csv(
        '/dev/stdin',
        header = false, delim = '\t',
        columns = {
          'column0': 'VARCHAR',
          'column1': 'VARCHAR'
        }
      )
    ) TO 'tmp_Seqs.parquet' (FORMAT PARQUET, COMPRESSION 'ZSTD', COMPRESSION_LEVEL 5);"

    ## Summarize sequence abundance by OTU and sample
    echo -e "\\n..Summarizing sequence abundance by OTU and sample\\n"
    summarize_dereplicated_data.R \
      --seqtab         ${seqtab} \
      --uc             UC_Pooled.parquet \
      --seqs           tmp_Seqs.parquet \
      --maxmeep        ${params.max_MEEP} \
      --recoversinglet ${params.recover_lowqsingletons} \
      --mergesamples   ${params.merge_replicates} \
      --threads        ${task.cpus}

    echo -e "..Removing temporary files\\n"
    rm tmp_Seqs.parquet

    """
}


// Post-clustering curation
process lulu {

    label "main_container"

    publishDir "${params.outdir}/05.LULU", mode: "${params.storagemode}"
    // cpus 8

    input:
      path otu_table
      path sequences

    output:
      path "OTU_table_LULU.txt.gz",          emit: lulu
      path "LULU_match_list.txt.gz",         emit: matches
      path "LULU_merging_statistics.txt.gz", emit: stats
      path "OTUs_LULU.fa.gz",                emit: fasta
      tuple val("${task.process}"), val('mumu'), eval('mumu --version | head -n 1 | sed "s/mumu //"'), topic: versions
      tuple val("${task.process}"), val('vsearch'), eval('vsearch --version 2>&1 | head -n 1 | sed "s/vsearch //g" | sed "s/,.*//g" | sed "s/^v//" | sed "s/_.*//"'), topic: versions
      tuple val("${task.process}"), val('ripgrep'), eval('rg --version | head -1 | sed "s/ripgrep //"'), topic: versions

    script:
    """
    echo -e "Post-clustering curation with MUMU (C++ implementation of LULU)\\n"

    ## If Clustered.fa.gz used as input
    ## (but there are sequences excluded from the OTU table)
    # echo -e "Removing size annotations from sequence headers"
    # zcat ${sequences} \
    #   | sed -r '/^>/ s/;size=[0-9]+//g' \
    #   | gzip -${params.gzip_compression} > tmp_sequences.fa.gz


    ## MUMU similarity threshold is specified as % (e.g., 84.0)
    ## while VSEARCH requires a value in 0-1 range (e.g., 0.84)
    
    ## With bc
    # VSID=\$(echo "scale=4; x = ${params.lulu_match} / 100; if(x<1) print 0; x" | bc)
    
    ## With awk
    VSID=\$(awk -v a=${params.lulu_match} 'BEGIN { print(a/100) }')

    echo -e "VSEARCH similarity threshold: " "\$VSID"

    ## Prepare match list (+ remove size annotations)
    echo -e "Preparing match list\\n"
    vsearch \
      --usearch_global ${sequences} \
      --db             ${sequences} \
      --self \
      --id         "\$VSID" \
      --iddef      1 \
      --gapopen    ${params.vsearch_gapopen} \
      --gapext     ${params.vsearch_gapext } \
      --query_cov  0.9 \
      --userfields query+target+id \
      --maxaccepts 0 \
      --maxhits    ${params.lulu_maxhits} \
      --threads    ${task.cpus} \
      --userout    LULU_match_list.txt

    # Input otu_table  = tab-separated, samples in columns
    # Input match_list = tab-separated, OTU pairwise similarity scores


    echo -e "\\nUnpacking OTU table\\n"
    gunzip --stdout ${otu_table} > tmp_OTU_table.txt

    echo -e "\\nRunning MUMU\\n"
    mumu \
      --otu_table     tmp_OTU_table.txt \
      --match_list    LULU_match_list.txt \
      --new_otu_table OTU_table_LULU.txt \
      --log LULU_merging_statistics.txt \
      --threads                      ${task.cpus} \
      --minimum_match                ${params.lulu_match} \
      --minimum_ratio                ${params.lulu_ratio} \
      --minimum_ratio_type           ${params.lulu_ratiotype} \
      --minimum_relative_cooccurence ${params.lulu_relcooc}

    echo -e "..Compressing LULU-curated OTU table\\n"
    parallel -j 1 \
      "pigz -p ${task.cpus} -${params.gzip_compression} {}" \
      ::: "OTU_table_LULU.txt" "LULU_merging_statistics.txt" "LULU_match_list.txt"

    echo -e "..LULU done\\n"

    echo -e "\\nPreparing sequence subset\\n"

    echo -e "..Extracting OTU IDs\\n"
    zcat OTU_table_LULU.txt.gz \
      | awk 'NR > 1 {print \$1}' \
      > curated_OTU_ids.txt

    echo -e "..Extracting sequences\\n"
    rg -z -A 1 \
      -f curated_OTU_ids.txt \
      --context-separator "" \
      --threads ${task.cpus} \
      ${sequences} \
    | sed '/^\$/d' \
    | gzip -${params.gzip_compression} \
    > OTUs_LULU.fa.gz

    ## Remove temporary files
    echo -e "\\nAll done!\\n"
    echo -e "Removing temporary files\\n"
    # rm tmp_sequences.fa.gz
    rm tmp_OTU_table.txt curated_OTU_ids.txt

    """
}

// LULU merging statistics format:
// 1.  `query_otu_name` - name of query OTU
// 2.  `parent_otu_name` - name of potential parent OTU
// 3.  `similarity_pct` - percentage of similarity (0 to 100)
// 4.  `query_total_abundance` - total abundance of the query OTU (sum through all samples)
// 5.  `parent_total_abundance` - total abundance of the potential parent OTU (sum through all samples)
// 6.  `query_overlap_abundance` - overlap abundance of the query OTU (sum through all samples where the potential parent OTU is also present)
// 7.  `parent_overlap_abundance` - overlap abundance of the potential parent OTU (sum through all samples where the query OTU is also present)
// 8.  `query_incidence` - incidence of the query OTU (number of samples where the query OTU is present)
// 9.  `parent_incidence` - incidence of the potential parent OTU (number of samples where the potential parent OTU is present)
// 10. `both_incidence` - incidence of the potential parent OTU (number of samples where both the potential parent OTU and the query OTU are present)
// 11. `smallest_abundance_ratio` - smallest abundance ratio (for each sample, compute the abundance of the potential parent OTU divided by the abundance of the query OTU)
// 12. `sum_abundance_ratios` - sum of the abundance ratios
// 13. `avg_abundance_ratio` - average value of abundance ratios
// 14. `smallest_nonnull_ratio` - smallest non-null abundance ratio (exclude ratios for samples where the query OTU is present but not the potential parent OTU)
// 15. `avg_nonnull_ratio` - average value of non-null abundance ratios (exclude ratios for samples where the query OTU is present but not the potential parent OTU)
// 16. `largest_ratio` - largest ratio value
// 17. `relative_cooccurrence` - relative co-occurence value (number of samples where both the potential parent OTU and the query OTU are present divided by the number of samples where the query OTU is present)
// 18. `status` - status: 'accepted' or 'rejected'
//     The potential parent OTU is either accepted as a parent, or rejected



// Prepare rRNA parts and sequence qualities of a Step-1 run (for the export of rRNA parts of OTUs)
// (convert rRNA parts from older NextITS versions to Parquet, summarize sequence qualities by hash)
process rrna_parts_prep {

    label "main_container"
    // cpus 4

    tag "${run_id}"

    input:
      tuple val(run_id), val(parts_mode), val(region_col), path(parts, stageAs: "parts/*"), path(quals, stageAs: "quals/*")

    output:
      path "${run_id}.parts.parquet", emit: parts, optional: true
      path "${run_id}.quals.parquet", emit: quals, optional: true
      tuple val("${task.process}"), val('duckdb'), eval('duckdb --version | cut -d" " -f1 | sed "s/^v//"'), topic: versions
      tuple val("${task.process}"), val('seqkit'), eval('seqkit version | sed "s/seqkit v//"'), topic: versions

    script:
    def memoryArg = task.memory ? "-m ${(task.memory.toMega() * 0.8) as long}MB" : ""
    def qualsArg  = quals.name.endsWith("NO_QUALS") ? "" : "-q ${quals}"
    """
    rrna_parts_prep.sh \
      -r ${run_id} \
      -p ${parts_mode} \
      -i parts \
      -c ${region_col} \
      ${qualsArg} \
      -t ${task.cpus} \
      ${memoryArg}
    """
}


// Export rRNA parts (SSU, ITS1, 5.8S, ITS2, LSU) and full-length sequences of OTU representatives
process rrna_parts {

    label "main_container"
    // cpus 4

    publishDir(
      path: "${params.outdir}",
      mode: "${params.storagemode}",
      saveAs: { filename -> filename.startsWith("LULU_") ? "05.LULU/rRNA_parts/${filename - ~/^LULU_/}" : "04.PooledResults/rRNA_parts/${filename}" }
    )

    input:
      path(parts, stageAs: "parts/*")
      path(quals, stageAs: "quals/*")
      path(runs)                         // Step-1 run info
      path(seqtab)                       // Sequence tables in long format
      path(uc_parquet)                   // Sequence membership
      path(otus_fasta)                   // OTU sequences
      path(lulu_otutab)                  // LULU-curated OTU table (or `no_lulu`)
      path(lulu_stats)                   // LULU merging statistics (or `no_lulustats`)
      val(rep_type)                      // Description of representative sequences

    output:
      path "*.fa.gz",                    emit: fasta, optional: true
      path "rRNA_parts.parquet",         emit: parts
      path "LULU_rRNA_parts.parquet",    emit: lulu_parts, optional: true
      path "rRNA_parts_summary.tsv",     emit: summary
      path "README_rRNA_parts.txt",      emit: readme
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'),  topic: versions
      tuple val("${task.process}"), val('data.table'), eval('Rscript -e "cat(as.character(packageVersion(\'data.table\')))"'),  topic: versions
      tuple val("${task.process}"), val('duckdb'), eval('Rscript -e "cat(as.character(packageVersion(\'duckdb\')))"'), topic: versions

    script:
    def memoryArg = task.memory ? "--memory ${(task.memory.toMega() * 0.8) as long}MB" : ""
    def luluOtus  = lulu_otutab.name == "no_lulu"      ? "NA" : lulu_otutab
    def luluStats = lulu_stats.name  == "no_lulustats" ? "NA" : lulu_stats
    """
    echo -e "Exporting rRNA parts of OTU representatives\\n"

    extract_rrna_parts.R \
      --otus      ${otus_fasta} \
      --uc        ${uc_parquet} \
      --seqtab    ${seqtab} \
      --parts     parts \
      --quals     quals \
      --runs      ${runs} \
      --luluotus  ${luluOtus} \
      --lulustats ${luluStats} \
      --reptype   "${rep_type}" \
      --threads   ${task.cpus} \
      ${memoryArg}
    """
}




// Auto documentation of analysis procedures
// (generate narrative description of methods)
process document_analysis_s2 {

    label "main_container"

    publishDir "${params.tracedir}", mode: 'copy', overwrite: true
    // cpus 1

    input:
      path versions       // "software_versions.yml"
      path params         // "pipeline_params.tsv"

    output:
      path "README_Step2_Methods.txt",  emit: docs


    script:
    """
    echo -e "Descriptive summary generation\n"

    document_s2.R \
      ${versions} \
      ${params} \
      README_Step2_Methods.txt

    """
}


// HTML run report for Step-2
process render_report_s2 {

    label "main_container"

    publishDir "${params.outdir}/06.Report", mode: "${params.storagemode}"
    // cpus 2

    input:
      path otutab
      path otus
      path lulu_otutab
      path lulu_stats
      path uc_pooled
      path taxonomy       // OTU_taxonomy.txt.gz (or `no_taxonomy`)
      path versions
      path params_tsv
      path methods
      path command, stageAs: "execution_command.txt"
      path logo,    stageAs: "nextits_logo.svg"
      path lib,     stageAs: "report_lib.R"
      path assets,  stageAs: "report_assets"
      val  stamp

    output:
      path "Step2_report.html",  emit: html
      path "Step2_summary.tsv",  emit: summary
      path "MultiQC/*",          emit: mqc, optional: true

    script:
    """
    echo -e "Rendering Step-2 HTML report\\n"

    render_report_s2.R \
      --otutab       ${otutab} \
      --otus         ${otus} \
      --lulu-otutab  ${lulu_otutab} \
      --lulu-stats   ${lulu_stats} \
      --uc-pooled    ${uc_pooled} \
      --taxonomy     ${taxonomy} \
      --params       ${params_tsv} \
      --versions     ${versions} \
      --methods      ${methods} \
      --command      execution_command.txt \
      --logo         nextits_logo.svg \
      --trace-stamp  "${stamp}" \
      --assets       report_assets \
      --out          Step2_report.html \
      --summary-tsv  Step2_summary.tsv

    ## Side output for users who aggregate whole projects with MultiQC.
    echo -e "\\nExporting MultiQC custom-content files\\n"

    write_mqc.R \
      --otu-summary  Step2_summary.tsv \
      --versions     ${versions} \
      --outdir       MultiQC
    """
}




// Step-2 workflow
workflow S2 {

    run_lulu = params.lulu

    // Find quality-filtered sequence tables
    def base = params.data_path
    def singleParquet = file("${base}/07_SeqTable/Seqs.parquet")
    
    if( singleParquet.exists() ) {
        log.info "Single-library analysis"
        ch_seqtabs = channel.value([ singleParquet ])
    } else {
        log.info "Multi-library analysis"
        ch_seqtabs = channel.fromPath(
          "${base}/*/07_SeqTable/Seqs.parquet",
          checkIfExists: true,
          maxDepth: 2).collect()
    }

    // Step-1 runs (rRNA parts and sequence qualities, for the export of rRNA parts of OTUs)
    def s1runs = params.rrna_parts ? step1Runs(base) : []

    // Aggregate sequences, remove de novo chimeras
    aggregate_sequences(ch_seqtabs)

    // Pool and dereplicate all sequences
    dereplication(aggregate_sequences.out.seqs)
    derep_ch   = dereplication.out.derep
    derepuc_ch = dereplication.out.derep_uc


    // // Pool and dereplicate all sequences
    // if(params.alignment_penalties == "UNITE"){
    //   // Clustering-based dereplication, allowing for a slight length variation of sequences 
    //   dereplication_unite(ch_seqs)
    //   derep_ch   = dereplication_unite.out.derep
    //   derepuc_ch = dereplication_unite.out.derep_uc
    // }
    // if(params.alignment_penalties == "default"){
    //   // Fast, hash-based dereiplication
    //   dereplication(ch_seqs)
    //   derep_ch   = dereplication.out.derep
    //   derepuc_ch = dereplication.out.derep_uc
    // }
    // 
    // NB. In case with large number of sequences, UNITE-style dereplication is extremly slow.
    // Probably, it is possible to improve the speed, by using two steps:
    //   hash-based dereplication first, then additional round of clustering-based derep.
    // But it would add extra complexity to manage and combine two UC files.

    // Prepare sequence table based on dereplicated sequences
    // (no clustering, pre-clustering, or denoising)
    if(params.preclustering == "none" & params.clustering == "none"){

      summarize_dereplicated_data(
        aggregate_sequences.out.seqs_parquet,
        derepuc_ch,
        derep_ch
      )

      ch_s2_otutab    = summarize_dereplicated_data.out.otutablong
      ch_s2_otus      = summarize_dereplicated_data.out.seqs
      ch_s2_uc        = summarize_dereplicated_data.out.uc
      ch_s2_lulu      = file("no_lulu")
      ch_s2_lulustats = file("no_lulustats")
    
    } else {

    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        Clustering / pre-clustering / denoising   with optional chunking
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

    // No chunking (process all sequences at once)
    if(!chunkingEnabled(params.chunking_n)){

      CLUSTERING(derep_ch, channel.empty())  // second channel is used for DADA2

      preclustuc_ch = CLUSTERING.out.preclustuc_ch
      cluster_ch    = CLUSTERING.out.cluster_ch
      clustuc_ch    = CLUSTERING.out.clustuc_ch

    } else {
    // Chunking (process sequences in N chunks)

      // Groupd sequences into clusters
      linclust(derep_ch)

      // Bucketize sequence clusters into chunks
      bucketize(derep_ch, linclust.out.db_clu)
      all_buckets_ch = bucketize.out.buckets
      buckets_ch     = all_buckets_ch.flatten()

      // For DADA2, prepare shared error model for all chunks
      if(params.preclustering == "dada2" && params.dada2_error_estimation == "shared"){
        
        prepare_dada2_error_subset(all_buckets_ch)
        
        shared_dada2_input_ch = prepare_dada2_error_subset.out.subset
          .map { subset_file -> tuple(subset_file.baseName, subset_file) }
        
        if(params.dada2_engine == "dada2"){
          dada2_error_est(shared_dada2_input_ch)
          CLUSTERING(buckets_ch, dada2_error_est.out.error_model)
        } else if(params.dada2_engine == "papa2"){
          papa2_error_est(shared_dada2_input_ch)
          CLUSTERING(buckets_ch, papa2_error_est.out.error_model)
        }
      
      } else {
        CLUSTERING(buckets_ch, channel.empty())
      }

      // collect UC and FASTA files from all chunks
      preclustuc_chunks = CLUSTERING.out.preclustuc_ch.collect()
      preclustaf_chunks = CLUSTERING.out.preclustaf_ch.collect()
      cluster_chunks    = CLUSTERING.out.cluster_ch.collect()
      clustuc_chunks    = CLUSTERING.out.clustuc_ch.collect()

      // Merge buckets into a single file
      merge_buckets(
        preclustuc_chunks,
        preclustaf_chunks,
        cluster_chunks,
        clustuc_chunks)

      cluster_ch    = merge_buckets.out.cluster_ch
      clustuc_ch    = merge_buckets.out.clustuc_ch
      preclustuc_ch = merge_buckets.out.preclustuc_ch.ifEmpty(file('NoPrecluster'))

      // Merge OTU taxonomy tables from OptimOTU
      if (params.clustering == "optimotu") {
        merge_optimotu_taxonomy(CLUSTERING.out.optimotu_tax_ch.collect())
      }

    }


    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        Result processing
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */

 
    // Pool UC files
    merge_uc(
     derepuc_ch,       // UC file with dereplication info
     preclustuc_ch,    // UC file with pre-clustering or denoising (optional)
     clustuc_ch        // UC file with OTU clustering info
    )

    // Summarize sequence abundances by OTU and sample
    summarize(
     aggregate_sequences.out.seqs_parquet,  // Step-1 sequnece tables in long format with de novo chimeras removed
     merge_uc.out.uc,                       // Combined UC files with sequence membership info
     cluster_ch                             // FASTA file with OTUs
    )

    // Post-clustering curation with LULU
    if ( run_lulu ) {
      lulu(
        summarize.out.otutabwide,
        summarize.out.seqs
        // cluster_ch        // In the Clustered.fa.gz, there are seqs excluded from OTU table
      )
      ch_s2_lulu      = lulu.out.lulu
      ch_s2_lulustats = lulu.out.stats
    } else {
      ch_s2_lulu      = file("no_lulu")
      ch_s2_lulustats = file("no_lulustats")
    }

    ch_s2_otutab = summarize.out.otutablong
    ch_s2_otus   = summarize.out.seqs
    ch_s2_uc     = merge_uc.out.uc

  } // end of preclustering == "none" & clustering == "none"


  // Export rRNA parts and full-length sequences of OTU representatives
  if( params.rrna_parts ){

    step1RunsDebug(s1runs).each { msg -> log.debug msg }
    step1RunsWarnings(s1runs).each { msg -> log.warn msg }
    step1RunsInfo(s1runs).each { msg -> log.info msg }
    def s1runs_parts = s1runs.findAll { r -> r.parts_mode != "none" || r.quals }

    if( s1runs_parts ){

      ch_s1runs = channel.fromList(s1runs_parts)
        .map { r -> tuple(r.id, r.parts_mode, r.region_col, r.parts ?: file("NO_PARTS"), r.quals ?: file("NO_QUALS")) }

      rrna_parts_prep(ch_s1runs)

      ch_s1runs_tsv = channel.of(
          ["RunID", "its_region", "itsx_tool", "ITSx_partial", "region_column", "parts", "qualities", "path"].join("\t")
        ).concat(
          channel.fromList(s1runs).map { r ->
            [r.id, r.its_region, r.itsx_tool, r.ITSx_partial, r.region_col, r.parts_mode, r.quals ? "yes" : "no", r.dir].join("\t")
          })
        .collectFile(name: "rRNA_runs.tsv", newLine: true, sort: false)

      rrna_parts(
        rrna_parts_prep.out.parts.collect().ifEmpty(file("NO_PARTS")),
        rrna_parts_prep.out.quals.collect().ifEmpty(file("NO_QUALS")),
        ch_s1runs_tsv,
        aggregate_sequences.out.seqs_parquet,
        ch_s2_uc,
        ch_s2_otus,
        ch_s2_lulu,
        ch_s2_lulustats,
        representativesDescription(params)
      )

    }
  }


  // Taxonomic annotation of OTUs
  // (the LULU-curated OTUs are a subset of all OTUs, so one classification covers both)
  if( params.tax_db ){
    def taxdb = taxDb(params)
    TAXONOMY(
      ch_s2_otus,
      ch_s2_lulu,
      file(taxdb.reference))
    ch_s2_tax    = TAXONOMY.out.table
    ch_taxdb_tsv = channel.fromList(taxDbParamsRows(taxdb))
  } else {
    ch_s2_tax    = file("no_taxonomy")
    ch_taxdb_tsv = channel.empty()
  }


  // Dump the software versions to a file
  ch_versions_yml = software_versions_to_yaml(channel.topic('versions'))
      .collectFile(
          storeDir: "${params.tracedir}",
          name:     'software_versions.yml',
          sort:     true,
          newLine:  true
      )

  // Add the resolved OptimOTU reference set (for the methods text and the report)
  if (params.clustering == "optimotu") {
    def refset = optimotuRefset(params)
    ch_refset_tsv = channel.of(
      "optimotu_refset.id\t${refset.id}",
      "optimotu_refset.citation\t${(refset.manifest.citation ?: '').replace('\t', ' ')}")
  } else {
    ch_refset_tsv = channel.empty()
  }

  // Dump the parameters to a file
  ch_params_tsv = dumpParamsTsv()
    .mix(ch_refset_tsv)
    .mix(ch_taxdb_tsv)
    .collectFile(
        storeDir: "${params.tracedir}",
        name:     "pipeline_params.tsv",
        sort:     true,
        newLine:  true
    )

  // Record the exact `nextflow run` invocation, for the report and for the record
  ch_command_txt = channel.of(workflow.commandLine)
    .collectFile(
        storeDir: "${params.tracedir}",
        name:     "execution_command.txt",
        newLine:  true
    )

  // Auto documentation of analysis procedures
  document_analysis_s2(
    ch_versions_yml,
    ch_params_tsv)

  render_report_s2(
    ch_s2_otutab,
    ch_s2_otus,
    ch_s2_lulu,
    ch_s2_lulustats,
    ch_s2_uc,
    ch_s2_tax,
    ch_versions_yml,
    ch_params_tsv,
    document_analysis_s2.out.docs,
    ch_command_txt,
    file("${projectDir}/images/NextITS_logo.svg"),
    file("${projectDir}/bin/report_lib.R"),
    file("${projectDir}/assets/report"),
    params.trace_timestamp)

}


// Description of representative sequences of OTUs (for the README of rRNA parts)
def representativesDescription(params) {

    def precl = [
        "unoise":      "UNOISE-denoised sequences (ASVs)",
        "dada2":       (params.dada2_engine == "dada2" ? "DADA2" : "PAPA2") + "-denoised sequences (ASVs)",
        "swarm_d1":    "SWARM (d = 1) clusters",
        "homopolymer": "homopolymer-corrected sequences"
        ][params.preclustering]

    def clust = [
        "vsearch":  "VSEARCH OTUs (${params.otu_id} similarity)",
        "swarm":    "SWARM clusters (d = ${params.swarm_d})",
        "optimotu": "OptimOTU clusters (taxon-specific thresholds)"
        ][params.clustering]

    def res
    if( clust && precl ){
      res = "${clust} of ${precl}"
    } else if( clust ){
      res = "${clust} of dereplicated sequences"
    } else if( precl ){
      res = precl.capitalize()
    } else {
      res = "Dereplicated sequences"
    }
    if( chunkingEnabled(params.chunking_n) ){
      res = res + ", with chunking"
    }
    return res
}

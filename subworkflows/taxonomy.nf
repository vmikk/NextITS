// Build a sintaxer index of the reference database
process tax_index {

    label "optimotu"
    tag "${db.name}"
    // cpus 1   (index building is single-threaded)

    input:
      path db              // SINTAX-formatted FASTA (plain, gzip, or zstd)

    output:
      path "reference.stx",  emit: index
      path "index_info.txt", emit: info

    script:
    """
    echo -e "Building sintaxer index of the reference database\\n"
    sintaxer index ${db} --output reference.stx

    ## sintaxer creates the index with 0600 permissions
    chmod 0644 reference.stx

    ## Index metadata (number of references annotated at each rank, used to define the rank columns)
    sintaxer inspect reference.stx > index_info.txt
    cat index_info.txt
    """
}


// Classify OTU sequences
process tax_classify {

    label "optimotu"
    // cpus 8

    input:
      path otus            // OTUs.fa.gz
      path index           // reference.stx

    output:
      path "sintaxer.tsv", emit: raw
      tuple val("${task.process}"), val('sintaxer'), eval("sintaxer --version | sed 's/^sintaxer //'"), topic: versions

    script:
    """
    echo -e "Taxonomic classification of OTUs with sintaxer\\n"
    sintaxer classify ${otus} \
      --db      ${index} \
      --output  sintaxer.tsv \
      --threads ${task.cpus} \
      --seed    1 \
      --cutoff  ${params.tax_cutoff} \
      --strand  ${params.tax_strand}
    """
}


// Per-OTU taxonomy table
process tax_table {

    label "main_container"
    // cpus 1

    publishDir(
      path: "${params.outdir}",
      mode: "${params.storagemode}",
      saveAs: { filename -> filename.endsWith("_LULU.txt.gz") ? "05.LULU/${filename}" : "04.PooledResults/${filename}" }
    )

    input:
      path raw             // sintaxer.tsv
      path info            // index_info.txt
      path lulu_otutab     // OTU_table_LULU.txt.gz (or `no_lulu`)

    output:
      path "OTU_taxonomy.txt.gz",      emit: table
      path "OTU_taxonomy_LULU.txt.gz", emit: lulu_table, optional: true
      tuple val("${task.process}"), val('R'), eval('Rscript -e "cat(R.version.string)" | sed "s/R version //" | cut -d" " -f1'), topic: versions
      tuple val("${task.process}"), val('data.table'), eval('Rscript -e "cat(as.character(packageVersion(\'data.table\')))"'), topic: versions

    script:
    def luluArg = lulu_otutab.name == "no_lulu" ? "NA" : lulu_otutab
    """
    echo -e "Preparing the taxonomy table\\n"

    taxonomy_table.R \
      --raw      ${raw} \
      --info     ${info} \
      --lulu     ${luluArg} \
      --out      OTU_taxonomy.txt.gz \
      --lulu-out OTU_taxonomy_LULU.txt.gz \
      --threads  ${task.cpus}
    """
}


workflow TAXONOMY {

    take:
      otus           // OTU sequences (OTUs.fa.gz)
      lulu_otutab    // LULU-curated OTU table (or `no_lulu`)
      db             // reference database (SINTAX-formatted FASTA)

    main:
      tax_index(db)
      tax_classify(otus, tax_index.out.index)
      tax_table(tax_classify.out.raw, tax_index.out.info, lulu_otutab)

    emit:
      table      = tax_table.out.table
      lulu_table = tax_table.out.lulu_table
}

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


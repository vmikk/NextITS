
/*
 * Locate and check the database given with `--tax_db`
 * Returns [id, title, database, version, region, citations, reference, dir, kind],
 * or [error: message] if the database can not be used
 */
def resolveTaxDb(params) {

    def value = params.tax_db?.toString()?.trim()
    if (!value) {
        return [error: "No taxonomy database given (`--tax_db`)."]
    }

    def dir       = null
    def reference = null
    def manifest  = [:]
    def kind

    def given = file(value)
    if (given.isDirectory()) {
        dir  = given
        kind = 'folder'
    } else if (given.exists()) {
        reference = given
        kind = 'fasta'
    } else if (value.contains('/') || value ==~ /(?i).+\.(fa|fasta|fna)(\.gz|\.zst)?$/) {
        return [error: "Taxonomy database not found: ${value}"]
    } else {
        def base = params.db_dir ?: System.getenv('NEXTITS_DB_DIR')
        if (!base) {
            return [error: "Cannot locate taxonomy database `${value}`: set `--db_dir` (or the NEXTITS_DB_DIR environment variable) to the folder with reference databases, or give the path to a database folder or to a SINTAX-formatted FASTA file with `--tax_db`."]
        }
        dir = file("${base}/taxonomy/${value}")
        if (!dir.isDirectory()) {
            def available = files("${base}/taxonomy/*", type: 'dir').collect { d -> d.name }.sort()
            return [error: "Taxonomy database `${value}` not found in ${base}/taxonomy/ (available: ${available ? available.join(', ') : 'none'})."]
        }
        kind = 'id'
    }

    // Database folder: manifest and the reference FASTA
    if (dir) {
        def manifest_file = dir.resolve('manifest.json')
        if (!manifest_file.exists()) {
            return [error: "Taxonomy database folder has no manifest.json: ${dir}"]
        }
        try {
            manifest = new groovy.json.JsonSlurper().parseText(manifest_file.text)
        } catch (Exception e) {
            return [error: "Can not read ${manifest_file}: ${e.message}"]
        }
        if (manifest.classifier && manifest.classifier != 'sintaxer') {
            return [error: "Taxonomy database ${dir} is for classifier `${manifest.classifier}`; only `sintaxer` is supported."]
        }
        reference = dir.resolve(manifest.reference ?: 'reference.sintax.fasta.gz')
        if (!reference.exists()) {
            return [error: "Taxonomy database ${dir} is incomplete, missing: ${reference}"]
        }
    }

    // Follow symlinks (containers mount only the paths of the staged files, not the targets of the links)
    try {
        reference = reference.toRealPath()
    } catch (Exception _e) { }

    def header_error = checkSintaxHeader(reference)
    if (header_error) {
        return [error: header_error]
    }

    // Citation: a string or a list of strings
    def citations = manifest.citation instanceof List ? manifest.citation : [manifest.citation]
    citations = citations.findAll { c -> c }.collect { c -> c.toString() }

    return [
        id:        (manifest.id ?: (dir ? dir.name : reference.name)).toString(),
        title:     (manifest.title ?: (kind == 'fasta' ? "User-supplied database (${reference.name})" : '')).toString(),
        database:  (manifest.database ?: '').toString(),
        version:   (manifest.database_version ?: '').toString(),
        region:    (manifest.region ?: '').toString(),
        citations: citations,
        reference: reference.toString(),
        dir:       dir ? dir.toString() : null,
        kind:      kind
    ]
}

// Same as resolveTaxDb, but stops the run if the database can not be used
def taxDb(params) {
    def db = resolveTaxDb(params)
    if (db.error) {
        error(db.error)
    }
    return db
}

/*
 * Check that the first record of a FASTA file has a SINTAX-style header (`;tax=`)
 * Returns an error message, or null (also for zstd-compressed files, which are not checked here)
 */
def checkSintaxHeader(path) {
    def first
    try {
        first = firstLine(path)
    } catch (Exception e) {
        return "Can not read taxonomy database ${path}: ${e.message}"
    }
    if (first.zstd) {
        return null
    }
    if (first.line == null) {
        return "Taxonomy database is empty: ${path}"
    }
    if (!first.line.startsWith('>')) {
        return "Taxonomy database is not a FASTA file: ${path}"
    }
    if (!first.line.contains(';tax=')) {
        return "Taxonomy database ${path} is not in SINTAX format, the first header has no `;tax=` annotation: ${first.line.take(100)}"
    }
    return null
}

// First non-empty line of a plain or gzip-compressed file ([zstd: true] for zstd-compressed files)
def firstLine(path) {
    return path.withInputStream { raw ->
        def stream = new BufferedInputStream(raw)
        stream.mark(4)
        def magic = (1..4).collect { _i -> stream.read() }    // -1 at the end of file
        stream.reset()
        if (magic == [0x28, 0xb5, 0x2f, 0xfd]) {
            return [zstd: true]
        }
        def input = magic[0..1] == [0x1f, 0x8b] ? new java.util.zip.GZIPInputStream(stream) : stream
        def reader = new BufferedReader(new InputStreamReader(input))
        def line = reader.lines().filter { l -> !l.trim().isEmpty() }.findFirst().orElse(null)
        return [zstd: false, line: line]
    }
}

// Rows for `pipeline_params.tsv` (used in the methods text and in the report)
// (multiple citations are separated by ` | `)
def taxDbParamsRows(db) {
    return [
        "tax_db.id\t${tsvValue(db.id)}",
        "tax_db.title\t${tsvValue(db.title)}",
        "tax_db.version\t${tsvValue(db.version)}",
        "tax_db.region\t${tsvValue(db.region)}",
        "tax_db.citation\t${db.citations.collect { c -> tsvValue(c) }.join(' | ')}",
        "tax_db.file\t${tsvValue(db.reference)}"
    ]
}

// Value for a `key<TAB>value` line (no tabs or line breaks)
def tsvValue(v) {
    return (v ?: '').toString().replaceAll(/[\t\r\n]+/, ' ').trim()
}

/*
 * Warnings if the database region does not match the rRNA region used in Step-1
 * (`runs` = output of `step1Runs`; runs without Step-1 parameters and `--its_region none` are not checked)
 */
def taxDbRegionWarnings(db, runs) {
    def region = (db.region ?: '').toString().toUpperCase()
    def its    = ["full", "ITS1", "ITS2", "ITS1_5.8S_ITS2"]
    def mismatch
    if (region.startsWith('ITS')) {
        mismatch = ["SSU", "LSU"]
    } else if (region.startsWith('SSU')) {
        mismatch = its + ["LSU"]
    } else if (region.startsWith('LSU')) {
        mismatch = its + ["SSU"]
    } else {
        return []
    }
    def bad = runs.findAll { r -> r.params_known && r.its_region in mismatch }
    if (!bad) {
        return []
    }
    return [ "Taxonomy database `${db.id}` is for the ${db.region} region, but Step-1 was run with " +
        bad.collect { r -> "`--its_region ${r.its_region}` (${r.id})" }.join(", ") ]
}

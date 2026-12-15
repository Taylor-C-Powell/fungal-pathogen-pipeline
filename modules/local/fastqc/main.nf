/*
 * FASTQC: per-sample read quality report.
 * Written in the nf-core module style (meta map in, versions.yml out,
 * options passed through task.ext) so it can be swapped for the
 * official nf-core/modules version later without touching main.nf.
 */
process FASTQC {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::fastqc=0.12.1"
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip") , emit: zip
    path "versions.yml"            , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    // FastQC names its reports after the input file, so link each file
    // to a predictable sample-based name first. The links go on one line
    // so the script keeps its indentation and the heredoc below closes.
    def files  = [reads].flatten()
    def names  = files.size() == 1 ? ["${prefix}.fastq.gz"] : files.withIndex().collect { f, i -> "${prefix}_${i + 1}.fastq.gz" }
    def links  = [files, names].transpose().collect { src, dst -> "[ -e ${dst} ] || ln -s ${src} ${dst}" }.join('; ')
    """
    ${links}

    fastqc \\
        ${args} \\
        --threads ${task.cpus} \\
        ${names.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$( fastqc --version | sed '/FastQC v/!d; s/.*v//' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_fastqc.html ${prefix}_fastqc.zip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastqc: 0.12.1
    END_VERSIONS
    """
}

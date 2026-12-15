/*
 * FASTP: adapter and quality trimming with an HTML and JSON report.
 * nf-core module style: meta map in, trimmed reads plus reports out.
 */
process FASTP {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::fastp=0.23.4"
    container 'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.trim.fastq.gz"), emit: reads
    tuple val(meta), path("*.fastp.json")   , emit: json
    tuple val(meta), path("*.fastp.html")   , emit: html
    tuple val(meta), path("*.fastp.log")    , emit: log
    path "versions.yml"                     , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files  = [reads].flatten()
    def io     = meta.single_end
        ? "--in1 ${files[0]} --out1 ${prefix}.trim.fastq.gz"
        : "--in1 ${files[0]} --in2 ${files[1]} --out1 ${prefix}_1.trim.fastq.gz --out2 ${prefix}_2.trim.fastq.gz --detect_adapter_for_pe"
    // fastp allows at most 16 worker threads
    def threads = task.cpus > 16 ? 16 : task.cpus
    """
    fastp \\
        ${io} \\
        --json ${prefix}.fastp.json \\
        --html ${prefix}.fastp.html \\
        --thread ${threads} \\
        ${args} \\
        2> >(tee ${prefix}.fastp.log >&2)

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$( fastp --version 2>&1 | sed -e 's/fastp //g' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def outs   = meta.single_end ? "${prefix}.trim.fastq.gz" : "${prefix}_1.trim.fastq.gz ${prefix}_2.trim.fastq.gz"
    """
    for f in ${outs}; do echo "" | gzip > \$f; done
    touch ${prefix}.fastp.json ${prefix}.fastp.html ${prefix}.fastp.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: 0.23.4
    END_VERSIONS
    """
}

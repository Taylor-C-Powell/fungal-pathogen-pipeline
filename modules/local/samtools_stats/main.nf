/*
 * SAMTOOLS_STATS: mapping summary for one sorted, indexed BAM.
 * flagstat gives the headline mapping and pairing rates; stats gives the
 * full report (insert sizes, error rate, coverage) that MultiQC can read.
 */
process SAMTOOLS_STATS {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::htslib=1.25 bioconda::samtools=1.25"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.flagstat"), emit: flagstat
    tuple val(meta), path("*.stats")   , emit: stats
    path "versions.yml"                , emit: versions

    script:
    def args   = task.ext.args  ?: ''   // samtools flagstat options
    def args2  = task.ext.args2 ?: ''   // samtools stats options
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    samtools flagstat \\
        ${args} \\
        --threads ${task.cpus} \\
        ${bam} \\
        > ${prefix}.flagstat

    samtools stats \\
        ${args2} \\
        --threads ${task.cpus} \\
        ${bam} \\
        > ${prefix}.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$( samtools --version | sed -n '1s/^samtools //p' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.flagstat ${prefix}.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: 1.25
    END_VERSIONS
    """
}

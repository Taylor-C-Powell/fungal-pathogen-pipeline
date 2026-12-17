/*
 * MINIMAP2_ALIGN: map trimmed short reads to a reference genome,
 * then coordinate-sort and index the alignments with samtools.
 * nf-core module style: meta map in, sorted BAM, BAI and versions out.
 *
 * The container is the one nf-core/modules pins for minimap2/align,
 * which ships minimap2 and samtools together.
 */
process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::minimap2=2.30 bioconda::samtools=1.23.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/37/37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2/data' :
        'community.wave.seqera.io/library/minimap2_samtools:b09096fc890429ce' }"

    input:
    tuple val(meta), path(reads)
    path fasta

    output:
    tuple val(meta), path("*.sorted.bam")    , emit: bam
    tuple val(meta), path("*.sorted.bam.bai"), emit: bai
    path "versions.yml"                      , emit: versions

    script:
    def args   = task.ext.args  ?: ''   // minimap2 options, e.g. the -x sr preset
    def args2  = task.ext.args2 ?: ''   // samtools sort options
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files  = [reads].flatten()
    // A read group per sample, so variant callers downstream can tell isolates apart
    def rg     = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA"
    // samtools sort -@ counts extra threads beyond the main one
    def sort_threads = Math.max(task.cpus - 1, 1)
    """
    # Fail the task if minimap2 fails, not only if samtools sort does
    set -o pipefail

    minimap2 \\
        -a \\
        ${args} \\
        -t ${task.cpus} \\
        -R '${rg}' \\
        ${fasta} \\
        ${files.join(' ')} \\
        | samtools sort \\
            ${args2} \\
            -@ ${sort_threads} \\
            -o ${prefix}.sorted.bam \\
            -

    samtools index ${prefix}.sorted.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$( minimap2 --version )
        samtools: \$( samtools --version | sed -n '1s/^samtools //p' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.sorted.bam ${prefix}.sorted.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: 2.30
        samtools: 1.23.1
    END_VERSIONS
    """
}

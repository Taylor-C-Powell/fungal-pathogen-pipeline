/*
 * SAMTOOLS_FAIDX: index the reference FASTA (.fai), which GATK needs
 * next to the FASTA before it will read it.
 * Same pinned htslib/samtools container as SAMTOOLS_STATS.
 */
process SAMTOOLS_FAIDX {
    tag "${fasta}"
    label 'process_single'

    conda "bioconda::htslib=1.25 bioconda::samtools=1.25"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data' :
        'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4' }"

    input:
    path fasta

    output:
    path "*.fai"       , emit: fai
    path "versions.yml", emit: versions

    script:
    def args = task.ext.args ?: ''
    """
    samtools faidx ${args} ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$( samtools --version | sed -n '1s/^samtools //p' )
    END_VERSIONS
    """

    stub:
    """
    touch ${fasta}.fai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: 1.25
    END_VERSIONS
    """
}

/*
 * GATK4_MARKDUPLICATES: flag PCR and optical duplicate reads so they
 * don't count as independent evidence for a variant, then index the
 * marked BAM. Duplicates are flagged, not removed; HaplotypeCaller skips
 * them by default. The container ships GATK and samtools together.
 */
process GATK4_MARKDUPLICATES {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4-lite=4.7.0.0 bioconda::samtools=1.24"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/3b/3b33544fcc9268dad01801b928e566f1beaacd078b1d58d7904d7c6aa68eba9a/data' :
        'community.wave.seqera.io/library/gatk4-lite_samtools:9b6806e26dd32afe' }"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.markdup.bam")    , emit: bam
    tuple val(meta), path("*.markdup.bam.bai"), emit: bai
    tuple val(meta), path("*.metrics")        , emit: metrics
    path "versions.yml"                       , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.markdup.bam \\
        --METRICS_FILE ${prefix}.markdup.metrics \\
        --TMP_DIR . \\
        ${args}

    samtools index ${prefix}.markdup.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$( gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p' )
        samtools: \$( samtools --version | sed -n '1s/^samtools //p' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.markdup.bam ${prefix}.markdup.bam.bai ${prefix}.markdup.metrics

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.7.0.0
        samtools: 1.24
    END_VERSIONS
    """
}

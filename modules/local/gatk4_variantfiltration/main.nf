/*
 * GATK4_VARIANTFILTRATION: mark low-confidence calls in one isolate's VCF.
 *
 * Hard filters, not VQSR: VQSR needs a truth set of known variants, and no such
 * set exists for Candida auris. The thresholds live in conf/modules.config so
 * they can be tuned per run without touching this module. Calls are marked, not
 * dropped, so the raw call set stays auditable.
 */
process GATK4_VARIANTFILTRATION {
    tag "${meta.id}"
    label 'process_low'

    conda "bioconda::gatk4-lite=4.7.0.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ce/ce8f4142326abbb74e28b97633a200b09439c54480803343b1cf13dc19e51ae5/data' :
        'community.wave.seqera.io/library/gatk4-lite:4.7.0.0--79918b8b2632f4b1' }"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.filtered.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.filtered.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                           , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        VariantFiltration \\
        --variant ${vcf} \\
        --output ${prefix}.filtered.vcf.gz \\
        --reference ${fasta} \\
        --tmp-dir . \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$( gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p' )
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.filtered.vcf.gz
    touch ${prefix}.filtered.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.7.0.0
    END_VERSIONS
    """
}

/*
 * GATK4_HAPLOTYPECALLER: call SNPs and small indels for one isolate
 * against the reference, writing a bgzipped, indexed VCF.
 * Ploidy is set in conf/modules.config (--sample-ploidy 1, since
 * Candida auris is haploid), not here, so diploid species can reuse
 * the module.
 */
process GATK4_HAPLOTYPECALLER {
    tag "${meta.id}"
    label 'process_medium'

    conda "bioconda::gatk4-lite=4.7.0.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ce/ce8f4142326abbb74e28b97633a200b09439c54480803343b1cf13dc19e51ae5/data' :
        'community.wave.seqera.io/library/gatk4-lite:4.7.0.0--79918b8b2632f4b1' }"

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai
    path dict

    output:
    tuple val(meta), path("*.vcf.gz")    , emit: vcf
    tuple val(meta), path("*.vcf.gz.tbi"), emit: tbi
    path "versions.yml"                  , emit: versions

    script:
    def args      = task.ext.args ?: ''
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        HaplotypeCaller \\
        --input ${bam} \\
        --output ${prefix}.vcf.gz \\
        --reference ${fasta} \\
        --native-pair-hmm-threads ${task.cpus} \\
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
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.7.0.0
    END_VERSIONS
    """
}

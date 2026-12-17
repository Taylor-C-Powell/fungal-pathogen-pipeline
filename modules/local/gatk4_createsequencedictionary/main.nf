/*
 * GATK4_CREATESEQUENCEDICTIONARY: write the reference's sequence
 * dictionary (.dict), which GATK tools need next to the FASTA.
 * The container is the one nf-core/modules pins for gatk4.
 */
process GATK4_CREATESEQUENCEDICTIONARY {
    tag "${fasta}"
    label 'process_single'

    conda "bioconda::gatk4-lite=4.7.0.0"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/ce/ce8f4142326abbb74e28b97633a200b09439c54480803343b1cf13dc19e51ae5/data' :
        'community.wave.seqera.io/library/gatk4-lite:4.7.0.0--79918b8b2632f4b1' }"

    input:
    path fasta

    output:
    path "*.dict"      , emit: dict
    path "versions.yml", emit: versions

    script:
    def args      = task.ext.args ?: ''
    // Leave the JVM some headroom inside the task's memory
    def avail_mem = task.memory ? (task.memory.mega * 0.8).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M -XX:-UsePerfData" \\
        CreateSequenceDictionary \\
        --REFERENCE ${fasta} \\
        --OUTPUT ${fasta.baseName}.dict \\
        --TMP_DIR . \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: \$( gatk --version 2>&1 | sed -n 's/^The Genome Analysis Toolkit (GATK) v//p' )
    END_VERSIONS
    """

    stub:
    """
    touch ${fasta.baseName}.dict

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        gatk4: 4.7.0.0
    END_VERSIONS
    """
}

/*
 * RESISTANCE_REPORT: flag known antifungal resistance changes in one isolate.
 *
 * Reads the filtered calls, works out the amino acid change each one makes in
 * ERG11 and FKS1 using the reference GFF, and checks those changes against
 * assets/resistance_mutations.tsv. Writes a short Markdown report plus two TSVs:
 * every coding change in the two target genes, and the catalogued ones alone.
 *
 * The work is done by bin/resistance_report.py, which uses only the Python
 * standard library, so the step needs no annotation database to be built or
 * kept up to date.
 */
process RESISTANCE_REPORT {
    tag "${meta.id}"
    label 'process_single'

    conda "conda-forge::python=3.12"
    // The full python image, not -slim: Nextflow collects task metrics with ps,
    // which the slim image leaves out. Nothing here needs a bioinformatics
    // container, since the script is standard library only.
    container "python:3.12"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta
    path gff
    path catalog

    output:
    tuple val(meta), path("*.resistance.md")       , emit: report
    tuple val(meta), path("*.resistance.tsv")      , emit: hits
    tuple val(meta), path("*.target_variants.tsv") , emit: target_variants
    path "versions.yml"                            , emit: versions

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    resistance_report.py \\
        --vcf ${vcf} \\
        --fasta ${fasta} \\
        --gff ${gff} \\
        --catalog ${catalog} \\
        --sample ${meta.id} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed -n 's/^Python //p' )
        resistance_catalog: ${catalog}
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.resistance.md ${prefix}.resistance.tsv ${prefix}.target_variants.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12.0
        resistance_catalog: ${catalog}
    END_VERSIONS
    """
}

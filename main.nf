#!/usr/bin/env nextflow
/*
 * fungal-pathogen-pipeline
 *
 * Raw Illumina reads from fungal pathogen isolates -> read QC -> trimming
 * -> alignment to a reference genome -> mapping stats
 * -> duplicate marking -> haploid variant calling with GATK
 * -> variant filtering -> flagging known antifungal resistance changes
 *    in ERG11 and FKS1.
 */

include { FASTQC as FASTQC_RAW  } from './modules/local/fastqc'
include { FASTP                 } from './modules/local/fastp'
include { FASTQC as FASTQC_TRIM } from './modules/local/fastqc'
include { MINIMAP2_ALIGN        } from './modules/local/minimap2_align'
include { SAMTOOLS_STATS        } from './modules/local/samtools_stats'
include { SAMTOOLS_FAIDX                 } from './modules/local/samtools_faidx'
include { GATK4_CREATESEQUENCEDICTIONARY } from './modules/local/gatk4_createsequencedictionary'
include { GATK4_MARKDUPLICATES           } from './modules/local/gatk4_markduplicates'
include { GATK4_HAPLOTYPECALLER          } from './modules/local/gatk4_haplotypecaller'
include { GATK4_VARIANTFILTRATION        } from './modules/local/gatk4_variantfiltration'
include { RESISTANCE_REPORT              } from './modules/local/resistance_report'

workflow {
    if (!params.input) {
        error "Missing --input. Pass a samplesheet CSV with columns sample,fastq_1,fastq_2 (see assets/samplesheet_example.csv)."
    }
    def samplesheet = file(params.input, checkIfExists: true)

    log.info """
    fungal-pathogen-pipeline v${workflow.manifest.version}
    input  : ${samplesheet}
    fasta  : ${params.fasta ?: 'none (alignment and variant calling skipped)'}
    gff    : ${params.gff ?: 'none (resistance flagging skipped)'}
    outdir : ${params.outdir}
    """.stripIndent()

    ch_reads = channel
        .fromPath(samplesheet)
        .splitCsv(header: true, strip: true)
        .map { row -> parseSample(row, samplesheet.parent) }

    FASTQC_RAW(ch_reads)
    FASTP(ch_reads)
    FASTQC_TRIM(FASTP.out.reads)

    ch_versions = FASTQC_RAW.out.versions.first()
        .mix(FASTP.out.versions.first())

    // Alignment and variant calling run when a reference genome is given with --fasta
    if (params.fasta) {
        ch_fasta = channel.value(file(params.fasta, checkIfExists: true))

        MINIMAP2_ALIGN(FASTP.out.reads, ch_fasta)
        SAMTOOLS_STATS(MINIMAP2_ALIGN.out.bam.join(MINIMAP2_ALIGN.out.bai))

        // Reference indexes GATK expects next to the FASTA
        SAMTOOLS_FAIDX(ch_fasta)
        GATK4_CREATESEQUENCEDICTIONARY(ch_fasta)

        // Flag duplicate reads, then call variants per isolate
        GATK4_MARKDUPLICATES(MINIMAP2_ALIGN.out.bam)
        GATK4_HAPLOTYPECALLER(
            GATK4_MARKDUPLICATES.out.bam.join(GATK4_MARKDUPLICATES.out.bai),
            ch_fasta,
            SAMTOOLS_FAIDX.out.fai,
            GATK4_CREATESEQUENCEDICTIONARY.out.dict
        )

        // Mark low-confidence calls before anything reads them
        GATK4_VARIANTFILTRATION(
            GATK4_HAPLOTYPECALLER.out.vcf.join(GATK4_HAPLOTYPECALLER.out.tbi),
            ch_fasta,
            SAMTOOLS_FAIDX.out.fai,
            GATK4_CREATESEQUENCEDICTIONARY.out.dict
        )

        ch_versions = ch_versions
            .mix(MINIMAP2_ALIGN.out.versions.first())
            .mix(SAMTOOLS_STATS.out.versions.first())
            .mix(SAMTOOLS_FAIDX.out.versions)
            .mix(GATK4_CREATESEQUENCEDICTIONARY.out.versions)
            .mix(GATK4_MARKDUPLICATES.out.versions.first())
            .mix(GATK4_HAPLOTYPECALLER.out.versions.first())
            .mix(GATK4_VARIANTFILTRATION.out.versions.first())

        // Resistance flagging needs the annotation, to find ERG11 and FKS1
        if (params.gff && !params.skip_resistance) {
            ch_gff     = channel.value(file(params.gff, checkIfExists: true))
            ch_catalog = channel.value(file(params.resistance_catalog, checkIfExists: true))

            RESISTANCE_REPORT(
                GATK4_VARIANTFILTRATION.out.vcf.join(GATK4_VARIANTFILTRATION.out.tbi),
                ch_fasta,
                ch_gff,
                ch_catalog
            )

            ch_versions = ch_versions.mix(RESISTANCE_REPORT.out.versions.first())
        } else if (!params.skip_resistance) {
            log.warn "No --gff given, so ERG11 and FKS1 resistance changes were not flagged."
        }
    } else {
        log.warn "No --fasta given, so reads are trimmed but not aligned or variant called."
    }

    // One versions file per run for reproducibility
    ch_versions
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info")
}

/*
 * Turn one samplesheet row into [ meta, [ reads ] ].
 * Relative paths are resolved against the samplesheet's own folder,
 * so a samplesheet and its reads can move together.
 */
def parseSample(Map row, sheetDir) {
    if (!row.sample) {
        error "Samplesheet row has no sample name: ${row}"
    }
    if (!row.fastq_1) {
        error "Sample '${row.sample}' has no fastq_1"
    }
    def toFile = { String p ->
        def isAbsolute = p.startsWith('/') || p.contains('://')
        file(isAbsolute ? p : sheetDir.resolve(p).toString(), checkIfExists: true)
    }
    def singleEnd = !row.fastq_2
    def meta      = [id: row.sample, single_end: singleEnd]
    def reads     = singleEnd ? [toFile(row.fastq_1)] : [toFile(row.fastq_1), toFile(row.fastq_2)]
    return [meta, reads]
}

#!/usr/bin/env nextflow
/*
 * fungal-pathogen-pipeline
 *
 * Raw Illumina reads from fungal pathogen isolates -> read QC -> trimming.
 * Variant calling and antifungal resistance detection come next.
 */

include { FASTQC as FASTQC_RAW  } from './modules/local/fastqc'
include { FASTP                 } from './modules/local/fastp'
include { FASTQC as FASTQC_TRIM } from './modules/local/fastqc'

workflow {
    if (!params.input) {
        error "Missing --input. Pass a samplesheet CSV with columns sample,fastq_1,fastq_2 (see assets/samplesheet_example.csv)."
    }
    def samplesheet = file(params.input, checkIfExists: true)

    log.info """
    fungal-pathogen-pipeline v${workflow.manifest.version}
    input  : ${samplesheet}
    outdir : ${params.outdir}
    """.stripIndent()

    ch_reads = channel
        .fromPath(samplesheet)
        .splitCsv(header: true, strip: true)
        .map { row -> parseSample(row, samplesheet.parent) }

    FASTQC_RAW(ch_reads)
    FASTP(ch_reads)
    FASTQC_TRIM(FASTP.out.reads)

    // One versions file per run for reproducibility
    FASTQC_RAW.out.versions.first()
        .mix(FASTP.out.versions.first())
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

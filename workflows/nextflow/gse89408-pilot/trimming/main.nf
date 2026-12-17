nextflow.enable.dsl = 2

params.samplesheet = null
params.outdir = null
params.conda_exe = null
params.fastp_env = null

include { FASTP } from './modules/fastp'
include { POST_FASTQC } from './modules/post_fastqc'
include { MULTIQC } from './modules/multiqc'

workflow {

    reads = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            tuple(
                row.sample,
                file(row.r1, checkIfExists: true),
                file(row.r2, checkIfExists: true)
            )
        }

    FASTP(reads)

    POST_FASTQC(FASTP.out.reads)

    reports = POST_FASTQC.out.zips
        .flatten()
        .mix(FASTP.out.reports)
        .collect()
        .map { paths -> paths.sort { it.name } }

    MULTIQC(reports)
}

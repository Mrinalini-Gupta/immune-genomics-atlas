nextflow.enable.dsl = 2

params.samplesheet = null
params.outdir = null
params.conda_exe = null

include { FASTQC } from './modules/fastqc'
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

    FASTQC(reads)

    MULTIQC(
        FASTQC.out.zips.flatten().collect().map { paths -> paths.sort { it.name } }
    )
}

nextflow.enable.dsl = 2

params.samplesheet = null
params.index = null
params.outdir = null
params.conda_exe = null
params.salmon_env = null

include { SALMON_QUANT } from './modules/salmon_quant'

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

    index = Channel.value(
        file(params.index, checkIfExists: true)
    )

    SALMON_QUANT(reads, index)
}

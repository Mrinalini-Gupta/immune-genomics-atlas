nextflow.enable.dsl = 2

params.transcriptome = null
params.outdir = null
params.conda_exe = null
params.salmon_env = null

include { SALMON_INDEX } from './modules/salmon_index'

workflow {

    reference = Channel.fromPath(
        params.transcriptome,
        checkIfExists: true
    )

    SALMON_INDEX(reference)
}

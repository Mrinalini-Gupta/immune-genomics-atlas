process SALMON_QUANT {

    tag "$sample"

    cpus 2
    memory '5 GB'
    maxForks 1

    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(sample), path(r1), path(r2)
    path index

    output:
    tuple val(sample), path("${sample}"), emit: quant

    script:
    """
    "${params.conda_exe}" run --no-capture-output \
        -p "${params.salmon_env}" salmon quant \
        --index "${index}" \
        --libType A \
        --mates1 "${r1}" \
        --mates2 "${r2}" \
        --validateMappings \
        --seqBias \
        --gcBias \
        --threads ${task.cpus} \
        --output "${sample}"
    """
}

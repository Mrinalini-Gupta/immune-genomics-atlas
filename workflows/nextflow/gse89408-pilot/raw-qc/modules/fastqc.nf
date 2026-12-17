process FASTQC {

    tag "$sample"

    cpus 1
    memory '2 GB'
    maxForks 1

    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    path "*_fastqc.html", emit: html
    path "*_fastqc.zip", emit: zips

    script:
    """
    "${params.conda_exe}" run --no-capture-output \
        -n iga-ngs fastqc \
        --threads ${task.cpus} \
        --outdir . \
        "${r1}" "${r2}"
    """
}

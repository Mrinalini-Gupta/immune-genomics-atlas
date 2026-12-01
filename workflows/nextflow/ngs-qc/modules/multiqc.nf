process MULTIQC {

    tag "aggregate_fastqc"

    cpus 1
    memory '1 GB'



    input:
    path fastqc_reports

    output:
    path "multiqc", emit: report


    script:
    """
    conda run --no-capture-output \
        --name iga-ngs \
        multiqc \
        --module fastqc \
        --require-logs \
        --outdir multiqc \
        .
    """
}

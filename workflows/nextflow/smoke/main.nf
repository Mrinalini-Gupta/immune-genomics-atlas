nextflow.enable.dsl = 2

process SMOKE_TEST {

    cpus 1
    memory '256 MB'

    output:
    stdout

    script:
    """
    echo "ImmuneGenomics Atlas: Nextflow smoke test passed"
    """
}

workflow {
    SMOKE_TEST()
    SMOKE_TEST.out.view()
}

nextflow.enable.dsl = 2

include { FASTQC } from './modules/fastqc'
include { MULTIQC } from './modules/multiqc'

params.reads = null

workflow {

    main:

    if (!params.reads) {
        error "Required parameter: --reads"
    }

    reads_ch = channel.fromPath(
        params.reads,
        checkIfExists: true
    )

    FASTQC(reads_ch)

    MULTIQC(
        FASTQC.out.zip.collect()
    )

    publish:

    fastqc_zip = FASTQC.out.zip
    fastqc_html = FASTQC.out.html
    multiqc_report = MULTIQC.out.report
}

output {

    fastqc_zip {
        path 'fastqc'
        mode 'copy'
    }

    fastqc_html {
        path 'fastqc'
        mode 'copy'
    }

    multiqc_report {
        path '.'
        mode 'copy'
    }
}

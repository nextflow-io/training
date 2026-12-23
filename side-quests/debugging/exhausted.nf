#!/usr/bin/env nextflow

process PROCESS_FILES {
    input:
    val language
    val name

    output:
    path "${output_prefix}.txt"

    script:
    // Define variables in Groovy code before the script
    output_prefix = "${language}_${name}"
    def timestamp = new Date().format("yyyy-MM-dd")

    """
    echo "Processing ${name} on ${timestamp}" > ${output_prefix}.txt
    """
}

workflow {

    language_ch = channel.of('fr')
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')

    PROCESS_FILES(language_ch, input_ch)
}

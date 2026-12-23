#!/usr/bin/env nextflow

input_ch = channel.of('Mateo', 'Raphael', 'Celine')

process PROCESS_FILES {
    input:
    val name

    output:
    path "${name}_processed.txt"

    script:
    // Define variables in Groovy code before the script
    def output_prefix = "${name}_processed"
    def timestamp = new Date().format("yyyy-MM-dd")

    """
    echo "Processing ${name} on ${timestamp}" > ${output_prefix}.txt
    """
}

workflow {
    PROCESS_FILES(input_ch)
}

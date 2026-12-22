#!/usr/bin/env nextflow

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
    echo "Using undefined variable: ${undefined_var}" >> ${output_prefix}.txt  // ERROR: undefined_var not defined
    """
}

workflow {
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')
    PROCESS_FILES(input_ch)
}

#!/usr/bin/env nextflow

process PROCESS_FILES {
    input:
    val name

    output:
    path "${name}_output.txt"

    script:
    """
    prefix="${name}_output"
    echo "Processing ${name}" > ${prefix}.txt
    """
}

workflow {

    // Create input channel
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')

    // Call the process with the input channel
    PROCESS_FILES(input_ch)
}

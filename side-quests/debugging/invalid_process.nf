#!/usr/bin/env nextflow

process PROCESS_FILES {
    inputs:
    val name

    output:
    path "${name}_output.txt"

    script:
    """
    echo "Processing ${name}" > ${name}_output.txt
    """
}

workflow {

    // Create input channel
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')

    // Call the process with the input channel
    PROCESS_FILES(input_ch)
}

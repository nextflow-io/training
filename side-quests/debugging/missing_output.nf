#!/usr/bin/env nextflow

process PROCESS_FILES {
    input:
    val name

    output:
    path "${name}.txt"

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

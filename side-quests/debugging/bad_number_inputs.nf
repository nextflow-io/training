#!/usr/bin/env nextflow

process PROCESS_FILES {
    input:
        val name  // Process expects only 1 input channel

    output:
        path "${name}_output.txt"

    script:
    """
    echo "Processing ${name}" > ${name}_output.txt
    """
}

workflow {

    // Create two separate channels
    names_ch = channel.of('Mateo', 'Raphael', 'Celine')
    files_ch = channel.of('Mateo.txt', 'Raphael.txt', 'Celine.txt')

    // ERROR: Passing 2 channels but process expects only 1
    PROCESS_FILES(names_ch, files_ch)
}

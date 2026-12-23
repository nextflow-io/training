#!/usr/bin/env nextflow

process PROCESS_FILES {

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    time '1 ms'

    input:
    val name

    output:
    path "${name}_output.txt"

    script:
    """
    sleep 1  # Takes 1 second, but time limit is 1ms
    echo "${name}" | cowpy > ${name}_output.txt
    """
}

workflow {

    // Create input channel
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')

    // Call the process with the input channel
    PROCESS_FILES(input_ch)
}

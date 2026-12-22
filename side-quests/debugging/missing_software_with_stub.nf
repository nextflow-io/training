#!/usr/bin/env nextflow

process PROCESS_FILES {

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    val name

    output:
    path "${name}_output.txt"

    script:
    """
    cowpy ${name} > ${name}_output.txt
    """

    stub:
    """
    touch ${name}_output.txt
    """
}

workflow {

    // Create input channel
    input_ch = channel.of('Mateo', 'Raphael', 'Celine')

    // Call the process with the input channel
    PROCESS_FILES(input_ch)
}

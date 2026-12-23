#!/usr/bin/env nextflow

process PROCESS_FILES {
    input:
    val name

    output:
    path "${name}_output.txt"

    script:
    """
    echo "Processing ${name}" > ${name}_output.txt
    """
}

workflow {

    input_ch = channel.of(
            ['Mateo', 'Mateo.txt'],
            ['Raphael', 'Raphael.txt'],
            ['Celine', 'Celine.txt'],
        )
        .view { item -> "Channel content: ${item}" }
        .map { name, _file_name -> name }
        .view { item -> "After mapping: ${item}" }

    PROCESS_FILES(input_ch)
}

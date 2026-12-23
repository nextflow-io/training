#!/usr/bin/env nextflow

workflow {
    main:
    // A path to a file, written as a string
    myFile = 'data/Celine_rep1_fr.txt'

    println "${myFile} is of class ${myFile.class}"

    publish:
    analysis_results = channel.empty()
}

output {
    analysis_results {
    }
}

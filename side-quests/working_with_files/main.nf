#!/usr/bin/env nextflow

workflow {
    main:
    // Create a Path object from a string path
    myFile = 'data/Celine_rep1_fr.txt'

    println "${myFile} is of class ${myFile.class}"

    publish:
    analysis_results = channel.empty()
}

output {
    analysis_results {
    }
}

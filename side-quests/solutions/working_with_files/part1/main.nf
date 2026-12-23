#!/usr/bin/env nextflow

include { COUNT_LINES } from './modules/count_lines.nf'

workflow {
    main:
    // Create a Path object from a string path
    myFile = file('data/Celine_rep1_fr.txt')

    // Print file attributes
    println "File object class: ${myFile.class}"
    println "File name: ${myFile.name}"
    println "Simple name: ${myFile.simpleName}"
    println "Extension: ${myFile.extension}"
    println "Parent directory: ${myFile.parent}"

    // Count the lines in the file
    COUNT_LINES(myFile)

    publish:
    analysis_results = channel.empty()
}

output {
    analysis_results {
    }
}

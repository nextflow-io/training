#!/usr/bin/env nextflow

// import the workflow code from the hello.nf file
include { HELLO } from './hello.nf'

/*
 * Pipeline parameters
 */
params {
    input: Path
    language: String
    batch: String
    character: String
}

workflow {

    main:
    // create a channel for inputs from a CSV file
    name_ch = channel.fromPath(params.input)
                        .splitCsv()
                        .map { row -> row[0] }
    // call the imported workflow on the channel of names
    HELLO(name_ch)

    publish:
    greetings = HELLO.out.greetings
    translated = HELLO.out.translated
    collected = HELLO.out.collected
    batch_report = HELLO.out.batch_report
    cowpy_art = HELLO.out.cowpy_art
}

output {
    greetings {
        path "${params.batch}/intermediates"
    }
    translated {
        path "${params.batch}/intermediates"
    }
    collected {
        path "${params.batch}/intermediates"
    }
    batch_report {
        path "${params.batch}"
        mode 'copy'
    }
    cowpy_art {
        path "${params.batch}"
        mode 'copy'
    }
}

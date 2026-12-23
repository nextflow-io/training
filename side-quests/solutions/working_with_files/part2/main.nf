#!/usr/bin/env nextflow

include { COUNT_LINES } from './modules/count_lines.nf'

workflow {
    main:
    // Load files with channel.fromFilePairs
    ch_files = channel.fromFilePairs('data/Celine_rep1_{en,fr}.txt')
    ch_files.map { key, intros ->
        def (name, repeat) = key.tokenize('_')
        [
            [
                id: name,
                repeat: repeat.replace('rep', ''),
            ],
            intros
        ]
    }
    .view()

    // Count the lines in the file
    // COUNT_LINES(ch_files)

    publish:
    analysis_results = channel.empty()
}

output {
    analysis_results {
    }
}

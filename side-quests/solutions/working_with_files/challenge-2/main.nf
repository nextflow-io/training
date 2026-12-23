#!/usr/bin/env nextflow

include { COUNT_LINES } from './modules/count_lines.nf'
include { ANALYZE_PAIR } from './modules/analyze_pair.nf'

workflow {
    main:
    // Load files with channel.fromFilePairs
    ch_files = channel.fromFilePairs('data/*_{en,es,fr,it,ar}.txt', size: -1)
    ch_pairs = ch_files.map { key, intros ->
        def (name, repeat) = key.tokenize('_')
        tuple(
            [
                id: name,
                repeat: repeat.replace('rep', ''),
            ],
            intros
        )
    }

    // Run the analysis
    ANALYZE_PAIR(ch_pairs)

    publish:
    analysis_results = ANALYZE_PAIR.out
}

output {
    analysis_results {
        path { meta, _stats -> "${meta.id}/${meta.repeat}" }
    }
}

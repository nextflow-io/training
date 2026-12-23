#!/usr/bin/env nextflow

include { ANALYZE_READS } from './modules/analyze_reads.nf'

workflow {
    main:
    // Load the read pairs with channel.fromFilePairs
    ch_files = channel.fromFilePairs('data/challenges/*_R{1,2}_001.fastq.gz')
    ch_samples = ch_files.map { key, reads ->
        def (patient, repeat, type) = key.tokenize('_')
        tuple(
            [
                id: patient,
                repeat: repeat.replace('rep', ''),
                type: type,
            ],
            reads
        )
    }

    // Run the analysis
    ANALYZE_READS(ch_samples)

    publish:
    analysis_results = ANALYZE_READS.out
}

output {
    analysis_results {
        path { meta, _stats -> "${meta.type}/${meta.id}/${meta.repeat}" }
    }
}

#!/usr/bin/env nextflow

include { COMPARE_WORD_COUNTS } from './modules/compare_word_counts.nf'
include { REPORT_REPLICATES } from './modules/report_replicates.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions_replicates.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, replicate: row.replicate, type: row.type], row.introduction]
        }

    getKey = { meta, intro -> [meta.subMap(['id', 'replicate']), intro] }

    ch_originals = ch_intros
        .filter { meta, intro -> meta.type == 'original' }
        .map(getKey)
    ch_translations = ch_intros
        .filter { meta, intro -> meta.type == 'translation' }
        .map(getKey)

    ch_pairs = ch_originals
        .join(ch_translations)
    ch_sentences = channel.of('S1', 'S2', 'S3')

    ch_by_sentence = ch_pairs
        .combine(ch_sentences)
        .map { key, original, translation, sentence ->
            [key + [sentence: sentence], original, translation]
        }

    ch_compare_in = ch_by_sentence.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_differences = COMPARE_WORD_COUNTS(ch_compare_in)

    ch_per_replicate = ch_differences
        .map { key, difference ->
            [key.subMap(['id', 'replicate']), key.sentence, difference]
        }
        .groupTuple()

    ch_per_person = ch_per_replicate
        .map { key, sentences, differences ->
            [key.subMap(['id']), [key.replicate, sentences, differences]]
        }
        .groupTuple()

    ch_reports = REPORT_REPLICATES(ch_per_person)
    ch_reports.view { report -> report.text }
}

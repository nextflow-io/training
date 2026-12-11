#!/usr/bin/env nextflow

include { COUNT_WORDS } from './modules/count_words.nf'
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

    ch_count_in = ch_by_sentence.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_counts = COUNT_WORDS(ch_count_in)

    ch_per_replicate = ch_counts
        .map { key, original_count, translation_count ->
            [key.subMap(['id', 'replicate']), key.sentence, original_count, translation_count]
        }
        .groupTuple()

    ch_per_person = ch_per_replicate
        .map { key, sentences, original_counts, translation_counts ->
            [key.subMap(['id']), [key.replicate, sentences, original_counts, translation_counts]]
        }
        .groupTuple()

    ch_reports = REPORT_REPLICATES(ch_per_person)
    ch_reports.view { report -> report.text }
}

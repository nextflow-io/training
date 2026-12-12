#!/usr/bin/env nextflow

include { COMPARE_COUNTS } from './modules/compare_counts.nf'
include { REPORT_REPEATS } from './modules/report_repeats.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions_repeats.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, rep: row.rep, type: row.type], row.introduction]
        }

    getKey = { meta, intro -> [meta.subMap(['id', 'rep']), intro] }

    ch_originals = ch_intros
        .filter { meta, intro -> meta.type == 'original' }
        .map(getKey)
    ch_translations = ch_intros
        .filter { meta, intro -> meta.type == 'translation' }
        .map(getKey)

    ch_pairs = ch_originals
        .join(ch_translations)
    ch_sentences = channel.of(1, 2, 3)

    ch_by_sentence = ch_pairs
        .combine(ch_sentences)
        .map { key, original, translation, sentence ->
            [key + [seg: sentence], original, translation]
        }

    ch_compare_in = ch_by_sentence.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_changes = COMPARE_COUNTS(ch_compare_in)

    ch_per_repeat = ch_changes
        .map { key, change ->
            [key.subMap(['id', 'rep']), [(key.seg): change]]
        }
        .groupTuple()
        .map { key, changes ->
            [key, changes.sum()]
        }

    ch_per_character = ch_per_repeat
        .map { key, changes ->
            [key.subMap(['id']), [(key.rep): changes]]
        }
        .groupTuple()
        .map { key, repeats ->
            [key, repeats.sum()]
        }

    ch_cohort = ch_per_character.toList()
    ch_report = REPORT_REPEATS(ch_cohort)
    ch_report.view { report -> report.text }
}

#!/usr/bin/env nextflow

include { COMPARE_WORD_COUNTS } from './modules/compare_word_counts.nf'
include { REPORT } from './modules/report.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, type: row.type], row.introduction]
        }

    getKey = { meta, intro -> [meta.subMap(['id']), intro] }

    ch_split_intros = ch_intros
        .branch { meta, intro ->
            original: meta.type == 'original'
                return getKey.call(meta, intro)
            translation: meta.type == 'translation'
                return getKey.call(meta, intro)
        }

    ch_pairs = ch_split_intros.original
        .join(ch_split_intros.translation)
    ch_sentences = channel.of(1, 2, 3)

    ch_by_sentence = ch_pairs
        .combine(ch_sentences)
        .map { key, original, translation, sentence ->
            [key + [seg: sentence], original, translation]
        }

    ch_compare_in = ch_by_sentence.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_changes = COMPARE_WORD_COUNTS(ch_compare_in)

    ch_per_character = ch_changes
        .map { key, change ->
            [key.subMap(['id']), [(key.seg): change]]
        }
        .groupTuple()
        .map { key, changes ->
            [key, changes.sum()]
        }

    ch_cohort = ch_per_character.toList()
    ch_report = REPORT(ch_cohort)
    ch_report.view { report -> report.text }
}

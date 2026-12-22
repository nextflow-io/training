#!/usr/bin/env nextflow

include { COMPARE_COUNTS } from './modules/compare_counts.nf'
include { REPORT } from './modules/report.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, type: row.type], row.introduction]
        }

    getKey = { meta, intro -> [meta.subMap(['id']), intro] }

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
    ch_ratios = COMPARE_COUNTS(ch_compare_in)

    ch_per_character = ch_ratios
        .map { key, ratio ->
            [key.subMap(['id']), [(key.seg): ratio]]
        }
        .groupTuple(size: 3)
        .map { key, ratios ->
            [key, ratios.sum()]
        }

    ch_cohort = ch_per_character.toList()
    ch_report = REPORT(ch_cohort)
    ch_report.view { report -> report.text }
}

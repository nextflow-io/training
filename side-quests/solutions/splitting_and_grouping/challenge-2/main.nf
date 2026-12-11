#!/usr/bin/env nextflow

include { COUNT_WORDS } from './modules/count_words.nf'
include { REPORT } from './modules/report.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }

    getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }

    ch_split_intros = ch_intros
        .branch { meta, intro ->
            original: meta.type == 'original'
                return getIdAndVersion.call(meta, intro)
            translation: meta.type == 'translation'
                return getIdAndVersion.call(meta, intro)
        }

    ch_pairs = ch_split_intros.original
        .join(ch_split_intros.translation)
    ch_sentences = channel.of(1, 2, 3)

    ch_by_sentence = ch_pairs
        .combine(ch_sentences)
        .map { key, original, translation, sentence ->
            [key + [sentence: sentence], original, translation]
        }

    ch_count_in = ch_by_sentence.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_counts = COUNT_WORDS(ch_count_in)

    ch_per_intro = ch_counts
        .map { key, original_count, translation_count ->
            [key.subMap(['id', 'version']), key.sentence, original_count, translation_count]
        }
        .groupTuple()

    ch_per_person = ch_per_intro
        .map { key, sentences, original_counts, translation_counts ->
            [key.subMap(['id']), [key.version, sentences, original_counts, translation_counts]]
        }
        .groupTuple()

    ch_reports = REPORT(ch_per_person)
    ch_reports.view { report -> report.text }
}

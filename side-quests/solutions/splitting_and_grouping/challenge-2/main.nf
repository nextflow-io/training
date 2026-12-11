#!/usr/bin/env nextflow

include { MEASURE } from './modules/measure.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }

    ch_split_intros = ch_intros
        .branch { meta, intro ->
            original: meta.type == 'original'
                return [meta.subMap(['id', 'version']), intro]
            translation: meta.type == 'translation'
                return [meta.subMap(['id', 'version']), intro]
        }

    ch_pairs = ch_split_intros.original
        .join(ch_split_intros.translation)
    ch_metrics = channel.of('words', 'characters', 'sentences')

    ch_measurements = ch_pairs
        .combine(ch_metrics)
        .map { key, original, translation, metric ->
            [key + [metric: metric], original, translation]
        }

    ch_values = MEASURE(
        ch_measurements.map { key, original, translation ->
            [key, file(original), file(translation)]
        }
    )

    ch_grouped = ch_values
        .map { key, original_value, translation_value ->
            [key.subMap(['id', 'metric']), key.version, original_value, translation_value]
        }
        .groupTuple()

    ch_reports = ch_grouped
        .map { key, versions, original_values, translation_values ->
            [key.subMap(['id']), [key.metric, versions, original_values, translation_values]]
        }
        .groupTuple()
        .view()
}

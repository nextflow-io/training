#!/usr/bin/env nextflow

include { MEASURE } from './modules/measure.nf'

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }

    getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }

    ch_originals = ch_intros
        .filter { meta, intro -> meta.type == 'original' }
        .map(getIdAndVersion)
    ch_translations = ch_intros
        .filter { meta, intro -> meta.type == 'translation' }
        .map(getIdAndVersion)

    ch_pairs = ch_originals
        .join(ch_translations)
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
            [key.subMap(['id', 'metric']), original_value, translation_value]
        }
        .groupTuple()

    ch_version_pairs = ch_grouped
        .transpose()
        .view()

    ch_reports = ch_grouped
        .map { key, original_values, translation_values ->
            [key.subMap(['id']), [key.metric, original_values, translation_values]]
        }
        .groupTuple()
}

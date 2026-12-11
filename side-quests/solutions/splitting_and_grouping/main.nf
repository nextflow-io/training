#!/usr/bin/env nextflow

include { MEASURE } from './modules/measure.nf'
include { REPORT } from './modules/report.nf'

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

    ch_measure_in = ch_measurements.map { key, original, translation ->
        [key, file(original), file(translation)]
    }
    ch_values = MEASURE(ch_measure_in)

    ch_per_intro = ch_values
        .map { key, original_value, translation_value ->
            [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
        }
        .groupTuple()

    ch_per_person = ch_per_intro
        .map { key, metrics, original_values, translation_values ->
            [key.subMap(['id']), [key.version, metrics, original_values, translation_values]]
        }
        .groupTuple()

    ch_reports = REPORT(ch_per_person)
    ch_reports.view { report -> report.text }
}

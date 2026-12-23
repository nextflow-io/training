#!/usr/bin/env nextflow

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
    ch_pairs.view()
}

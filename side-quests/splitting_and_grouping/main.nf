#!/usr/bin/env nextflow

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }
        .view()
}

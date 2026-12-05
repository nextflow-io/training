#!/usr/bin/env nextflow

workflow {
    ch_samples = channel.fromPath('./data/tumor_normal.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, repeat: row.repeat, type: row.type], row.bam]
        }

    getIdAndRepeat = { meta, bam -> [meta.subMap(['id', 'repeat']), bam] }

    ch_normal_samples = ch_samples
        .filter { meta, bam -> meta.type == 'normal' }
        .map(getIdAndRepeat)
    ch_tumor_samples = ch_samples
        .filter { meta, bam -> meta.type == 'tumor' }
        .map(getIdAndRepeat)

    ch_pairs = ch_normal_samples
        .join(ch_tumor_samples)
    ch_intervals = channel.of('chr1', 'chr2', 'chr3')

    ch_per_interval = ch_pairs
        .combine(ch_intervals)
        .map { key, normal, tumor, interval ->
            [key + [interval: interval], normal, tumor]
        }

    ch_grouped = ch_per_interval
        .map { key, normal, tumor ->
            [key.subMap(['id', 'interval']), normal, tumor]
        }
        .groupTuple()

    ch_gathered = ch_grouped
        .map { key, normals, tumors ->
            [key.subMap(['id']), [key.interval, normals, tumors]]
        }
        .groupTuple()
        .view()
}

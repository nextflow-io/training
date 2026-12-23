#!/usr/bin/env nextflow

workflow {
    main:
    ch_characters = channel.fromPath('./data/characters.csv')
        .splitCsv(header: true)
        .view()

    publish:
    reports = channel.empty()
}

output {
    reports {
        path 'reports'
    }
}

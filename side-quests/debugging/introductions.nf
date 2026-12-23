#!/usr/bin/env nextflow

process COUNT_LINES {

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(id), path(intro)

    output:
    path "${id}.count.txt"

    script:
    """
    lines=\$(wc -l < ${intro})
    echo "${id} has \${lines} lines" | cowpy > ${id}_count.txt
    """

    stub:
    """
    echo "${id} has 0 lines" > ${id}_count.txt
    """
}

process REPORT {

    input:
    path count_files

    output:
    path 'report.txt'

    script:
    """
    cat ${count_files} > report.txt
    """
}

workflow {

    main:
    intros_ch = channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [row.id, file(row.introduction)] }

    counts_ch = COUNT_LINES(intros_ch)
    report_ch = REPORT(counts_ch.collect())

    publish:
    report = report_ch
}

output {
    report {
        path '.'
    }
}

#!/usr/bin/env nextflow

workflow {
    main:
    names = channel.of('Mateo', 'Raphael', 'Celine')

    publish:
    greetings = channel.empty()
}

output {
    greetings {
    }
}

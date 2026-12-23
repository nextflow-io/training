#!/usr/bin/env nextflow

include { GREETING_WORKFLOW } from './workflows/greeting.nf'
include { TRANSFORM_WORKFLOW } from './workflows/transform.nf'

workflow {
    main:
    names = channel.of('Mateo', 'Raphael', 'Celine')

    // Run the greeting workflow
    GREETING_WORKFLOW(names)

    // Run the transform workflow
    TRANSFORM_WORKFLOW(GREETING_WORKFLOW.out.timestamped)

    publish:
    greetings = GREETING_WORKFLOW.out.greetings
    upper = TRANSFORM_WORKFLOW.out.upper
    reversed = TRANSFORM_WORKFLOW.out.reversed
}

output {
    greetings {
        path 'greetings'
    }
    upper {
        path 'upper'
    }
    reversed {
        path 'reversed'
    }
}

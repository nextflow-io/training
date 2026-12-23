#!/usr/bin/env nextflow

include { VALIDATE_NAME } from '../modules/validate_name.nf'
include { SAY_HELLO } from '../modules/say_hello.nf'
include { TIMESTAMP_GREETING } from '../modules/timestamp_greeting.nf'

workflow {
    main:
    names_ch = channel.of('Mateo', 'Raphael', 'Celine')

    // Chain processes: validate -> create greeting -> add timestamp
    validated_ch = VALIDATE_NAME(names_ch)
    greetings_ch = SAY_HELLO(validated_ch)
    timestamped_ch = TIMESTAMP_GREETING(greetings_ch)

    publish:
    greetings = greetings_ch
    timestamped = timestamped_ch
}

output {
    greetings {
    }
    timestamped {
    }
}

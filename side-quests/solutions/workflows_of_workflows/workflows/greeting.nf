#!/usr/bin/env nextflow

include { VALIDATE_NAME } from '../modules/validate_name.nf'
include { SAY_HELLO } from '../modules/say_hello.nf'
include { TIMESTAMP_GREETING } from '../modules/timestamp_greeting.nf'

workflow GREETING_WORKFLOW {
    take:
    names_ch // Input channel with names

    main:
    // Chain processes: validate -> create greeting -> add timestamp
    validated_ch = VALIDATE_NAME(names_ch)
    greetings_ch = SAY_HELLO(validated_ch)
    timestamped_ch = TIMESTAMP_GREETING(greetings_ch)

    emit:
    greetings = greetings_ch // Original greetings
    timestamped = timestamped_ch // Timestamped greetings
}

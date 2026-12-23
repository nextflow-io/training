#!/usr/bin/env nextflow

// Include modules
include { sayHello } from './modules/sayHello.nf'
include { translateGreeting } from './modules/translateGreeting.nf'
include { collectGreetings } from './modules/collectGreetings.nf'
include { cowpy } from './modules/cowpy.nf'

workflow HELLO {

    take:
    // channel of names
    name_ch

    main:
    // emit a greeting
    greetings_ch = sayHello(name_ch)
    // translate the greeting
    translated_ch = translateGreeting(greetings_ch, params.language)
    // collect all the greetings into one file
    collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)
    // generate ASCII art of the greetings with cowpy
    cowpy_ch = cowpy(collected_out.outfile, params.character)

    emit:
    greetings = greetings_ch
    translated = translated_ch
    collected = collected_out.outfile
    batch_report = collected_out.report
    cowpy_art = cowpy_ch
}

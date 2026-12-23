#!/usr/bin/env nextflow

/*
 * Complex workflow example for IDE navigation training
 */

include { COWPY } from './modules/cowpy.nf'
include { COUNT_WORDS } from './modules/count_words.nf'
include { SUMMARIZE } from './modules/utils.nf'

process SHOUT {
    tag "${id}"

    input:
    tuple val(id), val(character), path(introduction)

    output:
    tuple val(id), val(character), path("${id}_shout.txt")

    script:
    """
    tr '[:lower:]' '[:upper:]' < ${introduction} > ${id}_shout.txt
    """
}

process ADD_BANNER {
    tag "${id}"

    input:
    tuple val(id), path(art), path(banner)

    output:
    tuple val(id), path("${id}_poster.txt")

    script:
    """
    cat ${banner} ${art} > ${id}_poster.txt
    """
}

workflow INTRODUCTIONS {
    take:
    intros_ch
    banner_ch

    main:
    // Make the introductions louder
    SHOUT(intros_ch)

    // Turn them into ASCII art
    COWPY(SHOUT.out)

    // Count the words of each introduction
    COUNT_WORDS(intros_ch)

    // Add the banner to each piece of ASCII art
    poster_input = COWPY.out.art.combine(banner_ch)
    ADD_BANNER(poster_input)

    // Summarize the word counts
    count_files = COUNT_WORDS.out.map { _id, counts -> counts }
    SUMMARIZE(count_files.collect())

    emit:
    shouted = SHOUT.out
    art = COWPY.out.art
    counts = COUNT_WORDS.out
    posters = ADD_BANNER.out
    summary = SUMMARIZE.out
}

/*
 * Workflow parameters
 */
params {
    input: Path = 'data/introductions.csv'
    banner: Path = 'data/banner.txt'
}

workflow {

    main:
    // Input channels
    ch_intros = channel.fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [row.id, row.character, file(row.introduction)] }

    ch_banner = channel.fromPath(params.banner)

    // Execute pipeline
    INTRODUCTIONS(ch_intros, ch_banner)

    // Gather all the posters into one file
    INTRODUCTIONS.out.posters
        .map { _id, poster -> poster }
        .collectFile(name: 'all_posters.txt', sort: true)
        .view { posters -> "All posters collected: ${posters}" }

    publish:
    shouted = INTRODUCTIONS.out.shouted
    art = INTRODUCTIONS.out.art
    counts = INTRODUCTIONS.out.counts
    posters = INTRODUCTIONS.out.posters
    summary = INTRODUCTIONS.out.summary
}

output {
    shouted {
        path 'shouted'
    }
    art {
        path 'cowpy'
    }
    counts {
        path 'counts'
    }
    posters {
        path 'posters'
    }
    summary {
        path 'summary'
    }
}

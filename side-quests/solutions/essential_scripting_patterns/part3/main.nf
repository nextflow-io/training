#!/usr/bin/env nextflow

include { COWPY } from './modules/cowpy.nf'
include { BANNER } from './modules/banner.nf'
include { GENERATE_REPORT } from './modules/generate_report.nf'

def parseCharacter(row) {
    def character_meta = [
        id: row.id,
        language: row.language,
        character: row.character,
        habitat: row.habitat.replaceAll('_', ' '),
        age: row.age.toInteger()
    ]
    def intro = file(row.introduction)

    def m = (intro.name =~ /^(.+)_(rep\d+)_([a-z]{2})\.txt$/)
    def file_meta = m ? [rep: m[0][2]] : [:]

    def age_group = character_meta.age > 10 ? 'elder' : 'young'
    return tuple(character_meta + file_meta + [age_group: age_group], intro)
}

workflow {
    main:
    ch_characters = channel.fromPath('./data/characters.csv')
        .splitCsv(header: true)
        .map { row -> parseCharacter(row) }

    // Filter out incomplete or invalid characters
    ch_valid = ch_characters
        .filter { meta, _intro ->
            meta.id && meta.character && meta.age >= 5
        }

    ch_routes = ch_valid
        .branch { meta, _intro ->
            woodland: meta.habitat in ['forest', 'city park']
            other: true
        }

    COWPY(ch_routes.woodland)
    BANNER(ch_routes.other)
    GENERATE_REPORT(ch_characters)

    publish:
    reports = GENERATE_REPORT.out
    cowpy = COWPY.out
    banners = BANNER.out
}

output {
    reports {
        path 'reports'
    }
    cowpy {
        path 'cowpy'
    }
    banners {
        path 'banners'
    }
}

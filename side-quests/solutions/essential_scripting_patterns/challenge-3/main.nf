#!/usr/bin/env nextflow

include { COWPY } from '../part4/modules/cowpy.nf'
include { BANNER } from '../part4/modules/banner.nf'
include { GENERATE_REPORT } from '../part4/modules/generate_report.nf'

def validateInputs() {
    // Check the datasheet has every column the workflow reads
    def required = ['id', 'language', 'character', 'habitat', 'age', 'introduction']
    def columns = params.input.readLines()[0].tokenize(',')
    def missing = required.findAll { column -> !(column in columns) }
    if (missing) {
        error("Datasheet ${params.input.name} is missing columns: ${missing.join(', ')}")
    }
}

def parseCharacter(row) {
    def character_meta = [
        id: row.id,
        language: row.language,
        character: row.character,
        habitat: row.habitat.replaceAll('_', ' '),
        age: row.age.toInteger(),
        food: row.favourite_food?.toUpperCase() ?: 'UNKNOWN',
        nickname: row.nickname ?: row.id
    ]
    def intro = file(row.introduction)

    def m = (intro.name =~ /^(.+)_(rep\d+)_([a-z]{2})\.txt$/)
    def file_meta = m ? [rep: m[0][2]] : [:]

    def age_group = character_meta.age > 10 ? 'elder' : 'young'

    // Validate data makes sense
    if (character_meta.age > 100) {
        log.warn "Unusually high age for ${character_meta.id}: ${character_meta.age}"
    }

    return tuple(character_meta + file_meta + [age_group: age_group], intro)
}

params {
    input: Path
}

workflow {
    main:
    workflow.onComplete = {
        println ""
        println "Pipeline execution summary:"
        println "=========================="
        println "Completed at: ${workflow.complete}"
        println "Duration    : ${workflow.duration}"
        println "Success     : ${workflow.success}"
        println "workDir     : ${workflow.workDir}"
        println "exit status : ${workflow.exitStatus}"
        println ""

        if (workflow.success) {
            println "✅ Pipeline completed successfully!"
        } else {
            println "❌ Pipeline failed!"
            println "Error: ${workflow.errorMessage}"
        }
    }

    workflow.onError = {
        println "Error message: ${workflow.errorMessage}"

        // Write the error to a log file
        def error_file = file("${workflow.launchDir}/error.log")
        error_file.text = "Error: ${workflow.errorMessage}\n"
        println "Error details written to: ${error_file}"
    }

    validateInputs()
    ch_characters = channel.fromPath(params.input)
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

    // A cast list, grouped by age group
    ch_valid
        .map { meta, _intro -> meta }
        .collect()
        .view { metas ->
            metas.groupBy { meta -> meta.age_group }
                .collect { age_group, group -> "${age_group}: ${group*.id.join(', ')}" }
                .join('\n')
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

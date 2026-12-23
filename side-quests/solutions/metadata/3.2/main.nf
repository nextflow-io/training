#!/usr/bin/env nextflow

include { COWPY } from './modules/cowpy.nf'
include { IDENTIFY_LANGUAGE } from './modules/langid.nf'

workflow {
    main:
    ch_datasheet = channel.fromPath("./data/datasheet.csv")
        .splitCsv(header: true)
        .map { row ->
            if (!row.character) {
                error("Datasheet row '${row.id}' has no character")
            }
            [[id: row.id, character: row.character], row.greeting]
        }

    // Run langid to identify the language of each greeting
    IDENTIFY_LANGUAGE(ch_datasheet)
    ch_languages = IDENTIFY_LANGUAGE.out
        .map { meta, greeting, lang_id ->
            [meta + [lang: lang_id], greeting]
        }
        .map { meta, greeting ->

            def lang_group = "unknown"
            if (meta.lang in ["de", "en"]) {
                lang_group = "germanic"
            }
            else if (meta.lang in ["fr", "es", "it"]) {
                lang_group = "romance"
            }

            [meta + [lang_group: lang_group], greeting]
        }

    COWPY(ch_languages)

    publish:
    cowpy_art = COWPY.out
}

output {
    cowpy_art {
        path { meta, art ->
            art >> "${meta.lang_group}/${meta.lang}-${art.name}"
        }
    }
}

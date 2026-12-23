#!/usr/bin/env nextflow

workflow {
    main:
    ch_characters = channel.fromPath('./data/characters.csv')
        .splitCsv(header: true)
        .map { row ->
            // Scripting for data transformation
            def character_meta = [
                id: row.id,
                language: row.language,
                character: row.character,
                habitat: row.habitat.replaceAll('_', ' '),
                age: row.age.toInteger()
            ]
            def age_group = character_meta.age > 10 ? 'elder' : 'young'
            return tuple(character_meta + [age_group: age_group], file(row.introduction))
        }
        .view()

    publish:
    reports = channel.empty()
}

output {
    reports {
        path 'reports'
    }
}

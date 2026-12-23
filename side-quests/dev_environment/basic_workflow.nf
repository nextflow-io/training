#!/usr/bin/env nextflow

process COWPY {
    tag "${id}"

    // Container directive for reproducibility
    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(id), val(character), path(introduction)

    output:
    tuple val(id), path("cowpy-${introduction}"), emit: art

    script:
    """
    cat ${introduction} | cowpy -c ${character} > cowpy-${introduction}
    """
}

/*
 * Workflow parameters
 */
params {
    input: Path = 'data/introductions.csv'
}

/*
 * Main workflow demonstrating module usage and navigation
 */
workflow {

    main:
    // Create input channel from CSV file
    ch_input = channel.fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            return [row.id, row.character, file(row.introduction)]
        }
        .view { id, character, introduction -> "Processing introduction: ${id} (${character}) -> ${introduction}" }

    // Run COWPY - Ctrl-click on COWPY to navigate to its definition
    COWPY(ch_input)

    // View outputs
    COWPY.out.art.view { id, art -> "Cowpy art for ${id}: ${art}" }

    publish:
    cowpy_art = COWPY.out.art
}

output {
    cowpy_art {
        path 'cowpy'
    }
}

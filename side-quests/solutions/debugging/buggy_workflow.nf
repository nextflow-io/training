#!/usr/bin/env nextflow

/*
 * Buggy workflow for debugging exercises
 * This workflow contains several intentional bugs for learning purposes
 */

params{
    // Parameters with missing validation
    input: Path = 'data/introductions.csv'
    output: String = 'results'
}

/*
 * Process with input/output mismatch
 */
process processFiles {

    input:
    tuple val(id), path(input_file)

    output:
    // Fixed: removed trailing comma
    path "${id}_result.txt"

    script:
    """
    # Fixed: Used correct variable name
    echo "Processing: ${id}"
    cat ${input_file} > ${id}_result.txt
    """
}
// Fixed to add missing closing brace

/*
 * Process with resource issues
 */
process heavyProcess {

    // Fixed: Increase execution time to avoid timeout
    time '100 s'

    input:
    val id

    output:
    path "${id}_heavy.txt"

    script:
    """
    # Simulate heavy computation
    for i in {1..10000}; do
        echo "Heavy computation \${i} for ${id}" # Fixed: escaped variable
    done > ${id}_heavy.txt # Fixed: output file name corrected
    """
}

/*
 * Process with file handling issues
 */
process handleFiles {

    input:
    path input_file

    output:
    path "processed_${input_file}"

    script:
    """
    # BUG: Incorrect file handling - input_file might not exist
    if [ -f "${input_file}" ]; then
        cp ${input_file} processed_${input_file}
    fi
    """
}

/*
 * Main workflow with channel issues
 */
workflow {
    main:
    // Channel with incorrect usage
    input_ch = channel.fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [row.id, file(row.introduction)] }
    // Fixed: made the map return a tuple with the id and the introduction as a file

    processed_ch = processFiles(input_ch)

    heavy_ch = heavyProcess(input_ch.map { id, intro -> id })
    // Fixed: using the first element of the tuple as input

    // BUG: Incorrect channel usage
    // Fixed: take output from second process
    file_ch = handleFiles(heavy_ch)

    publish:
    processed = processed_ch
    heavy = heavy_ch
    files = file_ch
}

output {
    processed {
        path 'processed'
    }
    heavy {
        path 'heavy'
    }
    files {
        path 'files'
    }
}

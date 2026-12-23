#!/usr/bin/env nextflow

/*
 * Buggy workflow for debugging exercises: solution
 * All 10 intentional bugs are fixed; each fix is marked with its bug number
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
    path "${id}_result.txt"  // Fixed (bug 1): removed the trailing comma

    script:
    """
    echo "Processing: ${id}"  # Fixed (bug 3): input is id, not name
    cat ${input_file} > ${id}_result.txt  # Fixed (bug 3)
    """
}  // Fixed (bug 2): added the missing closing brace

/*
 * Process with resource issues
 */
process heavyProcess {

    time '100 s'  // Fixed (bug 8): realistic time limit

    input:
    val id

    output:
    path "${id}_heavy.txt"

    script:
    """
    # Simulate heavy computation
    for i in {1..10000}; do
        echo "Heavy computation \${i} for ${id}"  # Fixed (bug 5): escaped the Bash variable
    done > ${id}_heavy.txt  # Fixed (bug 9): matches the output declaration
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
    input_ch = channel
        .fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> [row.id, file(row.introduction)] }  // Fixed (bug 6): tuple of id and introduction file

    processed_ch = processFiles(input_ch)

    heavy_ch = heavyProcess(input_ch.map { id, _intro -> id })  // Fixed (bug 4: was ids; bug 7: pass only the id)

    handleFiles(heavy_ch)  // Fixed (bug 10): take the output of heavyProcess

    publish:
    processed = processed_ch
    heavy = heavy_ch
    files = handleFiles.out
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

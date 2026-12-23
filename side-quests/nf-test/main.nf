#!/usr/bin/env nextflow

/*
 * Pipeline parameters
 */
params {
    input: Path = 'data/names.csv'
}

/*
 * Use echo to print a greeting to a file
 */
process sayHello {

    tag "${name}"

    input:
    val name

    output:
    path "${name}.txt"

    script:
    """
    echo 'Hello, ${name}!' > '${name}.txt'
    """
}

/*
 * Use a text replace utility to convert the greeting to uppercase
 */
process convertToUpper {

    tag "${input_file}"

    input:
    path input_file

    output:
    path "UPPER-${input_file}"

    script:
    """
    cat ${input_file} | tr '[a-z]' '[A-Z]' > 'UPPER-${input_file}'
    """
}

workflow {

    main:
    // create a channel for inputs from a CSV file
    name_ch = channel.fromPath(params.input)
        .splitCsv()
        .map { row -> row[0] }

    // emit a greeting
    greetings_ch = sayHello(name_ch)

    // convert the greeting to uppercase
    upper_ch = convertToUpper(greetings_ch)

    publish:
    greetings = greetings_ch
    upper_greetings = upper_ch
}

output {
    greetings {
    }
    upper_greetings {
    }
}

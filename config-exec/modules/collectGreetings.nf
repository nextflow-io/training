/*
 * Collect translated greetings into a single output file
 */
process collectGreetings {

    tag "${batch_name}"

    input:
    // Differs from Hello Nextflow: `arity: '1..*'` keeps `input_files` a list even when there's only
    // one file (Nextflow Run's first run uses a single name), so that `input_files.size()` below
    // counts files rather than returning the size of a single file in bytes.
    path input_files, arity: '1..*'
    val batch_name
    val language

    output:
    path "${batch_name}-${language}-greetings.txt", emit: outfile
    path "${batch_name}-${language}-report.txt", emit: report

    script:
    count_greetings = input_files.size()
    """
    cat ${input_files} > '${batch_name}-${language}-greetings.txt'
    echo 'Number of greetings processed: ${count_greetings}' > '${batch_name}-${language}-report.txt'
    """
}

process COUNT_WORDS {
    tag "${id}"
    cpus 1
    memory '1.GB'

    input:
    tuple val(id), val(_character), path(introduction)

    output:
    tuple val(id), path("${id}_words.txt")

    script:
    """
    echo "${id}: \$(wc -w < ${introduction}) words" > ${id}_words.txt
    """

    stub:
    """
    touch ${id}_words.txt
    """
}

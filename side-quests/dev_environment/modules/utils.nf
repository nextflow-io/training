process SUMMARIZE {
    cpus 1
    memory '1.GB'

    input:
    path word_counts

    output:
    path "word_counts_summary.txt"

    script:
    """
    cat ${word_counts} | sort > word_counts_summary.txt
    """

    stub:
    """
    touch word_counts_summary.txt
    """
}

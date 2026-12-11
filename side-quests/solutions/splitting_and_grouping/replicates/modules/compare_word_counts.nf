/*
 * Compare the word counts of one sentence of an introduction and of its translation,
 * and output the change as a fraction of the original's count: -0.25 means a quarter fewer words
 */
process COMPARE_WORD_COUNTS {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat change.txt')

    script:
    def line = key.sentence.replace('S', '')
    """
    original_count=\$(awk 'NR == ${line} { print NF }' ${original})
    translation_count=\$(awk 'NR == ${line} { print NF }' ${translation})
    awk -v o=\$original_count -v t=\$translation_count \\
        'BEGIN { change = (t - o) / o; printf (change > 0 ? "+%.2f" : "%.2f"), change }' > change.txt
    """
}

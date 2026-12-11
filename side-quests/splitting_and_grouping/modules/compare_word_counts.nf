/*
 * Compare the word counts of one sentence of an introduction and of its translation
 */
process COMPARE_WORD_COUNTS {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat difference.txt')

    script:
    def line = key.sentence.replace('S', '')
    """
    original_count=\$(sed -n '${line}p' ${original} | wc -w)
    translation_count=\$(sed -n '${line}p' ${translation} | wc -w)
    difference=\$(( translation_count - original_count ))
    if (( difference > 0 )); then difference="+\$difference"; fi
    echo \$difference > difference.txt
    """
}

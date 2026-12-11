/*
 * Compare the word counts of one sentence of an introduction and of its translation,
 * and output the change in percent: how many more or fewer words the translation uses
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
    change=\$(( (translation_count - original_count) * 100 / original_count ))
    if (( change > 0 )); then change="+\$change"; fi
    echo "\$change%" > change.txt
    """
}

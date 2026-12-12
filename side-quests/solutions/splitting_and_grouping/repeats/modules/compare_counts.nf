/*
 * Compare the word counts of one sentence of an introduction and of its translation,
 * and output the change as a fraction of the original's count: -0.25 means a quarter fewer words
 */
process COMPARE_COUNTS {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat change.txt')

    script:
    """
    # Each file has one sentence per line: take line ${key.seg} of each
    original_sentence=\$(sed -n '${key.seg}p' ${original})
    translation_sentence=\$(sed -n '${key.seg}p' ${translation})

    # Count the words in each sentence
    original_words=\$(echo "\$original_sentence" | awk '{ print NF }')
    translation_words=\$(echo "\$translation_sentence" | awk '{ print NF }')

    # Work out the change as a fraction of the original's count, with two decimals and a + sign if positive
    awk -v original=\$original_words -v translation=\$translation_words 'BEGIN {
        change = (translation - original) / original
        if (change > 0) printf "+%.2f", change
        else printf "%.2f", change
    }' > change.txt
    """
}

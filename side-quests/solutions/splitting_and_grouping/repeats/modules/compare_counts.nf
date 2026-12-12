/*
 * Compare the word counts of one sentence of an introduction and of its translation,
 * and output their ratio, translation over original: 0.75 means a quarter fewer words
 */
process COMPARE_COUNTS {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat ratio.txt')

    script:
    """
    # Each file has one sentence per line: take line ${key.seg} of each
    original_sentence=\$(sed -n '${key.seg}p' ${original})
    translation_sentence=\$(sed -n '${key.seg}p' ${translation})

    # Count the words in each sentence
    original_words=\$(echo "\$original_sentence" | awk '{ print NF }')
    translation_words=\$(echo "\$translation_sentence" | awk '{ print NF }')

    # Divide the translation's word count by the original's, with two decimals
    awk -v original=\$original_words -v translation=\$translation_words \\
        'BEGIN { printf "%.2f", translation / original }' > ratio.txt
    """
}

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
    # Read the text as UTF-8, so that words with accents, like "à", are counted too
    export LC_ALL=C.UTF-8

    # Each file has one sentence per line: take line ${key.seg} of each, and count its words
    original_words=\$(sed -n '${key.seg}p' ${original} | wc -w)
    translation_words=\$(sed -n '${key.seg}p' ${translation} | wc -w)

    # Divide the translation's word count by the original's, with two decimals
    awk -v original=\$original_words -v translation=\$translation_words \\
        'BEGIN { printf "%.2f", translation / original }' > ratio.txt
    """
}

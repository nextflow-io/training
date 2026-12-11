/*
 * Count the words in one sentence of an introduction and of its translation
 */
process COUNT_WORDS {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat original.count'), eval('cat translation.count')

    script:
    """
    sed -n '${key.sentence}p' ${original} | wc -w > original.count
    sed -n '${key.sentence}p' ${translation} | wc -w > translation.count
    """
}

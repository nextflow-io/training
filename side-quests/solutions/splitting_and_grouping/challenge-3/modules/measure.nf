/*
 * Measure one metric on an introduction and on its translation
 */
process MEASURE {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat original.count'), eval('cat translation.count')

    script:
    def count = [
        words: 'wc -w',
        characters: "tr -d '\\n' | LC_ALL=C.UTF-8 wc -m",
        sentences: "grep -o '[.!?]' | wc -l",
    ][key.metric]
    """
    cat ${original} | ${count} > original.count
    cat ${translation} | ${count} > translation.count
    """
}

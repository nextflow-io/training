process ANALYZE_PAIR {
    tag "${meta.id}"

    input:
    tuple val(meta), path(intros)

    output:
    tuple val(meta), path("${meta.id}_stats.txt")

    script:
    """
    echo "Character: ${meta.id}" > ${meta.id}_stats.txt
    echo "Repeat: ${meta.repeat}" >> ${meta.id}_stats.txt
    # wc -w counts words in any script, such as Arabic, only in a UTF-8 locale
    export LC_ALL=C.UTF-8
    for intro in ${intros}; do
        # The language is the last part of the file name: Celine_rep1_fr.txt -> fr
        language=\$(basename \$intro .txt | cut -d '_' -f 3)
        echo "\$intro (\$language): \$(wc -l < \$intro) lines, \$(wc -w < \$intro) words" >> ${meta.id}_stats.txt
    done
    """
}

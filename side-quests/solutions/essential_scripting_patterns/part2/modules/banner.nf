process BANNER {

    tag "${meta.id}"

    input:
    tuple val(meta), path(intro)

    output:
    path "${meta.id}_banner.txt"

    script:
    """
    echo "*** ${meta.id} the ${meta.character} ***" > ${meta.id}_banner.txt
    cat ${intro} >> ${meta.id}_banner.txt
    """
}

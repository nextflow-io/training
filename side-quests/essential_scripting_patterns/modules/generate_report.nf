process GENERATE_REPORT {

    tag "${meta.id}"

    input:
    tuple val(meta), path(intro)

    output:
    path "${meta.id}_report.txt"

    script:
    """
    echo "Processing ${intro}" > ${meta.id}_report.txt
    echo "Character: ${meta.id}" >> ${meta.id}_report.txt
    """
}

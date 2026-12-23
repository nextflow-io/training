process ANALYZE_READS {
    tag "${meta.id}"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_stats.txt")

    script:
    """
    echo "Patient: ${meta.id}" > ${meta.id}_stats.txt
    echo "Repeat: ${meta.repeat}" >> ${meta.id}_stats.txt
    echo "Type: ${meta.type}" >> ${meta.id}_stats.txt
    echo "Read 1: ${reads[0]}" >> ${meta.id}_stats.txt
    echo "Read 2: ${reads[1]}" >> ${meta.id}_stats.txt
    echo "Read 1 size: \$(gunzip -dc ${reads[0]} | wc -l | awk '{print \$1/4}') reads" >> ${meta.id}_stats.txt
    echo "Read 2 size: \$(gunzip -dc ${reads[1]} | wc -l | awk '{print \$1/4}') reads" >> ${meta.id}_stats.txt
    """
}

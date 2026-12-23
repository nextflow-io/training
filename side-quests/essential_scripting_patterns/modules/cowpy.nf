process COWPY {

    tag "${meta.id}"

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(meta), path(intro)

    output:
    path "${meta.id}_cowpy.txt"

    script:
    """
    cat ${intro} | cowpy -c ${meta.character} > ${meta.id}_cowpy.txt
    """
}

process COWPY {

    tag "${meta.id}"

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(meta), path(intro)

    output:
    path "${meta.id}_cowpy.txt"

    script:
    def thoughts = meta.age_group == 'elder' ? '--thoughts' : ''
    """
    cat ${intro} | cowpy ${thoughts} -c ${meta.character} > ${meta.id}_cowpy.txt
    """
}

process COWPY {
    tag "${id}"

    // Container directive for reproducibility
    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(id), val(character), path(introduction)

    output:
    tuple val(id), path("cowpy-${introduction}"), emit: art

    script:
    """
    cat ${introduction} | cowpy -c ${character} > cowpy-${introduction}
    """
}

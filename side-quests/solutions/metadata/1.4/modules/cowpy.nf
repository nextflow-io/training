// Generate ASCII art with cowpy
process COWPY {

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    input:
    tuple val(id), val(character), path(greeting)

    output:
    path "cowpy-${greeting}"

    script:
    """
    cat ${greeting} | cowpy -c ${character} > cowpy-${greeting}
    """
}

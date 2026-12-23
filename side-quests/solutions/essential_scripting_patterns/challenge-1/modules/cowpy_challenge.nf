process COWPY {

    tag "${meta.id}"

    container 'community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273'

    cpus { intro.size() > 70 ? 2 : 1 }
    memory { 256.MB * task.attempt }
    errorStrategy { task.exitStatus == 137 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
    tuple val(meta), path(intro)

    output:
    path "${meta.id}_cowpy.txt"

    script:
    def thoughts = meta.age_group == 'elder' ? '--thoughts' : ''
    """
    # Stand-in for a step that needs about 700 MB of memory
    python -c "x = b'x' * (700 * 1024 * 1024)"
    cat ${intro} | cowpy ${thoughts} -c ${meta.character} > ${meta.id}_cowpy.txt
    """
}

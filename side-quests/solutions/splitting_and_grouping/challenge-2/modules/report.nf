/*
 * Write a report comparing each introduction of a person with its translation
 */
process REPORT {

    input:
    tuple val(person), val(introductions)

    output:
    path "${person.id}_report.txt"

    script:
    def lines = introductions
        .sort { intro -> intro[0] }
        .collect { version, metrics, original_values, translation_values ->
            def counts = [metrics, original_values, translation_values]
                .transpose()
                .sort { count -> count[0] }
                .collect { metric, original_value, translation_value -> "${metric} ${original_value} -> ${translation_value}" }
            "version ${version}: ${counts.join(', ')}"
        }
    def report = ([person.id] + lines).join('\n')
    """
    echo '${report}' > ${person.id}_report.txt
    """
}

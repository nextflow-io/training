/*
 * Write a report comparing each replicate introduction of a person with its translation, sentence by sentence
 */
process REPORT_REPLICATES {

    input:
    tuple val(person), val(replicates)

    output:
    path "${person.id}_report.txt"

    script:
    def lines = replicates
        .sort { rep -> rep[0] }
        .collect { replicate, sentences, original_counts, translation_counts ->
            def counts = [sentences, original_counts, translation_counts]
                .transpose()
                .sort { count -> count[0] }
            def per_sentence = counts.collect { sentence, original_count, translation_count ->
                "sentence ${sentence}: ${original_count} -> ${translation_count}"
            }
            def total_original = counts.sum { count -> count[1] as Integer }
            def total_translation = counts.sum { count -> count[2] as Integer }
            "replicate ${replicate}: ${per_sentence.join(', ')}, total: ${total_original} -> ${total_translation}"
        }
    def report = ([person.id] + lines).join('\n')
    """
    echo '${report}' > ${person.id}_report.txt
    """
}

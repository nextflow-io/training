/*
 * Write a report comparing a person's introduction with its translation, sentence by sentence
 */
process REPORT {

    input:
    tuple val(person), val(sentences), val(original_counts), val(translation_counts)

    output:
    path "${person.id}_report.txt"

    script:
    def counts = [sentences, original_counts, translation_counts]
        .transpose()
        .sort { count -> count[0] }
    def per_sentence = counts.collect { sentence, original_count, translation_count ->
        "sentence ${sentence}: ${original_count} -> ${translation_count}"
    }
    def total_original = counts.sum { count -> count[1] as Integer }
    def total_translation = counts.sum { count -> count[2] as Integer }
    def report = "${person.id}\n${per_sentence.join(', ')}, total: ${total_original} -> ${total_translation}"
    """
    echo '${report}' > ${person.id}_report.txt
    """
}

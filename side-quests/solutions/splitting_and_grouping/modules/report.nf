/*
 * Write a one-line report of how a person's translation changes the length of each sentence, and on average
 */
process REPORT {

    input:
    tuple val(person), val(sentences), val(changes)

    output:
    path "${person.id}_report.txt"

    script:
    def per_sentence = [sentences, changes].transpose().sort { change -> change[0] }
    def average = changes.sum { change -> change as Double } / changes.size()
    def summary = per_sentence.collect { sentence, change -> "${sentence} ${change}" }.join(', ')
    """
    echo '${person.id}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}' > ${person.id}_report.txt
    """
}

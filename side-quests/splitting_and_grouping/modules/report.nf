/*
 * Write a one-line report of how a person's translation differs in length, sentence by sentence
 */
process REPORT {

    input:
    tuple val(person), val(sentences), val(differences)

    output:
    path "${person.id}_report.txt"

    script:
    def changes = [sentences, differences].transpose().sort { change -> change[0] }
    def total = changes.sum { change -> change[1] as Integer }
    def summary = changes.collect { sentence, difference -> "${sentence} ${difference}" }.join(', ')
    """
    echo '${person.id}: ${summary}, total ${total > 0 ? '+' : ''}${total}' > ${person.id}_report.txt
    """
}

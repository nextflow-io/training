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
    def average = Math.round(changes.sum { change -> (change - '%') as Integer } / changes.size())
    def summary = per_sentence.collect { sentence, change -> "${sentence} ${change}" }.join(', ')
    """
    echo '${person.id}: ${summary}, average ${average > 0 ? '+' : ''}${average}%' > ${person.id}_report.txt
    """
}

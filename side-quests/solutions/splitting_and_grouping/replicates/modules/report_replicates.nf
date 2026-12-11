/*
 * Write a report of how a person's translations differ in length, one line per replicate
 */
process REPORT_REPLICATES {

    input:
    tuple val(person), val(replicates)

    output:
    path "${person.id}_report.txt"

    script:
    def lines = replicates.sort { rep -> rep[0] }.collect { replicate, sentences, differences ->
        def changes = [sentences, differences].transpose().sort { change -> change[0] }
        def total = changes.sum { change -> change[1] as Integer }
        def summary = changes.collect { sentence, difference -> "${sentence} ${difference}" }.join(', ')
        "${replicate}: ${summary}, total ${total > 0 ? '+' : ''}${total}"
    }
    def report = ([person.id] + lines).join('\n')
    """
    echo '${report}' > ${person.id}_report.txt
    """
}

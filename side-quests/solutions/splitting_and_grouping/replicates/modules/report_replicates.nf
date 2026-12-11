/*
 * Write a report of how a person's translations change the length of each sentence, one line per replicate
 */
process REPORT_REPLICATES {

    input:
    tuple val(person), val(replicates)

    output:
    path "${person.id}_report.txt"

    script:
    def lines = replicates.sort { rep -> rep[0] }.collect { replicate, sentences, changes ->
        def per_sentence = [sentences, changes].transpose().sort { change -> change[0] }
        def average = changes.sum { change -> change as Double } / changes.size()
        def summary = per_sentence.collect { sentence, change -> "${sentence} ${change}" }.join(', ')
        "${replicate}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}"
    }
    def report = ([person.id] + lines).join('\n')
    """
    echo '${report}' > ${person.id}_report.txt
    """
}

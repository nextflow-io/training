/*
 * Write a cohort report: one line per person, with how their translation changes the length of each sentence, and on average
 */
process REPORT {

    input:
    val people

    output:
    path 'cohort_report.txt'

    script:
    def lines = people.sort { entry -> entry[0].id }.collect { person, sentences, changes ->
        def per_sentence = [sentences, changes].transpose().sort { change -> change[0] }
        def average = changes.sum { change -> change as Double } / changes.size()
        def summary = per_sentence.collect { sentence, change -> "seg ${sentence} ${change}" }.join(', ')
        "${person.id}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}"
    }
    def report = lines.join('\n')
    """
    echo '${report}' > cohort_report.txt
    """
}

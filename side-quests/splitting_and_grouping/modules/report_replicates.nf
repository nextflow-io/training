/*
 * Write a cohort report: for each person, one line per replicate, with how the translation changes the length of each sentence, and on average
 */
process REPORT_REPLICATES {

    input:
    val people

    output:
    path 'cohort_report.txt'

    script:
    def blocks = people.sort { entry -> entry[0].id }.collect { person, replicates ->
        def lines = replicates.sort { rep -> rep[0] }.collect { replicate, sentences, changes ->
            def per_sentence = [sentences, changes].transpose().sort { change -> change[0] }
            def average = changes.sum { change -> change as Double } / changes.size()
            def summary = per_sentence.collect { sentence, change -> "seg ${sentence} ${change}" }.join(', ')
            "${replicate}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}"
        }
        ([person.id] + lines).join('\n')
    }
    def report = blocks.join('\n')
    """
    echo '${report}' > cohort_report.txt
    """
}

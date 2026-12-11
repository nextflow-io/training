/*
 * Write a cohort report: one line per person, with how their translation changes the length of each sentence, and on average
 */
process REPORT {

    input:
    val people

    output:
    path 'cohort_report.txt'

    script:
    def lines = people.sort { entry -> entry[0].id }.collect { person, changes ->
        def summary = changes.sort { entry -> entry.key }.collect { seg, change -> "seg ${seg} ${change}" }.join(', ')
        def average = changes.values().sum { change -> change as Double } / changes.size()
        "${person.id}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}"
    }
    def report = lines.join('\n')
    """
    echo '${report}' > cohort_report.txt
    """
}

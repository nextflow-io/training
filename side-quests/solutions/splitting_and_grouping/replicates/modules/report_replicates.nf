/*
 * Write a cohort report: for each character, one line per replicate, with how the translation changes the length of each sentence, and on average
 */
process REPORT_REPLICATES {

    input:
    val characters

    output:
    path 'cohort_report.txt'

    script:
    def blocks = characters.sort { entry -> entry[0].id }.collect { character, replicates ->
        def lines = replicates.sort { entry -> entry.key }.collect { replicate, changes ->
            def summary = changes.sort { entry -> entry.key }.collect { seg, change -> "seg ${seg} ${change}" }.join(', ')
            def average = changes.values().sum { change -> change as Double } / changes.size()
            "${replicate}: ${summary}, average ${Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)}"
        }
        ([character.id] + lines).join('\n')
    }
    def report = blocks.join('\n')
    """
    echo '${report}' > cohort_report.txt
    """
}

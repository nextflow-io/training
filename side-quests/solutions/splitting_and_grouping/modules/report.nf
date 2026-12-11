/*
 * Write a cohort report as CSV: one row per character, with how their translation changes the length of each sentence (seg), and on average
 */
process REPORT {

    input:
    val characters

    output:
    path 'cohort_report.csv'

    script:
    def segs = characters.collect { entry -> entry[1].keySet() }.flatten().unique().sort()
    def header = (['id'] + segs.collect { seg -> "seg${seg}" } + ['average']).join(',')
    def rows = characters.sort { entry -> entry[0].id }.collect { character, changes ->
        def average = changes.values().sum { change -> change as Double } / changes.size()
        ([character.id] + segs.collect { seg -> changes[seg] } + [Math.abs(average) < 0.005 ? '0.00' : String.format('%+.2f', average)]).join(',')
    }
    def report = ([header] + rows).join('\n')
    """
    echo '${report}' > cohort_report.csv
    """
}

/*
 * Write a cohort report as CSV: one row per character and repeat, with how the translation changes the length of each sentence (seg), and their mean
 */
process REPORT_REPEATS {

    input:
    val characters

    output:
    path 'cohort_report.csv'

    script:
    def segs = characters.collect { entry -> entry[1].values()*.keySet() }.flatten().unique().sort()
    def header = (['id', 'rep'] + segs.collect { seg -> "seg${seg}" } + ['mean']).join(',')
    def rows = characters.sort { entry -> entry[0].id }.collectMany { character, repeats ->
        repeats.sort { entry -> entry.key }.collect { rep, changes ->
            def mean = changes.values().sum { change -> change as Double } / changes.size()
            ([character.id, rep] + segs.collect { seg -> changes[seg] } + [Math.abs(mean) < 0.005 ? '0.00' : String.format('%+.2f', mean)]).join(',')
        }
    }
    def report = ([header] + rows).join('\n')
    """
    echo '${report}' > cohort_report.csv
    """
}

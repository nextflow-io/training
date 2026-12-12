/*
 * Write a cohort report as CSV: one row per character, with the ratio of the translation's word count to the original's for each sentence (seg), and their mean
 */
process REPORT {

    input:
    val characters

    output:
    path 'cohort_report.csv'

    script:
    def segs = characters.collect { entry -> entry[1].keySet() }.flatten().unique().sort()
    def header = (['id'] + segs.collect { seg -> "seg${seg}" } + ['mean']).join(',')
    def rows = characters.sort { entry -> entry[0].id }.collect { character, ratios ->
        def mean = ratios.values().sum { ratio -> ratio as Double } / ratios.size()
        ([character.id] + segs.collect { seg -> ratios[seg] } + [String.format('%.2f', mean)]).join(',')
    }
    def report = ([header] + rows).join('\n')
    """
    echo '${report}' > cohort_report.csv
    """
}

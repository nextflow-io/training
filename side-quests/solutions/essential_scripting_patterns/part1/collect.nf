#!/usr/bin/env nextflow

workflow {
    def names = ['Mateo', 'Raphael', 'Celine']

    // channel.collect() - groups multiple channel emissions into one
    ch_input = channel.fromList(names)
    ch_input.view { name -> "Individual channel item: ${name}" }
    ch_collected = ch_input.collect()
    ch_collected.view { list -> "channel.collect() result: ${list} (${list.size()} items grouped into 1)" }

    // List.collect() - transforms each element, keeps the structure
    def upper_names = names.collect { name ->
        name.toUpperCase()
    }
    println "List.collect() result: ${upper_names} (${names.size()} items transformed into ${upper_names.size()})"

    // Spread operator - concise property access
    def characters = [[id: 'Mateo', age: 7], [id: 'Raphael', age: 82], [id: 'Celine', age: 12]]
    def all_ids = characters*.id
    println "Spread operator result: ${all_ids}"
}

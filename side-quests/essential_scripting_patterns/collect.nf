#!/usr/bin/env nextflow

workflow {
    def names = ['Mateo', 'Raphael', 'Celine']

    // channel.collect() - groups multiple channel emissions into one
    ch_input = channel.fromList(names)
    ch_input.view { name -> "Individual channel item: ${name}" }
    ch_collected = ch_input.collect()
    ch_collected.view { list -> "channel.collect() result: ${list} (${list.size()} items grouped into 1)" }
}

# Splitting and Grouping: Challenges

The challenges on this page go beyond the [Splitting and Grouping](index.md) side quest, in one of two ways: either by applying its patterns to a real-world case, or by changing its workflow with a Nextflow feature that the side quest does not cover.

Each challenge starts from the workflow as it stands at the end of the side quest.
From the `side-quests/splitting_and_grouping` directory, copy the solution file to `splitting-challenge.nf`, as shown in each challenge, and make your changes in that file.
Your own `main.nf` stays as it is.

| Challenge                                                                                            | What it adds                                          | Covered in depth in                                                                             |
| ---------------------------------------------------------------------------------------------------- | ----------------------------------------------------- | ----------------------------------------------------------------------------------------------- |
| [1. Pair tumor and normal samples](#challenge-1-pair-tumor-and-normal-samples)                       | Applying the side quest's patterns to sequencing data | [Nextflow for Science](../../nf4_science/index.md)                                              |
| [2. Split the introductions in a single pass](#challenge-2-split-the-introductions-in-a-single-pass) | The `branch()` operator                               | [Essential Scripting Patterns](../essential_scripting_patterns/index.md#51-routing-with-branch) |

The solution files are in `../solutions/splitting_and_grouping/`, one directory per challenge.
To run a solution directly, launch it from the `side-quests/splitting_and_grouping` directory:

```bash
nextflow run ../solutions/splitting_and_grouping/challenge-1/main.nf
```

---

## Challenge 1: Pair tumor and normal samples

This challenge uses only what the side quest covers, applied to a different kind of data.

The `data/tumor_normal.csv` file describes sequencing data from three patients:

```console title="data/tumor_normal.csv"
id,repeat,type,bam
patientA,1,normal,patientA_rep1_normal.bam
patientA,2,normal,patientA_rep2_normal.bam
patientB,1,normal,patientB_rep1_normal.bam
patientC,1,normal,patientC_rep1_normal.bam
patientA,2,tumor,patientA_rep2_tumor.bam
patientA,1,tumor,patientA_rep1_tumor.bam
patientB,1,tumor,patientB_rep1_tumor.bam
patientC,1,tumor,patientC_rep1_tumor.bam
```

For each patient, there are samples of type `tumor` (typically from a tumor biopsy) and `normal` (from healthy tissue or blood), and each tumor sample is compared with the normal sample from the same patient.
For patient A, there are two sets of technical replicates (repeats), each with its own tumor and normal sample.
This is a simplified design for the exercise: in practice, technical replicates are usually merged before analysis, and several tumor samples are often compared with a single normal sample.
The `bam` column names each sample's file of aligned sequencing reads; these are hypothetical files, which don't actually exist.

A common analysis on this kind of data, variant calling, compares each tumor sample with its normal sample and reports the differences in a VCF file.
It is often parallelized by splitting the genome into intervals, such as chromosomes, and processing each interval as a separate task.

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

Change `splitting-challenge.nf` so that it:

1. Reads `data/tumor_normal.csv` instead of the introductions
2. Pairs each normal sample with the tumor sample from the same patient and replicate
3. Spreads each pair over the intervals `chr1`, `chr2` and `chr3`
4. Stands in for variant calling: in place of the `file()` conversion and the `MEASURE` call, turns each pair into the name of the VCF file a variant caller would produce for it, such as `patientA_rep1_chr1.vcf`
5. Gathers the intervals of each tumor/normal pair back together, as a step that merges a pair's per-interval VCF files would need
6. Groups the pairs of each patient into a single item, as a per-patient summary step would need

Since the workflow no longer runs `MEASURE` or `REPORT`, remove their `include` lines too.

When you're done, the workflow should print one item per patient, with an entry for each replicate listing its intervals and VCF files; for patient B, that's `[[id:patientB], [[1, [chr1, chr2, chr3], [patientB_rep1_chr1.vcf, patientB_rep1_chr2.vcf, patientB_rep1_chr3.vcf]]]]` (the order of the entries can vary).

??? tip "Hint 1"

    Each part of the side quest has a counterpart in this data:

    | In the side quest                         | In this challenge                        |
    | ----------------------------------------- | ---------------------------------------- |
    | `id` (a person)                           | `id` (a patient)                         |
    | `version`                                 | `repeat`                                 |
    | original                                  | normal sample                            |
    | translation                               | tumor sample                             |
    | metric                                    | interval                                 |
    | `MEASURE` (two values per item)           | the stand-in step (one VCF name per item) |

??? tip "Hint 2"

    The stand-in step is a `map` that builds the file name from the fields of the key, with a string such as `"${key.id}_rep${key.repeat}_${key.interval}.vcf"`.
    After it, each item holds the key and a single value instead of two, so the grouping steps have one list of values instead of two.
    Gathering per pair uses a key of `id` and `repeat`, as gathering per introduction used `id` and `version`.

??? solution

    Here is the complete workflow:

    ```groovy title="splitting-challenge.nf" linenums="1"
    #!/usr/bin/env nextflow

    workflow {
        ch_samples = channel.fromPath('./data/tumor_normal.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, repeat: row.repeat, type: row.type], row.bam]
            }

        getIdAndRepeat = { meta, bam -> [meta.subMap(['id', 'repeat']), bam] }

        ch_normal_samples = ch_samples
            .filter { meta, bam -> meta.type == 'normal' }
            .map(getIdAndRepeat)
        ch_tumor_samples = ch_samples
            .filter { meta, bam -> meta.type == 'tumor' }
            .map(getIdAndRepeat)

        ch_pairs = ch_normal_samples
            .join(ch_tumor_samples)
        ch_intervals = channel.of('chr1', 'chr2', 'chr3')

        ch_per_interval = ch_pairs
            .combine(ch_intervals)
            .map { key, normal, tumor, interval ->
                [key + [interval: interval], normal, tumor]
            }

        ch_variants = ch_per_interval
            .map { key, normal, tumor ->
                [key, "${key.id}_rep${key.repeat}_${key.interval}.vcf"]
            }

        ch_per_pair = ch_variants
            .map { key, vcf ->
                [key.subMap(['id', 'repeat']), key.interval, vcf]
            }
            .groupTuple()

        ch_per_patient = ch_per_pair
            .map { key, intervals, vcfs ->
                [key.subMap(['id']), [key.repeat, intervals, vcfs]]
            }
            .groupTuple()
            .view()
    }
    ```

    The steps are the same as in the side quest: `filter` separates the two types, `join` on a key of `id` and `repeat` pairs the samples, and `combine` spreads the pairs over the intervals.
    A `map` stands in for variant calling, then two rounds of `groupTuple` gather the intervals of each pair, and group the pairs of each patient.

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output has one item per patient, with an entry for each replicate, holding the replicate number, its intervals and their VCF files:

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [hungry_allen] revision: 82f5eed441

    [[id:patientA], [[2, [chr1, chr2, chr3], [patientA_rep2_chr1.vcf, patientA_rep2_chr2.vcf, patientA_rep2_chr3.vcf]], [1, [chr1, chr2, chr3], [patientA_rep1_chr1.vcf, patientA_rep1_chr2.vcf, patientA_rep1_chr3.vcf]]]]
    [[id:patientB], [[1, [chr1, chr2, chr3], [patientB_rep1_chr1.vcf, patientB_rep1_chr2.vcf, patientB_rep1_chr3.vcf]]]]
    [[id:patientC], [[1, [chr1, chr2, chr3], [patientC_rep1_chr1.vcf, patientC_rep1_chr2.vcf, patientC_rep1_chr3.vcf]]]]
    ```

    Patient A's tumor samples are listed in the opposite order from the normal samples in the datasheet, as Mateo's translations were.
    If you joined on `id` alone, the replicates would have been crossed, as in section 2.1.3 of the side quest.

    To learn more about analyzing this kind of data with Nextflow, see the [Nextflow for Science](../../nf4_science/index.md) courses, such as Nextflow for Genomics.

---

## Challenge 2: Split the introductions in a single pass

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

The workflow goes through the introductions twice to separate them: one `filter` keeps the originals, another keeps the translations, and each is followed by the same `map`.
Change `splitting-challenge.nf` so that a single operator splits the introductions into original and translation channels in one pass, and reshapes them as it does.
The rest of the workflow, and its output, should stay the same.

Reading the channel twice doesn't cost much, but a single operator states all the routing in one place, and it scales to more types without one `filter` per type.

Keep the named closure from section 2.4, so the reshaping is still defined in one place.

??? tip "Hint 1"

    The [`branch()`](https://www.nextflow.io/docs/latest/reference/operator.html#branch) operator sends each item of a channel to one of several named outputs, based on conditions you define.
    You can then use each output as a channel with a dot, as in `ch_split_intros.original`.

??? tip "Hint 2"

    A condition can be followed by a `return` statement that sets the value sent to that output, so you can reshape the items as you route them.
    Inside `branch`, call the named closure with `.call()`: `getIdAndVersion.call(meta, intro)`.
    Writing `getIdAndVersion(meta, intro)` doesn't work, because Nextflow reads it as a call to a function of that name, and there isn't one.

??? solution

    Replace the two `filter` and `map` chains with a single `branch`, which calls the named closure for each output:

    === "After"

        ```groovy title="splitting-challenge.nf" linenums="13" hl_lines="3-9 11-12"
            getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }

            ch_split_intros = ch_intros
                .branch { meta, intro ->
                    original: meta.type == 'original'
                        return getIdAndVersion.call(meta, intro)
                    translation: meta.type == 'translation'
                        return getIdAndVersion.call(meta, intro)
                }

            ch_pairs = ch_split_intros.original
                .join(ch_split_intros.translation)
        ```

    === "Before"

        ```groovy title="splitting-challenge.nf" linenums="13" hl_lines="3-8 10-11"
            getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }

            ch_originals = ch_intros
                .filter { meta, intro -> meta.type == 'original' }
                .map(getIdAndVersion)
            ch_translations = ch_intros
                .filter { meta, intro -> meta.type == 'translation' }
                .map(getIdAndVersion)

            ch_pairs = ch_originals
                .join(ch_translations)
        ```

    The `original` and `translation` conditions route each introduction to an output, and the `return` after each condition reshapes it with the named closure, so the separate `map` steps are no longer needed.
    Inside `branch`, the closure is called with `.call()`, which runs a closure stored in a variable; without it, Nextflow would look for a function named `getIdAndVersion`.
    `ch_split_intros.original` and `ch_split_intros.translation` take the place of the two filtered channels.
    Like `filter`, `branch` drops any item that matches none of the conditions; here, every introduction is either an original or a translation.

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output is the same as at the end of the side quest (the order of the items can vary):

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [mighty_wing] revision: 37b4c02d04

    executor >  local (15)
    [ad/7a3f59] MEASURE (3) | 12 of 12 ✔
    [ca/af15ef] REPORT (3)  | 3 of 3 ✔

    Mateo
    version 1: characters 28 -> 27, sentences 1 -> 1, words 6 -> 5
    version 2: characters 51 -> 40, sentences 2 -> 2, words 11 -> 8
    Raphael
    version 1: characters 28 -> 32, sentences 1 -> 1, words 6 -> 5
    Celine
    version 1: characters 26 -> 29, sentences 1 -> 1, words 6 -> 5
    ```

    To learn more about `branch()`, including how to route items to different processes, see [Routing with `.branch()`](../essential_scripting_patterns/index.md#51-routing-with-branch) in the Essential Scripting Patterns side quest.

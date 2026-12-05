# Splitting and Grouping: Challenges

The challenges on this page go beyond the [Splitting and Grouping](index.md) side quest, in one of two ways: either by applying its patterns to a real-world case, or by changing its workflow with a Nextflow feature that the side quest does not cover.

Each challenge starts from the workflow as it stands at the end of the side quest.
From the `side-quests/splitting_and_grouping` directory, copy the solution file to `splitting-challenge.nf`, as shown in each challenge, and make your changes in that file.
Your own `main.nf` stays as it is.

| Challenge                                                                                            | What it adds                                          | Covered in depth in                                                                                  |
| ---------------------------------------------------------------------------------------------------- | ----------------------------------------------------- | ---------------------------------------------------------------------------------------------------- |
| [1. Pair tumor and normal samples](#challenge-1-pair-tumor-and-normal-samples)                       | Applying the side quest's patterns to sequencing data | [Nextflow for Science](../../nf4_science/index.md)                                                   |
| [2. Split the introductions in a single pass](#challenge-2-split-the-introductions-in-a-single-pass) | The `branch()` operator                               | [Essential Scripting Patterns](../essential_scripting_patterns/index.md#51-routing-with-branch)      |
| [3. Pair the versions again](#challenge-3-pair-the-versions-again)                                   | The `transpose()` operator                            | [Nextflow operator reference](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) |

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
patientA,1,tumor,patientA_rep1_tumor.bam
patientA,2,normal,patientA_rep2_normal.bam
patientA,2,tumor,patientA_rep2_tumor.bam
patientB,1,normal,patientB_rep1_normal.bam
patientB,1,tumor,patientB_rep1_tumor.bam
patientC,1,normal,patientC_rep1_normal.bam
patientC,1,tumor,patientC_rep1_tumor.bam
```

For each patient, there are samples of type `tumor` (typically from a tumor biopsy) and `normal` (from healthy tissue or blood), and each tumor sample is compared with the normal sample from the same patient.
For patient A, there are two sets of technical replicates (repeats), each with its own tumor and normal sample.
The `bam` column names each sample's file of aligned sequencing reads; these are hypothetical files, which don't actually exist.

A common analysis on this kind of data, variant calling, is often parallelized by splitting the genome into intervals, such as chromosomes, and processing each interval as a separate task.

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

Change `splitting-challenge.nf` so that it:

1. Reads `data/tumor_normal.csv` instead of the introductions
2. Pairs each tumor sample with the normal sample from the same patient and replicate
3. Spreads each pair over the intervals `chr1`, `chr2` and `chr3`
4. Groups the replicates of each patient and interval
5. Gathers all the intervals of each patient into a single item

There is no process to run on the files in this challenge, so leave out the `MEASURE` step: group the per-interval items directly.

??? tip "Hint 1"

    Each part of the side quest has a counterpart in this data:

    | In the side quest | In this challenge        |
    | ----------------- | ------------------------ |
    | `id` (a person)   | `id` (a patient)         |
    | `version`         | `repeat`                 |
    | original          | normal sample            |
    | translation       | tumor sample             |
    | metric            | interval                 |

??? tip "Hint 2"

    Without `MEASURE`, the items going into the first `groupTuple` still hold the two file names rather than measured values.
    Apart from the names, the steps are the same as in the side quest.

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

        ch_grouped = ch_per_interval
            .map { key, normal, tumor ->
                [key.subMap(['id', 'interval']), normal, tumor]
            }
            .groupTuple()

        ch_gathered = ch_grouped
            .map { key, normals, tumors ->
                [key.subMap(['id']), [key.interval, normals, tumors]]
            }
            .groupTuple()
            .view()
    }
    ```

    The steps are the same as in the side quest: `filter` separates the two types, `join` on a key of `id` and `repeat` pairs the samples, `combine` spreads the pairs over the intervals, and two rounds of `groupTuple` group the replicates, then gather the intervals of each patient.

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output has one item per patient, with an entry for each interval, holding the interval's name, its normal files and its tumor files:

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [sick_ramanujan] revision: 15003936a2

    [[id:patientA], [[chr1, [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]], [chr2, [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]], [chr3, [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]]]]
    [[id:patientB], [[chr1, [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]], [chr2, [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]], [chr3, [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]]]]
    [[id:patientC], [[chr1, [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]], [chr2, [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]], [chr3, [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]]]]
    ```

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

In section 2.4, you used a named closure so that the two `map` steps share one definition.
With a single operator, the reshaping is short enough to write once per output, so the closure is no longer needed.

??? tip "Hint 1"

    The [`branch()`](https://www.nextflow.io/docs/latest/reference/operator.html#branch) operator sends each item of a channel to one of several named outputs, based on conditions you define.
    You can then use each output as a channel with a dot, as in `ch_split_intros.original`.

??? tip "Hint 2"

    A condition can be followed by a `return` statement that sets the value sent to that output, so you can reshape the items as you route them.

??? solution

    Replace the named closure and the two `filter` and `map` chains with a single `branch`:

    === "After"

        ```groovy title="splitting-challenge.nf" linenums="12" hl_lines="1-7 9-10"
            ch_split_intros = ch_intros
                .branch { meta, intro ->
                    original: meta.type == 'original'
                        return [meta.subMap(['id', 'version']), intro]
                    translation: meta.type == 'translation'
                        return [meta.subMap(['id', 'version']), intro]
                }

            ch_pairs = ch_split_intros.original
                .join(ch_split_intros.translation)
        ```

    === "Before"

        ```groovy title="splitting-challenge.nf" linenums="12" hl_lines="1 3-8 10-11"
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

    The `original` and `translation` conditions route each introduction to an output, and the `return` after each condition reshapes it, so the separate `map` steps and the named closure are no longer needed.
    `ch_split_intros.original` and `ch_split_intros.translation` take the place of the two filtered channels.

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output is the same as at the end of the side quest (the order of the items can vary):

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [elegant_coulomb] revision: 9b11c11a4a

    executor >  local (12)
    [77/7c2448] MEASURE (12) | 12 of 12 ✔

    [[id:Raphael], [[words, [6], [5]], [characters, [28], [32]], [sentences, [1], [1]]]]
    [[id:Mateo], [[sentences, [1, 2], [1, 2]], [characters, [28, 51], [27, 40]], [words, [6, 11], [5, 8]]]]
    [[id:Celine], [[words, [6], [5]], [characters, [26], [29]], [sentences, [1], [1]]]]
    ```

    To learn more about `branch()`, including how to route items to different processes, see [Routing with `.branch()`](../essential_scripting_patterns/index.md#51-routing-with-branch) in the Essential Scripting Patterns side quest.

---

## Challenge 3: Pair the versions again

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

In section 4.2, `groupTuple` collected each measurement's versions: each item of `ch_grouped` holds, for one person and metric, a list of values for the originals and a list of values for the translations, one of each per version.
That suits a step that works on all the versions together, such as an average.
Other steps work on one version at a time, for example to compute the difference between an original and its own translation.

Change `splitting-challenge.nf` to add a channel `ch_version_pairs` that turns each grouped item back into one item per version, holding that version's original value and translation value, with the same key.

??? tip "Hint 1"

    The [`transpose()`](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) operator does the reverse of `groupTuple()`: it turns an item that contains lists into one item per position in those lists.

??? tip "Hint 2"

    `transpose()` handles all the lists in an item at once, pairing their elements by position: the first original value with the first translation value, and so on.
    The pairs come out right only if the two lists are in matching order; consider whether they are.

??? solution

    Add a channel that transposes `ch_grouped`, and stop viewing the reports so the output shows only the new channel:

    === "After"

        ```groovy title="splitting-challenge.nf" linenums="41" hl_lines="3-5"
                .groupTuple()

            ch_version_pairs = ch_grouped
                .transpose()
                .view()

            ch_reports = ch_grouped
                .map { key, original_values, translation_values ->
                    [key.subMap(['id']), [key.metric, original_values, translation_values]]
                }
                .groupTuple()
        }
        ```

    === "Before"

        ```groovy title="splitting-challenge.nf" linenums="41" hl_lines="8"
                .groupTuple()

            ch_reports = ch_grouped
                .map { key, original_values, translation_values ->
                    [key.subMap(['id']), [key.metric, original_values, translation_values]]
                }
                .groupTuple()
                .view()
        }
        ```

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output has one item per version again, with the same keys as before (the order of the items can vary):

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [cranky_payne] revision: 8ff5a293d1

    executor >  local (12)
    [74/adadfc] MEASURE (9) | 12 of 12 ✔

    [[id:Mateo, metric:words], 6, 5]
    [[id:Mateo, metric:words], 11, 8]
    [[id:Raphael, metric:words], 6, 5]
    [[id:Mateo, metric:sentences], 1, 1]
    [[id:Mateo, metric:sentences], 2, 2]
    [[id:Raphael, metric:characters], 28, 32]
    [[id:Mateo, metric:characters], 51, 40]
    [[id:Mateo, metric:characters], 28, 27]
    [[id:Celine, metric:words], 6, 5]
    [[id:Celine, metric:characters], 26, 29]
    [[id:Celine, metric:sentences], 1, 1]
    [[id:Raphael, metric:sentences], 1, 1]
    ```

    Each original value is paired with the translation value from the same version: for example, Mateo's long version gives 11 words in English and 8 in Spanish.
    That's guaranteed, not luck: `groupTuple` built both lists from the same items, each of which already held an original value and its matching translation value, so position `n` in one list always matches position `n` in the other.

    To learn more about `transpose()`, including how it handles lists of different lengths, see the [operator reference](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) in the Nextflow documentation.

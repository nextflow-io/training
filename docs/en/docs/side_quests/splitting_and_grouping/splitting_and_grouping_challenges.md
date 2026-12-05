# Splitting and Grouping: Challenges

The bonus exercise at the end of the [Splitting and Grouping](index.md) side quest can be solved with what the side quest covers.
The challenges on this page go further on purpose: each one asks you to change the side quest's workflow with a Nextflow feature that the side quest does not cover.

Each challenge starts from the workflow as it stands at the end of the side quest.
From the `side-quests/splitting_and_grouping` directory, copy the solution file to `splitting-challenge.nf`, as shown in each challenge, and make your changes in that file.
Your own `main.nf` stays as it is.

The hint for each challenge introduces the new feature and links to the Nextflow documentation.
Each solution ends with a pointer to where the feature is covered in more depth.

| Challenge                                                                                | New feature                | Covered in depth in                                                                                  |
| ---------------------------------------------------------------------------------------- | -------------------------- | ---------------------------------------------------------------------------------------------------- |
| [1. Split the samples in a single pass](#challenge-1-split-the-samples-in-a-single-pass) | The `branch()` operator    | [Essential Scripting Patterns](../essential_scripting_patterns/index.md#51-routing-with-branch)      |
| [2. Pair the replicates again](#challenge-2-pair-the-replicates-again)                   | The `transpose()` operator | [Nextflow operator reference](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) |

The solution files are in `../solutions/splitting_and_grouping/`, one directory per challenge.
To run a solution directly, launch it from the `side-quests/splitting_and_grouping` directory:

```bash
nextflow run ../solutions/splitting_and_grouping/challenge-1/main.nf
```

---

## Challenge 1: Split the samples in a single pass

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

The workflow goes through the samples twice to separate them: one `filter` keeps the normal samples, another keeps the tumor samples, and each is followed by the same `map`.
Change `splitting-challenge.nf` so that a single operator splits the samples into normal and tumor channels in one pass, and reshapes them as it does.
The rest of the workflow, and its output, should stay the same.

In section 2.4, you used a named closure so that the two `map` steps share one definition.
With a single operator, the reshaping is short enough to write once per output, so the closure is no longer needed.

??? tip "Hint 1"

    The [`branch()`](https://www.nextflow.io/docs/latest/reference/operator.html#branch) operator sends each item of a channel to one of several named outputs, based on conditions you define.
    You can then use each output as a channel with a dot, as in `ch_split_samples.normal`.

??? tip "Hint 2"

    A condition can be followed by a `return` statement that sets the value sent to that output, so you can reshape the items as you route them.

??? solution

    Replace the named closure and the two `filter` and `map` chains with a single `branch`:

    === "After"

        ```groovy title="splitting-challenge.nf" linenums="8" hl_lines="1-8"
            ch_split_samples = ch_samples
                .branch { meta, file ->
                    normal: meta.type == 'normal'
                        return [meta.subMap(['id', 'repeat']), file]
                    tumor: meta.type == 'tumor'
                        return [meta.subMap(['id', 'repeat']), file]
                }
            ch_joined_samples = ch_split_samples.normal.join(ch_split_samples.tumor)
        ```

    === "Before"

        ```groovy title="splitting-challenge.nf" linenums="8"
            getSampleIdAndReplicate = { meta, file -> [meta.subMap(['id', 'repeat']), file] }

            ch_normal_samples = ch_samples
                .filter { meta, file -> meta.type == 'normal' }
                .map(getSampleIdAndReplicate)
            ch_tumor_samples = ch_samples
                .filter { meta, file -> meta.type == 'tumor' }
                .map(getSampleIdAndReplicate)
            ch_joined_samples = ch_normal_samples.join(ch_tumor_samples)
        ```

    The `normal` and `tumor` conditions route each sample to an output, and the `return` after each condition reshapes it, so the separate `map` steps and the named closure are no longer needed.
    `ch_split_samples.normal` and `ch_split_samples.tumor` take the place of the two filtered channels.

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output is the same as at the end of the side quest:

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [condescending_liskov] revision: 1424555bd0

    [[id:patientA, interval:chr1], [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]]
    [[id:patientA, interval:chr2], [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]]
    [[id:patientA, interval:chr3], [patientA_rep1_normal.bam, patientA_rep2_normal.bam], [patientA_rep1_tumor.bam, patientA_rep2_tumor.bam]]
    [[id:patientB, interval:chr1], [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]]
    [[id:patientB, interval:chr2], [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]]
    [[id:patientB, interval:chr3], [patientB_rep1_normal.bam], [patientB_rep1_tumor.bam]]
    [[id:patientC, interval:chr1], [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]]
    [[id:patientC, interval:chr2], [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]]
    [[id:patientC, interval:chr3], [patientC_rep1_normal.bam], [patientC_rep1_tumor.bam]]
    ```

    To learn more about `branch()`, including how to route samples to different processes, see [Routing with `.branch()`](../essential_scripting_patterns/index.md#51-routing-with-branch) in the Essential Scripting Patterns side quest.

---

## Challenge 2: Pair the replicates again

Start from the workflow as it stands at the end of the side quest:

```bash
cp ../solutions/splitting_and_grouping/main.nf splitting-challenge.nf
```

At the end of the side quest, each item of `ch_grouped_samples` holds, for one patient and interval, a list of normal files and a list of tumor files: one of each per technical replicate.
That suits a step that works on all the replicates together.
Other steps take one normal/tumor pair at a time, for example a tool that compares a tumor sample to its matched normal.
Once you split a grouped item back up, both replicates of a patient and interval have the same key, `[id, interval]`, because section 4 dropped the `repeat` field.
Only their position in the lists tells you which normal file goes with which tumor file.

Change `splitting-challenge.nf` to add a channel `ch_pairs` that turns each grouped item back into one item per replicate, holding that replicate's normal and tumor files, with the same grouping key.

??? tip "Hint 1"

    The [`transpose()`](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) operator does the reverse of `groupTuple()`: it turns an item that contains lists into one item per position in those lists.

??? tip "Hint 2"

    `transpose()` handles all the lists in an item at once, pairing their elements by position: the first normal file with the first tumor file, and so on.
    The pairs come out right only if the two lists are in matching order; consider whether they are.

??? solution

    Stop viewing `ch_grouped_samples`, and add a channel that transposes it:

    === "After"

        ```groovy title="splitting-challenge.nf" linenums="37" hl_lines="3-5"
                .groupTuple()

            ch_pairs = ch_grouped_samples
                .transpose()
                .view()
        }
        ```

    === "Before"

        ```groovy title="splitting-challenge.nf" linenums="37"
                .groupTuple()
                .view()
        }
        ```

    Run the workflow:

    ```bash
    nextflow run splitting-challenge.nf
    ```

    The output has one item per replicate again, with the same keys as before:

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `splitting-challenge.nf` [loving_leakey] revision: b1eb3cae17

    [[id:patientA, interval:chr1], patientA_rep1_normal.bam, patientA_rep1_tumor.bam]
    [[id:patientA, interval:chr1], patientA_rep2_normal.bam, patientA_rep2_tumor.bam]
    [[id:patientA, interval:chr2], patientA_rep1_normal.bam, patientA_rep1_tumor.bam]
    [[id:patientA, interval:chr2], patientA_rep2_normal.bam, patientA_rep2_tumor.bam]
    [[id:patientA, interval:chr3], patientA_rep1_normal.bam, patientA_rep1_tumor.bam]
    [[id:patientA, interval:chr3], patientA_rep2_normal.bam, patientA_rep2_tumor.bam]
    [[id:patientB, interval:chr1], patientB_rep1_normal.bam, patientB_rep1_tumor.bam]
    [[id:patientB, interval:chr2], patientB_rep1_normal.bam, patientB_rep1_tumor.bam]
    [[id:patientB, interval:chr3], patientB_rep1_normal.bam, patientB_rep1_tumor.bam]
    [[id:patientC, interval:chr1], patientC_rep1_normal.bam, patientC_rep1_tumor.bam]
    [[id:patientC, interval:chr2], patientC_rep1_normal.bam, patientC_rep1_tumor.bam]
    [[id:patientC, interval:chr3], patientC_rep1_normal.bam, patientC_rep1_tumor.bam]
    ```

    Each normal file is paired with the tumor file from the same replicate.
    That's guaranteed, not luck: `groupTuple` built both lists from the same items, each of which already held a normal file and its matching tumor file, so position `n` in one list always matches position `n` in the other.

    To learn more about `transpose()`, including how it handles lists of different lengths, see the [operator reference](https://www.nextflow.io/docs/latest/reference/operator.html#transpose) in the Nextflow documentation.

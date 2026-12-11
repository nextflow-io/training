# Splitting and Grouping

Nextflow provides powerful tools for reshaping the data that flows through a workflow. Real data rarely arrives in the shape a process needs: related files are listed separately, work has to be spread out to run in parallel, and results have to be brought back together.

In this side quest, you'll use channel operators to do all three: split items apart and match them up into pairs, spread the work out so each piece runs as its own task, then gather the results back together. The last two steps are commonly known as the **scatter/gather** pattern.

Nextflow's channel system is at the heart of this flexibility. You can create multiple channels from a single data source, reshape each one, and bring channels back together when needed, so the workflow can mirror the branching and converging paths of complex analyses.

### Learning goals

In this side quest, you'll learn to split and group data using Nextflow's channel operators.
We'll start from a channel of files read from a CSV file, then manipulate and reorganize this data.

By the end of this side quest, you'll be able to separate and combine data streams effectively, using the following techniques:

- Separate items into channels with `filter`
- Pair related items with `join`, on one field or on several fields at once
- Reshape channel items with `map`, `subMap` and named closures
- Make every combination of two channels with `combine`, so the combinations can be processed in parallel
- Bring results back together with `groupTuple`, first by one key and then by another

These skills will help you build workflows that can handle multiple input files and different types of data efficiently, while maintaining clean, maintainable code structure.

### Prerequisites

Before taking on this side quest, you should:

- Have completed the [Hello Nextflow](../../hello_nextflow/index.md) tutorial or equivalent beginner's course.
- Have completed the [Metadata in workflows](../metadata/index.md) side quest, or be comfortable with what it teaches: reading a CSV file with `splitCsv`, building meta maps, accessing their fields (`meta.type`), and closures that unpack each channel item into named parameters (`{ meta, intro -> ... }`).
  This side quest uses all of these from the first section on.

---

## 0. Get started

#### Open the training codespace

If you haven't yet done so, make sure to open the training environment as described in the [Environment Setup](../../envsetup/index.md).

[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/nextflow-io/training?quickstart=1&ref=master)

#### Move into the project directory

Let's move into the directory where the files for this tutorial are located.

```bash
cd side-quests/splitting_and_grouping
```

You can set VSCode to focus on this directory:

```bash
code .
```

The editor opens with the project directory in focus.

#### Review the materials

You'll find a main workflow file, a `modules` directory containing two processes you'll use in sections 3 and 4, and a `data` directory.

```console title="Directory contents"
.
├── data
│   ├── Celine_v1_en.txt
│   ├── Celine_v1_fr.txt
│   ├── introductions.csv
│   ├── Mateo_v1_en.txt
│   ├── Mateo_v1_es.txt
│   ├── Mateo_v2_en.txt
│   ├── Mateo_v2_es.txt
│   ├── Raphael_v1_en.txt
│   ├── Raphael_v1_it.txt
│   └── tumor_normal.csv
├── main.nf
└── modules
    ├── measure.nf
    └── report.nf
```

The `data` directory holds short self-introductions, in the style of the greetings from Hello Nextflow: each person says who they are and what kind of character they are.
The datasheet `introductions.csv` lists them:

```console title="introductions.csv"
id,version,type,introduction
Mateo,1,original,data/Mateo_v1_en.txt
Mateo,2,original,data/Mateo_v2_en.txt
Raphael,1,original,data/Raphael_v1_en.txt
Celine,1,original,data/Celine_v1_en.txt
Mateo,2,translation,data/Mateo_v2_es.txt
Mateo,1,translation,data/Mateo_v1_es.txt
Raphael,1,translation,data/Raphael_v1_it.txt
Celine,1,translation,data/Celine_v1_fr.txt
```

For each person, there is an `original` introduction in English and a `translation` into the person's language: Spanish for Mateo, Italian for Raphael and French for Celine.
Mateo has two versions of his introduction, a short one and a long one, and each version has its own translation.
For example:

```console title="data/Mateo_v2_en.txt"
Hello there! My name is Mateo, and I am a squirrel.
```

```console title="data/Mateo_v2_es.txt"
¡Hola! Me llamo Mateo y soy una ardilla.
```

Our goal is a contrastive analysis: comparing each introduction with its own translation, to see how the translation differs.
The `tumor_normal.csv` file is used in the challenges at the end; you won't need it until then.

#### Review the target

The `modules/report.nf` file contains the process that writes the final reports, one per person:

```groovy title="modules/report.nf" linenums="1"
/*
 * Write a report comparing each introduction of a person with its translation
 */
process REPORT {

    input:
    tuple val(person), val(introductions)

    output:
    path "${person.id}_report.txt"

    script:
    def lines = introductions
        .sort { intro -> intro[0] }
        .collect { version, metrics, original_values, translation_values ->
            def counts = [metrics, original_values, translation_values]
                .transpose()
                .sort { count -> count[0] }
                .collect { metric, original_value, translation_value -> "${metric} ${original_value} -> ${translation_value}" }
            "version ${version}: ${counts.join(', ')}"
        }
    def report = ([person.id] + lines).join('\n')
    """
    echo '${report}' > ${person.id}_report.txt
    """
}
```

You don't need to follow how the script builds the report.
What matters is its input: one item per person, made of the person's meta map and a list with one entry per introduction.
Each entry holds the version, a list of metrics, and the matching lists of values for the original and for the translation.
For Mateo, who has two versions, an input item looks like this (spread over several lines here to make it easier to read):

```console
[
    [id:Mateo],                          // the person
    [
        [
            1,                               // the version
            [words, characters, sentences],  // the metrics
            [6, 28, 1],                      // the values for the original
            [5, 27, 1]                       // the values for the translation
        ],
        [
            2,
            [words, characters, sentences],
            [11, 51, 2],
            [8, 40, 2]
        ]
    ]
]
```

You'll build exactly this in section 4.3, so there's no need to memorize it now.

The datasheet gives us nothing like that: one item per file.
This side quest is about getting from one shape to the other, by splitting, joining, spreading out and grouping the data.

#### Review the starting workflow

The `main.nf` file already reads the datasheet into a channel, using `splitCsv` and `map` to turn each row into a `[meta, intro]` tuple: a meta map of the introduction's metadata, and the path to its file.

```groovy title="main.nf" linenums="1"
#!/usr/bin/env nextflow

workflow {
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }
        .view()
}
```

If you completed the [Metadata in workflows](../metadata/index.md) side quest, you'll recognize this pattern.
Run the workflow to see what the channel contains:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [extravagant_wozniak] revision: d1f0a2da92

    [[id:Mateo, version:1, type:original], data/Mateo_v1_en.txt]
    [[id:Mateo, version:2, type:original], data/Mateo_v2_en.txt]
    [[id:Raphael, version:1, type:original], data/Raphael_v1_en.txt]
    [[id:Celine, version:1, type:original], data/Celine_v1_en.txt]
    [[id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    [[id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    [[id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    [[id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

Each item is a `[meta, intro]` tuple, with the metadata separated from the file path.
This structure is what lets you split and group the items based on their metadata fields.

!!! note

    Throughout this tutorial, we'll use the `ch_` prefix for all channel variables to clearly indicate they are Nextflow channels.

!!! info

    We'll encounter two different concepts called `map` in this training:

    - **Data structure**: The Groovy map (equivalent to dictionaries/hashes in other languages) that stores key-value pairs
    - **Channel operator**: The `.map()` operator that transforms items in a channel

    We'll clarify which one we mean in context, but this distinction is important to understand when working with Nextflow.

#### Review the assignment

Starting from that channel of introductions, your challenge is to write a Nextflow workflow that will:

1. **Separate** the originals from the translations
2. **Pair** each original with its own translation
3. **Measure** each pair on several metrics, in parallel
4. **Gather** the measurements back together, and group them per person
5. **Report** on each person with the `REPORT` process

This pattern is common in data analysis: split the data, match up related items, spread the work out so it runs in parallel, then bring the results back together.
In bioinformatics, for example, the same steps pair tumor samples with normal samples from the same patient; the challenges at the end apply what you learn here to that case.

#### Readiness checklist

Think you're ready to dive in?

- [ ] I understand the goal of this course and its prerequisites
- [ ] My codespace is up and running
- [ ] I've set my working directory appropriately
- [ ] I understand the assignment

If you can check all the boxes, you're good to go.

---

## 1. Filter data into separate channels

Each item in the channel holds a single file, either an original or a translation.
To compare an original with its translation, we'll need both in the same item.
We'll get there by separating the two types first, then joining them back together as pairs, with the original always first, because the measuring step in section 3 takes them in that order.

### 1.1. Filter data with `filter`

We can use the [`filter` operator](https://www.nextflow.io/docs/latest/operator.html#filter) to filter the data based on a condition. Let's say we only want the originals. We can do this by filtering the data based on the `type` field. Let's insert this before the `view` operator.

=== "After"

    ```groovy title="main.nf" linenums="4" hl_lines="6"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }
            .filter { meta, intro -> meta.type == 'original' }
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="4"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }
            .view()
    ```

Run the workflow again to see the filtered result:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [pensive_ritchie] revision: 9d8ba3d91e

    [[id:Mateo, version:1, type:original], data/Mateo_v1_en.txt]
    [[id:Mateo, version:2, type:original], data/Mateo_v2_en.txt]
    [[id:Raphael, version:1, type:original], data/Raphael_v1_en.txt]
    [[id:Celine, version:1, type:original], data/Celine_v1_en.txt]
    ```

We have successfully filtered the data to only include the originals. Let's recap how this works.

The `filter` operator takes a closure that is applied to each element in the channel. If the closure returns `true`, the element is included; if it returns `false`, the element is excluded.

In our case, we want to keep only items where `meta.type == 'original'`. The closure's two parameters, `meta` and `intro`, receive the two elements of each item; the closure accesses the type with `meta.type` and checks if it equals `'original'`.

This filter is chained directly in the channel operation.

### 1.2. Create separate filtered channels

Currently we're applying the filter to the channel created directly from the CSV, but we want to filter this in more ways than one, so let's re-write the logic to create a separate filtered channel for the originals.
A channel can feed several operators: each one receives every item, so `ch_intros` can be filtered once for the originals and again for the translations.

=== "After"

    ```groovy title="main.nf" linenums="4" hl_lines="7 9"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }

        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
        ch_originals
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="4"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }
            .filter { meta, intro -> meta.type == 'original' }
            .view()
    ```

Run the pipeline to see the results:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [magical_wegener] revision: f130c028f6

    [[id:Mateo, version:1, type:original], data/Mateo_v1_en.txt]
    [[id:Mateo, version:2, type:original], data/Mateo_v2_en.txt]
    [[id:Raphael, version:1, type:original], data/Raphael_v1_en.txt]
    [[id:Celine, version:1, type:original], data/Celine_v1_en.txt]
    ```

We've successfully filtered the data and created a separate channel for the originals.

### 1.3. Add a channel for the translations

Let's create a filtered channel for the translations as well:

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="3-4 6-8"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
        ch_originals
            .view { item -> 'Original: ' + item }
        ch_translations
            .view { item -> 'Translation: ' + item }
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10" hl_lines="4"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
        ch_originals
            .view()
    ```

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [nice_miescher] revision: 21d4d3ec78

    Original: [[id:Mateo, version:1, type:original], data/Mateo_v1_en.txt]
    Translation: [[id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    Original: [[id:Mateo, version:2, type:original], data/Mateo_v2_en.txt]
    Translation: [[id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    Original: [[id:Raphael, version:1, type:original], data/Raphael_v1_en.txt]
    Translation: [[id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    Original: [[id:Celine, version:1, type:original], data/Celine_v1_en.txt]
    Translation: [[id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

We've separated out the originals and the translations into two different channels, and used a closure supplied to `view()` to label them differently in the output: `#!groovy ch_translations.view { item -> 'Translation: ' + item }`.

!!! note

    The relative order of `Original:` and `Translation:` lines can vary between runs, since the two `view()` calls belong to independent channels that execute concurrently. The order of items _within_ each label is always preserved.

### Takeaway

In this section, you've learned:

- **Filtering data**: How to filter data with `filter`
- **Splitting data**: How to split data into different channels based on a condition
- **Viewing data**: How to use `view` to print the data and label output from different channels

### What's next?

The originals and translations are now in separate channels; next, you'll join them back together, matching each original to its translation.

---

## 2. Join the originals with their translations

The originals and translations are now in separate channels, but our analysis compares each original with its translation, so we need each pair together in a single item.
To do that, we need to join the two channels back together, making sure to match each original with the right translation.

Nextflow includes many methods for bringing channels together, but in this case the most appropriate operator is [`join`](https://www.nextflow.io/docs/latest/operator.html#join). If you are familiar with SQL, it acts like an inner `JOIN` on a key: only items with a match in both channels come out.

### 2.1. Use `map` and `join` to match up items by the person's ID

If we check the [`join`](https://www.nextflow.io/docs/latest/operator.html#join) documentation, we can see that by default it joins two channels based on the first item in each tuple.

#### 2.1.1. Check the data structure

Look back at the output from section 1.3.
The first element of each tuple is the whole meta map, and `join` matches on that first element.
An original and its translation have different meta maps, since their `type` fields differ, so they would never match.
For `join` to work, we should put the `id` field on its own as the first element of each tuple.

#### 2.1.2. Isolate the `id` field

To isolate the `id` field, we can use the [`map` operator](https://www.nextflow.io/docs/latest/operator.html#map) to create a new tuple with the `id` field as the first element.

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="3 6"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_originals
            .view { item -> 'Original: ' + item }
        ch_translations
            .view { item -> 'Translation: ' + item }
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
        ch_originals
            .view { item -> 'Original: ' + item }
        ch_translations
            .view { item -> 'Translation: ' + item }
    ```

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [admiring_jang] revision: e06170c424

    Original: [Mateo, [id:Mateo, version:1, type:original], data/Mateo_v1_en.txt]
    Original: [Mateo, [id:Mateo, version:2, type:original], data/Mateo_v2_en.txt]
    Original: [Raphael, [id:Raphael, version:1, type:original], data/Raphael_v1_en.txt]
    Original: [Celine, [id:Celine, version:1, type:original], data/Celine_v1_en.txt]
    Translation: [Mateo, [id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    Translation: [Mateo, [id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    Translation: [Raphael, [id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    Translation: [Celine, [id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

It might be subtle, but you should be able to see the first element in each tuple is now the `id` field.

#### 2.1.3. Join the two channels

Now we can use the `join` operator to match up the two channels based on the `id` field.

Once again, we will use `view` to print the joined outputs.

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="8-10"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.id, meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10" hl_lines="7-10"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_originals
            .view { item -> 'Original: ' + item }
        ch_translations
            .view { item -> 'Translation: ' + item }
    ```

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [dreamy_pike] revision: 78c6a6d7f7

    [Mateo, [id:Mateo, version:1, type:original], data/Mateo_v1_en.txt, [id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    [Mateo, [id:Mateo, version:2, type:original], data/Mateo_v2_en.txt, [id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    [Raphael, [id:Raphael, version:1, type:original], data/Raphael_v1_en.txt, [id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    [Celine, [id:Celine, version:1, type:original], data/Celine_v1_en.txt, [id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

It's a little hard to tell because it's so wide, but each tuple now has the format:

- `id`: The person's ID, which `join` matched on
- `original_meta_map`: The original's meta map
- `original_intro`: The original introduction's file
- `translation_meta_map`: The translation's meta map
- `translation_intro`: The translation's file

Raphael and Celine look fine, but look at Mateo's two rows.
His short original (`Mateo_v1_en.txt`) has been paired with the translation of his long one (`Mateo_v2_es.txt`), and the other way around.

The key `Mateo` appears twice in each channel, once per version, so it doesn't identify a single introduction.
When a key appears more than once, `join` pairs the items in the order they arrive.
In the datasheet, Mateo's translations are listed in the opposite order from his originals, so the pairs came out crossed, and nothing warned us.

!!! tip

    Add `failOnDuplicate: true` to `join` to make the run fail with an error when a key appears more than once, instead of pairing the items silently.

!!! warning

    The `join` operator will discard any un-matched tuples. In this example, every original has a translation, but if this is not true you must use the parameter `remainder: true` to keep the unmatched tuples. Check the [documentation](https://www.nextflow.io/docs/latest/operator.html#join) for more details.

So now you know how to use `map` to isolate a field in a tuple, and how to use `join` to combine tuples based on the first field.
You've also seen that the joining key must identify each item uniquely.
Next, we'll fix the crossed pairs by joining on more than one field.

### 2.2. Join on multiple fields

To match each version of an introduction with the translation of that same version, we need to join on both the `id` and the `version` fields.
There are actually multiple ways to achieve this but we are going to focus on creating a new joining key which includes both of them.
We'll start with a plain list of the two values, to show that a key can be any value, then improve on it in the next section.

Let's start by creating a new joining key. We can do this in the same way as before by using the [`map` operator](https://www.nextflow.io/docs/latest/operator.html#map) to create a new tuple with the `id` and `version` fields as the first element.

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="3 6"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [[meta.id, meta.version], meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [[meta.id, meta.version], meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10" hl_lines="3 6"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.id, meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.id, meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

Now the join uses both the `id` and `version` fields. Run the workflow:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [tender_curran] revision: 3d2107ab72

    [[Mateo, 1], [id:Mateo, version:1, type:original], data/Mateo_v1_en.txt, [id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    [[Mateo, 2], [id:Mateo, version:2, type:original], data/Mateo_v2_en.txt, [id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    [[Raphael, 1], [id:Raphael, version:1, type:original], data/Raphael_v1_en.txt, [id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    [[Celine, 1], [id:Celine, version:1, type:original], data/Celine_v1_en.txt, [id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

Each version of Mateo's introduction is now paired with its own translation.
The two pairs may not come out in the same order in every run: `join` emits each pair as soon as both of its items have arrived, but the pairs themselves are always the same.
Note how we have a tuple of two elements (`id` and `version` fields) as the first element of each joined result. This demonstrates how complex items can be used as a joining key, enabling fairly intricate matching between items.

If you want to explore more ways to join on different keys, check out the [join operator documentation](https://www.nextflow.io/docs/latest/operator.html#join) for additional options and examples.

### 2.3. Use `subMap` to create a new joining key

The previous approach loses the field names from our joining key: the `id` and `version` fields become just a list of values. To retain the field names for later access, we can use the [`subMap` method](<https://docs.groovy-lang.org/latest/html/groovy-jdk/java/util/Map.html#subMap(java.util.Collection)>).

The `subMap` method extracts only the specified key-value pairs from a map. Here we'll extract just the `id` and `version` fields to create our joining key.

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="3 6"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10" hl_lines="3 6"
        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [[meta.id, meta.version], meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [[meta.id, meta.version], meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [crazy_tesla] revision: c968cceafa

    [[id:Mateo, version:2], [id:Mateo, version:2, type:original], data/Mateo_v2_en.txt, [id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    [[id:Mateo, version:1], [id:Mateo, version:1, type:original], data/Mateo_v1_en.txt, [id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    [[id:Raphael, version:1], [id:Raphael, version:1, type:original], data/Raphael_v1_en.txt, [id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    [[id:Celine, version:1], [id:Celine, version:1, type:original], data/Celine_v1_en.txt, [id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

Now we have a new joining key that not only includes the `id` and `version` fields but also retains the field names so we can access them later by name, such as `id` and `version`.
A map works as a joining key whenever the maps are equal; the whole meta map wouldn't match in section 2.1 only because the `type` field differs between an original and its translation.

### 2.4. Use a named closure in map

The same `map` code still appears twice. To avoid duplication and reduce errors, we can use a named closure. A named closure allows us to create a reusable function that we can call in multiple places.

To do so, we define the closure as a new variable, then pass it to `map` in place of the code it replaces:

=== "After"

    ```groovy title="main.nf" linenums="4" hl_lines="7 11 14"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }

        getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }

        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map(getIdAndVersion)
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map(getIdAndVersion)

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="4" hl_lines="9 12"
        ch_intros = channel.fromPath('./data/introductions.csv')
            .splitCsv(header: true)
            .map { row ->
                [[id: row.id, version: row.version, type: row.type], row.introduction]
            }

        ch_originals = ch_intros
            .filter { meta, intro -> meta.type == 'original' }
            .map { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }
        ch_translations = ch_intros
            .filter { meta, intro -> meta.type == 'translation' }
            .map { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }

        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

!!! note

    The `map` operator has switched from using `{ }` to using `( )`. In both cases, `map` receives a closure: `.map { ... }` is shorthand for `.map({ ... })`. With a closure stored in a variable, you pass the variable in the parentheses: `.map(getIdAndVersion)`.

Run the workflow once more to check everything is still working:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [disturbed_sammet] revision: 6f44d2f8f5

    [[id:Mateo, version:2], [id:Mateo, version:2, type:original], data/Mateo_v2_en.txt, [id:Mateo, version:2, type:translation], data/Mateo_v2_es.txt]
    [[id:Mateo, version:1], [id:Mateo, version:1, type:original], data/Mateo_v1_en.txt, [id:Mateo, version:1, type:translation], data/Mateo_v1_es.txt]
    [[id:Raphael, version:1], [id:Raphael, version:1, type:original], data/Raphael_v1_en.txt, [id:Raphael, version:1, type:translation], data/Raphael_v1_it.txt]
    [[id:Celine, version:1], [id:Celine, version:1, type:original], data/Celine_v1_en.txt, [id:Celine, version:1, type:translation], data/Celine_v1_fr.txt]
    ```

The output is the same as before.
Using a named closure allows us to reuse the same transformation in multiple places, reducing the risk of errors and making the code more readable and maintainable.

### 2.5. Remove repeated information

Each item still repeats information.
The `id` and `version` fields appear three times: once in the joining key, and again in each of the two meta maps.
The only other field in the meta maps is `type`, and we don't need it either: the `join` operator puts the elements from the left channel before those from the right channel, so with the originals on the left and the translations on the right, each item has this structure: `key, <original elements>, <translation elements>`.

Since we know the position of each element, we can drop the meta maps from the items entirely, and keep just the joining key and the two files.
We can do this here because the meta maps hold nothing else; with richer metadata, you would keep the fields you still need, for example by adding them to the `subMap` key:

=== "After"

    ```groovy title="main.nf" linenums="10" hl_lines="1"
        getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }
    ```

=== "Before"

    ```groovy title="main.nf" linenums="10" hl_lines="1"
        getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), meta, intro] }
    ```

Run again to see the result:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [loquacious_brattain] revision: d289bf46f1

    [[id:Mateo, version:1], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt]
    [[id:Mateo, version:2], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt]
    [[id:Raphael, version:1], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt]
    [[id:Celine, version:1], data/Celine_v1_en.txt, data/Celine_v1_fr.txt]
    ```

Each tuple now contains just the joining key and the two file paths, with no repeated fields.

### Takeaway

In this section, you've learned:

- **Manipulating Tuples**: How to use `map` to isolate a field in a tuple
- **Joining Tuples**: How to use `join` to combine tuples based on the first field
- **Unique joining keys**: Why the joining key must identify each item uniquely
- **Multiple Field Joining**: How to join on multiple fields for more precise matching
- **Creating Joining Keys**: How to use `subMap` to create a new joining key
- **Named Closures**: How to use a named closure in map
- **Data Structure Optimization**: How to streamline channel structure by removing redundant information

Your workflow now separates the originals and translations, then joins them back together by person and version.
This is a common pattern, where items processed independently need to be matched up again.

### What's next?

Next, you'll measure each pair on several metrics, running every measurement in parallel.

---

## 3. Measure every pair on every metric

A contrastive analysis looks at several properties of each pair: here, we'll count the words, the characters and the sentences of each original and its translation.
Each measurement is independent of the others, so they can all run at the same time, as separate tasks.
Counting words is quick, but in real analyses each of these steps would typically run an expensive tool, which is where spreading the work out over many tasks pays off.
The same pattern spreads a genome over intervals, or a dataset over a range of parameter values; the first challenge at the end does the former.
To do that, we need one channel item per pair and per metric.

This is the scatter half of the scatter/gather pattern: spreading the work out over many independent tasks.
In section 4, you'll gather the results back together.

### 3.1. Make every pair and metric combination using `combine`

Let's start by creating a channel of metrics. We will just use the 3 metrics we define here; in a real workflow, they could come from a parameter or a file.

Then, to make one item per pair and per metric, we need the Cartesian product of the pairs and the metrics: every pair repeated once for each metric. We can achieve this by using the [`combine` operator](https://www.nextflow.io/docs/latest/operator.html#combine). It takes every item from one channel and repeats it for each item in the other channel.

=== "After"

    ```groovy title="main.nf" linenums="19" hl_lines="3 5-7"
        ch_pairs = ch_originals
            .join(ch_translations)
        ch_metrics = channel.of('words', 'characters', 'sentences')

        ch_measurements = ch_pairs
            .combine(ch_metrics)
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="19" hl_lines="3"
        ch_pairs = ch_originals
            .join(ch_translations)
        ch_pairs.view()
    ```

Now let's run it and see what happens:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [marvelous_torvalds] revision: ccd92561cf

    [[id:Mateo, version:2], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt, words]
    [[id:Mateo, version:2], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt, characters]
    [[id:Mateo, version:2], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt, sentences]
    [[id:Mateo, version:1], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt, words]
    [[id:Mateo, version:1], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt, characters]
    [[id:Mateo, version:1], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt, sentences]
    [[id:Raphael, version:1], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt, words]
    [[id:Raphael, version:1], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt, characters]
    [[id:Raphael, version:1], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt, sentences]
    [[id:Celine, version:1], data/Celine_v1_en.txt, data/Celine_v1_fr.txt, words]
    [[id:Celine, version:1], data/Celine_v1_en.txt, data/Celine_v1_fr.txt, characters]
    [[id:Celine, version:1], data/Celine_v1_en.txt, data/Celine_v1_fr.txt, sentences]
    ```

Success! We have repeated every pair for each of the 3 metrics: 4 pairs times 3 metrics gives 12 items.
Note that `combine` adds the metric to the end of each tuple, rather than nesting the pair inside a new tuple, so each item now has four elements.

### 3.2. Move the metric into the key

The metric is now the last element of each item. It belongs with the key instead: `combine` made the 12 items, and putting the metric in the key records which measurement each one is, so every item has a key of its own.
The process you'll use in section 3.3 reads the metric from the key, and in section 4, dropping it from the key again is what lets `groupTuple` merge the measurements back together.
We can use the `map` operator to move it into the key, using the `+` operator on maps (as in the Metadata side quest), which returns a copy of the map with the new field added:

=== "After"

    ```groovy title="main.nf" linenums="23" hl_lines="3-5"
        ch_measurements = ch_pairs
            .combine(ch_metrics)
            .map { key, original, translation, metric ->
                [key + [metric: metric], original, translation]
            }
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="23"
        ch_measurements = ch_pairs
            .combine(ch_metrics)
            .view()
    ```

Let's break down what this `map` operation does step by step.

First, we name each element of the item in the closure's parameters: the key, the original, the translation and the metric.

```groovy
.map { key, original, translation, metric ->
```

Second, we build a new tuple, with the metric added to the key using `+`:

```groovy
[key + [metric: metric], original, translation]
```

Let's run it again and check the channel contents:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [ecstatic_wescoff] revision: de1d1440d5

    [[id:Mateo, version:1, metric:words], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt]
    [[id:Mateo, version:1, metric:characters], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt]
    [[id:Mateo, version:1, metric:sentences], data/Mateo_v1_en.txt, data/Mateo_v1_es.txt]
    [[id:Mateo, version:2, metric:words], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt]
    [[id:Mateo, version:2, metric:characters], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt]
    [[id:Mateo, version:2, metric:sentences], data/Mateo_v2_en.txt, data/Mateo_v2_es.txt]
    [[id:Raphael, version:1, metric:words], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt]
    [[id:Raphael, version:1, metric:characters], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt]
    [[id:Raphael, version:1, metric:sentences], data/Raphael_v1_en.txt, data/Raphael_v1_it.txt]
    [[id:Celine, version:1, metric:words], data/Celine_v1_en.txt, data/Celine_v1_fr.txt]
    [[id:Celine, version:1, metric:characters], data/Celine_v1_en.txt, data/Celine_v1_fr.txt]
    [[id:Celine, version:1, metric:sentences], data/Celine_v1_en.txt, data/Celine_v1_fr.txt]
    ```

Each item now has a key that identifies one measurement: which person, which version and which metric.

### 3.3. Measure each pair with a process

The `modules/measure.nf` file contains a process that takes one item and measures its metric on the original and on the translation:

```groovy title="modules/measure.nf" linenums="1"
/*
 * Measure one metric on an introduction and on its translation
 */
process MEASURE {

    input:
    tuple val(key), path(original), path(translation)

    output:
    tuple val(key), eval('cat original.count'), eval('cat translation.count')

    script:
    def count = [
        words: 'wc -w',
        characters: "tr -d '\\n' | LC_ALL=C.UTF-8 wc -m",
        sentences: "grep -o '[.!?]' | wc -l",
    ][key.metric]
    """
    cat ${original} | ${count} > original.count
    cat ${translation} | ${count} > translation.count
    """
}
```

You don't need to follow every detail of the module: what matters for this side quest is the shape of what goes in and what comes out.
Each input is a tuple of the key and the two files; each output is a tuple of the key and the two counts.
In case you're curious, the `count` map holds the command that counts each metric, `[key.metric]` picks the one for this item, and the [`eval` outputs](https://www.nextflow.io/docs/latest/process.html#outputs) capture the result of a command as a value rather than a file.

Include the process at the top of `main.nf`:

=== "After"

    ```groovy title="main.nf" linenums="1" hl_lines="3"
    #!/usr/bin/env nextflow

    include { MEASURE } from './modules/measure.nf'

    workflow {
    ```

=== "Before"

    ```groovy title="main.nf" linenums="1"
    #!/usr/bin/env nextflow

    workflow {
    ```

Then prepare the input channel and call the process on it:

=== "After"

    ```groovy title="main.nf" linenums="25" hl_lines="7-11"
        ch_measurements = ch_pairs
            .combine(ch_metrics)
            .map { key, original, translation, metric ->
                [key + [metric: metric], original, translation]
            }

        ch_measure_in = ch_measurements.map { key, original, translation ->
            [key, file(original), file(translation)]
        }
        ch_values = MEASURE(ch_measure_in)
        ch_values.view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="25" hl_lines="6"
        ch_measurements = ch_pairs
            .combine(ch_metrics)
            .map { key, original, translation, metric ->
                [key + [metric: metric], original, translation]
            }
            .view()
    ```

The `introduction` column of the datasheet gives the files' paths as strings, relative to the project directory, and a process `path` input doesn't accept a relative path string (the Metadata side quest's datasheet used absolute paths, which is why it didn't need this).
So before calling `MEASURE`, we use `map` to convert the two paths with `file()`, which turns each one into a file object.
In your own workflows, you would normally do this when reading the datasheet; we do it here so that the outputs earlier in this side quest could show the short paths.

Run the workflow:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [jolly_murdock] revision: 47a03e99b7

    executor >  local (12)
    [c8/91d467] MEASURE (12) | 12 of 12 ✔

    [[id:Celine, version:1, metric:words], 6, 5]
    [[id:Mateo, version:2, metric:characters], 51, 40]
    [[id:Mateo, version:2, metric:sentences], 2, 2]
    [[id:Raphael, version:1, metric:characters], 28, 32]
    [[id:Mateo, version:2, metric:words], 11, 8]
    [[id:Mateo, version:1, metric:words], 6, 5]
    [[id:Raphael, version:1, metric:words], 6, 5]
    [[id:Mateo, version:1, metric:characters], 28, 27]
    [[id:Mateo, version:1, metric:sentences], 1, 1]
    [[id:Raphael, version:1, metric:sentences], 1, 1]
    [[id:Celine, version:1, metric:characters], 26, 29]
    [[id:Celine, version:1, metric:sentences], 1, 1]
    ```

The process ran 12 tasks, one per item, and each item now holds the key and the two counts.
For example, the long version of Mateo's introduction has 11 words in English, and 8 in its Spanish translation.

!!! note

    The tasks run in parallel and finish in any order, so the order of the items varies from one run to the next.

### Takeaway

In this section, you've learned:

- **Making combinations**: How to use `combine` to repeat every item of one channel for each item of another
- **Organizing channel structure**: How to name each element of an item in the closure's parameters, and use `map` to restructure it
- **Adding a field to the key**: How to use `+` to add a field to the key, so each combination has a key of its own
- **Processing the combinations**: How to pass the combined items to a process so each one runs as its own task
- **Converting paths**: How to turn path strings into file objects with `file()`; in your own code, do this in the `map` that reads the datasheet

### What's next?

Next, you'll gather the measurements back together, into one report per person.

---

## 4. Gather the measurements back together

Each measurement is now a separate item.
To write the reports, we need to bring the measurements back together into the shape `REPORT` expects (see section 0): one item per person, holding one entry per introduction.
We'll do it in two steps:

1. Gather the metrics of each introduction: the three measurements of one introduction and its translation, back in a single item. This is the gather half of the scatter/gather pattern, undoing the spreading from section 3.
2. Group the introductions of each person into a single item, ready for `REPORT`.

Nextflow's main tool for this is the [`groupTuple` operator](https://www.nextflow.io/docs/latest/operator.html#grouptuple).

### 4.1. Isolate the grouping key

`groupTuple` groups items by their first element, so we first need to build a key with just the fields to group by.
To gather the metrics of each introduction, the key must keep the `id` and `version` fields, which identify an introduction, and drop the `metric` field: this undoes the step from section 3.2 that added it.

We still want to know which values come from which metric, though, so we move the metric out of the key and into the item, next to the values.
We can reuse the `subMap` method from before to isolate our `id` and `version` fields, using the `map` operator to rebuild each item:

=== "After"

    ```groovy title="main.nf" linenums="34" hl_lines="3-7"
        ch_values = MEASURE(ch_measure_in)

        ch_per_intro = ch_values
            .map { key, original_value, translation_value ->
                [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
            }
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="34" hl_lines="2"
        ch_values = MEASURE(ch_measure_in)
        ch_values.view()
    ```

Let's run it again and check the channel contents:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [tiny_bhaskara] revision: dded5b8f45

    executor >  local (12)
    [1b/5d561b] MEASURE (12) | 12 of 12 ✔

    [[id:Raphael, version:1], sentences, 1, 1]
    [[id:Mateo, version:1], words, 6, 5]
    [[id:Mateo, version:2], sentences, 2, 2]
    [[id:Mateo, version:2], words, 11, 8]
    [[id:Celine, version:1], words, 6, 5]
    [[id:Mateo, version:1], characters, 28, 27]
    [[id:Mateo, version:1], sentences, 1, 1]
    [[id:Raphael, version:1], words, 6, 5]
    [[id:Raphael, version:1], characters, 28, 32]
    [[id:Mateo, version:2], characters, 51, 40]
    [[id:Celine, version:1], characters, 26, 29]
    [[id:Celine, version:1], sentences, 1, 1]
    ```

Each item now has the grouping key, then the metric, then the two values.
We have successfully isolated the `id` and `version` fields, but not grouped the items yet.

!!! note

    The `metric` field has to leave the key, because the next step gathers the metrics together. If it stayed in the key, each metric would form its own group.

### 4.2. Gather the metrics with `groupTuple`

Let's now group the items by this new key, using the `groupTuple` operator.

=== "After"

    ```groovy title="main.nf" linenums="36" hl_lines="5"
        ch_per_intro = ch_values
            .map { key, original_value, translation_value ->
                [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
            }
            .groupTuple()
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="36"
        ch_per_intro = ch_values
            .map { key, original_value, translation_value ->
                [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
            }
            .view()
    ```

That's all there is to it! We just added a single line of code. Let's see what happens when we run it:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [naughty_perlman] revision: a39a1496d8

    executor >  local (12)
    [c0/cdb80c] MEASURE (12) | 12 of 12 ✔

    [[id:Raphael, version:1], [words, sentences, characters], [6, 1, 28], [5, 1, 32]]
    [[id:Mateo, version:1], [words, sentences, characters], [6, 1, 28], [5, 1, 27]]
    [[id:Celine, version:1], [words, characters, sentences], [6, 26, 1], [5, 29, 1]]
    [[id:Mateo, version:2], [sentences, characters, words], [2, 51, 11], [2, 40, 8]]
    ```

Note our data has changed structure: each introduction is back to a single item, and within it, the metrics and values are now in lists.
`groupTuple` collects all the items that share the same key, and turns each of the other elements into a list of the values from those items.
This is important to remember when trying to handle the data downstream.

The lists stay aligned: the first metric, the first original value and the first translation value all come from the same item, and so on.
For example, `[[id:Mateo, version:1], [words, sentences, characters], [6, 1, 28], [5, 1, 27]]` reads as: 6 words in the original and 5 in the translation, 1 sentence in each, and 28 characters in the original and 27 in the translation.
The metrics come out in a different order from one item to the next, since the tasks finish in any order, but the alignment always holds.

!!! note

    `groupTuple` can't know that a group is complete until its input channel has ended, so it waits for all the items before emitting any groups.
    If you know how many items each group should have, the `size` option lets it emit each group as soon as it is full.
    Its `sort` option, on the other hand, sorts each list on its own, which would break the alignment between them.

!!! tip

    This arrival order is also why section 1 split the introductions and joined them, rather than grouping originals and translations together with `groupTuple`: a group would list each original and its translation in whichever order they arrived, while `join` always puts the item from its left channel first.

### 4.3. Group the introductions of each person

`REPORT` takes one item per person, so we group again, with a key that keeps only the `id` field.

`REPORT` also expects each introduction as a single entry: its version, its metrics, and its two lists of values.
So for each item, we pack these four elements into one before grouping.
Without the packing, `groupTuple` would still keep everything aligned, but as four separate lists of lists, one for the versions, one for the metrics and so on, which is harder to read and to work with:

=== "After"

    ```groovy title="main.nf" linenums="36" hl_lines="7-12"
        ch_per_intro = ch_values
            .map { key, original_value, translation_value ->
                [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
            }
            .groupTuple()

        ch_per_person = ch_per_intro
            .map { key, metrics, original_values, translation_values ->
                [key.subMap(['id']), [key.version, metrics, original_values, translation_values]]
            }
            .groupTuple()
            .view()
    ```

=== "Before"

    ```groovy title="main.nf" linenums="36" hl_lines="6"
        ch_per_intro = ch_values
            .map { key, original_value, translation_value ->
                [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
            }
            .groupTuple()
            .view()
    ```

Run the workflow:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [special_pasteur] revision: 2a44aea9ab

    executor >  local (12)
    [40/8b7239] MEASURE (11) | 12 of 12 ✔

    [[id:Mateo], [[1, [characters, sentences, words], [28, 1, 6], [27, 1, 5]], [2, [characters, words, sentences], [51, 11, 2], [40, 8, 2]]]]
    [[id:Raphael], [[1, [sentences, words, characters], [1, 6, 28], [1, 5, 32]]]]
    [[id:Celine], [[1, [words, sentences, characters], [6, 1, 26], [5, 1, 29]]]]
    ```

Each person now has a single item: their ID, and a list with one entry per introduction, holding the version, the metrics, the values for the original, and the values for the translation.
This is exactly the shape `REPORT` expects.

### 4.4. Write the reports

All that's left is to call `REPORT`.
Include it at the top of `main.nf`:

=== "After"

    ```groovy title="main.nf" linenums="1" hl_lines="4"
    #!/usr/bin/env nextflow

    include { MEASURE } from './modules/measure.nf'
    include { REPORT } from './modules/report.nf'

    workflow {
    ```

=== "Before"

    ```groovy title="main.nf" linenums="1"
    #!/usr/bin/env nextflow

    include { MEASURE } from './modules/measure.nf'

    workflow {
    ```

Then call it on the per-person channel, and view the contents of each report file:

=== "After"

    ```groovy title="main.nf" linenums="43" hl_lines="7-8"
        ch_per_person = ch_per_intro
            .map { key, metrics, original_values, translation_values ->
                [key.subMap(['id']), [key.version, metrics, original_values, translation_values]]
            }
            .groupTuple()

        ch_reports = REPORT(ch_per_person)
        ch_reports.view { report -> report.text }
    ```

=== "Before"

    ```groovy title="main.nf" linenums="43" hl_lines="6"
        ch_per_person = ch_per_intro
            .map { key, metrics, original_values, translation_values ->
                [key.subMap(['id']), [key.version, metrics, original_values, translation_values]]
            }
            .groupTuple()
            .view()
    ```

`REPORT` outputs a file per person; `report.text` reads the file's contents, so `view` prints the report itself rather than its path.

Run the workflow:

```bash
nextflow run main.nf
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [nasty_euler] revision: 305af4a639

    executor >  local (15)
    [73/90d1d4] MEASURE (12) | 12 of 12 ✔
    [37/89a810] REPORT (3)   | 3 of 3 ✔

    Raphael
    version 1: characters 28 -> 32, sentences 1 -> 1, words 6 -> 5
    Mateo
    version 1: characters 28 -> 27, sentences 1 -> 1, words 6 -> 5
    version 2: characters 51 -> 40, sentences 2 -> 2, words 11 -> 8
    Celine
    version 1: characters 26 -> 29, sentences 1 -> 1, words 6 -> 5
    ```

The measurements that were spread out over separate tasks are back together, as one report per person.
Each line compares an introduction with its translation, metric by metric: for example, the long version of Mateo's introduction loses 3 words in Spanish, and 11 characters.

### Takeaway

In this section, you've learned:

- **Isolating grouping keys**: How to use `subMap` to extract specific fields for grouping
- **Gathering results**: How to use `groupTuple` to bring the results of spread-out tasks back together
- **Understanding grouped data structures**: How `groupTuple` turns each non-key element into a list, with the lists kept aligned
- **Shaping data for a process**: How to group again, and pack elements together, to match what a process expects as input

### What's next?

Review what you've learned in the summary, then put it to use in the challenges.

---

## Summary

In this side quest, you reshaped a channel of single files into the input a reporting process needs.
You split the introductions with `filter`, paired each original with its translation using `join` on a key that identifies each pair uniquely, spread every pair over the metrics with `combine` and a field added to the key, gathered the results with `groupTuple` (twice, with a smaller key each time), and passed them to `REPORT`.

None of this needed loops: each step describes what should happen to every item, and the same workflow handles three people or three thousand, with Nextflow running the independent tasks in parallel.

### Key patterns

1.  **Starting from structured input data:** The workflow starts from a channel of `[meta, intro]` tuples read from a CSV file (the pattern from [Metadata in workflows](../metadata/index.md))

    ```groovy
    ch_intros = channel.fromPath('./data/introductions.csv')
        .splitCsv(header: true)
        .map { row ->
            [[id: row.id, version: row.version, type: row.type], row.introduction]
        }
    ```

2.  **Splitting data into separate channels:** We used `filter` to divide data into independent streams based on the `type` field

    ```groovy
    ch_intros.filter { meta, intro -> meta.type == 'original' }
    ```

3.  **Joining matched items:** We used `join` to recombine related items, using a joining key that identifies each item uniquely

    - Join two channels by key (first element of tuple)

    ```groovy
    ch_originals.join(ch_translations)
    ```

    - Join on multiple fields using `subMap`

    ```groovy
    getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }

    ch_originals = ch_intros
        .filter { meta, intro -> meta.type == 'original' }
        .map(getIdAndVersion)
    ch_translations = ch_intros
        .filter { meta, intro -> meta.type == 'translation' }
        .map(getIdAndVersion)

    ch_pairs = ch_originals.join(ch_translations)
    ```

4.  **Spreading work over combinations:** We used `combine` to repeat every pair for each metric, so each combination can be processed as its own task.

    ```groovy
    ch_pairs.combine(ch_metrics)
    ```

5.  **Grouping and gathering by keys:** We used `groupTuple` to group by the first element in each tuple, first gathering the metrics of each introduction, then grouping the introductions of each person.

    ```groovy
    ch_values.map { key, original_value, translation_value ->
            [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
        }
        .groupTuple()
    ```

6.  **The key defines the group:** A field in the key keeps items apart when grouping; dropping it with `subMap` merges them.

    - Add a field to the key, so each item has a key of its own

    ```groovy
    [key + [metric: metric], original, translation]
    ```

    - Drop it from the key, so `groupTuple` merges the items

    ```groovy
    [key.subMap(['id', 'version']), key.metric, original_value, translation_value]
    ```

7.  **Optimizing the data structure:** We used `subMap` to extract specific fields and created a named closure for making transformations reusable.

    - Extract specific fields from a map

    ```groovy
    meta.subMap(['id', 'version'])
    ```

    - Use named closure for reusable transformations

    ```groovy
    getIdAndVersion = { meta, intro -> [meta.subMap(['id', 'version']), intro] }
    ch_originals.map(getIdAndVersion)
    ```

### Additional resources

- [filter](https://www.nextflow.io/docs/latest/operator.html#filter)
- [map](https://www.nextflow.io/docs/latest/operator.html#map)
- [join](https://www.nextflow.io/docs/latest/operator.html#join)
- [groupTuple](https://www.nextflow.io/docs/latest/operator.html#grouptuple)
- [combine](https://www.nextflow.io/docs/latest/operator.html#combine)

---

## What's next?

To go further, try the [Splitting and Grouping challenges](splitting_and_grouping_challenges.md).
The first one applies what you learned here to a bioinformatics case, pairing tumor samples with normal samples from the same patients; the second extends this workflow with a Nextflow feature this side quest doesn't cover.

Return to the [menu of Side Quests](../index.md) or click the button in the bottom right of the page to move on to the next topic in the list.

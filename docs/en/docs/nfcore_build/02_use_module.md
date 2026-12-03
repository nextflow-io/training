# Part 2: Use an nf-core module

In this second part of the Build with nf-core training course, we show you how to find, install, and use an existing nf-core module in your pipeline.

One of the great benefits of working with nf-core is the ability to leverage pre-built, tested modules from the [nf-core/modules](https://github.com/nf-core/modules) repository.
Rather than writing every process from scratch, you can install and use community-maintained modules that follow best practices.

To demonstrate how this works, we'll replace the custom `collectGreetings` module with the `find/concatenate` module from nf-core/modules in the `core-hello` pipeline.

??? info "How to begin from this section"

    This section of the course assumes you have completed [Part 1: Rewrite Hello for nf-core](./01_rewrite_hello.md) and have a working `core-hello` pipeline.

    If you did not complete Part 1 or want to start fresh for this part, you can use the `core-hello-part1` solution as your starting point.
    Run this command from within the `nfcore-build/` directory:

    ```bash
    cp -r solutions/core-hello-part1 core-hello
    cd core-hello
    ```

    This gives you a fully functional nf-core pipeline ready for adding modules.
    You can test that it runs successfully by running the following command:

    ```bash
    nextflow run . --outdir core-hello-results -profile test,docker
    ```

---

## 1. Find and install a suitable nf-core module

First, let's learn how to find an existing nf-core module and install it into our pipeline.

We'll aim to replace the `collectGreetings` process, which uses the Unix `cat` command to concatenate multiple greeting files into one.
Concatenating files is a very common operation, so it stands to reason that there might already be a module in nf-core designed for that purpose.

Let's dive in.

### 1.1. Browse available modules on the nf-core website

The nf-core project maintains a centralized catalog of modules at [https://nf-co.re/modules](https://nf-co.re/modules).

Navigate to the modules page in your web browser and use the search bar to search for 'concatenate'.

![module search results](./img/module-search-results.png)

As you can see, there are quite a few results, many of them modules designed to concatenate very specific types of files.
Among them, you should see one called `find_concatenate` that is general-purpose.

!!! info "Module naming convention"

    The underscore (`_`) is used as a stand-in for the slash (`/`) character in module names.

    nf-core modules follow the naming convention `software/command` when a tool provides multiple commands, like `samtools/view` (samtools package, view command) or `gatk/haplotypecaller` (GATK package, HaplotypeCaller command).
    For tools that provide only one main command, modules use a single level like `fastqc` or `multiqc`.

Click on the `find_concatenate` module box to view the module documentation.

The module page shows:

- A short description: "A module for concatenation of gzipped or uncompressed files getting around UNIX terminal argument size"
- Installation command: `nf-core modules install find/concatenate`
- Input and output channel structure
- Available parameters

### 1.2. List available modules from the command line

Alternatively, you can also search for modules directly from the command line using nf-core tools.

```bash
nf-core modules list remote
```

??? success "Command output (truncated)"

    ```console
    ...
    │ fastqc                                                │
    │ find/concatenate                                      │
    │ gatk4/applybqsr                                       │
    │ gatk4/baserecalibrator                                │
    ...
    ```

This will display a list of all available modules in the nf-core/modules repository, though it's a little less convenient if you don't already know the name of the module you're searching for.
However, if you do, you can pipe the list to `grep` to find specific modules:

```bash
nf-core modules list remote | grep 'find/concatenate'
```

??? success "Command output"

    ```console
    │ find/concatenate                                      │
    ```

Just keep in mind that `grep` approach will only pull out results with the search term in their name.

### 1.3. Get detailed information about the module

To see detailed information about a specific module from the command line, use the `info` command:

```bash
nf-core modules info find/concatenate
```

This displays documentation about the module, including its inputs, outputs, and basic usage information.

??? success "Command output"

    ```console

                                              ,--./,-.
              ___     __   __   __   ___     /,-._.--~\
        |\ | |__  __ /  ` /  \ |__) |__         }  {
        | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                              `._,._,'

        nf-core/tools version 4.1.0 - https://nf-co.re


    INFO     Reinstalling modules found in 'modules.json' but missing from
             directory:
    ╭─ Module: find/concatenate  ──────────────────────────────────────────────────╮
    │ 🌐 Repository: https://github.com/nf-core/modules.git                        │
    │ 🔧 Tools: find, pigz                                                         │
    │ 📖 Description: A module for concatenation of gzipped or uncompressed files  │
    │ getting around UNIX terminal argument size                                   │
    ╰──────────────────────────────────────────────────────────────────────────────╯
                      ╷                                                    ╷
     📥 Inputs        │Description                                         │Pattern
    ╺━━━━━━━━━━━━━━━━━┿━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┿━━━━━━━╸
     input[0]         │                                                    │
    ╶─────────────────┼────────────────────────────────────────────────────┼───────╴
      meta  (map)     │Groovy Map containing sample information e.g. [     │
                      │id:'test' ]                                         │
    ╶─────────────────┼────────────────────────────────────────────────────┼───────╴
      files_in  (file)│List of either compressed or uncompressed files     │      *
                      ╵                                                    ╵
                                      ╷                                ╷
     📥 Outputs                       │Description                     │    Pattern
    ╺━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┿━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┿━━━━━━━━━━━╸
     file_out                         │                                │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      meta  (map)                     │Groovy Map containing sample    │
                                      │information e.g. [ id:'test' ]  │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      ${prefix}  (file)               │Concatenated file. Will be      │${file_out}
                                      │gzipped if ${prefix} ends with  │
                                      │".gz" or inputs are gzipped,    │
                                      │will be uncompressed otherwise. │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
     versions_find                    │                                │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      ${task.process}  (string)       │The name of the process         │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      find  (string)                  │The name of the tool            │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      find --version | sed '1!d; s/.* │The expression to obtain the    │
     //'  (eval)                      │version of the tool             │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
     versions_pigz                    │                                │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      ${task.process}  (string)       │The name of the process         │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      pigz  (string)                  │The name of the tool            │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      pigz --version 2>&1 | sed       │The expression to obtain the    │
     's/pigz //g'  (eval)             │version of the tool             │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
     versions_coreutils               │                                │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      ${task.process}  (string)       │The name of the process         │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      coreutils  (string)             │The name of the tool            │
    ╶─────────────────────────────────┼────────────────────────────────┼───────────╴
      cat --version | sed '1!d; s/.*  │The expression to obtain the    │
     //'  (eval)                      │version of the tool             │
                                      ╵                                ╵

     💻  Installation command: nf-core modules install find/concatenate

    ```

This is the exact same information you can find on the website.

You can ignore the `INFO Reinstalling modules found in 'modules.json' but missing from directory` message; it is emitted by nf-core/tools 4.1.0 for any module you query with `info`, whether or not it is actually installed, and has no effect since the `info` command doesn't install anything.

### 1.4. Install the find/concatenate module

Now that we've found the module we want, we need to add it to our pipeline's source code.

The good news is that the nf-core project includes some tooling to make this part easy.
Specifically, the `nf-core modules install` command makes it possible to automate retrieving the code and making it available to your project in a single step.

Make sure your working directory is the root of the `core-hello` pipeline project (run `cd core-hello` if you are still in the `nfcore-build/` directory), then run the installation command:

```bash
nf-core modules install find/concatenate
```

??? success "Command output"

    ```console

                                          ,--./,-.
          ___     __   __   __   ___     /,-._.--~\
    |\ | |__  __ /  ` /  \ |__) |__         }  {
    | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                          `._,._,'

    nf-core/tools version 4.1.0 - https://nf-co.re


    INFO     Reinstalling modules found in 'modules.json' but missing from
             directory:
    INFO     Installing 'find/concatenate'
    INFO     Use the following statement to include this module:

     include { FIND_CONCATENATE } from '../modules/nf-core/find/concatenate/main'
    ```

The command downloads the module files to `modules/nf-core/find/concatenate/` and updates `modules.json` to track the installed module.

Let's check that the module files are in place:

```bash
tree -L 4 modules
```

??? abstract "Directory contents"

    ```console
    modules
    ├── local
    │   ├── collectGreetings.nf
    │   ├── cowpy.nf
    │   ├── sayHello.nf
    │   └── translateGreeting.nf
    └── nf-core
        └── find
            └── concatenate
                ├── environment.yml
                ├── main.nf
                ├── meta.yml
                └── tests

    5 directories, 7 files
    ```

You can also confirm the installation by inspecting `modules.json`, which now lists `find/concatenate` under the nf-core/modules repository.

??? abstract "File contents"

    ```json title="modules.json"
    {
        "name": "core/hello",
        "homePage": "https://github.com/core/hello",
        "repos": {
            "https://github.com/nf-core/modules.git": {
                "modules": {
                    "nf-core": {
                        "find/concatenate": {
                            "branch": "master",
                            "git_sha": "7b3452a23773f687ededb4befd037920e5a51341",
                            "installed_by": [
                                "modules"
                            ]
                        }
                    }
                },
                "subworkflows": {
                    "nf-core": {
                        "utils_nextflow_pipeline": {
                            "branch": "master",
                            "git_sha": "c2b22d85f30a706a3073387f30380704fcae013b",
                            "installed_by": [
                                "subworkflows"
                            ]
                        },
                        "utils_nfcore_pipeline": {
                            "branch": "master",
                            "git_sha": "a3fb7351b1fdb2b1de282b765816bbea190e86a8",
                            "installed_by": [
                                "subworkflows"
                            ]
                        },
                        "utils_nfschema_plugin": {
                            "branch": "master",
                            "git_sha": "a7b27fd25bfa8dcc07d299e88bd790585901a436",
                            "installed_by": [
                                "subworkflows"
                            ]
                        }
                    }
                }
            }
        }
    }
    ```

This confirms that the `find/concatenate` module is now part of your project's source code.
Your `git_sha` may differ: nf-core updates modules over time, and the install command fetches the latest version.
However, to actually use the new module, we need to import it into our pipeline.

Finally, you can also use the `nf-core modules list local` command to check what modules are currently tracked in your pipeline.

```bash
nf-core modules list local
```

??? success "Command output"

    ```console

                                          ,--./,-.
          ___     __   __   __   ___     /,-._.--~\
    |\ | |__  __ /  ` /  \ |__) |__         }  {
    | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                          `._,._,'

    nf-core/tools version 4.1.0 - https://nf-co.re


    INFO     Repository type: pipeline
    INFO     Modules installed in '.':

    ┏━━━━━━━━━━━━━━━━━━┳━━━━━━━━━━━━━━━━━┳━━━━━━━━━━━━━┳━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┳━━━━━━━━━━━━┓
    ┃ Module Name      ┃ Repository      ┃ Version SHA ┃ Message                                                                       ┃ Date       ┃
    ┡━━━━━━━━━━━━━━━━━━╇━━━━━━━━━━━━━━━━━╇━━━━━━━━━━━━━╇━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━╇━━━━━━━━━━━━┩
    │ find/concatenate │ nf-core/modules │ 7b3452a     │ Add license header text to all modules and subworkflow main.nf files (#13448) │ 2026-10-27 │
    └──────────────────┴─────────────────┴─────────────┴───────────────────────────────────────────────────────────────────────────────┴────────────┘
    ```

This shows `find/concatenate` in the resulting table alongside its repository, version SHA, message, and date.
As with `modules.json`, your version SHA, message and date may differ.

### 1.5. Update the module imports

Let's replace the `include` statement for the `collectGreetings` module with the one for `FIND_CONCATENATE` in the imports section of the `workflows/hello.nf` workflow.

The import statement points to the module's `main.nf` under `modules/nf-core/`:

```groovy title="Import statement for the find/concatenate module"
include { FIND_CONCATENATE } from '../modules/nf-core/find/concatenate/main'
```

Note that the nf-core convention is to use uppercase for module names when importing them.

Open up `core-hello/workflows/hello.nf` and make the following substitution:

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="1" hl_lines="10"
    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */
    include { paramsSummaryMap       } from 'plugin/nf-schema'
    include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
    include { sayHello               } from '../modules/local/sayHello.nf'
    include { translateGreeting      } from '../modules/local/translateGreeting.nf'
    include { FIND_CONCATENATE       } from '../modules/nf-core/find/concatenate/main'
    include { cowpy                  } from '../modules/local/cowpy.nf'
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="1" hl_lines="10"
    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */
    include { paramsSummaryMap       } from 'plugin/nf-schema'
    include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
    include { sayHello               } from '../modules/local/sayHello.nf'
    include { translateGreeting      } from '../modules/local/translateGreeting.nf'
    include { collectGreetings       } from '../modules/local/collectGreetings.nf'
    include { cowpy                  } from '../modules/local/cowpy.nf'
    ```

Notice how the path for the nf-core module differs from the local modules:

- **nf-core module**: `'../modules/nf-core/find/concatenate/main'` (references `main.nf`)
- **Local module**: `'../modules/local/collectGreetings.nf'` (single file reference)

The module is now available to the workflow, so all we need to do is swap out the call to `collectGreetings` to use `FIND_CONCATENATE`. Right?

Not so fast.

At this point, you might be tempted to dive in and start editing code, but it's worth taking a moment to examine carefully what the new module expects and what it produces.

We're going to tackle that as a separate section because it involves a new mechanism we haven't covered yet: metadata maps.

!!! info

    You can optionally delete the `collectGreetings.nf` file:

    ```bash
    rm modules/local/collectGreetings.nf
    ```

    However, you might want to keep it as a reference for understanding the differences between local and nf-core modules.

### Takeaway

You know how to find an nf-core module and make it available to your project.

### What's next?

Assess what a new module requires and identify any important changes needed in order to integrate it into a pipeline.

---

## 2. Assess the requirements of the new module

Specifically, we need to examine the **interface** of the module, i.e. its input and output definitions, and compare it to the interface of the module we're seeking to replace.
This will allow us to determine whether we can just treat the new module as a drop-in replacement or whether we'll need to adapt some of the wiring.

Ideally this is something you should do _before_ you even install the module, but hey, better late than never.
(For what it's worth, there is an `uninstall` command to get rid of modules you decide you no longer want.)

!!! info

    The `FIND_CONCATENATE` process includes some rather clever handling of different compression types, file extensions and so on that aren't strictly relevant to what we're trying to show you here, so we'll ignore most of it and focus only on the parts that are important.

### 2.1. Compare the two modules' interfaces

As a reminder, this is what the interface to our `collectGreetings` module looks like:

```groovy title="modules/local/collectGreetings.nf (excerpt)" linenums="4" hl_lines="6-8 11-12"
process collectGreetings {

    tag "${batch_name}"

    input:
    path input_files
    val batch_name
    val language

    output:
    path "${batch_name}-${language}-greetings.txt", emit: outfile
    path "${batch_name}-${language}-report.txt", emit: report
```

The `collectGreetings` module takes three inputs:

- `input_files` contains one or more input files to process;
- `batch_name` and `language` are values that we use to assign a run-specific name to the output files, which is a form of metadata.

Upon completion, `collectGreetings` outputs two file paths:

- The concatenated greetings, emitted with the `outfile` tag;
- A batch report that counts the greetings processed, emitted with the `report` tag.

In comparison, the `find/concatenate` module's interface is more complex:

```groovy title="modules/nf-core/find/concatenate/main.nf (excerpt)" linenums="4" hl_lines="11 14"
process FIND_CONCATENATE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7f/7fd226561e12b32bcacdf4f5ff74577e76233adf52ae5cbc499a2cdfe0e27d82/data'
        : 'community.wave.seqera.io/library/findutils_pigz:c4dd5edc44402661'}"

    input:
    tuple val(meta), path(files_in, stageAs: 'to_concatenate/*', arity: '1..*')

    output:
    tuple val(meta), path("${prefix}"), emit: file_out
    tuple val("${task.process}"), val("find"), eval("find --version | sed '1!d; s/.* //'"), topic: versions, emit: versions_find
    tuple val("${task.process}"), val("pigz"), eval("pigz --version 2>&1 | sed 's/pigz //g'"), topic: versions, emit: versions_pigz
    tuple val("${task.process}"), val("coreutils"), eval("cat --version | sed '1!d; s/.* //'"), topic: versions, emit: versions_coreutils
```

The `FIND_CONCATENATE` module takes a single input, but that input is a tuple containing two things:

- `meta` is a structure containing metadata, called a metamap;
- `files_in` contains one or more input files to process, equivalent to `collectGreetings`'s `input_files`.
  The `arity: '1..*'` option requires at least one file, and `stageAs: 'to_concatenate/*'` stages the files into a `to_concatenate/` subdirectory of the task work directory.

Upon completion, `FIND_CONCATENATE` delivers its outputs in two parts:

- A tuple containing the metamap and the concatenated output file, emitted with the `file_out` tag;
- Three version tuples (one per tool used) published to the `versions` topic channel for software version tracking.

Note also that by default, the output file will be named based on an identifier that is part of the metadata (code not shown here).

`FIND_CONCATENATE` only concatenates files; it does not produce anything equivalent to the batch report.
When we swap in the new module, the pipeline will no longer produce the report.

This may seem like a lot to keep track of just looking at the code, so here's a diagram to help you visualize how everything fits together.

<figure class="drawio">
--8<-- "docs/en/docs/nfcore_build/img/module_comparison.drawio.svg"
</figure>

You can see that the two modules have similar input requirements in terms of content (a set of input files plus some metadata) but very different expectations for how that content is packaged.
Ignoring the versions output for now, their main output is equivalent too (a concatenated file), except `FIND_CONCATENATE` also emits the metamap in conjunction with the output file.

The packaging differences will be fairly easy to deal with, as you'll see in a little bit.
However, to understand the metamap part, we need to introduce you to some additional context.

### 2.2. Understanding metamaps

We just told you that the `FIND_CONCATENATE` module expects a metadata map as part of its input tuple.
Let's take a few minutes to take a closer look at what that is.

The **metadata map**, often referred to as **metamap** for short, is a Groovy-style map containing information about units of data.
In the context of Nextflow pipelines, units of data can be anything you want: individual samples, batches of samples, or entire datasets.

By convention, an nf-core metamap is named `meta` and contains the required field `id`, which is used for naming outputs and tracking units of data.

For example, a typical metadata map might look like this:

```groovy title="Example of sample-level metamap"
[id: 'sample1', single_end: false, strandedness: 'forward']
```

Or in a case where the metadata is attached at the batch level:

```groovy title="Example of batch-level metamap"
[id: 'batch1', date: '25.10.01']
```

Now let's put this in the context of the `FIND_CONCATENATE` process, which expects the input files to be packaged into a tuple with a metamap, and outputs the metamap as part of the output tuple as well.

```groovy title="modules/nf-core/find/concatenate/main.nf (excerpt)" linenums="13" hl_lines="2 5"
input:
tuple val(meta), path(files_in, stageAs: 'to_concatenate/*', arity: '1..*')

output:
tuple val(meta), path("${prefix}"), emit: file_out
```

As a result, every unit of data travels through the pipeline with the relevant metadata attached.
Subsequent processes can then readily access that metadata too.

Remember how we told you that the file output by `FIND_CONCATENATE` will be named based on an identifier that is part of the metadata?
This is the relevant code:

```groovy title="modules/nf-core/find/concatenate/main.nf (excerpt)" linenums="40"
prefix = task.ext.prefix ?: "${meta.id}${file_extensions[0]}"
```

This translates roughly as follows: if a `prefix` is provided via the external task parameter system (`task.ext`), use that to name the output file; otherwise create one using `#!groovy ${meta.id}`, which corresponds to the `id` field in the metamap.

You can imagine the input channel coming into this module with contents like this:

```groovy title="Example input channel contents"
ch_input = [[[id: 'batch1', date: '25.10.01'], ['file1A.txt', 'file1B.txt']],
            [[id: 'batch2', date: '25.10.26'], ['file2A.txt', 'file2B.txt']],
            [[id: 'batch3', date: '25.11.14'], ['file3A.txt', 'file3B.txt']]]
```

Then the output channel contents coming out like this:

```groovy title="Example output channel contents"
ch_output = [[[id: 'batch1', date: '25.10.01'], 'batch1.txt'],
            [[id: 'batch2', date: '25.10.26'], 'batch2.txt'],
            [[id: 'batch3', date: '25.11.14'], 'batch3.txt']]
```

As mentioned earlier, the `tuple val(meta), path(files_in)` input setup is a standard pattern used across all nf-core modules.

Hopefully you can start to see how useful this can be.
Not only does it allow you to name outputs based on metadata, but you can also do things like use it to apply different parameter values, and in combination with specific operators, you can even group, sort or filter out data as it flows through the pipeline.

!!! info "Learn more about metadata"

    For a comprehensive introduction to working with metadata in Nextflow workflows, including how to read metadata from samplesheets and use it to customize processing, see the [Metadata in workflows](../side_quests/metadata/index.md) side quest.

### 2.3. Summarize changes to be made

Based on what we've reviewed, these are the major changes we need to make to our pipeline to utilize the `find/concatenate` module:

- Create a metamap whose `id` combines the batch name and the language, to name the output file;
- Package the metamap into a tuple with the set of input files to concatenate (coming out of `translateGreeting`);
- Switch the call from `collectGreetings()` to `FIND_CONCATENATE`, which means dropping the batch report;
- Extract the output file from the tuple produced by the `FIND_CONCATENATE` process before passing it to `cowpy`.

That should do the trick! Now that we've got a plan, we're ready to dive in.

### Takeaway

You know how to assess the input and output interface of a new module to identify its requirements, and you've learned how metamaps are used by nf-core pipelines to keep metadata closely associated with the data as it flows through a pipeline.

### What's next?

Integrate the new module into a workflow.

---

## 3. Integrate `FIND_CONCATENATE` into the `hello.nf` workflow

Now that you know everything about metamaps (or enough for the purposes of this course, anyway), it's time to actually implement the changes we outlined above.

For the sake of clarity, we'll break this down and cover each step separately.

!!! info

    All the changes shown below are made to the workflow logic in the `main` block in the `core-hello/workflows/hello.nf` workflow file.

### 3.1. Create a metadata map

First, we need to create a metadata map for `FIND_CONCATENATE`, keeping in mind that nf-core modules require the metamap to contain at least an `id` field.

Since we don't need any other metadata, we can keep it simple and use something like this:

```groovy title="Syntax example"
def cat_meta = [id: 'test']
```

Except we don't want to hardcode the `id` value.
`collectGreetings` named its outputs after the batch name and the language, so we combine the values of the `params.batch` and `params.language` parameters into the `id`:

```groovy title="Syntax example"
def cat_meta = [id: "${params.batch}-${params.language}"]
```

Yes, it is literally that simple to create a basic metamap.

Let's add these lines after the `translateGreeting` call, removing the `collectGreetings` call:

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="7-8"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="7-8"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // collect all the greetings into one file
        collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

This creates a simple metadata map where the `id` combines the batch name and the language (`test-es` when using the test profile).
`FIND_CONCATENATE` uses this `id` to name its output file, `test-es.txt`.

### 3.2. Create a channel with metadata tuples

Next, transform the channel of files into a channel of tuples containing metadata and files:

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="10-11"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // create a channel with metadata and files in tuple format
        ch_for_cat = translated_ch.collect().map { files -> tuple(cat_meta, files) }

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

The line we've added achieves two things:

- `.collect()` gathers all files from the `translateGreeting` output into a single list
- `#!groovy .map { files -> tuple(cat_meta, files) }` creates a tuple of `[metadata, files]` in the format `FIND_CONCATENATE` expects

That is all we need to do to set up the input tuple for `FIND_CONCATENATE`.

### 3.3. Call the `FIND_CONCATENATE` module

Now call `FIND_CONCATENATE` on the newly created channel:

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="13-14"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // create a channel with metadata and files in tuple format
        ch_for_cat = translated_ch.collect().map { files -> tuple(cat_meta, files) }

        // concatenate the greetings
        FIND_CONCATENATE(ch_for_cat)

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // create a channel with metadata and files in tuple format
        ch_for_cat = translated_ch.collect().map { files -> tuple(cat_meta, files) }

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

This completes the trickiest part of this substitution, but we're not quite done yet: we still need to update how we pass the concatenated output to the `cowpy` process.

### 3.4. Extract the output file from the tuple for `cowpy`

Previously, the `collectGreetings` process just produced a file that we could pass to `cowpy` directly.
However, the `FIND_CONCATENATE` process produces a tuple that includes the metamap in addition to the output file.

Since `cowpy` doesn't accept metadata tuples yet (we'll fix this in the next part of the course), we need to extract the output file from the tuple produced by `FIND_CONCATENATE` before handing it to `cowpy`:

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="16-17 20"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // create a channel with metadata and files in tuple format
        ch_for_cat = translated_ch.collect().map { files -> tuple(cat_meta, files) }

        // concatenate the greetings
        FIND_CONCATENATE(ch_for_cat)

        // extract the file from the tuple since cowpy doesn't use metadata yet
        ch_for_cowpy = FIND_CONCATENATE.out.file_out.map { meta, file -> file }

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(ch_for_cowpy, params.character)
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="17"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // create metadata map with the batch name and language as the ID
        def cat_meta = [ id: "${params.batch}-${params.language}" ]

        // create a channel with metadata and files in tuple format
        ch_for_cat = translated_ch.collect().map { files -> tuple(cat_meta, files) }

        // concatenate the greetings
        FIND_CONCATENATE(ch_for_cat)

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)
    ```

The `#!groovy .map { meta, file -> file }` operation extracts the file from the `[metadata, file]` tuple produced by `FIND_CONCATENATE` into a new channel, `ch_for_cowpy`.

Then it's just a matter of passing `ch_for_cowpy` to `cowpy` instead of `collected_out.outfile` in that last line.

!!! info

    In the next part of the course, we'll update `cowpy` to work with metadata tuples directly, so this extraction step will no longer be necessary.

### 3.5. Test the workflow

Let's test that the workflow works with the newly integrated `find/concatenate` module:

```bash
nextflow run . --outdir core-hello-results -profile test,docker
```

This should run reasonably quickly.

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [scruffy_lagrange] revision: d6bbba9521

    Input/output options
      input                     : /workspaces/training/nfcore-build/core-hello/assets/names.csv
      outdir                    : core-hello-results

    Institutional config options
      config_profile_name       : Test profile
      config_profile_description: Minimal test dataset to check pipeline function

    Generic options
      validate_params           : false
      trace_report_suffix       : 2026-12-03_16-44-39

    Core Nextflow options
      runName                   : scruffy_lagrange
      containerEngine           : docker
      launchDir                 : /workspaces/training/nfcore-build/core-hello
      workDir                   : /workspaces/training/nfcore-build/core-hello/work
      projectDir                : /workspaces/training/nfcore-build/core-hello
      userName                  : root
      profile                   : test,docker
      configFiles               : /workspaces/training/nfcore-build/core-hello/nextflow.config

    !! Only displaying parameters that differ from the pipeline defaults !!
    ------------------------------------------------------
    executor >  local (8)
    [20/5adf30] CORE_HELLO:HELLO:sayHello (Mateo)                  | 3 of 3 ✔
    [92/463966] CORE_HELLO:HELLO:translateGreeting (es-Celine.txt) | 3 of 3 ✔
    [62/9ad43e] CORE_HELLO:HELLO:FIND_CONCATENATE (test-es)        | 1 of 1 ✔
    [0b/0461e3] CORE_HELLO:HELLO:cowpy (tux)                       | 1 of 1 ✔
    -[core/hello] Pipeline completed successfully-
    ```

Notice that `FIND_CONCATENATE` now appears in the process execution list instead of `collectGreetings`, tagged with the metamap `id`, `test-es`.

Have a look at the published outputs:

```bash
tree core-hello-results
```

??? abstract "Directory contents"

    ```console
    core-hello-results
    ├── cowpy
    │   └── cowpy-test-es.txt
    ├── find
    │   └── test-es.txt
    ├── pipeline_info
    │   ├── execution_report_2026-12-03_16-44-39.html
    │   ├── execution_timeline_2026-12-03_16-44-39.html
    │   ├── execution_trace_2026-12-03_16-44-39.txt
    │   ├── hello_software_versions.yml
    │   ├── params_2026-12-03_16-44-41.json
    │   └── pipeline_dag_2026-12-03_16-44-39.html
    ├── sayhello
    │   ├── Celine.txt
    │   ├── Mateo.txt
    │   └── Raphael.txt
    └── translategreeting
        ├── es-Celine.txt
        ├── es-Mateo.txt
        └── es-Raphael.txt

    6 directories, 14 files
    ```

The concatenated greetings are now in `find/test-es.txt`, named after the metamap `id`, and the ASCII art in `cowpy/cowpy-test-es.txt`.
There is no `collectgreetings/` directory and no batch report.

!!! note

    If you ran the pipeline with the same `--outdir` earlier (for example, to test the `core-hello-part1` starting point), the old outputs are still there: a `collectgreetings/` directory with `test-es-greetings.txt` and `test-es-report.txt`, and `cowpy/cowpy-test-es-greetings.txt` next to the new `cowpy/cowpy-test-es.txt`.
    Nextflow does not clean up the output directory between runs.
    Delete `core-hello-results/` before running if you want to see only the new outputs.

And that's it! We're now using a robust community-curated module instead of custom prototype-grade code for that step in the pipeline.

### Takeaway

You now know how to:

- Find and install nf-core modules
- Assess the requirements of an nf-core module
- Create a simple metadata map for use with an nf-core module
- Integrate an nf-core module into your workflow

### What's next?

Learn to adapt your local modules to follow nf-core conventions.
We'll also show you how to create new nf-core modules from a template using the nf-core tooling.

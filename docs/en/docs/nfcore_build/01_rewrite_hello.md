# Part 1: Rewrite Hello for nf-core

In this first part of the Build with nf-core training course, we show you how to create an nf-core compatible version of the pipeline produced by the [Hello Nextflow](../hello_nextflow/index.md) beginners' course.

We're going to do this in two phases: first, we'll use nf-core tooling to create a pipeline scaffold, then graft the existing 'regular' pipeline code onto the scaffold.

If you're not familiar with the Hello pipeline or you could use a reminder, see [this info page](../info/hello_pipeline.md).

!!! tip

    This part of the course will introduce two important Nextflow mechanisms that are not covered in the Hello Nextflow introductory course: [meta maps](../side_quests/metadata/index.md) and [workflows of workflows](../side_quests/composing_pipelines/01_workflows_of_workflows.md), which are both covered in detail in the linked Side Quests.

    The instructions below includes the essential information you need in order to understand how these are used in the nf-core context, but it can be a lot to take in at once.
    If you have the time, we recommend working through the two Side Quests first (in no particular order):

    - [Workflows of Workflows](../side_quests/composing_pipelines/01_workflows_of_workflows.md)
    - [Metadata and meta maps](../side_quests/metadata/index.md)

---

## 1. Examine the pipeline code structure

The nf-core project enforces strong guidelines for how pipelines are structured, and for how the code is organized, configured and documented.

Before we tackle our pipeline creation project, we need to understand that structure and organization.
So let's have a look at how the pipeline code is organized in the `nf-core/demo` repository, using the copy in `pipelines/nf-core/demo` that you cloned during [Getting started](00_orientation.md).

As a reminder, you can either use `tree` or use the file explorer to find and open the `pipelines/nf-core/demo` directory.

```bash
tree -L 1 pipelines/nf-core/demo
```

??? abstract "Directory contents"

    ```console
    pipelines/nf-core/demo
    ├── assets
    ├── CHANGELOG.md
    ├── CITATIONS.md
    ├── CODE_OF_CONDUCT.md
    ├── conf
    ├── docs
    ├── LICENSE
    ├── main.nf
    ├── modules
    ├── modules.json
    ├── nextflow.config
    ├── nextflow_schema.json
    ├── nf-test.config
    ├── README.md
    ├── ro-crate-metadata.json
    ├── subworkflows
    ├── tests
    ├── tower.yml
    └── workflows
    ```

For now we are going to focus specifically on the pipeline code components (`main.nf`, `workflows`, `subworkflows`, `modules`) and how they relate to each other.

### 1.1. Modular structure of nf-core workflows

The standard nf-core pipeline code organization follows a modular structure that is designed to maximize code reuse, as introduced in [Hello Modules](../hello_nextflow/05_hello_modules.md), Part 5 of the [Hello Nextflow](../hello_nextflow/index.md) course, although in true nf-core fashion, this is implemented with a bit of additional complexity.
Specifically, nf-core pipelines make abundant use of subworkflows, i.e. workflow scripts that are imported by a parent workflow.

That may sound a bit abstract, so let's take a look how this is used in practice in the `nf-core/demo` pipeline.

If you look inside the `main.nf` file, you'll see it imports a workflow called `DEMO` from `workflows/demo.nf`, as well as some modules and subworkflows.

Here is what the relationships between the relevant code components look like:

<figure class="drawio">
    --8<-- "docs/en/docs/nfcore_build/img/nf-core_demo_code_organization.drawio.svg"
</figure>

The unnamed workflow in `main.nf` is called an _entrypoint_ script. It acts as a wrapper for two kinds of nested workflows: the `DEMO` workflow containing the actual analysis logic, located in `workflows/demo.nf`, and a set of housekeeping workflows located under `subworkflows/`.
The `demo.nf` workflow calls on **modules** located under `modules/`; these contain the **processes** that will perform the actual analysis steps.

!!! info

    Subworkflows are not limited to housekeeping functions, and they can make use of process modules.

    The `nf-core/demo` pipeline shown here happens to be on the simpler side on the spectrum, but other nf-core pipelines (such as `nf-core/rnaseq`) utilize subworkflows that are involved in the actual analysis.

Now, let's review these components in detail.

### 1.2. The entrypoint script: `main.nf`

The `main.nf` script is the entrypoint that Nextflow starts from when we execute `nextflow run nf-core/demo`.
That means when you run `nextflow run nf-core/demo` to run the pipeline, Nextflow automatically finds and executes the `main.nf` script.
This works for any Nextflow pipeline that follows this conventional naming and structure, not just nf-core pipelines.

Using an entrypoint script makes it easy to run standardized 'housekeeping' subworkflows before and after the actual analysis script gets run.
We'll go over those after we've reviewed the actual analysis workflow and its modules.

### 1.3. The analysis script: `workflows/demo.nf`

The `workflows/demo.nf` workflow is where the central logic of the pipeline is stored.
It is structured much like a normal Nextflow workflow, except it is designed to be called from a parent workflow, which requires a few extra features.
We'll cover the relevant differences in the next part of this course, when we tackle the conversion of the simple Hello pipeline from Hello Nextflow into an nf-core-compatible form.

The `demo.nf` workflow calls on **modules** located under `modules/`, which we'll review next.

!!! info

    Some nf-core analysis workflows display additional levels of nesting by calling on lower-level subworkflows.
    This is mostly used for wrapping two or more modules that are commonly used together into easily reusable pipeline segments.
    You can see some examples by browsing available [nf-core subworkflows](https://nf-co.re/subworkflows/) on the nf-core website.

    When the analysis script uses subworkflows, those are stored under the `subworkflows/` directory.

### 1.4. The modules

The modules are where the process code lives, as described in [Part 5 of the Hello Nextflow training course](../hello_nextflow/05_hello_modules.md).

In the nf-core project, modules are organized using a multi-level nested structure that reflect both their origin and their contents.
At the top level, modules are differentiated as either `nf-core` or `local` (not part of the nf-core project), and then further placed into a directory named after the tool(s) they wrap.
If the tool belongs to a toolkit (i.e. a package containing multiple tools) then there is an intermediate directory level named after the toolkit.

You can see this applied in practice to the `nf-core/demo` pipeline modules:

```bash
tree -L 3 pipelines/nf-core/demo/modules
```

??? abstract "Directory contents"

    ```console
    pipelines/nf-core/demo/modules
    ├── local
    │   └── cowpy
    │       ├── environment.yml
    │       ├── main.nf
    │       └── meta.yaml
    └── nf-core
        ├── fastqc
        │   ├── environment.yml
        │   ├── main.nf
        │   ├── meta.yml
        │   └── tests
        ├── multiqc
        │   ├── environment.yml
        │   ├── main.nf
        │   ├── meta.yml
        │   └── tests
        └── seqtk
            └── trim

    9 directories, 9 files
    ```

Here you see that the `fastqc` and `multiqc` modules sit at the top level within the `nf-core` modules, whereas the `trim` module sits under the toolkit that it belongs to, `seqtk`.
The `cowpy` module under `local` is a local module, written specifically for this pipeline rather than installed from the nf-core modules repository.

The module code file describing the process is always called `main.nf`, and is accompanied by tests and `.yml` files which we'll ignore for now.

Taken together, the entrypoint workflow, analysis workflow and modules are sufficient for running the 'interesting' parts of the pipeline.
However, we know there are also housekeeping subworkflows in there, so let's look at those now.

### 1.5. The housekeeping subworkflows

Like modules, subworkflows are differentiated into `local` and `nf-core` directories, and each subworkflow has its own nested directory structure with its own `main.nf` script, tests and `.yml` file.

```bash
tree -L 3 pipelines/nf-core/demo/subworkflows
```

??? abstract "Directory contents"

    ```console
    pipelines/nf-core/demo/subworkflows
    ├── local
    │   └── utils_nfcore_demo_pipeline
    │       └── main.nf
    └── nf-core
        ├── utils_nextflow_pipeline
        │   ├── main.nf
        │   ├── meta.yml
        │   └── tests
        ├── utils_nfcore_pipeline
        │   ├── main.nf
        │   ├── meta.yml
        │   └── tests
        └── utils_nfschema_plugin
            ├── main.nf
            ├── meta.yml
            └── tests

    9 directories, 7 files
    ```

As noted above, the `nf-core/demo` pipeline does not include any analysis-specific subworkflows, so all the subworkflows we see here are so-called 'housekeeping' or 'utility' workflows, as denoted by the `utils_` prefix in their names.
These subworkflows are what produces the fancy nf-core header in the console output, among other accessory functions.

!!! tip

    Aside from their naming pattern, another indication that these subworkflows do not perform any truly analysis-related function is that they do not call any processes at all.

This completes the round-up of core code components that constitute the `nf-core/demo` pipeline.

### Takeaway

You now have a high-level understanding of the modular structure of nf-core pipelines.

### What's next?

Create a pipeline scaffold using nf-core tooling.

---

## 2. Create a new pipeline project

As you have seen, nf-core pipelines follow a standardized structure with many accessory files.
Creating all that from scratch would be very tedious, so the nf-core community has developed tooling to do it from a template instead, to bootstrap the process.

### 2.1. Run the template-based pipeline creation tool

Let's start by creating a new pipeline with the `nf-core pipelines create` command.
This will create a new pipeline scaffold using the nf-core base template, customized with a pipeline name, description, and author.

```bash
nf-core pipelines create
```

Running this command will open a Text User Interface (TUI) for pipeline creation:

<div style="text-align: center;">
    <iframe width="560" height="315" src="https://www.youtube.com/embed/VwjXNXONHlY?si=d0HkFSISnKn76TeI" title="YouTube video player" frameborder="0" allow="accelerometer; autoplay; clipboard-write; encrypted-media; gyroscope; picture-in-picture; web-share" allowfullscreen="" data-ruffle-polyfilled=""></iframe>
</div>

This TUI will ask you to provide basic information about your pipeline and will provide you with a choice of features to include or exclude in your pipeline scaffold.

- On the welcome screen, click **Let's go!**.
- On the `Choose pipeline type` screen, click **Custom**.
- Enter your pipeline details as follows (replacing `< YOUR NAME >` with your own name), then click **Next**.

```
[ ] GitHub organisation: core
[ ] Workflow name: hello
[ ] A short description of your pipeline: A basic nf-core style version of Hello Nextflow
[ ] Name of the main author(s): < YOUR NAME >
```

- On the Template features screen, set `Toggle all features` to **off**, then selectively **enable** the following. Check your selections and click **Continue**.

```
[ ] Add testing profiles
[ ] Use nf-core components
[ ] Use nf-schema
[ ] Add configuration files
[ ] Add documentation
```

- On the `Final details` screen, click **Finish**. Wait for the pipeline to be created, then click **Continue**.
- On the Create GitHub repository screen, click **Finish without creating a repo**. This will display instructions for creating a GitHub repository later. Ignore these and click **Close**.

Once the TUI closes, you should see the following console output.

??? success "Command output"

    ```console
                                              ,--./,-.
              ___     __   __   __   ___     /,-._.--~\
        |\ | |__  __ /  ` /  \ |__) |__         }  {
        | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                              `._,._,'

        nf-core/tools version 4.1.0 - https://nf-co.re


    INFO     Launching interactive nf-core pipeline creation tool.
    ```

Once the TUI has finished, the tool reports that it created the pipeline and initialized a local git repository for the new pipeline:

```console
INFO     Creating new pipeline: 'hello'
INFO     Initialising local pipeline git repository
INFO     Pipeline created: ./core-hello
```

You should now see a new directory called `core-hello`.

View the contents of the new directory to see how much work you saved yourself by using the template.

```bash
tree core-hello
```

??? abstract "Directory contents"

    ```console
    core-hello
    ├── assets
    │   ├── samplesheet.csv
    │   └── schema_input.json
    ├── conf
    │   ├── base.config
    │   ├── modules.config
    │   ├── test.config
    │   └── test_full.config
    ├── docs
    │   ├── CONTRIBUTING.md
    │   ├── output.md
    │   ├── README.md
    │   └── usage.md
    ├── main.nf
    ├── modules.json
    ├── nextflow.config
    ├── nextflow_schema.json
    ├── README.md
    ├── subworkflows
    │   ├── local
    │   │   └── utils_nfcore_hello_pipeline
    │   │       └── main.nf
    │   └── nf-core
    │       ├── utils_nextflow_pipeline
    │       │   ├── main.nf
    │       │   ├── meta.yml
    │       │   └── tests
    │       │       ├── main.function.nf.test
    │       │       ├── main.function.nf.test.snap
    │       │       ├── main.workflow.nf.test
    │       │       └── nextflow.config
    │       ├── utils_nfcore_pipeline
    │       │   ├── main.nf
    │       │   ├── meta.yml
    │       │   └── tests
    │       │       ├── main.function.nf.test
    │       │       ├── main.function.nf.test.snap
    │       │       ├── main.nf.test
    │       │       ├── main.nf.test.snap
    │       │       ├── main.workflow.nf.test
    │       │       ├── main.workflow.nf.test.snap
    │       │       └── nextflow.config
    │       └── utils_nfschema_plugin
    │           ├── main.nf
    │           ├── meta.yml
    │           └── tests
    │               ├── main.nf.test
    │               ├── nextflow.config
    │               └── nextflow_schema.json
    └── workflows
        └── hello.nf

    14 directories, 37 files
    ```

That's a lot of files!
Don't worry if you're feeling a little lost; we'll walk through the important parts shortly, and then step by step throughout the rest of the course.

Overall, this should look similar to the code structure we observed for the nf-core/demo pipeline, except there is no `modules` directory here.

### 2.2. Test that the scaffold is functional

Believe it or not, even though you haven't yet added any modules to make it do real work, the pipeline scaffold can actually be run using the test profile, the same way we ran the `nf-core/demo` pipeline.

```bash
nextflow run ./core-hello -profile docker,test --outdir core-hello-results
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `./core-hello/main.nf` [dreamy_stallman] revision: d6bbba9521

    WARN: Unrecognized config option 'validation.defaultIgnoreParams'
    WARN: Unrecognized config option 'validation.monochromeLogs'
    Input/output options
      input                     : https://raw.githubusercontent.com/nf-core/test-datasets/viralrecon/samplesheet/samplesheet_test_illumina_amplicon.csv
      outdir                    : core-hello-results

    Institutional config options
      config_profile_name       : Test profile
      config_profile_description: Minimal test dataset to check pipeline function

    Generic options
      trace_report_suffix       : 2026-12-03_16-45-42

    Core Nextflow options
      runName                   : dreamy_stallman
      containerEngine           : docker
      launchDir                 : /workspaces/training/nfcore-build
      workDir                   : /workspaces/training/nfcore-build/work
      projectDir                : /workspaces/training/nfcore-build/core-hello
      userName                  : root
      profile                   : docker,test
      configFiles               : /workspaces/training/nfcore-build/core-hello/nextflow.config

    !! Only displaying parameters that differ from the pipeline defaults !!
    ------------------------------------------------------
    -[core/hello] Pipeline completed successfully-
    ```

The `WARN: Unrecognized config option 'validation.*'` lines come from the version of the nf-schema plugin pinned in the freshly created template.
They are harmless and do not affect the run.

The rest of this course uses nf-schema 2.7.2, which does not produce these warnings.
Open `core-hello/nextflow.config` and update the plugin version in the `plugins` block:

=== "After"

    ```groovy title="core-hello/nextflow.config" linenums="246" hl_lines="3"
    // Nextflow plugins
    plugins {
        id 'nf-schema@2.7.2' // Validation of pipeline parameters and creation of an input channel from a sample sheet
    }
    ```

=== "Before"

    ```groovy title="core-hello/nextflow.config" linenums="246" hl_lines="3"
    // Nextflow plugins
    plugins {
        id 'nf-schema@2.5.1' // Validation of pipeline parameters and creation of an input channel from a sample sheet
    }
    ```

This shows you that all the basic wiring is in place.
So where are the outputs? Are there any?

In fact, a new directory of results called `core-hello-results` was created containing the standard execution reports:

```bash
tree core-hello-results
```

??? abstract "Directory contents"

    ```console
    core-hello-results
    └── pipeline_info
        ├── execution_report_2026-12-03_16-45-42.html
        ├── execution_timeline_2026-12-03_16-45-42.html
        ├── execution_trace_2026-12-03_16-45-42.txt
        ├── hello_software_versions.yml
        ├── params_2026-12-03_16-45-43.json
        └── pipeline_dag_2026-12-03_16-45-42.html

    1 directory, 6 files
    ```

You can take a peek at the reports to see what was run, and the answer is: nothing at all!

![empty execution timeline report](./img/execution_timeline_empty.png)

Let's have a closer look at what is actually in the box.

### 2.3. Examine the scaffold structure

If you recall the structure of the `nf-core/demo` pipeline, there was a `main.nf` file containing an entrypoint workflow that wrapped the `DEMO` workflow.
Now if you open the `main.nf` file in your newly created project, you'll see it imports a workflow called `HELLO` from `workflows/hello.nf`.
That is the direct equivalent to the `DEMO` workflow, though at the moment it's just a placeholder.

And accordingly, this is what the overall structure of the pipeline scaffold looks like:

<figure class="drawio">
--8<-- "docs/en/docs/nfcore_build/img/core-hello-initial.drawio.svg"
</figure>

This should remind you of the `nf-core/demo` pipeline structure!
The only real difference is that the `DEMO` workflow included processes from modules.
Here, the equivalent `HELLO` workflow does not yet include any processes.

Let's take a closer look.

### 2.4. Examine the placeholder workflow

This serves as the placeholder for our analysis workflow, with some nf-core functionality already in place.

```groovy title="core-hello/workflows/hello.nf" linenums="1" hl_lines="15 17 21 53"
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow HELLO {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    outdir

    main:

    def ch_versions = channel.empty()

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'hello_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    emit:
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
```

Compared to a basic Nextflow workflow like the one developed in [Hello Nextflow](../hello_nextflow/index.md), you'll notice a few things that are new here (highlighted lines above):

- The workflow block has a name
- Workflow inputs are declared using the `take:` keyword (here a samplesheet channel and an output directory), and the channel construction is moved up to the parent workflow
- Workflow content is placed inside a `main:` block
- Outputs are declared using the `emit:` keyword

These are optional features of Nextflow that make the workflow **composable**, meaning that it can be called from within another workflow.

??? note "The `channel.topic` block"

    You may have noticed the `def topic_versions = channel.topic("versions")` block starting at line 28.
    This is boilerplate housekeeping code that collects software version information from all modules automatically.
    nf-core is rolling out this mechanism across all pipelines in 2026, so you'll see it in all new pipelines going forward.
    Part 3 of this course explains how it works in detail.

We are going to need to plug the relevant logic from our workflow of interest into that structure.

### Takeaway

You now know how to create a pipeline scaffold using nf-core tools and compare it to the demo pipeline structure.

### What's next?

Learn how to make a simple workflow composable as a prelude to making it nf-core compatible.

---

## 3. Make a composable Hello Nextflow workflow

Now it's time to get to work integrating our workflow into the nf-core scaffold.

As a reminder, we're working with the workflow featured in our [Hello Nextflow](../hello_nextflow/index.md) training course.
That workflow was written as a simple unnamed workflow that can be run on its own.

In order to map clearly what parts of the original workflow should go where in the nf-core scaffold, we're going to start by transforming the original Hello workflow into a **composable** workflow that can be run from within a parent workflow, as the nf-core template requires.

This is what we are trying to build right now:

<figure class="drawio">
--8<-- "docs/en/docs/nfcore_build/img/composable-hello.drawio.svg"
</figure>

Effectively, we want to mimic the modular structure of the nf-core scaffold, but with less complexity to start with.

We provide you with a clean, fully functional copy of the Hello Nextflow workflow, as it stands at the end of [Part 5: Hello Modules](../hello_nextflow/05_hello_modules.md), in the directory `original-hello`, along with its modules and configuration file.
The test input file, `names.csv`, is in the `data` directory.

```bash
tree original-hello/
```

??? abstract "Directory contents"

    ```console
    original-hello/
    ├── main.nf
    ├── modules
    │   ├── collectGreetings.nf
    │   ├── cowpy.nf
    │   ├── sayHello.nf
    │   └── translateGreeting.nf
    └── nextflow.config

    1 directory, 6 files
    ```

Feel free to run it to satisfy yourself that it works.
The workflow has no default input, so run it with the `test` profile, which sets `input` to `data/names.csv`:

```bash
nextflow run original-hello/main.nf -profile test
```

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `original-hello/main.nf` [thirsty_torvalds] revision: 36a8bb9ecf

    executor >  local (8)
    [51/318f15] sayHello (Celine)                | 3 of 3 ✔
    [ca/118d6b] translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [df/d85eab] collectGreetings (test)          | 1 of 1 ✔
    [42/8aa67f] cowpy (tux)                      | 1 of 1 ✔

    Outputs:

      /workspaces/training/nfcore-build/results

      greetings:
        - test/intermediates/Raphael.txt
        - test/intermediates/Mateo.txt
        - test/intermediates/Celine.txt

      translated:
        - test/intermediates/es-Celine.txt
        - test/intermediates/es-Raphael.txt
        - test/intermediates/es-Mateo.txt

      collected: test/intermediates/test-es-greetings.txt

      batch_report: test/test-es-report.txt

      cowpy_art: test/cowpy-test-es-greetings.txt
    ```

If that works for you, you're ready to start hacking.

### 3.1. Modify the original Hello workflow

In an nf-core pipeline, the analysis workflow lives in its own file, separate from the `main.nf` entrypoint.
To mirror that, rename `main.nf` to `hello.nf`; you'll create a new `main.nf` entrypoint in section 3.2.

```bash
mv original-hello/main.nf original-hello/hello.nf
```

Open the `hello.nf` workflow file to inspect the code, which is shown in full below (not counting the processes, which are in modules):

```groovy title="original-hello/hello.nf" linenums="1"
#!/usr/bin/env nextflow

// Include modules
include { sayHello } from './modules/sayHello.nf'
include { translateGreeting } from './modules/translateGreeting.nf'
include { collectGreetings } from './modules/collectGreetings.nf'
include { cowpy } from './modules/cowpy.nf'

/*
 * Pipeline parameters
 */
params {
    input: Path
    language: String
    batch: String
    character: String
}

workflow {

    main:
    // create a channel for inputs from a CSV file
    name_ch = channel.fromPath(params.input)
                        .splitCsv()
                        .map { row -> row[0] }
    // emit a greeting
    greetings_ch = sayHello(name_ch)
    // translate the greeting
    translated_ch = translateGreeting(greetings_ch, params.language)
    // collect all the greetings into one file
    collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)
    // generate ASCII art of the greetings with cowpy
    cowpy_ch = cowpy(collected_out.outfile, params.character)

    publish:
    greetings = greetings_ch
    translated = translated_ch
    collected = collected_out.outfile
    batch_report = collected_out.report
    cowpy_art = cowpy_ch
}

output {
    greetings {
        path "${params.batch}/intermediates"
    }
    translated {
        path "${params.batch}/intermediates"
    }
    collected {
        path "${params.batch}/intermediates"
    }
    batch_report {
        path "${params.batch}"
        mode 'copy'
    }
    cowpy_art {
        path "${params.batch}"
        mode 'copy'
    }
}
```

As you can see, this workflow was written as a simple unnamed workflow that can be run on its own.
To make it composable, we are going to make the following changes:

1. Name the workflow
2. Replace channel construction with `take:`
3. Replace `publish:` with `emit:`
4. Remove the `params` and `output` blocks

Let's walk through the necessary changes one by one.

#### 3.1.1. Name the workflow

First, let's give the workflow a name so we can refer to it from a parent workflow.

=== "After"

    ```groovy title="original-hello/hello.nf" linenums="19"
    workflow HELLO {
    ```

=== "Before"

    ```groovy title="original-hello/hello.nf" linenums="19"
    workflow {
    ```

The same conventions apply to workflow names as to module names.

!!! info

    If you have the Nextflow language server extension installed, the syntax checker will now light up your code with red squiggles and report three errors:

    ```console
    Params block cannot be defined without an entry workflow
    Named workflow cannot have a publish section
    Output block cannot be defined without an entry workflow
    ```

    A named workflow is not an entry workflow, so it cannot declare pipeline parameters or publish outputs.
    The next steps resolve all three errors.

#### 3.1.2. Replace channel construction with `take`

Now, replace the channel construction with a simple `take` statement declaring expected inputs.

=== "After"

    ```groovy title="original-hello/hello.nf" linenums="19" hl_lines="3-5"
    workflow HELLO {

        take:
        // channel of names
        name_ch

        main:
        // emit a greeting
        greetings_ch = sayHello(name_ch)
    ```

=== "Before"

    ```groovy title="original-hello/hello.nf" linenums="19" hl_lines="4-7"
    workflow HELLO {

        main:
        // create a channel for inputs from a CSV file
        name_ch = channel.fromPath(params.input)
                            .splitCsv()
                            .map { row -> row[0] }
        // emit a greeting
        greetings_ch = sayHello(name_ch)
    ```

This leaves the details of how the inputs are provided up to the parent workflow.

The `main:` statement was already there in the original workflow.
It says 'this is what this workflow _does_', and now also separates the operations from the input declarations above it.
The input channel keeps the name `name_ch`, so the call to `sayHello()` does not change.

#### 3.1.3. Replace `publish:` with `emit:`

Next, replace the `publish:` statement with an `emit:` statement, keeping the five outputs it declares.

=== "After"

    ```groovy title="original-hello/hello.nf" linenums="35" hl_lines="1"
        emit:
        greetings = greetings_ch
        translated = translated_ch
        collected = collected_out.outfile
        batch_report = collected_out.report
        cowpy_art = cowpy_ch
    }
    ```

=== "Before"

    ```groovy title="original-hello/hello.nf" linenums="35" hl_lines="1"
        publish:
        greetings = greetings_ch
        translated = translated_ch
        collected = collected_out.outfile
        batch_report = collected_out.report
        cowpy_art = cowpy_ch
    }
    ```

The `publish:` section sends channels to the `output {}` block to be published, and only the entry workflow can do that.
The `emit:` section exposes the same channels as outputs of the named workflow, so the workflow that calls it can access them, for example as `HELLO.out.cowpy_art`.

In short: named workflows emit, the entry workflow publishes.

#### 3.1.4. Remove the `params` and `output` blocks

Finally, delete the `params` block from the top of the file:

=== "After"

    ```groovy title="original-hello/hello.nf" linenums="1"
    #!/usr/bin/env nextflow

    // Include modules
    include { sayHello } from './modules/sayHello.nf'
    include { translateGreeting } from './modules/translateGreeting.nf'
    include { collectGreetings } from './modules/collectGreetings.nf'
    include { cowpy } from './modules/cowpy.nf'

    workflow HELLO {
    ```

=== "Before"

    ```groovy title="original-hello/hello.nf" linenums="1" hl_lines="9-17"
    #!/usr/bin/env nextflow

    // Include modules
    include { sayHello } from './modules/sayHello.nf'
    include { translateGreeting } from './modules/translateGreeting.nf'
    include { collectGreetings } from './modules/collectGreetings.nf'
    include { cowpy } from './modules/cowpy.nf'

    /*
     * Pipeline parameters
     */
    params {
        input: Path
        language: String
        batch: String
        character: String
    }

    workflow HELLO {
    ```

Then delete the whole `output {}` block at the end of the file, so that the file ends with the closing brace of the `HELLO` workflow.

Like the `publish:` section, the typed `params` block and the `output` block can only be defined alongside an entry workflow.
They move to the new entrypoint workflow in section 3.2.

The workflow body still refers to `params.language`, `params.batch` and `params.character`.
That works: parameters declared in the entry workflow are accessible from any workflow that it calls.

#### 3.1.5. Recap of the completed changes

If you've done all the changes as described, your workflow should now look like this:

```groovy title="original-hello/hello.nf" linenums="1" hl_lines="9 11-13 25"
#!/usr/bin/env nextflow

// Include modules
include { sayHello } from './modules/sayHello.nf'
include { translateGreeting } from './modules/translateGreeting.nf'
include { collectGreetings } from './modules/collectGreetings.nf'
include { cowpy } from './modules/cowpy.nf'

workflow HELLO {

    take:
    // channel of names
    name_ch

    main:
    // emit a greeting
    greetings_ch = sayHello(name_ch)
    // translate the greeting
    translated_ch = translateGreeting(greetings_ch, params.language)
    // collect all the greetings into one file
    collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)
    // generate ASCII art of the greetings with cowpy
    cowpy_ch = cowpy(collected_out.outfile, params.character)

    emit:
    greetings = greetings_ch
    translated = translated_ch
    collected = collected_out.outfile
    batch_report = collected_out.report
    cowpy_art = cowpy_ch
}
```

This describes everything Nextflow needs EXCEPT the parameters, what to feed into the input channel, and where to publish the outputs.
Those are going to be defined in the parent workflow, also called the **entrypoint** workflow.

### 3.2. Make a dummy entrypoint workflow

Before integrating our composable workflow into the complex nf-core scaffold, let's verify it works correctly.
We can make a simple dummy entrypoint workflow to test the composable workflow in isolation.

Create a new blank file named `main.nf` in the same `original-hello` directory.

```bash
touch original-hello/main.nf
```

Copy the following code into the `main.nf` file.

```groovy title="original-hello/main.nf" linenums="1"
#!/usr/bin/env nextflow

// import the workflow code from the hello.nf file
include { HELLO } from './hello.nf'

/*
 * Pipeline parameters
 */
params {
    input: Path
    language: String
    batch: String
    character: String
}

workflow {

    main:
    // create a channel for inputs from a CSV file
    name_ch = channel.fromPath(params.input)
                        .splitCsv()
                        .map { row -> row[0] }
    // call the imported workflow on the channel of names
    HELLO(name_ch)

    publish:
    greetings = HELLO.out.greetings
    translated = HELLO.out.translated
    collected = HELLO.out.collected
    batch_report = HELLO.out.batch_report
    cowpy_art = HELLO.out.cowpy_art
}

output {
    greetings {
        path "${params.batch}/intermediates"
    }
    translated {
        path "${params.batch}/intermediates"
    }
    collected {
        path "${params.batch}/intermediates"
    }
    batch_report {
        path "${params.batch}"
        mode 'copy'
    }
    cowpy_art {
        path "${params.batch}"
        mode 'copy'
    }
}
```

There are three important observations to make here:

- The syntax for calling the imported workflow is essentially the same as the syntax for calling modules.
- Everything that is related to pulling the inputs into the workflow (the `params` block and the channel construction) is now declared in this parent workflow.
- The `publish:` section takes the channels emitted by `HELLO` (`HELLO.out.<name>`), and the `output` block is the same as in the original workflow: the named workflow emits, the entry workflow publishes.

!!! info

    Naming the entrypoint workflow file `main.nf` is a convention, not a requirement.

    If you follow this convention, you can omit specifying the workflow file name in your `nextflow run` command.
    Nextflow will automatically look for a file named `main.nf` in the execution directory.

    However, you can name the entrypoint workflow file something else if you prefer.
    In that case, be sure to specify the workflow file name in your `nextflow run` command.

### 3.3. Test that the workflow runs

We finally have all the pieces we need to verify that the composable workflow works.
Let's run it with the test profile!

```bash
nextflow run ./original-hello -profile test
```

Here you see the advantage of using the `main.nf` naming convention.
If we had named the entrypoint workflow `something_else.nf`, we would have had to do `nextflow run original-hello/something_else.nf`.

If you made all the changes correctly, this should run to completion.

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./original-hello/main.nf` [lonely_ardinghelli] revision: dd15dc0459

    executor >  local (8)
    [d8/7e95e4] HELLO:sayHello (Mateo)                 | 3 of 3 ✔
    [2b/68ee49] HELLO:translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [ed/b3192b] HELLO:collectGreetings (test)          | 1 of 1 ✔
    [f1/0f1bb9] HELLO:cowpy (tux)                      | 1 of 1 ✔

    Outputs:

      /workspaces/training/nfcore-build/results

      greetings:
        - test/intermediates/Mateo.txt
        - test/intermediates/Celine.txt
        - test/intermediates/Raphael.txt

      translated:
        - test/intermediates/es-Celine.txt
        - test/intermediates/es-Raphael.txt
        - test/intermediates/es-Mateo.txt

      collected: test/intermediates/test-es-greetings.txt

      batch_report: test/test-es-report.txt

      cowpy_art: test/cowpy-test-es-greetings.txt
    ```

The process names are now prefixed with `HELLO:`, showing that they run inside the `HELLO` workflow.
The outputs are published to the same place as before, under `results/test/`.

This means we've successfully upgraded our `HELLO` workflow to be composable.

### Takeaway

You know how to make a workflow composable by giving it a name, declaring its inputs with `take` and its outputs with `emit`, and how to call it from an entrypoint workflow that declares the parameters, builds the input channel and publishes the outputs.

### What's next?

Learn how to graft a basic composable workflow onto the nf-core scaffold.

---

## 4. Fit the updated workflow logic into the placeholder workflow

Now that we've verified our composable workflow works correctly, let's return to the nf-core pipeline scaffold we created in section 2.
We want to integrate the composable workflow we just developed into the nf-core template structure, so the end result should look something like this.

<figure class="drawio">
--8<-- "docs/en/docs/nfcore_build/img/core-hello.drawio.svg"
</figure>

So how do we make that happen? Let's have a look at the current content of the `HELLO` workflow in `core-hello/workflows/hello.nf` (the nf-core scaffold).

```groovy title="core-hello/workflows/hello.nf" linenums="1" hl_lines="15 17 21 53"
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow HELLO {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    outdir

    main:

    def ch_versions = channel.empty()

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'hello_software_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    emit:
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
```

The highlighted lines define the composable workflow structure: `workflow HELLO {`, `take:`, `main:`, and `emit:`.
The large block between lines 25–52 is more substantial: it handles software version capture using topic channels, a mechanism nf-core is rolling out across all pipelines in 2026.
We'll explain it in Part 3; for now, treat it as boilerplate that you can leave untouched.

We need to add the relevant code from the composable version of the original workflow that we developed in section 3.

We're going to tackle this in the following stages:

1. Copy over the modules and set up module imports
2. Leave the `take` declaration as is
3. Add the workflow logic to the `main` block
4. Update the `emit` block

!!! info

    We're going to ignore the version capture block for this first pass.
    Part 3 explains how it works.

### 4.1. Copy the modules and set up module imports

The four processes from our Hello Nextflow workflow are stored as modules in `original-hello/modules/`.
We need to copy those modules into the nf-core project structure (under `core-hello/modules/local/`) and add import statements to the nf-core workflow file.

First let's copy the module files from `original-hello/` to `core-hello/`:

```bash
mkdir -p core-hello/modules/local/
cp original-hello/modules/* core-hello/modules/local/.
```

You should now see the directory of modules listed under `core-hello/`.

```bash
tree core-hello/modules
```

??? abstract "Directory contents"

    ```console
    core-hello/modules
    └── local
        ├── collectGreetings.nf
        ├── cowpy.nf
        ├── sayHello.nf
        └── translateGreeting.nf

    1 directory, 4 files
    ```

Now let's set up the module import statements.

These were the import statements in the `original-hello/hello.nf` workflow:

```groovy title="original-hello/hello.nf" linenums="3"
// Include modules
include { sayHello } from './modules/sayHello.nf'
include { translateGreeting } from './modules/translateGreeting.nf'
include { collectGreetings } from './modules/collectGreetings.nf'
include { cowpy } from './modules/cowpy.nf'
```

Open the `core-hello/workflows/hello.nf` file and transpose those import statements into it as shown below.

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="1" hl_lines="8-11"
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

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="1"
    /*
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    */
    include { paramsSummaryMap       } from 'plugin/nf-schema'
    include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
    ```

Two more interesting observations here:

- We've adapted the formatting of the import statements to follow the nf-core style convention.
- We've updated the relative paths to the modules to reflect that they're now stored at a different level of nesting.

### 4.2. Leave the `take` declaration as is

The nf-core project has a lot of prebuilt functionality around the concept of the samplesheet, which is typically a CSV file containing columnar data.
Since that is essentially what our `names.csv` file is, we'll keep the current `take` declaration as is, and simply update the name of the input channel in the next step.

```groovy title="core-hello/workflows/hello.nf" linenums="21"
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    outdir
```

The input handling will be done upstream of this workflow (not in this code file).

### 4.3. Add the workflow logic to the `main` block

Now that our modules are available to the workflow, we can plug the workflow logic into the `main` block.

As a reminder, this is the relevant code in the composable workflow, which is the same as in the original workflow:

```groovy title="original-hello/hello.nf" linenums="15"
    main:
    // emit a greeting
    greetings_ch = sayHello(name_ch)
    // translate the greeting
    translated_ch = translateGreeting(greetings_ch, params.language)
    // collect all the greetings into one file
    collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)
    // generate ASCII art of the greetings with cowpy
    cowpy_ch = cowpy(collected_out.outfile, params.character)
```

We need to copy the code that comes after `main:` into the new version of the workflow.
We'll also add a blank line between steps, to match the layout of the template.

There is already some code in there that has to do with capturing the versions of the tools that get run by the workflow. We're going to leave that alone for now (we'll deal with the tool versions later).
We'll keep the `def ch_versions = channel.empty()` initialization at the top, then insert our workflow logic, keeping the version collation code at the end.
This ordering makes sense because in a real pipeline, the processes would emit version information that would be added to the `ch_versions` channel as the workflow runs.

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="19" hl_lines="11-21"
    workflow HELLO {

        take:
        ch_samplesheet // channel: samplesheet read in from --input
        outdir

        main:

        def ch_versions = channel.empty()

        // emit a greeting
        greetings_ch = sayHello(name_ch)

        // translate the greeting
        translated_ch = translateGreeting(greetings_ch, params.language)

        // collect all the greetings into one file
        collected_out = collectGreetings(translated_ch.collect(), params.batch, params.language)

        // generate ASCII art of the greetings with cowpy
        cowpy_ch = cowpy(collected_out.outfile, params.character)

        //
        // Collate and save software versions
        //
        def topic_versions = channel.topic("versions")
            .distinct()
            .branch { entry ->
                versions_file: entry instanceof Path
                versions_tuple: true
            }

        def topic_versions_string = topic_versions.versions_tuple
            .map { process, tool, version ->
                [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
            }
            .groupTuple(by:0)
            .map { process, tool_versions ->
                tool_versions.unique().sort()
                "${process}:\n${tool_versions.join('\n')}"
            }

        def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
            .mix(topic_versions_string)
            .collectFile(
                storeDir: "${outdir}/pipeline_info",
                name:  'hello_software_'  + 'versions.yml',
                sort: true,
                newLine: true
            )
        emit:
        versions       = ch_versions                 // channel: [ path(versions.yml) ]
    }
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="19"
    workflow HELLO {

        take:
        ch_samplesheet // channel: samplesheet read in from --input
        outdir

        main:

        def ch_versions = channel.empty()

        //
        // Collate and save software versions
        //
        def topic_versions = channel.topic("versions")
            .distinct()
            .branch { entry ->
                versions_file: entry instanceof Path
                versions_tuple: true
            }

        def topic_versions_string = topic_versions.versions_tuple
            .map { process, tool, version ->
                [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
            }
            .groupTuple(by:0)
            .map { process, tool_versions ->
                tool_versions.unique().sort()
                "${process}:\n${tool_versions.join('\n')}"
            }

        def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
            .mix(topic_versions_string)
            .collectFile(
                storeDir: "${outdir}/pipeline_info",
                name:  'hello_software_'  + 'versions.yml',
                sort: true,
                newLine: true
            )
        emit:
        versions       = ch_versions                 // channel: [ path(versions.yml) ]
    }
    ```

This looks great, but we still need to update the name of the channel we're passing to the `sayHello()` process from `name_ch` to `ch_samplesheet` as shown below, to match what is written under the `take:` keyword (following the nf-core convention for samplesheets).

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="2"
        // emit a greeting
        greetings_ch = sayHello(ch_samplesheet)
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="29" hl_lines="2"
        // emit a greeting
        greetings_ch = sayHello(name_ch)
    ```

Now the workflow logic is correctly wired up.

### 4.4. Update the `emit` block

Finally, we need to update the `emit` block to include the declaration of the workflow's final output, the ASCII art produced by `cowpy`.

=== "After"

    ```groovy title="core-hello/workflows/hello.nf" linenums="69" hl_lines="2"
        emit:
        cowpy_hellos   = cowpy_ch
        versions       = ch_versions                 // channel: [ path(versions.yml) ]
    ```

=== "Before"

    ```groovy title="core-hello/workflows/hello.nf" linenums="69"
        emit:
        versions       = ch_versions                 // channel: [ path(versions.yml) ]
    ```

This concludes the modifications we need to make to the `HELLO` workflow itself.
At this point, we have achieved the overall code structure we set out to implement.

### Takeaway

You know how to fit the core pieces of a composable workflow into an nf-core placeholder workflow.

### What's next?

Learn how to adapt how the inputs are handled in the nf-core pipeline scaffold.

---

## 5. Adapt the input handling

Now that we've successfully integrated our workflow logic into the nf-core scaffold, we need to address one more critical piece: ensuring that our input data is processed correctly.
The nf-core template comes with sophisticated input handling designed for complex genomics datasets, so we need to adapt it to work with our simpler `names.csv` file.

### 5.1. Identify where inputs are handled

The first step is to figure out where the input handling is done.

You may recall that when we rewrote the Hello Nextflow workflow to be composable, we moved the input parameter declaration up one level, in the `main.nf` entrypoint workflow.
So let's have a look at the top level `main.nf` entrypoint workflow that was created as part of the pipeline scaffold:

```groovy title="core-hello/main.nf" linenums="1"
#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    core/hello
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/core/hello
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { HELLO  } from './workflows/hello'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_hello_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_hello_pipeline'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow CORE_HELLO {

    take:
    samplesheet // channel: samplesheet read in from --input

    main:

    //
    // WORKFLOW: Run pipeline
    //
    HELLO (
        samplesheet,
        params.outdir,
    )
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    CORE_HELLO (
        PIPELINE_INITIALISATION.out.samplesheet
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.monochrome_logs,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
```

The nf-core project makes heavy use of nested subworkflows, so this bit can be a little confusing on first approach.

What matters here is that there are two workflows defined:

- `CORE_HELLO` is a thin wrapper for running the `HELLO` workflow we just finished adapting in `core-hello/workflows/hello.nf`.
- An unnamed workflow that calls `CORE_HELLO` as well as two other subworkflows, `PIPELINE_INITIALISATION` and `PIPELINE_COMPLETION`.

Here is a diagram of how they relate to each other:

<figure class="drawio">
--8<-- "docs/en/docs/nfcore_build/img/hello-nested-workflows.drawio.svg"
</figure>

Importantly, we cannot find any code constructing an input channel at this level, only references to a samplesheet provided via the `--input` parameter.

A bit of poking around reveals that the input handling is done by the `PIPELINE_INITIALISATION` subworkflow, appropriately enough, which is imported from `core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf`.

If we open up that file and scroll down, we come to this chunk of code:

```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="84"
    //
    // Create channel from input file provided through params.input
    //

    channel
        .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
        .map {
            meta, fastq_1, fastq_2 ->
                if (!fastq_2) {
                    return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                } else {
                    return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                }
        }
        .groupTuple()
        .map { samplesheet ->
            validateInputSamplesheet(samplesheet)
        }
        .map {
            meta, fastqs ->
                return [ meta, fastqs.flatten() ]
        }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
```

This is the channel factory that parses the samplesheet and passes it on in a form that is ready to be consumed by the `HELLO` workflow.

!!! info

    The template assigns the channel with the `set` operator, which is a little different from what we've used previously.
    This:

    ```groovy
    channel.<...>.set { ch_samplesheet }
    ```

    is equivalent to this:

    ```groovy
    ch_samplesheet = channel.<...>
    ```

    Typed workflows do not support the `set` operator, so prefer the standard assignment shown in the second form.
    The replacement code in the next step uses it.

This code involves some parsing and validation steps that are highly specific to the example samplesheet included with the nf-core pipeline template, which at time of writing is very domain-specific and not suitable for our simple pipeline project.

### 5.2. Replace the templated input channel code

The good news is that our pipeline's needs are much simpler, so we can replace all of that by the channel construction code we developed in the original Hello Nextflow workflow.

As a reminder, this is what the channel construction looked like (as seen in the solutions directory):

```groovy title="solutions/composable-hello/main.nf" linenums="19" hl_lines="2"
    // create a channel for inputs from a CSV file
    name_ch = channel.fromPath(params.input)
                        .splitCsv()
                        .map { row -> row[0] }
```

So we just need to plug that into the initialisation workflow, with one minor change: we update the channel name from `name_ch` to `ch_samplesheet` (see highlighted line).
The parameter is already called `params.input`, matching the nf-core convention.

=== "After"

    ```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="84" hl_lines="5-7"
        //
        // Create channel from input file provided through params.input
        //

        ch_samplesheet = channel.fromPath(params.input)
            .splitCsv()
            .map { row -> row[0] }

        emit:
        samplesheet = ch_samplesheet
        versions    = ch_versions
    ```

=== "Before"

    ```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="84" hl_lines="5-23"
        //
        // Create channel from input file provided through params.input
        //

        channel
            .fromList(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
            .map {
                meta, fastq_1, fastq_2 ->
                    if (!fastq_2) {
                        return [ meta.id, meta + [ single_end:true ], [ fastq_1 ] ]
                    } else {
                        return [ meta.id, meta + [ single_end:false ], [ fastq_1, fastq_2 ] ]
                    }
            }
            .groupTuple()
            .map { samplesheet ->
                validateInputSamplesheet(samplesheet)
            }
            .map {
                meta, fastqs ->
                    return [ meta, fastqs.flatten() ]
            }
            .set { ch_samplesheet }

        emit:
        samplesheet = ch_samplesheet
        versions    = ch_versions
    ```

That completes the changes we need to make the input processing work.

In its current form, this won't let us take advantage of nf-core's built-in capabilities for schema validation, but we can add that in later.
For now, we're focused on keeping it as simple as possible to get to something we can run successfully on test data.

### 5.3. Update the test profile

Speaking of test data and parameters, let's update the test profile for this pipeline to use the `names.csv` mini-samplesheet instead of the example samplesheet provided in the template.

Under `core-hello/conf`, we find two templated test profiles: `test.config` and `test_full.config`, which are meant to test a small data sample and a full-size one.
Given the purpose of our pipeline, there's not really a point to setting up a full-size test profile, so feel free to ignore or delete `test_full.config`.
We're going to focus on setting up `test.config` to run on our `names.csv` file with a few test parameters.

#### 5.3.1. Copy over the `names.csv` file

First we need to copy the `names.csv` file to an appropriate place in our pipeline project.
Typically small test files are stored in the `assets` directory, so let's copy the file over from the `data` directory.

```bash
cp data/names.csv core-hello/assets/.
```

Now the `names.csv` file is ready to be used as test input.

#### 5.3.2. Update the `test.config` file

Now we can update the `test.config` file as follows:

=== "After"

    ```groovy title="core-hello/conf/test.config" linenums="21" hl_lines="6 8-10"
    params {
        config_profile_name        = 'Test profile'
        config_profile_description = 'Minimal test dataset to check pipeline function'

        // Input data
        input  = "${projectDir}/assets/names.csv"

        // Other parameters
        batch     = 'test'
        character = 'tux'
    }
    ```

=== "Before"

    ```groovy title="core-hello/conf/test.config" linenums="21" hl_lines="6-8"
    params {
        config_profile_name        = 'Test profile'
        config_profile_description = 'Minimal test dataset to check pipeline function'

        // Input data
        // TODO nf-core: Specify the paths to your test data on nf-core/test-datasets
        // TODO nf-core: Give any required params for the test so that command line flags are not needed
        input  = params.pipelines_testdata_base_path + 'viralrecon/samplesheet/samplesheet_test_illumina_amplicon.csv'
    }
    ```

Key points:

- **Using `#!groovy ${projectDir}`**: This is a Nextflow implicit variable that points to the directory where the main workflow script is located (the pipeline root). Using it ensures the path works regardless of where the pipeline is run from.
- **Absolute paths**: By using `#!groovy ${projectDir}`, we create an absolute path, which is important for test data that ships with the pipeline.
- **Test data location**: nf-core pipelines typically store test data in the `assets/` directory within the pipeline repository for small test files, or reference external test datasets for larger files.

And while we're at it, let's tighten the default resource limits to ensure this will run on very basic machines (like the minimal VMs in Github Codespaces):

=== "After"

    ```groovy title="core-hello/conf/test.config" linenums="13" hl_lines="3-4"
    process {
        resourceLimits = [
            cpus: 2,
            memory: '4.GB',
            time: '1.h'
        ]
    }
    ```

=== "Before"

    ```groovy title="core-hello/conf/test.config" linenums="13" hl_lines="3-4"
    process {
        resourceLimits = [
            cpus: 4,
            memory: '15.GB',
            time: '1.h'
        ]
    }
    ```

#### 5.3.3. Add default values for the pipeline options

The test profile sets `batch` and `character` for test runs, but the pipeline also needs default values for these options, as well as for `language`, which the test profile does not set.
In the original workflow, those defaults were set in the `params` section of `original-hello/nextflow.config`.

Open `core-hello/nextflow.config` and add them to the `params` block, under the `input` parameter:

=== "After"

    ```groovy title="core-hello/nextflow.config" linenums="10" hl_lines="7-10"
    params {

        // TODO nf-core: Specify your pipeline's command line flags
        // Input options
        input                      = null

        // Pipeline options
        language                   = 'es'
        batch                      = 'batch'
        character                  = 'turkey'

        // Boilerplate options
    ```

=== "Before"

    ```groovy title="core-hello/nextflow.config" linenums="10"
    params {

        // TODO nf-core: Specify your pipeline's command line flags
        // Input options
        input                      = null

        // Boilerplate options
    ```

Without these defaults, any run that doesn't set `--language`, `--batch` and `--character` on the command line would pass undefined values to the processes.

This completes the code modifications we need to do.

### 5.4. Disable parameter validation

We replaced the templated samplesheet parsing with our own simple channel construction, but the template still ships a `nextflow_schema.json` and `assets/schema_input.json` describing a fastq-based samplesheet.
Because we have not yet adapted those schemas to our `names.csv` format and our new pipeline options, we need to switch off parameter validation for now (we'll set it up properly later).

Open `core-hello/nextflow.config` and set `validate_params` to `false`:

=== "After"

    ```groovy title="core-hello/nextflow.config" linenums="42"
        validate_params            = false
    ```

=== "Before"

    ```groovy title="core-hello/nextflow.config" linenums="42"
        validate_params            = true
    ```

We set this in the config file rather than on the command line because starting in Nextflow version 26.04, all values supplied on the command line are typed as strings.
As a result, Boolean parameters must be set in a config file or a `-params-file` to take a genuine `true`/`false` value.

For example, using `--validate_params false` here would evaluate as the **string** `"false"`, which leaves validation switched on.

!!! tip "v2 parser compatibility lines in `nextflow.config`"

    Speaking of v2 syntax, you may notice these two lines just below the `params` block in the config file:

    ```groovy
    outputDir = params.outdir
    workflow.output.mode = params.publish_dir_mode
    ```

    These are required for compatibility with the v2 syntax parser.

    - With the v2 syntax, `params.*` variables cannot be referenced directly inside `publishDir` directives in process modules, so `outputDir` is defined here as a top-level config variable that those directives can access.

    - `workflow.output.mode` sets the default publishing mode for the v2 workflow output block.

    Both are generated automatically by the nf-core pipeline template and do not need to be modified.

### 5.5. Run the pipeline with the test profile

That was a lot, but we can finally try running the pipeline!

```bash
nextflow run core-hello --outdir core-hello-results -profile test,docker
```

If you've done all of the modifications correctly, it should run to completion.

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Downloading plugin nf-schema@2.7.2
    Launching `core-hello/main.nf` [mad_swanson] revision: d6bbba9521

    Input/output options
      input                     : /workspaces/training/nfcore-build/core-hello/assets/names.csv
      outdir                    : core-hello-results

    Institutional config options
      config_profile_name       : Test profile
      config_profile_description: Minimal test dataset to check pipeline function

    Generic options
      validate_params           : false
      trace_report_suffix       : 2026-12-03_16-46-41

    Core Nextflow options
      runName                   : mad_swanson
      containerEngine           : docker
      launchDir                 : /workspaces/training/nfcore-build
      workDir                   : /workspaces/training/nfcore-build/work
      projectDir                : /workspaces/training/nfcore-build/core-hello
      userName                  : root
      profile                   : test,docker
      configFiles               : /workspaces/training/nfcore-build/core-hello/nextflow.config

    !! Only displaying parameters that differ from the pipeline defaults !!
    ------------------------------------------------------
    executor >  local (8)
    [0b/859575] CORE_HELLO:HELLO:sayHello (Mateo)                  | 3 of 3 ✔
    [b2/adcf36] CORE_HELLO:HELLO:translateGreeting (es-Celine.txt) | 3 of 3 ✔
    [16/7b573d] CORE_HELLO:HELLO:collectGreetings (test)           | 1 of 1 ✔
    [26/56a90a] CORE_HELLO:HELLO:cowpy (tux)                       | 1 of 1 ✔
    -[core/hello] Pipeline completed successfully-
    ```

As you can see, this produced the typical nf-core summary at the start thanks to the initialisation subworkflow, and the lines for each module now show the full `PIPELINE:WORKFLOW:module` names.

### 5.6. Find the pipeline outputs

The question now is: where are the outputs of the pipeline?

In the original workflow, the `publish:` section and the `output` block published the outputs to the `results/` directory.
We didn't bring those over into the nf-core scaffold, yet the pipeline still published its outputs, to the `core-hello-results/` directory that we specified with `--outdir`.

```bash
tree core-hello-results
```

??? abstract "Directory contents"

    ```console
    core-hello-results
    ├── collectgreetings
    │   ├── test-es-greetings.txt
    │   └── test-es-report.txt
    ├── cowpy
    │   └── cowpy-test-es-greetings.txt
    ├── pipeline_info
    │   ├── execution_report_2026-12-03_16-45-42.html
    │   ├── execution_report_2026-12-03_16-46-41.html
    │   ├── execution_timeline_2026-12-03_16-45-42.html
    │   ├── execution_timeline_2026-12-03_16-46-41.html
    │   ├── execution_trace_2026-12-03_16-45-42.txt
    │   ├── execution_trace_2026-12-03_16-46-41.txt
    │   ├── hello_software_versions.yml
    │   ├── params_2026-12-03_16-45-43.json
    │   ├── params_2026-12-03_16-46-45.json
    │   ├── pipeline_dag_2026-12-03_16-45-42.html
    │   └── pipeline_dag_2026-12-03_16-46-41.html
    ├── sayhello
    │   ├── Celine.txt
    │   ├── Mateo.txt
    │   └── Raphael.txt
    └── translategreeting
        ├── es-Celine.txt
        ├── es-Mateo.txt
        └── es-Raphael.txt

    5 directories, 20 files
    ```

The `pipeline_info/` directory contains another set of execution reports in addition to the ones we got from the first run, when the workflow was still just a placeholder.
This time you see all the tasks that were run as expected.

![execution timeline report for the Hello pipeline](./img/execution_timeline_hello.png)

!!! info

    How many tasks run in parallel depends on the CPUs available to Nextflow.
    On a minimalist machine like the default Github Codespaces VM, some tasks may have to wait for others to finish.
    To see more tasks run in parallel, try increasing the CPU allocation of your codespace and the resource limits in the test configuration.

The pipeline results are organized in one subdirectory per process, named after the process in lowercase.
That comes from the nf-core template: `conf/modules.config` sets a default `publishDir` directive that applies to every process in the pipeline.

nf-core pipelines still publish outputs with `publishDir` directives configured in `conf/modules.config`, rather than with the `publish:` section and `output` block that you used in Hello Nextflow.
That is why those blocks don't carry over from the original workflow into the template.
Part 3 of this course explains how this works and how to customise where each output is published.

And there it is! It may seem like a lot of work to accomplish the same result as the original pipeline, but you do get all those lovely reports generated automatically, and you now have a solid foundation for taking advantage of additional features of nf-core, including input validation and some neat metadata handling capabilities that we'll cover in a later section.

---

### Takeaway

You know how to convert a regular Nextflow pipeline into an nf-core style pipeline using the nf-core template.
As part of that, you learned how to make a workflow composable, and how to identify the elements of the nf-core template that most commonly need to be adapted when developing a custom nf-core style pipeline.

### What's next?

Take a break, that was hard work! When you're ready, move on to [Part 2: Use an nf-core module](./02_use_module.md) to learn how to leverage community-maintained modules from the nf-core/modules repository.

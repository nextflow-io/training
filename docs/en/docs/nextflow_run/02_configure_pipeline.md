# Part 2: Configure the pipeline

In [Part 1](./01_run_nextflow.md), you ran a complete multi-step pipeline that processes multiple inputs in parallel using containers.
Now we're going to look at how to configure pipeline behavior using `nextflow.config`: first by examining the configuration file we already gave you, then by configuring the compute infrastructure, then by supplying pipeline parameters, and finally by controlling how and where outputs get published.

---

## 1. Examine the main configuration file

Nextflow automatically picks up `nextflow.config` from the working directory and applies its settings to every run.

We provide you with a configuration file that covers four areas: software packaging, process settings, pipeline parameters, and execution profiles.

??? full-code "nextflow.config"

    ```groovy title="nextflow.config" linenums="1"
    docker.enabled = true

    /*
     * Process settings
     */
    process {
        cpus = 1
        memory = 1.GB
    }

    /*
     * Pipeline parameters
     */
    params {
        language = 'es'
        batch = 'batch'
        character = 'turkey'
    }

    /*
     * Profiles
     */
    profiles {
        test {
            params.input = 'data/names.csv'
            params.batch = 'test'
            params.character = 'tux'
        }
        conda {
            docker.enabled = false
            conda.enabled = true
        }
    }
    ```

Let's go through each one, then put profiles to use by running the pipeline with one.

### 1.1. Software packaging

Software packaging is how Nextflow supplies the actual tools your processes need, whether that's a container image, a Conda environment, or something else.

```groovy title="nextflow.config" linenums="1"
docker.enabled = true
```

This line enables Docker for every process.
Any process that declares a `container` directive runs inside the specified image.

### 1.2. Process settings

Remember that a process is a single step in your pipeline, like `sayHello` or `cowpy`.
Nextflow lets you configure a number of things about how each one actually runs: how much CPU and memory it gets, which container or Conda environment it uses, and more.

```groovy title="nextflow.config" linenums="3"
/*
 * Process settings
 */
process {
    cpus = 1
    memory = 1.GB
}
```

This caps every process at a single CPU and 1 GB of memory.

Nextflow also lets you set different values for individual named processes or groups of processes; you'll learn how in [Part 2: Manage compute resources and failures](../config_exec/02_resources_and_retries.md#12-set-resource-allocations-for-a-specific-process) of the [Configure Execution](../config_exec/index.md) course.

### 1.3. Pipeline parameters

Parameters are the pipeline's command-line inputs: `--input`, which you've been setting directly on the command line since Part 1, plus `--language`, `--batch` and `--character`.
`--language` sets the language that `translateGreeting` translates the greetings into, as a two-letter code such as `es` for Spanish or `fr` for French.
Setting defaults for them here means you don't have to type them out every time, though as you'll see later in this part, there are a couple of other ways to supply them too.

```groovy title="nextflow.config" linenums="11"
/*
 * Pipeline parameters
 */
params {
    language = 'es'
    batch = 'batch'
    character = 'turkey'
}
```

These defaults kick in whenever a parameter isn't supplied on the command line.
There is no default for `input`, since the pipeline can't guess which file you want to process.
Every run needs a value for it, from the command line, a profile or a parameter file; without one, Nextflow stops with the error ``Parameter `input` is required but no value was provided``.

### 1.4. Profiles

Profiles let you bundle up a set of settings under a single name, so you can switch between whole configurations with one flag instead of changing values by hand every time.

```groovy title="nextflow.config" linenums="20"
/*
 * Profiles
 */
profiles {
    test {
        params.input = 'data/names.csv'
        params.batch = 'test'
        params.character = 'tux'
    }
    conda {
        docker.enabled = false
        conda.enabled = true
    }
}
```

The `test` profile sets three parameters to run the pipeline with a small, well-defined input set; every nf-core pipeline ships with one of these for quick validation, and it's a convention worth following in your own pipelines too.

The `conda` profile switches software packaging from Docker to Conda.

You activate a profile by passing `-profile <name>` on the command line.

Let's put the `test` profile to use.

```bash
nextflow run main.nf -profile test
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [peaceful_wescoff] revision: 36a8bb9ecf

    executor >  local (8)
    [82/6f90d6] sayHello (Raphael)                 | 3 of 3 ✔
    [94/3b9839] translateGreeting (es-Raphael.txt) | 3 of 3 ✔
    [55/137488] collectGreetings (test)            | 1 of 1 ✔
    [eb/459d08] cowpy (tux)                        | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - test/intermediates/Mateo.txt
        - test/intermediates/Celine.txt
        - test/intermediates/Raphael.txt

      translated:
        - test/intermediates/es-Mateo.txt
        - test/intermediates/es-Celine.txt
        - test/intermediates/es-Raphael.txt

      collected: test/intermediates/test-es-greetings.txt

      batch_report: test/test-es-report.txt

      cowpy_art: test/cowpy-test-es-greetings.txt
    ```

The pipeline runs with `input = 'data/names.csv'`, `batch = 'test'` and `character = 'tux'`.
Check `results/test/`: the batch name is now part of the directory path itself, and the ASCII art features the tux penguin instead of a turkey.

!!! note

    You can activate several profiles at once, and use `nextflow config -profile <name>,<name>` to see the fully resolved result before running anything.
    Combining profiles, and how Nextflow resolves conflicts between them, is covered in depth in [Part 3: Use profiles to switch configurations](../config_exec/03_profiles.md) of the [Configure Execution](../config_exec/index.md) course.

### Takeaway

You know what the most common elements of a `nextflow.config` file do, and how to activate a profile.

### What's next?

Learn how to adapt the compute infrastructure settings for a particular run, and how to check how the pipeline used its resources.

---

## 2. Configure the compute infrastructure

Some configuration describes the environment the pipeline runs in rather than the analysis itself: how much CPU and memory each task gets, how software is supplied, and which system executes the tasks.
These settings typically change from one machine to the next, while the pipeline and its parameters stay the same.

In this section, you'll generate an execution report to see how the pipeline used its resources, adapt the infrastructure settings with a run-specific configuration file, and compare the two reports.

### 2.1. Generate an execution report

Add `-with-report` to any `nextflow run` command to generate an HTML report after the pipeline completes:

```bash
nextflow run main.nf --input data/names.csv -with-report
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [special_jones] revision: 36a8bb9ecf

    executor >  local (8)
    [63/de936d] sayHello (Celine)                 | 3 of 3 ✔
    [15/96954f] translateGreeting (es-Celine.txt) | 3 of 3 ✔
    [97/f282ee] collectGreetings (batch)          | 1 of 1 ✔
    [7d/f762e2] cowpy (turkey)                    | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Mateo.txt
        - batch/intermediates/Celine.txt

      translated:
        - batch/intermediates/es-Raphael.txt
        - batch/intermediates/es-Mateo.txt
        - batch/intermediates/es-Celine.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

Nextflow writes the report to a file named `report-<timestamp>.html` in the working directory.
Open it in a browser to see an execution summary, a table of every task with its status and runtime, and resource usage charts broken down by process.

The **Tasks** tab lists every task the pipeline ran, with its process name, status, and resource usage:

![Execution report tasks table](img/execution_report_tasks.png)

Find the `allocated cpus` and `allocated memory` columns.
Every task was allocated 1 CPU and 1 GB of memory: the values set in the `process` block of `nextflow.config`, which you examined in [1.2](#12-process-settings).

The report is especially useful when a pipeline takes longer than expected or a task fails: the task table shows exactly where time was spent and which tasks succeeded or failed.
Comparing what each task was allocated with what it actually used is also how you work out sensible resource settings for a pipeline.

### 2.2. Use a run-specific configuration file

Say you're moving the pipeline to a machine that doesn't have Docker, and you want to give every process more room to work with.
A configuration file called `custom.config`, with just the overrides you need, is already provided in your working directory:

```groovy title="custom.config" linenums="1"
process {
    cpus = 2
    memory = 2.GB
}

docker.enabled = false
conda.enabled = true
```

Pass it alongside your main pipeline with `-c`, and generate a report again:

```bash
nextflow run main.nf -c custom.config --input data/names.csv -with-report
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [agitated_shockley] revision: 36a8bb9ecf

    executor >  local (8)
    [b4/985cb0] sayHello (Celine)                | 3 of 3 ✔
    [9e/e969f0] translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [99/7af5a9] collectGreetings (batch)         | 1 of 1 ✔
    [b8/ff7c18] cowpy (turkey)                   | 1 of 1 ✔
    Creating env using conda: conda-forge::cowpy==1.1.5 [cache /workspaces/training/nextflow-run/work/conda/env-898314d566668b6587ad714ae06b8520]

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - batch/intermediates/Celine.txt
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Mateo.txt

      translated:
        - batch/intermediates/es-Raphael.txt
        - batch/intermediates/es-Celine.txt
        - batch/intermediates/es-Mateo.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

Nextflow merges `custom.config` on top of the pipeline's own `nextflow.config`, so every process now gets 2 CPUs and 2 GB of memory instead of the defaults, and runs through Conda instead of Docker.
`cowpy` is the only process with a Conda package declared alongside its container, so it's the one you'll see Nextflow actually build an environment for:

```console
Creating env using conda: conda-forge::cowpy==1.1.5 [cache /path/to/work/conda/env-898314d566668b6587ad714ae06b8520]
```

Open the new report, which has a later timestamp in its file name, and compare its **Tasks** tab with the first one:

- `allocated cpus` is now 2 and `allocated memory` is now 2 GB for every task.
- The `container` column is empty for `cowpy`, since it ran in a Conda environment instead of a Docker container.

The other numbers, such as run times and memory used, will differ slightly between the two runs, but not in any meaningful way.
These toy tasks take a fraction of a second and a few megabytes of memory, so they have far more resources than they need either way.
With real data, the same comparison shows whether tasks are starved of resources or are reserving much more than they use.

A small file that only overrides resource allocation and packaging, without touching pipeline parameters, is exactly the pattern nf-core pipelines expect from institutional configs.
Browse the [nf-core/configs](https://github.com/nf-core/configs) repository for real-world examples.

That gives you a disposable way to adapt a pipeline to a new environment without touching your normal configuration.

### 2.3. Choose where tasks run

So far, every task has run on the machine you launched Nextflow from.
The console output tells you as much: `executor > local (8)` means that the **local executor** ran 8 tasks.

An executor is the system that Nextflow submits tasks to.
Besides the local executor, Nextflow supports HPC schedulers such as Slurm, PBS and LSF, and cloud batch services such as AWS Batch, Google Cloud Batch and Azure Batch.
With one of these, Nextflow submits each task as a separate job, monitors it, and collects its outputs, while the overall workflow logic stays the same.

Like the other infrastructure settings in this section, the executor is set in configuration, not in the pipeline code.
It is a process setting, like `cpus` and `memory`: setting it in the `process` scope applies it to every process in the pipeline, and it can also be set differently for individual processes.
There is no separate pipeline-wide executor setting.

Since the executor depends on the system you're running on, it usually goes in a profile, alongside other settings specific to that system.
For example, a profile for a Slurm cluster could look like this:

```groovy title="nextflow.config"
profiles {
    slurm {
        process.executor = 'slurm'
        process.queue = 'short'
    }
}
```

With a profile like this for each system you use, the same pipeline runs unchanged on your laptop, a cluster or the cloud: you only change the `-profile` value.
Many institutions provide a ready-made profile for their cluster; nf-core collects them in the [nf-core/configs](https://github.com/nf-core/configs) repository mentioned in [2.2](#22-use-a-run-specific-configuration-file).

For hands-on examples, see [Part 1: Adapt to your compute environment](../config_exec/01_packaging_and_execution.md#2-select-an-execution-platform) of the [Configure Execution](../config_exec/index.md) course.

### Takeaway

You know how to generate an execution report with `-with-report`, how to adapt resource allocation and software packaging with a run-specific configuration file, and how the executor determines where tasks run.

### What's next?

Learn how to supply and share pipeline parameters.

---

## 3. Configure pipeline parameters

Parameters describe the analysis itself: which inputs to process and how.
You've already set `--input` on the command line and seen the defaults for the others in `nextflow.config`.
This section covers a more shareable way to supply them, what happens when the same parameter is set in more than one place, and what happens when a value is invalid.

### 3.1. Use a parameter file

Say you need to share an exact set of run parameters with a collaborator, or record them for a publication.

Nextflow allows you to supply [parameter files](https://nextflow.io/docs/latest/config.html#parameter-file) in YAML or JSON format, which are a simpler way to distribute an exact, reproducible set of values.

A parameter file called `test-params.yaml` is already provided in your working directory:

```yaml title="test-params.yaml" linenums="1"
input: "data/names.csv"
batch: "yaml"
language: "fr"
character: "stegosaurus"
```

The syntax uses colons (`:`) instead of the equal signs (`=`) used in `nextflow.config`, since this file is plain YAML rather than Groovy.
Besides the input, it sets a different batch name, language and character from the defaults.

!!! info

    A JSON version, `test-params.json`, is also provided. Feel free to try it on your own; the syntax for passing it is identical.

Pass the file with `-params-file`:

```bash
nextflow run main.nf -params-file test-params.yaml
```

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [marvelous_babbage] revision: 36a8bb9ecf

    executor >  local (8)
    [8e/779b2e] sayHello (Celine)                  | 3 of 3 ✔
    [8a/918a10] translateGreeting (fr-Raphael.txt) | 3 of 3 ✔
    [9d/d75427] collectGreetings (yaml)            | 1 of 1 ✔
    [17/fc8abb] cowpy (stegosaurus)                | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - yaml/intermediates/Raphael.txt
        - yaml/intermediates/Celine.txt
        - yaml/intermediates/Mateo.txt

      translated:
        - yaml/intermediates/fr-Mateo.txt
        - yaml/intermediates/fr-Celine.txt
        - yaml/intermediates/fr-Raphael.txt

      collected: yaml/intermediates/yaml-fr-greetings.txt

      batch_report: yaml/yaml-fr-report.txt

      cowpy_art: yaml/cowpy-yaml-fr-greetings.txt
    ```

The language code is part of the output file names, so the translated files are now named `fr-*.txt` and the collected greetings are in `yaml-fr-greetings.txt`.

??? abstract "File contents"

    ```console title="results/yaml/cowpy-yaml-fr-greetings.txt"
     ___________________
    / Bonjour, Mateo!   \
    | Bonjour, Celine!  |
    \ Bonjour, Raphael! /
     -------------------
    \                             .       .
     \                           / `.   .' "
      \                  .---.  <    > <    >  .---.
       \                 |    \  \ - ~ ~ - /  /    |
             _____          ..-~             ~-..-~
            |     |   \~~~\.'                    `./~~~/
           ---------   \__/                        \__/
          .'  O    \     /               /       \  "
         (_____,    `._.'               |         }  \/~~~/
          `----.          /       }     |        /    \__/
                `-.      |       /      |       /      `. ,~~|
                    ~-.__|      /_ - ~ ^|      /- _      `..-'
                        |     /        |     /     ~-.     `-. _  _  _
                        |_____|        |_____|         ~ - . _ _ _ _ _>
    ```

A parameter file is especially valuable once a pipeline has more than a handful of parameters: it lets you supply them all at once, without a sprawling command line or any change to the workflow script, and it's easy to distribute alongside your results.

### 3.2. Understand which value takes precedence

You can now set parameters in several places: defaults in `nextflow.config`, a profile, a parameter file, and the command line.
When the same parameter is set in more than one place, Nextflow applies a fixed order of precedence.
Values on the command line override values in a parameter file, which override values in configuration files.

Run the pipeline with the same parameter file as before, and also set `--character` on the command line:

```bash
nextflow run main.nf -params-file test-params.yaml --character tux
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [sharp_shaw] revision: 36a8bb9ecf

    executor >  local (8)
    [71/524881] sayHello (Celine)                 | 3 of 3 ✔
    [0d/a6cea3] translateGreeting (fr-Celine.txt) | 3 of 3 ✔
    [b9/92e888] collectGreetings (yaml)           | 1 of 1 ✔
    [6f/5e9d6c] cowpy (tux)                       | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - yaml/intermediates/Raphael.txt
        - yaml/intermediates/Mateo.txt
        - yaml/intermediates/Celine.txt

      translated:
        - yaml/intermediates/fr-Raphael.txt
        - yaml/intermediates/fr-Mateo.txt
        - yaml/intermediates/fr-Celine.txt

      collected: yaml/intermediates/yaml-fr-greetings.txt

      batch_report: yaml/yaml-fr-report.txt

      cowpy_art: yaml/cowpy-yaml-fr-greetings.txt
    ```

The outputs are still written under `yaml/` and the greetings are still in French, because `batch` and `language` were only set in the parameter file.
The ASCII art now shows the tux penguin instead of the stegosaurus, because the command-line value of `character` overrides the one in the parameter file:

??? abstract "File contents"

    ```console title="results/yaml/cowpy-yaml-fr-greetings.txt"
     ___________________
    / Bonjour, Raphael! \
    | Bonjour, Mateo!   |
    \ Bonjour, Celine!  /
     -------------------
       \
        \
            .--.
           |o_o |
           |:_/ |
          //   \ \
         (|     | )
        /'\_   _/`\
        \___)=(___/
    ```

This makes it easy to reuse a parameter file and adjust a single value for one run, without editing the file.
See [Configuration](https://nextflow.io/docs/latest/config.html) in the Nextflow reference for the complete order of precedence.

Parameters and infrastructure settings are configured separately for a reason.
Keep parameters in parameter files or on the command line, and keep configuration files passed with `-c` for infrastructure settings like the ones in [section 2](#2-configure-the-compute-infrastructure).
nf-core pipelines follow this rule strictly: their [documentation](https://nf-co.re/docs/running/configuration/configuration-options#custom-configuration-files) warns that parameters set in a custom configuration file will not override the pipeline's defaults, and recommends `-params-file` instead.

### 3.3. Catch invalid parameter values

The pipeline declares the type of each parameter, such as a file path for `input`.
Nextflow uses these declarations to check the values you supply before it runs anything.

Try running the pipeline with an input file that doesn't exist:

```bash
nextflow run main.nf --input data/nonexistent.csv
```

??? failure "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [big_bardeen] revision: 36a8bb9ecf

    Input file 'data/nonexistent.csv' does not exist
    ```

The run stops immediately, with a message that names the problem, and no tasks are executed.
Catching an invalid value at launch is much cheaper than discovering it partway through a long run.
When a run fails like this, check the parameter values in your command, parameter file and configuration before anything else.

Pipelines can go further, for example by rejecting unknown parameter names or checking the contents of a samplesheet.
nf-core pipelines do this with a parameter schema; see [Parameter validation](../nfcore_use/02_configure_execution.md#13-parameter-validation) in the [Use nf-core](../nfcore_use/index.md) course to see it in action.

### Takeaway

You know how to supply parameters with a parameter file, which value takes precedence when a parameter is set in several places, and how Nextflow reports invalid parameter values.

### What's next?

Learn how to control how and where your pipeline's outputs get published.

---

## 4. Manage pipeline outputs

This pipeline publishes its outputs with workflow outputs, Nextflow's current system for publishing.
In this system, the pipeline author declares the outputs in an `output` block in the workflow script, and defines how they are organized within an output directory.

As a user, you control where that output directory is created and what it's called, and how files get published (copied or symlinked) when the author hasn't fixed the mode.
You can't reorganize the outputs within the directory from configuration.
Only the pipeline author can make parts of the organization adjustable, by building parameters into the output paths.
This pipeline does that with the `batch` parameter, which names the top-level subdirectory: that's why the outputs landed under `test/` and `yaml/` earlier in this part.

### 4.1. Customize the output directory

By default, Nextflow publishes outputs under `results/`.
Point it elsewhere with `-output-dir` (or its short form, `-o`):

```bash
nextflow run main.nf --input data/names.csv -output-dir outputs
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [focused_ampere] revision: 36a8bb9ecf

    executor >  local (8)
    [08/ab7db4] sayHello (Celine)                  | 3 of 3 ✔
    [d6/ba70df] translateGreeting (es-Raphael.txt) | 3 of 3 ✔
    [69/b44588] collectGreetings (batch)           | 1 of 1 ✔
    [63/f3de39] cowpy (turkey)                     | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/outputs

      greetings:
        - batch/intermediates/Mateo.txt
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Celine.txt

      translated:
        - batch/intermediates/es-Celine.txt
        - batch/intermediates/es-Mateo.txt
        - batch/intermediates/es-Raphael.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

??? abstract "Directory contents"

    ```console
    outputs/batch
    ├── batch-es-report.txt
    ├── cowpy-batch-es-greetings.txt
    └── intermediates
        ├── Celine.txt
        ├── Mateo.txt
        ├── Raphael.txt
        ├── batch-es-greetings.txt
        ├── es-Celine.txt
        ├── es-Mateo.txt
        └── es-Raphael.txt
    ```

The outputs now land under `outputs/batch/` instead of the built-in `results/batch/` default.
The pipeline's own code still decides the structure within that base directory, like the `batch/` and `intermediates/` subdirectories; `-output-dir` only controls where that structure starts.

`-output-dir` is really just a command-line shortcut for the `outputDir` configuration option, so it can go anywhere configuration can: directly in `nextflow.config`, inside a profile, or in a `-c` overlay file like the one you used earlier in this part.
For example, this snippet shows the same setting placed directly in `nextflow.config` instead of passed on the command line:

```groovy title="nextflow.config"
outputDir = 'outputs'
```

See [Configuration file](https://nextflow.io/docs/latest/config.html) in the Nextflow reference for the full list of places a configuration option like this can live.

### 4.2. Choose how outputs get published

By default, Nextflow publishes outputs as symlinks that point to the locations of the outputs under `work/`, not real copies:

```console
$ ls -l results/batch/intermediates/Mateo.txt
lrwxr-xr-x  ...  Mateo.txt -> /workspaces/training/nextflow-run/work/2f/59217b.../Mateo.txt
```

Pipeline authors can set the 'publish mode' to either `'copy'` or `'move'` for each individual output in the `output` block.
They typically do this for the final outputs of the pipeline, while leaving the default `'symlink'` behavior set for intermediate files that can be deleted once the full pipeline has been run.
This pipeline does exactly that: `batch_report` and `cowpy_art` are set to `mode 'copy'`, so the two files directly under `results/batch/` are real files, while everything under `intermediates/` is a symlink.

That avoids duplicating data on disk, but it means you can't delete the task directories under `work/` without breaking the link, losing the ability to use `-resume`.
If you want all output files to be properly copied instead, set [`workflow.output.mode`](https://nextflow.io/docs/latest/reference/config.html#workflow) to `'copy'` in your pipeline configuration. (Unlike `-output-dir`, there's no command-line flag for this; it's config-only.)

Try setting it in `nextflow.config`:

=== "After"

    ```groovy title="nextflow.config" hl_lines="7"
    params {
        language = 'es'
        batch = 'batch'
        character = 'turkey'
    }

    workflow.output.mode = 'copy'
    ```

=== "Before"

    ```groovy title="nextflow.config"
    params {
        language = 'es'
        batch = 'batch'
        character = 'turkey'
    }
    ```

Then run the pipeline, changing the batch name so that you can see the difference in the outputs:

```bash
nextflow run main.nf --input data/names.csv --batch withmode
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [infallible_rosalind] revision: 36a8bb9ecf

    executor >  local (8)
    [36/101ad1] sayHello (Celine)                | 3 of 3 ✔
    [25/4ffdd9] translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [6d/c5ce12] collectGreetings (withmode)      | 1 of 1 ✔
    [d1/dea421] cowpy (turkey)                   | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - withmode/intermediates/Mateo.txt
        - withmode/intermediates/Celine.txt
        - withmode/intermediates/Raphael.txt

      translated:
        - withmode/intermediates/es-Raphael.txt
        - withmode/intermediates/es-Celine.txt
        - withmode/intermediates/es-Mateo.txt

      collected: withmode/intermediates/withmode-es-greetings.txt

      batch_report: withmode/withmode-es-report.txt

      cowpy_art: withmode/cowpy-withmode-es-greetings.txt
    ```

Have a look at one of the intermediate files like before:

```console
$ ls -l results/withmode/intermediates/Mateo.txt
-rw-r--r--  ...  Mateo.txt
```

Now it's a real, independent file that will stay available even if `work/` gets cleaned up.

!!! warning

    The `workflow.output.mode` setting only fills in a default for outputs that don't already have a mode set in the pipeline code.
    It cannot override a mode the author hardcoded, no matter what you set it to.
    For example, setting it to `'symlink'` still leaves `batch_report` and `cowpy_art` as copies, because the pipeline code sets their mode to `'copy'`.

### 4.3. Recognize pipelines that use `publishDir`

Many existing pipelines publish their outputs with an older mechanism instead: the [`publishDir`](https://docs.seqera.io/nextflow/reference/process/directives/publish-dir) process directive.
In that system, each process declares its own destination directory and publish mode, rather than the workflow declaring all outputs in one place.
You can tell which system a pipeline uses by looking for an `output` block in the main workflow script; if there isn't one, it uses `publishDir`.

The settings covered in this section work differently for these pipelines:

- **Output directory**: the destination is usually built from a pipeline parameter, typically `--outdir` in nf-core pipelines, rather than from `-output-dir`.
- **Publish mode**: the mode is set per process. `workflow.output.mode` does not apply, so pipelines often provide a parameter for it instead; nf-core pipelines use `--publish_dir_mode`.
- **Organization**: unlike workflow outputs, `publishDir` settings can be overridden from configuration, so you can change where an individual process publishes its files.

For example, this configuration would publish the outputs of a process named `FASTQC` to a directory of your choice, as copies:

```groovy title="custom.config"
process {
    withName: 'FASTQC' {
        publishDir = [path: 'my_results/qc', mode: 'copy']
    }
}
```

A setting like this replaces the process's publishing settings entirely, so you need to include every option you want to keep.
nf-core pipelines that use this mechanism define their output organization the same way, in a `conf/modules.config` file; see the one in [nf-core/demo](https://github.com/nf-core/demo/blob/master/conf/modules.config) for an example.
Check the pipeline's documentation before changing these settings, since downstream tools or reports may expect files in their default locations.

### Takeaway

You know how to customize the base output directory and choose between copied and symlinked outputs, both without touching the pipeline's code.
You also know how outputs are handled in pipelines that use the older `publishDir` mechanism.

### What's next?

Head on to [Part 3](./03_manage_executions.md), where you'll learn how to inspect the history of past runs and clean up old work directories.
Part 3 is optional; if time is short, skip ahead to [Part 4](./04_remote_repositories.md).

---

## Summary

In this part you learned to:

- Configure pipeline behavior using `nextflow.config` and profiles
- Generate an execution report and adapt resource allocation and software packaging with a run-specific configuration file
- Understand how the executor determines where tasks run
- Supply parameters with a parameter file, and understand which value takes precedence
- Recognize when Nextflow rejects an invalid parameter value
- Customize the output directory and choose between copied and symlinked outputs
- Recognize pipelines that use `publishDir`, and how their outputs are configured

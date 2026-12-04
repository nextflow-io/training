# Part 3: Use profiles to switch configurations

Across [Part 1](./01_packaging_and_execution.md) and [Part 2](./02_resources_and_retries.md), you accumulated a few configuration options: software packaging, execution platform, and resource allocations.
In practice, you'll often want to switch between whole sets of these options depending on where you're running, for example a laptop for development and an HPC cluster for production.

Nextflow lets you set up any number of [profiles](https://nextflow.io/docs/latest/config.html#profiles) describing different configurations, and select one (or several) at runtime with a single flag.

You've already used one: the `test` profile from [Nextflow Run](../nextflow_run/index.md) overrides the input parameters to a small, well-defined set.
Now you'll create your own infrastructure profiles and combine them with it.

---

## 1. Create profiles for different environments

### 1.1. Set up the profiles

Add two profiles to `nextflow.config`: one for running on a regular laptop with Docker, and one for a university HPC cluster with a Slurm scheduler and Conda.

=== "After"

    ```groovy title="nextflow.config" linenums="31" hl_lines="11-23"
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
        my_laptop {
            process.executor = 'local'
            docker.enabled = true
        }
        univ_hpc {
            process.executor = 'slurm'
            conda.enabled = true
            process.resourceLimits = [
                memory: 750.GB,
                cpus: 200,
                time: 30.d
            ]
        }
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" linenums="31"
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

The `univ_hpc` profile also sets resource limits, since that's typically required on shared HPC infrastructure.

### 1.2. Run the workflow with a profile

Select a profile at runtime with `-profile`.

```bash
nextflow run main.nf --input data/names.csv -profile my_laptop
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [extravagant_neumann] revision: 36a8bb9ecf

    executor >  local (9)
    [0d/8386a9] sayHello (Raphael)               | 3 of 3 ✔
    [e7/098fc8] translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [35/28f14a] collectGreetings (batch)         | 1 of 1 ✔
    [48/5ef7e1] cowpy (turkey)                   | 1 of 1, retries: 1 ✔
    [0c/2fc434] NOTE: Process `cowpy (turkey)` terminated with an error exit status (137) -- Execution is retried (1)

    Outputs:

      /workspaces/training/config-exec/results

      greetings:
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Celine.txt
        - batch/intermediates/Mateo.txt

      translated:
        - batch/intermediates/es-Raphael.txt
        - batch/intermediates/es-Celine.txt
        - batch/intermediates/es-Mateo.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

The `cowpy` task still fails once and succeeds on retry, since the retry settings from [Part 2](./02_resources_and_retries.md) are still in place.

!!! warning

    The `univ_hpc` profile won't run in the training environment, since there's no Slurm scheduler available.

If you find other settings that always belong together, add them to the corresponding profile.
You can also create additional profiles to group any other combination you need.

### 1.3. Run with multiple profiles

Profiles aren't mutually exclusive.
You can activate several at once with `-profile <profile1>,<profile2>`.
Combine `my_laptop` with the `test` profile you already know from Nextflow Run.

```bash
nextflow run main.nf --input data/names.csv -profile my_laptop,test
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [condescending_goldstine] revision: 36a8bb9ecf

    executor >  local (9)
    [4c/4c532e] sayHello (Mateo)                   | 3 of 3 ✔
    [4e/752cfc] translateGreeting (es-Raphael.txt) | 3 of 3 ✔
    [85/d2ec6a] collectGreetings (test)            | 1 of 1 ✔
    [e3/0b1467] cowpy (tux)                        | 1 of 1, retries: 1 ✔
    [d6/51b321] NOTE: Process `cowpy (tux)` terminated with an error exit status (137) -- Execution is retried (1)

    Outputs:

      /workspaces/training/config-exec/results

      greetings:
        - test/intermediates/Raphael.txt
        - test/intermediates/Celine.txt
        - test/intermediates/Mateo.txt

      translated:
        - test/intermediates/es-Celine.txt
        - test/intermediates/es-Mateo.txt
        - test/intermediates/es-Raphael.txt

      collected: test/intermediates/test-es-greetings.txt

      batch_report: test/test-es-report.txt

      cowpy_art: test/cowpy-test-es-greetings.txt
    ```

The outputs pick up `batch = 'test'` from the `test` profile: they're published under `results/test/` with `test` in their file names (`test-es-greetings.txt`, and so on), and the `cowpy` task runs with the `tux` character.

If you combine profiles that set the same option, Nextflow resolves the conflict using whichever value it reads last, that is, whichever comes later in the file.
If the conflicting settings come from different configuration sources entirely, the standard [order of precedence](https://www.nextflow.io/docs/latest/config.html) applies.

### Takeaway

You know how to define profiles that bundle infrastructure-specific configuration, select one at runtime with `-profile`, combine multiple profiles in a single run, and how Nextflow resolves conflicts when more than one profile sets the same option.

### What's next?

Learn how to inspect the fully resolved configuration before you run anything.

---

## 2. Inspect the resolved configuration

[Nextflow Run](../nextflow_run/02_configure_pipeline.md#14-profiles) mentioned `nextflow config -profile <name>` as a way to check what a profile resolves to.
That command becomes especially useful once you're combining multiple profiles: as you just saw, when two profiles set the same option, it can be tricky to work out by hand which value actually wins.
The `nextflow config` command resolves all of that for you, without running the pipeline.

### 2.1. Resolve the default configuration

```bash
nextflow config
```

??? success "Command output"

    ```groovy
    params {
       language = 'es'
       batch = 'batch'
       character = 'turkey'
    }

    docker {
       enabled = true
    }

    process {
       memory = '1 GB'
       withName:cowpy {
          conda = 'conda-forge::cowpy==1.1.5'
          memory = { 8.MB * task.attempt }
          errorStrategy = 'retry'
          maxRetries = 3
       }
    }
    ```

This is exactly what would apply if you ran the pipeline with no extra flags.
There is no `input` under `params`, since the pipeline has no default input; you provide it on the command line.

### 2.2. Resolve the configuration with profiles activated

Add the same profiles you'd use for an actual run.

```bash
nextflow config -profile my_laptop,test
```

??? success "Command output"

    ```groovy
    params {
       language = 'es'
       batch = 'test'
       character = 'tux'
       input = 'data/names.csv'
    }

    docker {
       enabled = true
    }

    process {
       memory = '1 GB'
       withName:cowpy {
          conda = 'conda-forge::cowpy==1.1.5'
          memory = { 8.MB * task.attempt }
          errorStrategy = 'retry'
          maxRetries = 3
       }
       executor = 'local'
    }
    ```

Comparing the two confirms what changed: `params.input`, `params.batch`, `params.character`, and `process.executor` all reflect the `my_laptop,test` profiles.
This gets especially valuable for pipelines with many layers of configuration, where working out the resolved settings by hand would be tedious and error-prone.

### Takeaway

You know how to use `nextflow config` to inspect the fully resolved configuration for any combination of profiles, before running anything.

### What's next?

You've covered the essentials of configuring Nextflow pipelines.
See [Course summary](next_steps.md) for where to go from here.

---

## Summary

In this part you learned to:

- Define profiles that bundle infrastructure-specific configuration
- Combine multiple profiles in a single run, and understand how conflicts between them resolve
- Use `nextflow config` to inspect the fully resolved configuration

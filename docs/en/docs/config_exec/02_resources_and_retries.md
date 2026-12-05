# Part 2: Manage compute resources and failures

In [Part 1](./01_packaging_and_execution.md), you adapted where and how a pipeline's tasks run.
Here you'll adapt how much compute each task gets, and what happens when a task fails despite your best guess at an allocation.

---

## 1. Control compute resource allocations

By default, Nextflow allocates a single CPU to each process via the `cpus` directive, and does not impose a memory limit unless you set one:

```groovy title="Built-in configuration"
process {
    cpus = 1
}
```

You already know from [Nextflow Run](../nextflow_run/index.md) that this pipeline's configuration sets `memory` to 1 GB for all processes.
But how do you know what values to actually use for your own pipelines?

### 1.1. Generate a resource utilization report

You already generated an execution report with `-with-report` in [Nextflow Run](../nextflow_run/02_configure_pipeline.md).
That same report is how you find out how much CPU and memory your processes actually need: run the workflow with some default allocations, record actual usage, then adjust from there.

```bash
nextflow run main.nf --input data/names.csv -with-report report-config-1.html
```

The report is an HTML file you can open in a browser.
It breaks down runtime and resource utilization per process, including what percentage of the allocated resources was actually used.
Here's what it shows for `cowpy` with the current defaults (1 CPU, 1 GB memory):

| Metric           | Value  |
| ---------------- | ------ |
| CPU usage        | 121%   |
| Peak memory used | 6.4 MB |
| Allocated memory | 1 GB   |

`cowpy` uses well under 1% of its 1 GB allocation; the `%cpu` above 100% just means it briefly uses more than one CPU's worth of processing inside the container, in short bursts.

See [Reports](https://nextflow.io/docs/latest/reports.html) for the full list of available features.

### 1.2. Set resource allocations for a specific process

The report above shows `cowpy` comfortably within its current allocation, but say you wanted to give it more headroom anyway, for example because you expect larger inputs in production.
You can override the defaults for a single process with `withName`.
The `withName: 'cowpy'` block you set up in [Part 1](./01_packaging_and_execution.md) already has `memory` and `cpus` lines; uncomment them.

=== "After"

    ```groovy title="nextflow.config" linenums="9" hl_lines="5-6"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            memory = 2.GB
            cpus = 2
        }
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" linenums="9"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            // memory = 2.GB
            // cpus = 2
        }
    }
    ```

With this in place, every process requests 1 GB of memory and a single CPU, except `cowpy`, which requests 2 GB and 2 CPUs (on top of the `conda` setting from [Part 1](./01_packaging_and_execution.md)).

!!! info

    If your machine has few CPUs and you allocate a high number per process, task calls may queue up behind each other, since Nextflow won't request more CPUs than are available.

Run it again with a different report filename, so you can compare before and after.

```bash
nextflow run main.nf --input data/names.csv -with-report report-config-2.html
```

??? success "Command output"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [magical_chandrasekhar] revision: 36a8bb9ecf

    executor >  local (8)
    [1d/fb2a38] sayHello (Raphael)                 | 3 of 3 ✔
    [7c/c1877a] translateGreeting (es-Raphael.txt) | 3 of 3 ✔
    [11/605cdd] collectGreetings (batch)           | 1 of 1 ✔
    [cd/04a857] cowpy (turkey)                     | 1 of 1 ✔

    Outputs:

      /workspaces/training/config-exec/results

      greetings:
        - batch/intermediates/Celine.txt
        - batch/intermediates/Mateo.txt
        - batch/intermediates/Raphael.txt

      translated:
        - batch/intermediates/es-Celine.txt
        - batch/intermediates/es-Mateo.txt
        - batch/intermediates/es-Raphael.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

Comparing the two reports for `cowpy`:

| Metric           | Before (1 CPU, 1 GB) | After (2 CPUs, 2 GB) |
| ---------------- | -------------------- | -------------------- |
| Peak memory used | 6.4 MB               | 5.7 MB               |
| CPU usage        | 121%                 | 118%                 |

Doubling the allocation didn't change actual usage in any meaningful way; the small differences are normal run-to-run variation.
That tells you the original 1 GB / 1 CPU was already generous for this toy workload.
On a real pipeline processing non-trivial data, you'd expect the numbers themselves to differ meaningfully between processes, which is exactly why you profile before deciding what to allocate, rather than guessing.

### 1.3. Add resource limits

Depending on your compute infrastructure, there may be hard constraints on what you can request, for example a cluster-wide cap.
The `resourceLimits` directive lets you set those limits:

```groovy title="Syntax example"
process {
    resourceLimits = [
        memory: 750.GB,
        cpus: 200,
        time: 30.d
    ]
}
```

Nextflow translates these into whatever the target executor expects.
If a process requests more than the limit, the request gets capped rather than rejected.

!!! warning

    This isn't something you can run in the training environment, since it requires HPC infrastructure to have an effect.

??? info "Institutional reference configurations"

    The nf-core project maintains a [collection of configuration files](https://nf-co.re/configs/) shared by institutions worldwide, covering a wide range of HPC and cloud executors.
    They're a useful starting point whether or not your own institution is among them.

### Takeaway

You know how to generate a profiling report to assess resource utilization, override resource allocations for a specific process, and cap allocations with `resourceLimits`.

### What's next?

Learn how to make a pipeline recover automatically when a task fails, whether or not your resource allocation guess was right.

---

## 2. Handle task failures with retries

Profiling tells you what a process needs most of the time, but real workloads vary: an allocation that's comfortable for most inputs can still be too tight for an unusually large one, and guesses can simply be wrong.
Rather than letting a single failed task bring down the whole run, Nextflow can retry a failed task automatically, optionally giving it more resources on each attempt.

### 2.1. Retry a failed task automatically

To see this in action, deliberately set `cowpy`'s memory allocation below what it actually needs: 8 MB.
The report in [1.1](#11-generate-a-resource-utilization-report) showed a peak of about 6.4 MB for `cowpy`, but the memory limit applies to everything running inside the task's container, not only the `cowpy` command, so 8 MB is not enough.

=== "After"

    ```groovy title="nextflow.config" linenums="9" hl_lines="5-7"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            memory = 8.MB
            errorStrategy = 'retry'
            maxRetries = 2
        }
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" linenums="9"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            memory = 2.GB
            cpus = 2
        }
    }
    ```

`errorStrategy` tells Nextflow what to do when a task fails: `'retry'` resubmits the task instead of stopping the whole pipeline.
`maxRetries` caps how many extra attempts it gets before Nextflow gives up.

```bash
nextflow run main.nf --input data/names.csv
```

??? failure "Command output (abridged)"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [trusting_northcutt] revision: 36a8bb9ecf

    executor >  local (10)
    [38/903b57] sayHello (Mateo)                  | 3 of 3 ✔
    [06/b993cf] translateGreeting (es-Mateo.txt)  | 3 of 3 ✔
    [30/c528c8] collectGreetings (batch)          | 1 of 1 ✔
    [e8/971924] cowpy (turkey)                    | 0 of 1, retries: 2 ✘
    [e8/3aeb22] NOTE: Process `cowpy (turkey)` terminated with an error exit status (137) -- Execution is retried (1)
    [80/5cf8ac] NOTE: Process `cowpy (turkey)` terminated with an error exit status (137) -- Execution is retried (2)
    ERROR ~ Error executing process > 'cowpy (turkey)'

    Caused by:
      Process `cowpy (turkey)` terminated with an error exit status (137)


    Command executed:

      cat batch-es-greetings.txt | cowpy -c "turkey" > cowpy-batch-es-greetings.txt

    Command exit status:
      137

    Command output:
      (empty)

    Command error:
      .command.sh: line 2:    18 Done                    cat batch-es-greetings.txt
              19 Killed                  | cowpy -c "turkey" > cowpy-batch-es-greetings.txt

    Work dir:
      /workspaces/training/config-exec/work/e8/971924ed91be7d984c5f6437c17ef7

    Container:
      community.wave.seqera.io/library/cowpy:1.1.5--3db457ae1977a273

    Tip: you can try to figure out what's wrong by changing to the process work dir and showing the script file named `.command.sh`

     -- Check '.nextflow.log' file for details
    ```

Exit code 137 is the standard signal for an out-of-memory kill: the container didn't have enough memory to run `cowpy`, so the `cowpy` command was killed (`Killed` in the command error).
Nextflow retried the task twice, three attempts in total, matching `maxRetries = 2`.
Since the memory allocation never changed between attempts, every attempt hit the same wall; once retries are exhausted, Nextflow reports the failure in full and stops the pipeline, exiting with a non-zero status.

Retrying on its own doesn't fix anything if the underlying cause doesn't change between attempts.

### 2.2. Increase resources on each retry

Inside a process directive, `task.attempt` holds the current attempt number, starting at 1.
You can use it in a closure to scale a resource allocation up with each retry.

=== "After"

    ```groovy title="nextflow.config" linenums="9" hl_lines="5 7"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            memory = { 8.MB * task.attempt }
            errorStrategy = 'retry'
            maxRetries = 3
        }
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" linenums="9"
    process {
        memory = 1.GB
        withName: 'cowpy' {
            conda = 'conda-forge::cowpy==1.1.5'
            memory = 8.MB
            errorStrategy = 'retry'
            maxRetries = 2
        }
    }
    ```

Run the workflow again:

```bash
nextflow run main.nf --input data/names.csv
```

??? success "Command output (abridged)"

    ```console
    N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [pedantic_panini] revision: 36a8bb9ecf

    executor >  local (9)
    [8f/6e89c0] sayHello (Raphael)                 | 3 of 3 ✔
    [15/29716a] translateGreeting (es-Celine.txt)  | 3 of 3 ✔
    [53/51b264] collectGreetings (batch)           | 1 of 1 ✔
    [c2/3ad2d5] cowpy (turkey)                     | 1 of 1, retries: 1 ✔
    [a6/a6290b] NOTE: Process `cowpy (turkey)` terminated with an error exit status (137) -- Execution is retried (1)

    Outputs:

      /workspaces/training/config-exec/results

      greetings:
        - batch/intermediates/Mateo.txt
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Celine.txt

      translated:
        - batch/intermediates/es-Mateo.txt
        - batch/intermediates/es-Raphael.txt
        - batch/intermediates/es-Celine.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

The first attempt still fails at 8 MB, but the retry runs with 16 MB (`8.MB * 2`) and succeeds, and the pipeline completes with all outputs published.

!!! warning

    The console output still includes a `NOTE:` line reporting the failed first attempt, even though the pipeline as a whole succeeded: Nextflow logs each retry individually, but a retried failure doesn't affect the overall outcome.
    Check for the `Outputs:` summary, or the command's exit status, to confirm whether the run actually succeeded.

See [Dynamic computing resources](https://nextflow.io/docs/latest/process.html#dynamic-task-resources) in the Nextflow documentation for more advanced retry patterns, including scaling based on which specific error occurred.

### Takeaway

You know how to make a pipeline automatically retry failed tasks, and how to scale resource allocations with each retry using `task.attempt`.

### What's next?

Head on to [Part 3](./03_profiles.md), where you'll learn how to bundle configuration like this into switchable profiles.

---

## Summary

In this part you learned to:

- Generate a resource profiling report and set per-process resource allocations
- Cap resource requests with `resourceLimits`
- Automatically retry a failed task with `errorStrategy` and `maxRetries`
- Scale a resource allocation up with each retry using `task.attempt`

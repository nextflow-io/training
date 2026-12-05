# Part 1: Run Nextflow

In this part, we introduce the core concepts of running Nextflow pipelines.
We run a complete multi-step pipeline on a single input first, then scale it up to multiple inputs processed in parallel.

This course focuses on running pipelines, so it does not cover the code behind them.
To learn how this pipeline is written, see [Hello Nextflow](../hello_nextflow/index.md).

---

## 1. Run the pipeline on a single input

The workflow `main.nf` reads names from the first column of a CSV file and runs them through four steps.

<figure class="drawio">
--8<-- "docs/en/docs/hello_nextflow/img/hello-pipeline-complete.drawio.svg"
</figure>

`sayHello` writes a greeting for each name to a file, `translateGreeting` translates the greeting into another language with a short Python script, `collectGreetings` merges all results into one file, and `cowpy` generates ASCII art from the merged output using a containerized tool.
Nextflow wires these steps together with channels: the output of one process becomes the input of the next, so the whole chain runs automatically as data becomes available, without you having to orchestrate each step by hand.

For this first run, the input file `data/single-name.csv` contains a single name, `Mateo`.

### 1.1. Launch the workflow

Run the following command in your terminal.

```bash
nextflow run main.nf --input data/single-name.csv
```

!!! tip

    The `cowpy` step runs in a Docker container.
    If you are running the course on your own machine without Docker, add `-profile conda` to every `nextflow run` command in this course to use Conda instead.
    [Part 2](./02_configure_pipeline.md#14-profiles) explains how profiles work.

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [friendly_wilson] revision: 36a8bb9ecf

    executor >  local (4)
    [45/7a0a17] sayHello (Mateo)                 | 1 of 1 ✔
    [0d/02b055] translateGreeting (es-Mateo.txt) | 1 of 1 ✔
    [63/c419da] collectGreetings (batch)         | 1 of 1 ✔
    [75/784393] cowpy (turkey)                   | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - batch/intermediates/Mateo.txt

      translated:
        - batch/intermediates/es-Mateo.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

The key lines in the output are the process status lines, one per step:

```console
[45/7a0a17] sayHello (Mateo)                 | 1 of 1 ✔
[0d/02b055] translateGreeting (es-Mateo.txt) | 1 of 1 ✔
[63/c419da] collectGreetings (batch)         | 1 of 1 ✔
[75/784393] cowpy (turkey)                   | 1 of 1 ✔
```

Each of the four processes ran successfully once.
The prefix in brackets, such as `[45/7a0a17]`, is a truncated path to the task's working directory; more on that in [1.3](#13-explore-the-work-directory).
The text in parentheses after each process name is a label the pipeline author chose to identify each task, such as the name or file it processed.
The `Outputs:` block that follows lists every file the pipeline published, grouped under labels defined by the pipeline author.

With a single input, `collectGreetings` has only one file to merge, so this step doesn't do much yet.
It becomes useful in [section 2](#2-run-the-pipeline-on-multiple-inputs), when the pipeline processes several names.

Parameters such as `--input` use two dashes, to distinguish them from Nextflow's own command-line options, which use one dash (for example `-resume`, used in section 2).

### 1.2. Find the outputs

This workflow is configured to publish its outputs to a `results` directory:

```console title="results/"
results
└── batch
    ├── batch-es-report.txt
    ├── cowpy-batch-es-greetings.txt
    └── intermediates
        ├── batch-es-greetings.txt
        ├── es-Mateo.txt
        └── Mateo.txt
```

The pipeline author chose to publish the final outputs at the top level and the intermediate files in a subdirectory.
The top-level directory is named after the `batch` parameter, which defaults to `batch`; you'll see it change in later exercises.
The `es` in the file names comes from the `language` parameter, which sets the language that `translateGreeting` translates into.

Open `cowpy-batch-es-greetings.txt` to see the ASCII art.

??? abstract "File contents"

    ```console title="results/batch/cowpy-batch-es-greetings.txt"
     ______________
    < Hola, Mateo! >
     --------------
      \                                  ,+*^^*+___+++_
       \                           ,*^^^^              )
        \                       _+*                     ^**+_
         \                    +^       _ _++*+_+++_,         )
                  _+^^*+_    (     ,+*^ ^          \+_        )
                 {       )  (    ,(    ,_+--+--,      ^)      ^\
                { (\@)    } f   ,(  ,+-^ __*_*_  ^^\_   ^\       )
               {:;-/    (_+*-+^^^^^+*+*<_ _++_)_    )    )      /
              ( /  (    (        ,___    ^*+_+* )   <    <      \
               U _/     )    *--<  ) ^\-----++__)   )    )       )
                (      )  _(^)^^))  )  )\^^^^^))^*+/    /       /
              (      /  (_))_^)) )  )  ))^^^^^))^^^)__/     +^^
             (     ,/    (^))^))  )  ) ))^^^^^^^))^^)       _)
              *+__+*       (_))^)  ) ) ))^^^^^^))^^^^^)____*^
              \             \_)^)_)) ))^^^^^^^^^^))^^^^)
               (_             ^\__^^^^^^^^^^^^))^^^^^^^)
                 ^\___            ^\__^^^^^^))^^^^^^^^)\\
                      ^^^^^\uuu/^^\uuu/^^^^\^\^\^\^\^\^\^\
                         ___) >____) >___   ^\_\_\_\_\_\_\)
                        ^^^//\\_^^//\\_^       ^(\_\_\_\)
                          ^^^ ^^ ^^^ ^
    ```

The `language` parameter defaults to `es` in `nextflow.config`, which is why the greeting is in Spanish, and the `character` parameter defaults to `turkey`, which is why the ASCII art shows a turkey.

!!! note

    The `cowpy` step runs inside a Docker container rather than relying on software installed locally.
    A container packages an application together with everything it needs to run, so you don't have to install and manage dependencies yourself, and the pipeline behaves the same way on any machine that can run the container.

### 1.3. Explore the `work/` directory

Behind the scenes, Nextflow creates a unique task directory for every process call inside a directory named `work/`.
The hash shown in the console output is the path to that directory.
For example, the `sayHello` task ran in `work/45/7a0a17...`:

```bash
ls -a work/45/7a0a17*
```

Inside you will find the output file along with several hidden log files:

- **`.command.sh`**: the exact command Nextflow ran
- **`.command.out`** / **`.command.err`**: stdout and stderr from the process
- **`.command.log`**: combined log output
- **`.exitcode`**: the process exit code

The `.command.sh` file is especially useful when debugging; it shows precisely what was executed:

```console title="work/45/7a0a17.../.command.sh"
#!/bin/bash -ue
echo 'Hello, Mateo!' > 'Mateo.txt'
```

Each of the four tasks has its own directory.
When one step uses the output of another, Nextflow places a symbolic link to the upstream file in the downstream task's directory.
For example, the `translateGreeting` task directory contains a link to the file produced by `sayHello`, next to its own output:

```console title="work/0d/02b055.../"
es-Mateo.txt
Mateo.txt -> /workspaces/training/nextflow-run/work/45/7a0a17.../Mateo.txt
```

You can follow the greeting through every step of the pipeline this way.

### Takeaway

You know how to run a Nextflow pipeline and find its outputs, and you know that each step is executed in its own task directory under `work/`.

### What's next?

Run the same pipeline on multiple inputs, and reuse the work that is already done.

---

## 2. Run the pipeline on multiple inputs

Real pipelines usually process many pieces of data, not just one.
The file `data/names.csv` contains three names, including `Mateo` from the first run.

### 2.1. Run the workflow with `-resume`

Run the pipeline on the new input file, and add `-resume` to the command line:

```bash
nextflow run main.nf --input data/names.csv -resume
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [modest_dalembert] revision: 36a8bb9ecf

    executor >  local (6)
    [4a/9c0671] sayHello (Celine)                 | 3 of 3, cached: 1 ✔
    [65/1c4897] translateGreeting (es-Celine.txt) | 3 of 3, cached: 1 ✔
    [d1/918d89] collectGreetings (batch)          | 1 of 1 ✔
    [0c/8a2186] cowpy (turkey)                    | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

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

`sayHello` and `translateGreeting` each ran once per input (3 of 3), but one of those tasks was `cached`.
That is `Mateo`: Nextflow recognized that it had already processed this exact input in the previous run, and reused the results instead of running the task again.
Only the two new names were processed.

`collectGreetings` and `cowpy` each ran once (1 of 1), and neither was cached, because their input changed: there are now three greetings to merge instead of one.
Nextflow reuses a task only when its inputs are identical to those of a previous run.

This fan-out-then-fan-in shape, several parallel tasks feeding into a smaller number of downstream tasks, is common in real pipelines.
Nextflow doesn't wait for an entire step to finish before starting the next one.
The `sayHello` tasks run in parallel as soon as your machine has the resources to do so, and as soon as one `sayHello` output is ready, the matching `translateGreeting` task can start.
`collectGreetings` and `cowpy` do have to wait, since each of them depends on every upstream result being available first.

The `-resume` capability is especially valuable in long pipelines.
If a run is interrupted by a system error, or you add new samples to an analysis, you can pick up where you left off without repeating the steps that already completed.

### 2.2. Find the outputs

The `results` directory now contains outputs for all three names:

```console title="results/"
results
└── batch
    ├── batch-es-report.txt
    ├── cowpy-batch-es-greetings.txt
    └── intermediates
        ├── batch-es-greetings.txt
        ├── Celine.txt
        ├── es-Celine.txt
        ├── es-Mateo.txt
        ├── es-Raphael.txt
        ├── Mateo.txt
        └── Raphael.txt
```

The final outputs from the first run were overwritten, since this run writes files with the same names.
The ASCII art now includes all three greetings, merged by `collectGreetings`:

??? abstract "File contents"

    ```console title="results/batch/cowpy-batch-es-greetings.txt"
     ________________
    / Hola, Mateo!   \
    | Hola, Raphael! |
    \ Hola, Celine!  /
     ----------------
      \                                  ,+*^^*+___+++_
       \                           ,*^^^^              )
        \                       _+*                     ^**+_
         \                    +^       _ _++*+_+++_,         )
                  _+^^*+_    (     ,+*^ ^          \+_        )
                 {       )  (    ,(    ,_+--+--,      ^)      ^\
                { (\@)    } f   ,(  ,+-^ __*_*_  ^^\_   ^\       )
               {:;-/    (_+*-+^^^^^+*+*<_ _++_)_    )    )      /
              ( /  (    (        ,___    ^*+_+* )   <    <      \
               U _/     )    *--<  ) ^\-----++__)   )    )       )
                (      )  _(^)^^))  )  )\^^^^^))^*+/    /       /
              (      /  (_))_^)) )  )  ))^^^^^))^^^)__/     +^^
             (     ,/    (^))^))  )  ) ))^^^^^^^))^^)       _)
              *+__+*       (_))^)  ) ) ))^^^^^^))^^^^^)____*^
              \             \_)^)_)) ))^^^^^^^^^^))^^^^)
               (_             ^\__^^^^^^^^^^^^))^^^^^^^)
                 ^\___            ^\__^^^^^^))^^^^^^^^)\\
                      ^^^^^\uuu/^^\uuu/^^^^\^\^\^\^\^\^\^\
                         ___) >____) >___   ^\_\_\_\_\_\_\)
                        ^^^//\\_^^//\\_^       ^(\_\_\_\)
                          ^^^ ^^ ^^^ ^
    ```

The `batch-es-report.txt` file confirms the count: `Number of greetings processed: 3`.

### 2.3. Explore the task directories

Just like the tasks you explored in [1.3](#13-explore-the-work-directory), each task in this run gets its own directory under `work/`, completely isolated from the others.
Each `sayHello` task directory contains only the output for its own name, and its `.command.sh` only ever contains the command for that one name.

This isolation is what makes parallel execution safe: tasks running at the same time never share a working directory, so nothing one task writes can collide with or overwrite what another task writes, even if they happen to produce files with the same name.
It's also what lets `-resume` cache and reuse individual tasks independently: each task's inputs, outputs, and logs live entirely inside its own directory.

`collectGreetings` shows how this works across steps and across runs.
It depends on the outputs of all three `translateGreeting` tasks, which live in three different task directories, so Nextflow places links to those files in `collectGreetings`'s own directory:

```console title="work/d1/918d89.../"
batch-es-greetings.txt
batch-es-report.txt
es-Celine.txt  -> /workspaces/training/nextflow-run/work/65/1c4897.../es-Celine.txt
es-Mateo.txt   -> /workspaces/training/nextflow-run/work/0d/02b055.../es-Mateo.txt
es-Raphael.txt -> /workspaces/training/nextflow-run/work/c2/0bc247.../es-Raphael.txt
```

The link for `es-Mateo.txt` points to `work/0d/02b055...`: the `translateGreeting` task directory from the first run, which this run reused.

### 2.4. Run the workflow again with `-ansi-log false`

By default, Nextflow condenses the output to a single summary line per process.
To see each process call listed individually, run the same command again with `-ansi-log false`:

```bash
nextflow run main.nf --input data/names.csv -resume -ansi-log false
```

??? success "Command output"

    ```console
    N E X T F L O W  ~  version 26.10.7
    Launching `main.nf` [grave_watson] - revision: 36a8bb9ecf
    [4a/9c0671] Cached process > sayHello (Celine)
    [45/7a0a17] Cached process > sayHello (Mateo)
    [e9/f42631] Cached process > sayHello (Raphael)
    [c2/0bc247] Cached process > translateGreeting (es-Raphael.txt)
    [0d/02b055] Cached process > translateGreeting (es-Mateo.txt)
    [65/1c4897] Cached process > translateGreeting (es-Celine.txt)
    [d1/918d89] Cached process > collectGreetings (batch)
    [0c/8a2186] Cached process > cowpy (turkey)

    Outputs:

      /workspaces/training/nextflow-run/results

      greetings:
        - batch/intermediates/Celine.txt
        - batch/intermediates/Raphael.txt
        - batch/intermediates/Mateo.txt

      translated:
        - batch/intermediates/es-Raphael.txt
        - batch/intermediates/es-Mateo.txt
        - batch/intermediates/es-Celine.txt

      collected: batch/intermediates/batch-es-greetings.txt

      batch_report: batch/batch-es-report.txt

      cowpy_art: batch/cowpy-batch-es-greetings.txt
    ```

This shows all 8 process calls and the task directory for each one.
Since nothing changed since the previous run, every task was cached.
The `sayHello (Mateo)` task at `[45/7a0a17]` is the one from the very first run.

### 2.5. Generate an execution timeline

To see how the tasks were scheduled, add `-with-timeline` to the command.
Leave out `-resume` this time, so that every task runs instead of being retrieved from the cache:

```bash
nextflow run main.nf --input data/names.csv -with-timeline
```

??? success "Command output"

    ```console hl_lines="6 7 8 9"
     N E X T F L O W   ~  version 26.10.7

    Launching `main.nf` [ecstatic_goldstine] revision: 36a8bb9ecf

    executor >  local (8)
    [4a/b6a457] sayHello (Mateo)                 | 3 of 3 ✔
    [28/44c2c6] translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [c3/9e63f4] collectGreetings (batch)         | 1 of 1 ✔
    [c9/a60001] cowpy (turkey)                   | 1 of 1 ✔

    Outputs:

      /workspaces/training/nextflow-run/results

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

All 8 tasks ran, with no `cached` count.

Nextflow writes the timeline to a file named `timeline-<timestamp>.html` in the working directory.
Open it in a browser to see a bar for every task, positioned and sized by when it ran and how long it took:

![Execution timeline](img/execution_timeline.png)

The timeline makes the fan-out-then-fan-in shape described in [2.1](#21-run-the-workflow-with-resume) visible at a glance: the three `sayHello` tasks run in parallel, then the three `translateGreeting` tasks, then `collectGreetings` and `cowpy` run one after the other since each depends on everything before it.
Nextflow parallelized these tasks automatically; nothing in the command asked it to.

### Takeaway

You know how to run a pipeline on multiple inputs processed in parallel, how to use `-resume` to avoid repeating completed work, and how Nextflow keeps each task isolated in its own directory.
You also know how to see how tasks were scheduled with `-with-timeline`.

### What's next?

Head on to [Part 2](./02_configure_pipeline.md), where you'll learn how to configure pipeline behavior using `nextflow.config`.

---

## Summary

In this part you learned to:

- Run a Nextflow pipeline and find its outputs
- Explore the `work/` directory, its log files, and how steps pass files to each other
- Run the pipeline on multiple inputs processed in parallel
- Use `-resume` to skip completed work when adding new inputs
- Display each task individually with `-ansi-log false`
- Visualize how tasks ran in parallel with `-with-timeline`

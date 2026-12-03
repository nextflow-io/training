# Part 3: Manage workflow executions

As you run and re-run pipelines, you accumulate execution history and old `work/` directories.
In [Part 1](./01_run_nextflow.md#21-run-the-workflow-with-resume) you already used `-resume` to skip work that was already done.
Here you'll learn how to inspect the history of past runs with [`nextflow log`](https://nextflow.io/docs/latest/reference/cli.html#log) and delete old work directories you no longer need with [`nextflow clean`](https://nextflow.io/docs/latest/reference/cli.html#clean).

This part is optional.
If time is short, skip ahead to [Part 4](./04_remote_repositories.md), which does not depend on it.

---

## 1. Inspect the log of past executions

Whether you're developing a pipeline or running it in production, at some point you'll need to look up information about past runs.

### 1.1. The history file

Every time you launch a Nextflow workflow, a line gets written to a log file called `history`, under a hidden directory called `.nextflow` in the current working directory.

??? abstract "File contents"

    ```txt title=".nextflow/history" linenums="1"
    2026-12-03 13:40:17	2.7s	chaotic_fermi	OK	36a8bb9ecf398a8748176de579a2c063	cea2d2f2-7f9d-4350-836b-ba67c0d40916	nextflow run main.nf --input data/names.csv --character turkey
    2026-12-03 13:40:21	2.4s	magical_gutenberg	OK	36a8bb9ecf398a8748176de579a2c063	4ee663e1-7729-472f-9e19-3a073b719c93	nextflow run main.nf --input data/names.csv --character tux
    2026-12-03 13:40:25	2.2s	goofy_spence	OK	36a8bb9ecf398a8748176de579a2c063	6e283e9e-7c0c-46b3-86de-a737baf55c39	nextflow run main.nf --input data/names.csv --character stegosaurus
    2026-12-03 13:40:29	1.1s	intergalactic_yalow	OK	36a8bb9ecf398a8748176de579a2c063	6e283e9e-7c0c-46b3-86de-a737baf55c39	nextflow run main.nf --input data/names.csv --character stegosaurus -resume
    ```

Each line gives you the timestamp, duration, run name, status, revision ID, session ID, and full command line for a run launched from this directory.

Look at the last two lines: they're two separate invocations (one plain, one with `-resume`) of the exact same command, and they share the same session ID.
The session ID only changes when you launch a genuinely new run; using `-resume` keeps it, which is how Nextflow knows which cache to reuse.

### 1.2. Use `nextflow log` for a friendlier view

Reading the raw history file works, but `nextflow log` formats the same information with a header:

```bash
nextflow log
```

??? success "Command output"

    ```console linenums="1"
    TIMESTAMP          	DURATION	RUN NAME           	STATUS	REVISION ID	SESSION ID                          	COMMAND
    2026-12-03 13:40:17	2.7s    	chaotic_fermi      	OK    	36a8bb9ecf 	cea2d2f2-7f9d-4350-836b-ba67c0d40916	nextflow run main.nf --input data/names.csv --character turkey
    2026-12-03 13:40:21	2.4s    	magical_gutenberg  	OK    	36a8bb9ecf 	4ee663e1-7729-472f-9e19-3a073b719c93	nextflow run main.nf --input data/names.csv --character tux
    2026-12-03 13:40:25	2.2s    	goofy_spence       	OK    	36a8bb9ecf 	6e283e9e-7c0c-46b3-86de-a737baf55c39	nextflow run main.nf --input data/names.csv --character stegosaurus
    2026-12-03 13:40:29	1.1s    	intergalactic_yalow	OK    	36a8bb9ecf 	6e283e9e-7c0c-46b3-86de-a737baf55c39	nextflow run main.nf --input data/names.csv --character stegosaurus -resume
    ```

Nextflow groups the caching information it uses for `-resume` under `.nextflow/cache`, keyed by session ID.
That's why looking up the right run name or session ID here is the first step whenever you need to investigate or clean up a past execution.

### Takeaway

You know where Nextflow records the history of past runs, and how to inspect it with `nextflow log`.

### What's next?

Learn how to remove old work directories you no longer need.

---

## 2. Delete older work directories

Every run leaves its task directories behind under `work/`, even after you've copied the outputs you care about to `results/`.
Run enough pipelines during development and those subdirectories add up, so Nextflow provides `nextflow clean` to remove the ones you no longer need.

### 2.1. Determine deletion criteria

`nextflow clean` supports several ways to select what to remove; see the [reference documentation](https://www.nextflow.io/docs/latest/reference/cli.html#clean) for the full list.
Here you'll delete everything from runs before a given run, using its run name.

Look up the most recent run you want to keep using `nextflow log`; in the [example from 1.2](#12-use-nextflow-log-for-a-friendlier-view) that's `goofy_spence`, the last plain run before the `-resume` one.
The run name is the machine-generated two-part string shown in the `Launching (...)` console line, or in the `RUN NAME` column of `nextflow log`.

### 2.2. Do a dry run

Add `-n` first to check what a given command would delete without actually deleting anything:

```bash
nextflow clean -before goofy_spence -n
```

??? success "Command output"

    ```console
    Would remove /workspaces/training/nextflow-run/work/bf/ef4738763c8493c76cc82efdb4716a
    Would remove /workspaces/training/nextflow-run/work/f0/71dd86e48de65d33162505152101d9
    Would remove /workspaces/training/nextflow-run/work/6c/2c55050e59d16e7575e3d92567841e
    Would remove /workspaces/training/nextflow-run/work/c6/136dcdb624e05b4bbfef184f49c0fc
    Would remove /workspaces/training/nextflow-run/work/2b/dbecddf322dc93b8426a1a26578e8b
    Would remove /workspaces/training/nextflow-run/work/cf/a1bd86691594c603946481b489e78d
    Would remove /workspaces/training/nextflow-run/work/9c/3882836f6dd1a95f31c6267d57f5a1
    Would remove /workspaces/training/nextflow-run/work/4a/942e681c4edfde64e3710b054d6aa0
    Would remove /workspaces/training/nextflow-run/work/04/86f0f7f9a8f2dd9dd8803694649a32
    Would remove /workspaces/training/nextflow-run/work/bf/596d485568f69866beabff15a78f30
    Would remove /workspaces/training/nextflow-run/work/34/913fb4d4d230c1470aa9b493ecba16
    Would remove /workspaces/training/nextflow-run/work/65/2b6ad5cdcc72da72d6208b7e4f6e76
    Would remove /workspaces/training/nextflow-run/work/94/75b53c3141b5d689170a3ea7e9e5bd
    Would remove /workspaces/training/nextflow-run/work/fb/5c183807a74dfe1e0936960093cbee
    Would remove /workspaces/training/nextflow-run/work/6e/239a1bc98864fe90a62fccb0c27803
    Would remove /workspaces/training/nextflow-run/work/9b/38129a2b8e8fb5c34c64a7d2286bd5
    ```

That's 16 task directories: the 8 tasks from the `turkey` run plus the 8 from the `tux` run, exactly as many as you'd expect for two full runs of this four-process pipeline.
The `goofy_spence` run itself, and the cached tasks the `-resume` run reused from it, are left alone.

Your output will list different directory names, and how many lines you get depends on how many runs you've done; if you don't see any lines, either the run name doesn't match one in your log, or there's nothing to delete before it.

### 2.3. Proceed with deletion

Once the dry run looks right, re-run the same command with `-f` instead of `-n`:

```bash
nextflow clean -before goofy_spence -f
```

??? success "Command output"

    ```console
    Removed /workspaces/training/nextflow-run/work/bf/ef4738763c8493c76cc82efdb4716a
    Removed /workspaces/training/nextflow-run/work/f0/71dd86e48de65d33162505152101d9
    Removed /workspaces/training/nextflow-run/work/6c/2c55050e59d16e7575e3d92567841e
    Removed /workspaces/training/nextflow-run/work/c6/136dcdb624e05b4bbfef184f49c0fc
    Removed /workspaces/training/nextflow-run/work/2b/dbecddf322dc93b8426a1a26578e8b
    Removed /workspaces/training/nextflow-run/work/cf/a1bd86691594c603946481b489e78d
    Removed /workspaces/training/nextflow-run/work/9c/3882836f6dd1a95f31c6267d57f5a1
    Removed /workspaces/training/nextflow-run/work/4a/942e681c4edfde64e3710b054d6aa0
    Removed /workspaces/training/nextflow-run/work/04/86f0f7f9a8f2dd9dd8803694649a32
    Removed /workspaces/training/nextflow-run/work/bf/596d485568f69866beabff15a78f30
    Removed /workspaces/training/nextflow-run/work/34/913fb4d4d230c1470aa9b493ecba16
    Removed /workspaces/training/nextflow-run/work/65/2b6ad5cdcc72da72d6208b7e4f6e76
    Removed /workspaces/training/nextflow-run/work/94/75b53c3141b5d689170a3ea7e9e5bd
    Removed /workspaces/training/nextflow-run/work/fb/5c183807a74dfe1e0936960093cbee
    Removed /workspaces/training/nextflow-run/work/6e/239a1bc98864fe90a62fccb0c27803
    Removed /workspaces/training/nextflow-run/work/9b/38129a2b8e8fb5c34c64a7d2286bd5
    ```

`nextflow clean` empties the task directories but leaves the two-character parent directories (like `bf/`) in place.

!!! warning

    Deleting work directories from past runs removes them from Nextflow's cache and deletes any outputs stored only there.
    That breaks Nextflow's ability to resume execution without re-running the corresponding processes, so only clean up runs you're confident you won't need to resume from.
    This is also why it's worth publishing anything you care about to `results/` with `mode 'copy'` rather than relying on the `work/` directory or a `symlink` publish mode.

    `nextflow clean -f` also removes the cleaned runs from the execution history, without telling you: afterwards they no longer appear in `nextflow log`.
    Note down any run names or session IDs you still need before you clean.

### Takeaway

You know how to remove old work directories with `nextflow clean`, and why doing so trades away the ability to resume from those runs.

### What's next?

Learn how to run pipelines directly from remote repositories such as GitHub in [Part 4](./04_remote_repositories.md).

---

## Summary

In this part you learned to:

- Inspect the history of past runs with `nextflow log`
- Remove old work directories with `nextflow clean`, and understand the resume trade-off that comes with it

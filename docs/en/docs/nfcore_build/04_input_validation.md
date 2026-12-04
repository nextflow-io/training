# Part 4: Input validation

In this fourth part of the Build with nf-core training course, we show you how to use the nf-schema plugin to validate pipeline inputs and parameters.

??? info "How to begin from this section"

    This section assumes you have completed [Part 3: Make an nf-core module](./03_make_module.md) and have updated the `COWPY` process module to nf-core standards in your pipeline.

    If you did not complete Part 3 or want to start fresh for this part, you can use the `core-hello-part3` solution as your starting point.
    Run these commands from inside the `nfcore-build/` directory:

    ```bash
    cp -r solutions/core-hello-part3 core-hello
    cd core-hello
    ```

    This gives you a pipeline with the `COWPY` module already upgraded to follow nf-core standards.
    You can test that it runs successfully by running the following command:

    ```bash
    nextflow run . --outdir core-hello-results -profile test,docker
    ```

---

## 0. Warmup: A bit of background

### 0.1. Why validation matters

Imagine running your pipeline for two hours, only to have it crash because a user provided a file with the wrong extension. Or spending hours debugging cryptic errors, only to discover that a parameter was misspelled. Without input validation, these scenarios are common.

Consider this example:

```console title="Without validation"
$ nextflow run my-pipeline --input data.txt --output results

...2 hours later...

ERROR ~ No such file: 'data.fq.gz'
  Expected FASTQ format but received TXT
```

The pipeline accepted invalid inputs and ran for hours before failing. With proper validation:

```console title="With validation"
$ nextflow run my-pipeline --input data.txt --output results

ERROR ~ Validation of pipeline parameters failed!

 * --input (data.txt): File extension '.txt' does not match required pattern '.fq.gz' or '.fastq.gz'
 * --output: required parameter is missing (expected: --outdir)

Pipeline failed before execution - please fix the errors above
```

The pipeline fails immediately with clear, actionable error messages. This saves time, compute resources, and frustration.

### 0.2. The nf-schema plugin

The [nf-schema plugin](https://nextflow-io.github.io/nf-schema/latest/) is a Nextflow plugin that provides comprehensive validation capabilities for Nextflow pipelines.
While nf-schema works with any Nextflow workflow, it's the standard validation solution for all nf-core pipelines.

nf-schema provides several key functions:

- **Parameter validation**: Validates pipeline parameters against `nextflow_schema.json`
- **Sample sheet validation**: Validates input files against `assets/schema_input.json`
- **Channel conversion**: Converts validated sample sheets to Nextflow channels
- **Help text generation**: Automatically generates `--help` output from schema definitions
- **Parameter summary**: Displays which parameters differ from defaults

nf-schema is the successor to the deprecated nf-validation plugin and uses standard [JSON Schema Draft 2020-12](https://json-schema.org/) for validation.

??? info "What are Nextflow plugins?"

    Plugins are extensions that add new functionality to the Nextflow language itself. They're installed via a `plugins{}` block in `nextflow.config` and can provide:

    - New functions and classes that can be imported (like `samplesheetToList`)
    - New DSL features and operators
    - Integration with external services

    The nf-schema plugin is specified in `nextflow.config`:

    ```groovy
    plugins {
        id 'nf-schema@2.7.2'
    }
    ```

    Once installed, you can import functions from plugins using `include { functionName } from 'plugin/plugin-name'` syntax.

### 0.3. Two schema files for two types of validation

An nf-core pipeline will utilize two separate schema files, which correspond to two types of validation:

| Schema File                | Purpose               | Validates                                            |
| -------------------------- | --------------------- | ---------------------------------------------------- |
| `nextflow_schema.json`     | Parameter validation  | Command-line flags: `--input`, `--outdir`, `--batch` |
| `assets/schema_input.json` | Input data validation | Contents of sample sheets and input files            |

Both schemas use the JSON Schema format, a widely-adopted standard for describing and validating data structures.

**Parameter validation** validates command-line parameters (flags like `--outdir`, `--batch`, `--input`):

- Checks parameter types, ranges, and formats
- Ensures required parameters are provided
- Validates file paths exist
- Defined in `nextflow_schema.json`

**Input data validation** validates the structure of sample sheets and manifest files (CSV/TSV files that describe your data):

- Checks column structure and data types
- Validates that file paths referenced in the sample sheet exist
- Ensures required fields are present
- Defined in `assets/schema_input.json`

!!! warning "What input data validation does NOT do"

    Input data validation checks the structure of *manifest files* (sample sheets, CSV files), NOT the contents of your actual data files (FASTQ, BAM, VCF, etc.).

    For large-scale data, validating file contents (like checking BAM integrity) should happen in pipeline processes running on worker nodes, not during the validation stage on the orchestrating machine.

### 0.4. When should validation occur?

```mermaid
graph LR
    A[User runs pipeline] --> B[Parameter validation]
    B -->|✓ Valid| C[Input data validation]
    B -->|✗ Invalid| D[Error: Fix parameters]
    C -->|✓ Valid| E[Pipeline executes]
    C -->|✗ Invalid| F[Error: Fix input data]
```

Validation should happen **before** any pipeline processes run, to provide fast feedback and prevent wasted compute time.

Now let's apply these principles in practice, starting with parameter validation.

---

## 1. Parameter validation (nextflow_schema.json)

Let's start by adding parameter validation to our pipeline. This validates command-line flags like `--input`, `--outdir`, and `--batch`.

### 1.1. Enable validation and skip input file validation

The nf-core pipeline template comes with nf-schema already installed and configured:

- The nf-schema plugin is installed via the `plugins{}` block in `nextflow.config`
- Parameter validation is controlled by `params.validate_params`
- The validation is performed by the `UTILS_NFSCHEMA_PLUGIN` subworkflow during pipeline initialization

In Part 1 we set `validate_params = false` so the pipeline could run before we had configured any schemas.
Now that we're ready to add validation, the first step is to turn it on.

Open `nextflow.config` and find the `validate_params` parameter (around line 42), and set it to `true`:

=== "After"

    ```groovy title="nextflow.config" hl_lines="1" linenums="42"
    validate_params            = true
    ```

=== "Before"

    ```groovy title="nextflow.config" hl_lines="1" linenums="42"
    validate_params            = false
    ```

The validation behavior itself is controlled through the `validation{}` scope in `nextflow.config`.

Since we'll be working on parameter validation first (this section) and won't configure the input data schema until section 2, we also need to temporarily tell nf-schema to skip validating the `input` parameter's file contents.

Find the `validation` block (around line 256) and add `ignoreParams` to skip input file validation:

=== "After"

    ```groovy title="nextflow.config" hl_lines="3" linenums="256"
    validation {
        defaultIgnoreParams = ["genomes"]
        ignoreParams = ['input']
        monochromeLogs = params.monochrome_logs
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" linenums="256"
    validation {
        defaultIgnoreParams = ["genomes"]
        monochromeLogs = params.monochrome_logs
    }
    ```

This configuration tells nf-schema to:

- **`defaultIgnoreParams`**: Skip validation of complex parameters like `genomes` (set by template developers)
- **`ignoreParams`**: Skip validation of the `input` parameter's file contents (temporary; we'll re-enable this in section 2)
- **`monochromeLogs`**: Disable colored output in validation messages when set to `true` (controlled by `params.monochrome_logs`)

!!! info "Why ignore the input parameter?"

    The `input` parameter in `nextflow_schema.json` has `"schema": "assets/schema_input.json"` which tells nf-schema to validate the *contents* of the input CSV file against that schema.
    Since we haven't configured that schema yet, we temporarily ignore this validation.
    We'll remove this setting in section 2 after configuring the input data schema.

### 1.2. Examine the parameter schema

Let's look at a section of the `nextflow_schema.json` file that came with our pipeline template:

```bash
grep -A 25 '"input_output_options"' nextflow_schema.json
```

The parameter schema is organized into groups. Here's the `input_output_options` group:

```json title="core-hello/nextflow_schema.json (excerpt)" linenums="8"
        "input_output_options": {
            "title": "Input/output options",
            "type": "object",
            "fa_icon": "fas fa-terminal",
            "description": "Define where the pipeline should find input data and save output data.",
            "required": ["input", "outdir"],
            "properties": {
                "input": {
                    "type": "string",
                    "format": "file-path",
                    "exists": true,
                    "schema": "assets/schema_input.json",
                    "mimetype": "text/csv",
                    "pattern": "^\\S+\\.csv$",
                    "description": "Path to comma-separated file containing information about the samples in the experiment.",
                    "help_text": "You will need to create a design file with information about the samples in your experiment before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row.",
                    "fa_icon": "fas fa-file-csv"
                },
                "outdir": {
                    "type": "string",
                    "format": "directory-path",
                    "description": "The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.",
                    "fa_icon": "fas fa-folder-open"
                }
            }
        },
```

Each input described here has the following key properties that can be validated:

- **`type`**: Data type (string, integer, boolean, number)
- **`format`**: Special formats like `file-path` or `directory-path`
- **`exists`**: For file paths, check if the file exists
- **`pattern`**: Regular expression the value must match
- **`required`**: Array of parameter names that must be provided
- **`mimetype`**: Expected file mimetype for validation

If you've got a sharp eye, you might notice that the pipeline parameters we've been using (`batch`, `language` and `character`) aren't defined yet in the schema.
We're going to add them in the next section.

??? info "Where do schema parameters come from?"

    The schema validation uses `nextflow.config` as the base for parameter definitions.
    Parameters declared elsewhere in your workflow scripts (like in `main.nf` or module files) are **not** automatically picked up by the schema validator.

    This means you should always declare your pipeline parameters in `nextflow.config`, and then define their validation rules in `nextflow_schema.json`.

### 1.3. Add the pipeline parameters to the schema

Following the advice above, we declared `batch`, `language` and `character` in the `params` block of `nextflow.config` in Part 1, with their default values:

```groovy title="nextflow.config" linenums="16"
    // Pipeline options
    language                   = 'es'
    batch                      = 'batch'
    character                  = 'turkey'
```

So all that's left is to add them to the schema.

The `nf-core pipelines schema build` command adds the missing parameters for you, with their type and default value:

```bash
nf-core pipelines schema build
```

The tool compares the parameters in `nextflow.config` with the schema and finds the first of the three new parameters, `language`:

```console
                                          ,--./,-.
          ___     __   __   __   ___     /,-._.--~\
    |\ | |__  __ /  ` /  \ |__) |__         }  {
    | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                          `._,._,'

    nf-core/tools version 4.1.0 - https://nf-co.re

INFO     [✓] Default parameters match schema validation
INFO     [✓] Pipeline schema looks valid (found 17 params)
✨ Found 'params.language' in the pipeline config, but not in the schema. Add to pipeline schema? [y/n]:
```

Type `y` and press Enter to add `language` to the schema.
The tool then asks the same question about `batch` and `character`:

```console
✨ Found 'params.batch' in the pipeline config, but not in the schema. Add to pipeline schema? [y/n]:
✨ Found 'params.character' in the pipeline config, but not in the schema. Add to pipeline schema? [y/n]:
```

Answer `y` to both.
The tool adds the three parameters to `nextflow_schema.json` with the type `string` and their default values from `nextflow.config`, but without descriptions, and outside any parameter group.
It then offers to open a web interface for the remaining changes:

```console
INFO     Writing schema with 20 params: 'nextflow_schema.json'
🚀  Launch web builder for customisation and editing? [y/n]:
```

Type `n` and press Enter.
We'll make the remaining changes directly in the JSON file, so you can see how the schema is structured.
If you answer `y` instead, the tool opens a graphical schema builder on the nf-core website, where you can make the same changes and save them back to the file.

#### 1.3.1. Add the parameters to the "Input/output options" group

Open `core-hello/nextflow_schema.json`.
Add the three parameters to the `properties` of the `input_output_options` group, below `input`, each with a description and an icon:

=== "After"

    ```json title="core-hello/nextflow_schema.json" linenums="8" hl_lines="19-36"
            "input_output_options": {
              "title": "Input/output options",
              "type": "object",
              "fa_icon": "fas fa-terminal",
              "description": "Define where the pipeline should find input data and save output data.",
              "required": ["input", "outdir"],
              "properties": {
                "input": {
                  "type": "string",
                  "format": "file-path",
                  "exists": true,
                  "schema": "assets/schema_input.json",
                  "mimetype": "text/csv",
                  "pattern": "^\\S+\\.csv$",
                  "description": "Path to comma-separated file containing information about the samples in the experiment.",
                  "help_text": "You will need to create a design file with information about the samples in your experiment before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row.",
                  "fa_icon": "fas fa-file-csv"
                },
                "batch": {
                  "type": "string",
                  "default": "batch",
                  "description": "Name for this batch of greetings",
                  "fa_icon": "fas fa-layer-group"
                },
                "language": {
                  "type": "string",
                  "default": "es",
                  "description": "Code of the language to translate the greetings into",
                  "fa_icon": "fas fa-language"
                },
                "character": {
                  "type": "string",
                  "default": "turkey",
                  "description": "Character that cowpy uses to say the greetings",
                  "fa_icon": "fas fa-comment"
                },
                "outdir": {
                  "type": "string",
                  "format": "directory-path",
                  "description": "The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.",
                  "fa_icon": "fas fa-folder-open"
                }
              }
            },
    ```

=== "Before"

    ```json title="core-hello/nextflow_schema.json" linenums="8"
            "input_output_options": {
              "title": "Input/output options",
              "type": "object",
              "fa_icon": "fas fa-terminal",
              "description": "Define where the pipeline should find input data and save output data.",
              "required": ["input", "outdir"],
              "properties": {
                "input": {
                  "type": "string",
                  "format": "file-path",
                  "exists": true,
                  "schema": "assets/schema_input.json",
                  "mimetype": "text/csv",
                  "pattern": "^\\S+\\.csv$",
                  "description": "Path to comma-separated file containing information about the samples in the experiment.",
                  "help_text": "You will need to create a design file with information about the samples in your experiment before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 3 columns, and a header row.",
                  "fa_icon": "fas fa-file-csv"
                },
                "outdir": {
                  "type": "string",
                  "format": "directory-path",
                  "description": "The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure.",
                  "fa_icon": "fas fa-folder-open"
                }
              }
            },
    ```

Don't add them to the group's `required` list: they have default values, so users don't have to provide them.

#### 1.3.2. Remove the ungrouped copies

The tool added the three parameters in a `properties` block at the end of the file, outside any group.
Delete that block, along with the comma after the closing bracket of `allOf`, which is now the last entry in the file:

=== "After"

    ```json title="core-hello/nextflow_schema.json" linenums="170" hl_lines="11"
          "allOf": [
            {
              "$ref": "#/$defs/input_output_options"
            },
            {
              "$ref": "#/$defs/institutional_config_options"
            },
            {
              "$ref": "#/$defs/generic_options"
            }
          ]
        }
    ```

=== "Before"

    ```json title="core-hello/nextflow_schema.json" linenums="170" hl_lines="11-26"
          "allOf": [
            {
              "$ref": "#/$defs/input_output_options"
            },
            {
              "$ref": "#/$defs/institutional_config_options"
            },
            {
              "$ref": "#/$defs/generic_options"
            }
          ],
          "properties": {
            "language": {
              "type": "string",
              "default": "es"
            },
            "batch": {
              "type": "string",
              "default": "batch"
            },
            "character": {
              "type": "string",
              "default": "turkey"
            }
          }
        }
    ```

### 1.4. Verify the changes

Check that the schema is still valid and that its defaults match `nextflow.config`:

```bash
nf-core pipelines schema lint
```

```console
                                          ,--./,-.
          ___     __   __   __   ___     /,-._.--~\
    |\ | |__  __ /  ` /  \ |__) |__         }  {
    | \| |       \__, \__/ |  \ |___     \`-._,-`-,
                                          `._,._,'

    nf-core/tools version 4.1.0 - https://nf-co.re

INFO     [✓] Default parameters match schema validation
INFO     [✓] Pipeline schema looks valid (found 20 params)
```

The schema now holds 20 parameters, and `batch`, `language` and `character` sit in the "Input/output options" group, each with its default value and a description.

### 1.5. Test parameter validation

Now let's test that parameter validation works correctly.

First, try running without the required `input` parameter:

```bash
nextflow run . --outdir core-hello-results -profile docker
```

??? failure "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [friendly_bose] revision: d6bbba9521

    ...

    ERROR ~ Validation of pipeline parameters failed!

     -- Check '.nextflow.log' file for details
    The following invalid input values have been detected:

    * Missing required parameter(s): input

     -- Check script 'subworkflows/nf-core/utils_nfschema_plugin/main.nf' at line: 72 or see '.nextflow.log' file for more details
    ```

The validation catches the missing required parameter before the pipeline runs.

Validation also checks the values that you provide.
The template's `publish_dir_mode` parameter only accepts a fixed set of values, which are listed in the schema.
Try running with a misspelled value:

```bash
nextflow run . --outdir core-hello-results -profile test,docker --publish_dir_mode copyy
```

??? failure "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [fabulous_ramachandran] revision: d6bbba9521

    ...

    ERROR ~ Validation of pipeline parameters failed!

     -- Check '.nextflow.log' file for details
    The following invalid input values have been detected:

    * --publish_dir_mode (copyy): Expected any of [[symlink, rellink, link, copy, copyNoFollow, move]]

     -- Check script 'subworkflows/nf-core/utils_nfschema_plugin/main.nf' at line: 72 or see '.nextflow.log' file for more details
    ```

The error names the parameter, the value provided, and the values that are allowed.

Now try with a valid set of parameters:

```bash
nextflow run . --input assets/names.csv --outdir core-hello-results --batch my-batch -profile test,docker
```

The `test` profile caps the resources that each task requests so that the run fits on a small machine.
Values given on the command line take precedence over the values set in the profile.

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [silly_curie] revision: d6bbba9521

    ...

    executor >  local (8)
    [ef/5fa357] CORE_HELLO:HELLO:sayHello (Raphael)               | 3 of 3 ✔
    [f3/378e0c] CORE_HELLO:HELLO:translateGreeting (es-Mateo.txt) | 3 of 3 ✔
    [eb/7f5fdc] CORE_HELLO:HELLO:FIND_CONCATENATE (my-batch-es)   | 1 of 1 ✔
    [7e/f0d4a9] CORE_HELLO:HELLO:COWPY (my-batch-es)              | 1 of 1 ✔
    -[core/hello] Pipeline completed successfully-
    ```

The pipeline runs successfully, and the `batch`, `language` and `character` parameters are now validated.

### Takeaway

You've learned how to use `nf-core pipelines schema build` to add parameters to `nextflow_schema.json`, how to group and describe them in the schema, and how to check the result with `nf-core pipelines schema lint`.
You've also seen parameter validation in action.

### What's next?

Now that parameter validation is working, let's add validation for the input data file contents.

---

## 2. Input data validation (schema_input.json)

We're going to add validation for the contents of our input CSV file.
Whereas parameter validation checks command-line flags, input data validation ensures the data inside the CSV file is structured correctly.

### 2.1. Understand the names.csv format

Let's remind ourselves what our input looks like:

```bash
cat assets/names.csv
```

```csv title="assets/names.csv"
Mateo,es,squirrel
Raphael,it,turtle
Celine,fr,moose
```

This is a simple CSV with:

- Three columns (no header)
- On each line: a name, a language code, and a character
- All three columns are text strings

For our pipeline, only the first column is required.
The pipeline uses only the names; the language for the run comes from the `--language` parameter, not from the file.
We still validate the other two columns so that malformed values are caught.

### 2.2. Design the schema structure

For our use case, we want to:

1. Accept CSV input with at least one column
2. Treat the first element of each row as a name string
3. Ensure names are not empty and do not start with whitespace
4. Ensure the language field matches one of the language codes that the `translateGreeting` module supports (es, fr, it, nl, ar, ja, en)
5. Ensure the character field is a single word with no whitespace

We'll structure this as an array of objects, where each object has at least a `name` field.

### 2.3. Update the schema file

The nf-core pipeline template includes a default `assets/schema_input.json` designed for paired-end sequencing data.
We need to replace it with a simpler schema for our names use case.

Open `assets/schema_input.json` and replace the `properties` and `required` sections:

=== "After"

    ```json title="assets/schema_input.json" linenums="1" hl_lines="5 10-24 26"
    {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://raw.githubusercontent.com/core/hello/master/assets/schema_input.json",
        "title": "core/hello pipeline - params.input schema",
        "description": "Schema for the names file provided with params.input",
        "type": "array",
        "items": {
            "type": "object",
            "properties": {
                "name": {
                    "type": "string",
                    "pattern": "^\\S.*$",
                    "errorMessage": "Name must be provided and cannot be empty or start with whitespace"
                },
                "language": {
                    "type": "string",
                    "enum": ["es", "fr", "it", "nl", "ar", "ja", "en"],
                    "errorMessage": "Language must be one of: es, fr, it, nl, ar, ja, en"
                },
                "character": {
                    "type": "string",
                    "pattern": "^\\S+$",
                    "errorMessage": "Character must be a single word with no whitespace"
                }
            },
            "required": ["name"]
        }
    }
    ```

=== "Before"

    ```json title="assets/schema_input.json" linenums="1" hl_lines="5 10-29 31"
    {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "https://raw.githubusercontent.com/core/hello/master/assets/schema_input.json",
        "title": "core/hello pipeline - params.input schema",
        "description": "Schema for the file provided with params.input",
        "type": "array",
        "items": {
            "type": "object",
            "properties": {
                "sample": {
                    "type": "string",
                    "pattern": "^\\S+$",
                    "errorMessage": "Sample name must be provided and cannot contain spaces",
                    "meta": ["id"]
                },
                "fastq_1": {
                    "type": "string",
                    "format": "file-path",
                    "exists": true,
                    "pattern": "^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q\\.gz$",
                    "errorMessage": "FastQ file for reads 1 must be provided, cannot contain spaces and must have extension '.fq.gz' or '.fastq.gz'"
                },
                "fastq_2": {
                    "type": "string",
                    "format": "file-path",
                    "exists": true,
                    "pattern": "^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q\\.gz$",
                    "errorMessage": "FastQ file for reads 2 cannot contain spaces and must have extension '.fq.gz' or '.fastq.gz'"
                }
            },
            "required": ["sample", "fastq_1"]
        }
    }
    ```

The key changes:

- **`description`**: Updated to mention "names file"
- **`properties`**: Replaced `sample`, `fastq_1`, and `fastq_2` with `name`, `language`, and `character`
  - **`type:`** All three fields are strings
  - **`pattern: "^\\S.*$"`**: Name must start with a non-whitespace character (but can contain spaces after that)
  - **`"enum": ["es", "fr", "it", "nl", "ar", "ja", "en"]`**: Language code must be in the supported set
  - **`pattern: "^\\S+$"`**: Character must be a single word with no whitespace
  - **`errorMessage`**: Custom error message shown if validation fails
- **`required`**: Changed from `["sample", "fastq_1"]` to `["name"]`

### 2.4. Add a header to the names.csv file

When nf-schema reads a CSV file, it expects the first row to contain column headers that match the field names in the schema.

For our simple case, we need to add a header line to our names file:

=== "After"

    ```csv title="assets/names.csv" linenums="1" hl_lines="1"
    name,language,character
    Mateo,es,squirrel
    Raphael,it,turtle
    Celine,fr,moose
    ```

=== "Before"

    ```csv title="assets/names.csv" linenums="1"
    Mateo,es,squirrel
    Raphael,it,turtle
    Celine,fr,moose
    ```

Now the CSV file has a header line that matches the field names in our schema.

The final step is to implement the validation in the pipeline code using `samplesheetToList`.

### 2.5. Implement validation in the pipeline

Now we need to replace our simple CSV parsing with nf-schema's `samplesheetToList` function, which will validate and parse the samplesheet.

The `samplesheetToList` function:

1. Reads the input sample sheet (CSV, TSV, JSON, or YAML)
2. Validates it against the provided JSON schema
3. Returns a Groovy list where each entry corresponds to a row
4. Throws helpful error messages if validation fails

Let's update the input handling code:

Open `subworkflows/local/utils_nfcore_hello_pipeline/main.nf` and locate the section where we create the input channel (around line 80).

We need to:

1. Use the `samplesheetToList` function (already imported in the template)
2. Validate and parse the input
3. Extract just the names for our workflow

First, note that the `samplesheetToList` function is already imported at the top of the file (the nf-core template includes this by default):

```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="1" hl_lines="13"
//
// Subworkflow with functionality specific to the core/hello pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'
```

Now update the channel creation code:

=== "After"

    ```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="84" hl_lines="5"
        //
        // Create channel from input file provided through params.input
        //

        ch_samplesheet = channel.fromList(samplesheetToList(params.input, "${projectDir}/assets/schema_input.json"))
            .map { row -> row[0] }

        emit:
        samplesheet = ch_samplesheet
        versions    = ch_versions
    ```

=== "Before"

    ```groovy title="core-hello/subworkflows/local/utils_nfcore_hello_pipeline/main.nf" linenums="84" hl_lines="5 6"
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

Let's break down what changed:

1. **`#!groovy samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")`**: Validates the input file against our schema and returns a list
2. **`channel.fromList(...)`**: Converts the list into a Nextflow channel

This completes the implementation of input data validation using `samplesheetToList` and JSON schemas.

Now that we've configured the input data schema, we can remove the temporary ignore setting we added earlier.

### 2.6. Re-enable input validation

Open `nextflow.config` and remove the `ignoreParams` line from the `validation` block:

=== "After"

    ```groovy title="nextflow.config" linenums="256"
    validation {
        defaultIgnoreParams = ["genomes"]
        monochromeLogs = params.monochrome_logs
    }
    ```

=== "Before"

    ```groovy title="nextflow.config" hl_lines="3" linenums="256"
    validation {
        defaultIgnoreParams = ["genomes"]
        ignoreParams = ['input']
        monochromeLogs = params.monochrome_logs
    }
    ```

Now nf-schema will validate both parameter types AND the input file contents.

### 2.7. Test input validation

Let's verify that our validation works by testing both valid and invalid inputs.

#### 2.7.1. Test with valid input

First, confirm the pipeline runs successfully with valid input.
With `validate_params = true` and the input schema in place, both parameter and input data validation now run for real.

```bash
nextflow run . --outdir core-hello-results -profile test,docker
```

??? success "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [furious_yonath] revision: d6bbba9521

    ...

    executor >  local (8)
    [e7/c3af3d] CORE_HELLO:HELLO:sayHello (Raphael)                 | 3 of 3 ✔
    [01/ef9585] CORE_HELLO:HELLO:translateGreeting (es-Raphael.txt) | 3 of 3 ✔
    [42/91823e] CORE_HELLO:HELLO:FIND_CONCATENATE (test-es)         | 1 of 1 ✔
    [7d/c75b06] CORE_HELLO:HELLO:COWPY (test-es)                    | 1 of 1 ✔
    -[core/hello] Pipeline completed successfully-
    ```

The pipeline runs successfully and validation passes silently.

#### 2.7.2. Test with invalid input

Passing validation is always a good feeling, but let's make sure that the validation will actually catch errors.

To create a test file with an invalid language code, start by making a copy of the `names.csv` file:

```bash
cp assets/names.csv assets/invalid_names.csv
```

Now open the file and change the language code on the first data line from `es` to `xx`:

=== "After"

    ```csv title="assets/invalid_names.csv" hl_lines="2" linenums="1"
    name,language,character
    Mateo,xx,squirrel
    Raphael,it,turtle
    Celine,fr,moose
    ```

=== "Before"

    ```csv title="assets/invalid_names.csv" hl_lines="2" linenums="1"
    name,language,character
    Mateo,es,squirrel
    Raphael,it,turtle
    Celine,fr,moose
    ```

`xx` is not one of the language codes allowed by our schema, so the validation should throw an error.

Try running the pipeline with this invalid input:

```bash
nextflow run . --input assets/invalid_names.csv --outdir core-hello-results -profile docker
```

??? failure "Command output"

    ```console
     N E X T F L O W   ~  version 26.10.7

    Launching `./main.nf` [stoic_fibonacci] revision: d6bbba9521

    Input/output options
      input              : assets/invalid_names.csv
      outdir             : core-hello-results

    Generic options
      trace_report_suffix: 2026-12-03_16-46-24

    Core Nextflow options
      runName            : stoic_fibonacci
      containerEngine    : docker
      launchDir          : /workspaces/training/nfcore-build/core-hello
      workDir            : /workspaces/training/nfcore-build/core-hello/work
      projectDir         : /workspaces/training/nfcore-build/core-hello
      userName           : root
      profile            : docker
      configFiles        : /workspaces/training/nfcore-build/core-hello/nextflow.config

    !! Only displaying parameters that differ from the pipeline defaults !!
    ------------------------------------------------------
    ERROR ~ Validation of pipeline parameters failed!

     -- Check '.nextflow.log' file for details
    The following invalid input values have been detected:

    * --input (assets/invalid_names.csv): Validation of file failed:
        -> Entry 1: Error for field 'language' (xx): Expected any of [[es, fr, it, nl, ar, ja, en]] (Language must be one of: es, fr, it, nl, ar, ja, en)

     -- Check script 'subworkflows/nf-core/utils_nfschema_plugin/main.nf' at line: 72 or see '.nextflow.log' file for more details
    ```

The validation caught the error and provided a clear, helpful error message pointing to:

- Which file failed validation
- Which entry has the problem (entry 1, the first data row)
- What the specific problem is (`xx` is not one of the allowed language codes), followed by the custom `errorMessage` from the schema

The schema validation ensures that input files have the correct structure before the pipeline runs, saving time and preventing confusing errors later in execution.

If you'd like to practice this, feel free to create other names input files that violate the schema in other fun ways.

### Takeaway

You've implemented and tested both parameter validation and input data validation. Your pipeline now validates inputs before execution, providing fast feedback and clear error messages.

!!! tip "Further reading"

    To learn more about advanced validation features and patterns, check out the [nf-schema documentation](https://nextflow-io.github.io/nf-schema/latest/).

### What's next?

You've completed all four parts of the Build with nf-core training course!

Continue to the [Summary](next_steps.md) to reflect on what you've built and learned.

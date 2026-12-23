# Shared data for the side quests

This document is for authors.
It describes the data that the domain-agnostic side quests share, so a learner coming from Hello Nextflow meets the same characters and file conventions in every side quest.
Each side quest takes the subset it needs and adds only the fields it teaches with.

## 1. Principles

- **Extend Hello, don't replace it.** The roster starts from Hello's `names.csv` (Mateo, Raphael, Celine) and `names-extended.csv` (Dolly, Idris), with the same language and cowpy character for each.
- **Only cowpy and standard Unix tools.** Measurements come from `wc`, `grep`, `awk` and the like, so the numbers in the lessons are real and reproducible.
- **Text files, one sentence per line.** Small enough to `cat` in a lesson; line counts mean something (sentences).
- **Metadata lives in two places, on purpose:** in datasheets (CSV with a header) and in file names.
  Side quests that teach parsing (File Input Processing, and Essential Scripting Patterns for `rep`) use the file names; side quests that teach channel shapes use the datasheets.
- **Each side quest keeps its own copy of the data.** The files are tiny, and a shared `side-quests/data/` would make side quests depend on each other.
- **Paths in datasheets are relative to the side quest directory** (`data/Celine_rep1_en.txt`).
  Metadata's datasheet uses absolute `/workspaces/...` paths; new data doesn't.
- **Edge cases are designed in, not accidental.** Each one exists because a lesson needs it, and this document says which.

## 2. Roster

| id      | language | character (cowpy) | notes                                                              |
| ------- | -------- | ----------------- | ------------------------------------------------------------------ |
| Mateo   | `es`     | squirrel          | likes nuts; lives in the park                                      |
| Raphael | `it`     | turtle            | likes sunny days                                                   |
| Celine  | `fr`     | moose             | lives in the forest                                                |
| Dolly   | `en`     | sheep             | English speaker: no translation, a built-in "missing partner" case |
| Idris   | `ar`     | stegosaurus       | Arabic sorts before English: a built-in "translation first" case   |

- These five are the whole cast: no new names.
  The core three are the default; side quests that need volume or edge cases add Dolly and Idris.
- Their languages are all ones Hello's `translateGreeting` supports, so any side quest can reuse that module.

## 3. Files

### 3.1. Introductions

A character introducing themselves, one sentence per line.

| kind        | file name                                  | content                                          |
| ----------- | ------------------------------------------ | ------------------------------------------------ |
| original    | `<id>_rep1_en.txt`                         | 3 short sentences in English                     |
| translation | `<id>_rep1_<lang>.txt`                     | the same 3 sentences in the character's language |
| repeat      | `<id>_rep2_en.txt`, `<id>_rep2_<lang>.txt` | 3 much longer sentences, same character          |

Splitting and Grouping compares word counts between an original and its translation; the repeats give visibly different ratios (0.9–1.1 against 0.75–1.50), which is what makes a mispaired join show up.

Dolly and Idris have a first introduction only.
Dolly has no translation.

### 3.2. Greetings

Single-line greeting files named for the greeting (`bonjour.txt`, `hola.txt`), used by Metadata and Meta Maps, whose datasheet lists them in a `greeting` column.
New side quests use introductions instead, since a one-line file can't show splitting, line counts or size differences.

### 3.3. File-name convention

`<id>_<rep>_<lang>.txt`, every field present, separated by `_`: `Celine_rep1_en.txt`, `Celine_rep1_fr.txt`, `Celine_rep2_en.txt`.

- File Input Processing splits these names into a meta map (`id`, `repeat`, `lang`).
- Repeats are `rep1`, `rep2`, in file names and in datasheet `rep` columns alike.
  Not `R1`/`R2`, which readers with a sequencing background take for read 1 and read 2.

### 3.4. Pairs

An original and its translation are the pair.
`channel.fromFilePairs('data/*_{en,es,fr,it,ar}.txt')` groups `Celine_rep1_en.txt` with `Celine_rep1_fr.txt` under the key `Celine_rep1` (the part the `*` matched), and each repeat makes a pair of its own.
The key carries both the character and the repeat, so the lesson extracts both from it.

- Dolly (`en` only) has no partner, so `fromFilePairs` leaves her out without a warning: a deliberate teaching point about what the factory does with incomplete pairs.
- `fromFilePairs` sorts the files in a pair by name, so the original isn't always first: Idris's pair is `[Idris_rep1_ar.txt, Idris_rep1_en.txt]`, the others are English first.
  A process that takes the first file as the original gets Idris wrong; it should read each file's language from its name.
- The glob lists the languages, unlike the `*_R{1,2}` of paired sequencing reads.
  The `*_R{1,2}` shape is practised in File Input Processing's first challenge (paired FASTQ files).

## 4. Datasheets

One superset of columns; each side quest's CSV uses a subset, in this order:

| column         | example                    | used by                                                     |
| -------------- | -------------------------- | ----------------------------------------------------------- |
| `id`           | `Celine`                   | all                                                         |
| `rep`          | `rep1`                     | Splitting and Grouping Part 4                               |
| `type`         | `original` / `translation` | Splitting and Grouping                                      |
| `language`     | `fr`                       | Essential Scripting Patterns                                |
| `character`    | `moose`                    | Metadata, cowpy steps                                       |
| `habitat`      | `forest`                   | Essential Scripting Patterns (`branch`, maps)               |
| `nickname`     | _(empty for some)_         | Essential Scripting Patterns (Elvis operator)               |
| `age`          | `12`                       | Essential Scripting Patterns (numbers, conditionals)        |
| `introduction` | `data/Celine_rep1_en.txt`  | Splitting and Grouping, any side quest that processes files |
| `greeting`     | `data/bonjour.txt`         | Metadata and Meta Maps                                      |

A column that holds a file path is named for what the file contains (`introduction`, `greeting`), never `file`, `path` or `data`.

Hello's `names.csv` stays headerless (`name,lang,character`), as Hello teaches reading it that way.

## 5. Side quest by side quest

| side quest                   | data                                                                                                     |
| ---------------------------- | -------------------------------------------------------------------------------------------------------- |
| Splitting and Grouping       | introductions, originals and translations, repeats, datasheets                                           |
| File Input Processing        | introductions of all five characters; a remote file (a raw GitHub URL to one introduction); pairs (§3.4) |
| Essential Scripting Patterns | one datasheet, `characters.csv`, with `id, language, character, habitat, nickname, age, introduction`    |
| Debugging                    | planned: a datasheet of introductions in place of the placeholder FASTQ names                            |
| Dev Environment              | three introductions and a datasheet, `introductions.csv`, with `id, character, introduction`             |

File Input Processing's remote file is read from the `master` branch on GitHub, so a file it uses must be on `master` by the time the side quest is released.

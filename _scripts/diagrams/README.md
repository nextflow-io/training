# Course diagrams

Course diagrams are `.drawio.svg` files: ordinary SVG images that also carry the editable draw.io model.
They are embedded in lesson pages with `<Diagram src="<course>/img/<name>.drawio.svg" />` (see CONTRIBUTING.md).
Edit them in VS Code with the [Draw.io Integration](https://marketplace.visualstudio.com/items?itemName=hediet.vscode-drawio) extension, or at [diagrams.net](https://app.diagrams.net).

The scripts here need only Python 3 (no extra packages). `styleguide.py` also needs Google Chrome or Chromium to print its PDF.

| Script                    | Purpose                                                                                        |
| ------------------------- | ---------------------------------------------------------------------------------------------- |
| `check.py`                | Check diagrams against the house style. Errors fail; spacing issues are warnings (`--strict`). |
| `excalidraw_to_drawio.py` | Turn an old Excalidraw SVG export into a styled `.drawio.svg` starting point.                  |
| `layouts.py`              | Standard layouts, such as `process_view()` for a process definition.                           |
| `house_style.py`          | Every colour, font, line weight and spacing value. Change the style here.                      |
| `drawio.py`               | Read, edit, render and write `.drawio.svg` files from Python.                                  |
| `styleguide.py`           | Rebuild `styleguide.pdf`, a one-page A4 summary of the house style, from `house_style.py`.     |

```bash
python3 _scripts/diagrams/check.py docs/src/content/docs/hello_nextflow/img/
python3 _scripts/diagrams/excalidraw_to_drawio.py old.svg new.drawio.svg
```

`check.py --fix` also runs as a `prek` hook on changed diagrams, like Prettier: it fixes corners, arrowhead gaps and command-line flags drawn as plain text, and stops the commit, so you can stage its changes and commit again.
What it can't fix fails the hook, and CI; warnings don't.
If the diagram is open in VS Code, reopen its tab before saving again, or the editor saves its older copy over the fix.

## Workflow

1. Generate a starting file (convert an old export, or build one with `drawio.py`).
2. Open it in VS Code and adjust the layout by hand.
3. Run `check.py` and fix what it reports.
4. Save once in the editor so draw.io redraws the image. Files written by `drawio.py` are already redrawn by its own renderer.

After a script edits a file, close and reopen its editor tab before saving, or the editor overwrites the change with the copy it has open.

## House style

**Colours** (fill / outline / text):

| Role                   | Fill      | Outline   | Text      |
| ---------------------- | --------- | --------- | --------- |
| Process                | `#087f68` | `#065647` | white     |
| File                   | `#e8f0fb` | `#3b7ddd` | `#1e1e1e` |
| Channel                | `#b9d0f2` | `#3b7ddd` | `#1e1e1e` |
| Value inside a channel | white     | `#3b7ddd` | `#1e1e1e` |
| Key of a tuple item    | `#d0e0f6` | `#3b7ddd` | `#1e1e1e` |
| Command-line flag      | `#eceff2` | none      | `#1e1e1e` |
| Lines, notes, captions |           | `#1e1e1e` |           |
| Parameter labels, code |           |           | `#1e1e1e` |

Processes are Nextflow green; files and channels are the blue of the homepage Hello Nextflow card.
The roles differ in lightness as well as hue, so they stay distinct under protanopia, deuteranopia and tritanopia, and under the site's dark-mode filter.

**Text**: plain SVG text only (`html=0`, no `whiteSpace=wrap`; break lines explicitly).
Helvetica for labels (boxes 28 px, items in channels 22, notes 22, captions 28 bold in sentence case; a caption naming a code object, such as `sayHello.out`, is Menlo bold); Menlo for parameters and flags (26) and code (20).
No handwritten fonts.

**Lines** (diagrams are shown at under half size, so they are drawn heavy):
data arrows 3 px with filled arrowheads (size 12), stopping 6 px short of the box they point at (`targetPerimeterSpacing`; `check.py --fix` sets it);
parameter arrows 2.5 px, black, dashed `4 2`, open arrowheads;
box outlines 2.5; frames 2.

**Layout** (10 px grid; a box's edge or centre sits on it):

- Boxes are 80 px high; items inside a channel 50.
- Gaps between boxes joined by an arrow: 130 px horizontally, 70 vertically.
- Arrow into or out of a frame: 80 px gap, or 100 when a parameter label sits in that gap.
- Frames have 30 px padding on every side.
- Nested corners are concentric: a container's corner radius is the radius of what it holds plus the gap between them (channels 23 px around their items, frames 38 around boxes and 53 around channels). `check.py` reports any that aren't; `check.py --fix` sets them.
- Vertical arrows are exactly vertical, leaving and landing at the centre of both boxes. Fix misalignment by moving the downstream box, not the arrow's anchor.
- Arrows between level boxes leave and land at the middle of the facing sides.
- Fan-outs: targets stacked 40 px apart, the stack centred on the source; arrows leave at evenly spaced points (0.25 / 0.5 / 0.75, or 0.3 / 0.7) and land at each target's centre.
- Several arrows into one side of a box land at evenly spaced points.
- Notes sit 20 px right of their box, centred on it. Captions (36 px high) sit 40 px under the box or channel they describe (in a captioned stack of two, the top caption goes 40 px above its shape instead, so no caption sits between them), or 15 px under a dashed group's outline (the group's own padding supplies the rest).
- Show channels explicitly (a blue box with its items) only where the text is about how steps are connected; elsewhere a file box such as `*.txt` stands for the channel. When a process's input channel is shown explicitly, show its output channel explicitly too.
- A diagram of a single process definition is drawn from the process's point of view: label its value inputs with the input names (`batch_name`, `language`), not parameters, and caption channels with plain words ("translated greetings") in the caption font, 25 px under the channel instead of 40. Don't name code the text hasn't introduced yet (no `.collect()` before section 2.4).
- Use example values everywhere (`--batch trio`, `trio-es-greetings.txt`), never placeholders such as `${batch_name}`.
- Name channels as the workflow code does (`greetings_ch`, `translated_ch.collect()`), not `process.out`.
- A step fed by a captioned channel sits on the next row, reached by a bent arrow from the channel's right side down into the step's top centre (the staircase), so the arrow doesn't cross the caption.
- Two parameters entering one side of a box land at 0.25 and 0.75, both arrows straight and each label level with its entry. Two command-line flags stacked like this land at 0.15 and 0.85 instead, so their blocks don't touch.
- Parameter labels sit level with the point where their arrow lands, and end one monospace space before the arrow starts. A parameter that feeds several steps uses one trunk that branches.
- A command-line flag (`--batch trio`) sits on a flag block: a square grey block with no outline, 44 px high, with 28 px of padding either side of the text. Its arrow starts at the block's edge. Process input names (`batch_name`) and operator code stay plain text. `check.py --fix` turns a flag drawn as plain text into a block.

## Where diagrams go in a lesson

- The diagram that opens a section shows the first working version the section builds, not its end state.
  If the section then extends it, show the finished state just before the heading of the step with the section's final run, with the example values that run uses ("The workflow now looks like this:").
- Wherever the text defines a process or changes its inputs or outputs, show a process view (`layouts.process_view()`): one call of the process on its own, with plain file boxes for its input and output (no channels; the workflow diagrams show those) and example file names. Several files received as one input sit in one white group box. Value inputs enter from the left, labelled with their input names; when there are any, the file input moves to the row above and arrives from the top (staircase). File contents sit centred under each file box in the note style (above the top box of a stack of two outputs). Place it before the code, as "what we're about to build": at the start of the section that defines or changes the process (its intro, before the first numbered step), with a lead-in such as "The process will take ...:".
- A diagram never shows code or features the text hasn't introduced yet.
- A part's warmup shows the starting workflow, with the values the warmup run uses.
- A step that fails gets a dark red (`#c92a2a`) bold cross (the multiplication sign `×`, 60 px, centred on the line and above it in the layer order, not the letter X) with the word "fails" under it on its outgoing arrow, and the output it doesn't produce is drawn dashed (or an empty dashed channel captioned "no output"). The marker always pairs colour with text.
- Operator chains (`.flatten()`, `.splitCsv()`, `.map {}`) stack channels vertically, centred, with the operator code beside each arrow.
- Side outputs that are not pipeline data, such as QC metrics and reports, are file boxes with a dashed outline (`dashPattern=6 4`), narrower than data files (120 px), kept in their own column beside the steps that produce them.
- Steps run once per sample sit in a frame captioned "for each sample". An output collected from all samples (by a later step, or as the final result) leaves the frame into a stack: the file box with two copies behind it, offset 10 and 20 px up and to the left, labelled once, never numbered per sample, with the note "from all samples" by the arrow. The stack means "any number of files".
- Lines that merge into one (several outputs feeding the same input) use square corners, so the join is clean.
- Course maps (`*course-map*`) are a compact overview of a whole course: smaller labels (22 px), 50 px gaps, open brackets (`bracket-below` / `bracket-above` styles) grouping each part's steps under its title and subtitle. In a part's own map, everything outside that part is faded to 25% opacity (an arrow stays at full strength only when both its ends are in the part) and "← you are here" follows the part's title. The checker relaxes gap and caption spacing for these files.
- A code reorganization ("this turns into that") uses a wide hollow arrow (`transform` style), never a data-flow arrow, and shows the pieces on each side on matching rows so the mapping reads without extra arrows (see `hello-course-code`).
- Project structure (which code lives in which file) has its own visual language, never the pipeline palette: code files are pages with a folded corner (`codefile`), directories are folders (`codedir`), all in neutral greys (`#f8f9fa` fill, `#495057` outline) with monospace names. When a file's contents matter, show it as a code card (`codecard` with a `codebar` title) listing its blocks, marking added lines with `+`. Colour code by kind, as a coloured edge on neutral boxes, so parts can be traced across a before/after: files have a coloured outline and the blocks inside them a coloured bar on the left (workflow code vermillion `#d55e00`, process code purple `#9c36b5`, configuration grey `#495057`). A before/after is split by a light vertical divider with one hollow arrow crossing it, centred, and each side's boxes fit their contents. Write each file's name (bold code font) and its role (grey) inside it, top left, with 30 px padding.
- Nested directories (e.g. `local/` and `nf-core/` inside `modules/`) are drawn as folders inside the folder, each level one step darker (`codesubdir`, `#e9ecef`); files are white at every level, so they stand out from any folder. File and folder names are left-aligned. Folders that share a column share a width.
- In project-structure diagrams, a code reference (an `include` pointing to its module file) is a thin dotted grey line with no arrowhead (`code_link_style()`), never a data or parameter arrow. Blocks take the colour of the code they refer to (an `include` is purple, like the module it brings in).
- Labels must fit their boxes; `check.py` reports any that don't (Menlo widths are exact, Helvetica is estimated per character).
- Tuple items (where the text is about the shape of channel items, as in Splitting and Grouping) are a white item box split into segments, 10 px apart: the key first (`key` role, bold), then one segment per element, in the file style for files and the item style for values. A nested list is a white box inside the item, holding its own tuples stacked. Segments show values only, with a letter prefix on numbers whose meaning isn't obvious (`Mateo, R1, S2` for `[id:Mateo, replicate:1, sentence:2]`, and say so in the text); file names stay in full. Show enough items to make the point, with `…` for the rest.
- When a failure shows in a value (a wrong pair, a wrong version), ring the part of the label that shows it (`failmark` style: a red ellipse with no fill), and pair the rings with the "X ..." marker in words, as for a failing step.

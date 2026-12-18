#!/usr/bin/env python3
"""Rebuild styleguide.pdf: a one-page A4 summary of the diagram house style.

Every sample is drawn by drawio.py from the values in house_style.py, so run this after changing the style.
Printing the PDF needs Google Chrome or Chromium (set CHROME to its path if it isn't found).

    python3 _scripts/diagrams/styleguide.py
"""
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import house_style as S  # noqa: E402
from drawio import Diagram  # noqa: E402

REPO = HERE.parent.parent
CONTEXT = REPO / "docs/src/content/docs/hello_nextflow/img/hello-collect-report.drawio.svg"
SCALE = 0.5  # diagrams are shown at under half the size they are drawn
vs, es = S.vertex_style, S.edge_style
R, L = (1, 0.5), (0, 0.5)
DASHED = "dashed=1;dashPattern=6 4;"


def svg(build, scale=SCALE, pad=6):
    d = Diagram()
    build(d)
    x, y, w, h, body = d.render(pad=pad)
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w * scale:.0f}" height="{h * scale:.0f}" '
            f'viewBox="{x} {y} {w} {h}">{body}</svg>')


def flag(d, cid, text, x, y_mid):
    d.add_vertex(cid, text, vs("flag"), x, y_mid - S.FLAG_H / 2, S.flag_width(text), S.FLAG_H)
    return x + S.flag_width(text)


def channel(d, x, names):
    w = len(names) * 130 + (len(names) - 1) * S.ITEM_GAP + 2 * S.CHANNEL_PAD
    d.add_vertex("ch", "", vs("channel"), x, 0, w, S.ITEM_H + 2 * S.CHANNEL_PAD)
    for i, n in enumerate(names):
        d.add_vertex(f"i{i}", n, vs("item"), x + S.CHANNEL_PAD + i * (130 + S.ITEM_GAP), S.CHANNEL_PAD, 130, S.ITEM_H,
                     parent="ch")
    return x + w


# ---------------------------------------------------------------- samples
def process(d):
    d.add_vertex("p", "sayHello", vs("process"), 0, 0, 220, 80)


def file(d):
    d.add_vertex("f", "output.txt", vs("file"), 0, 0, 240, 80)


def side_output(d):
    d.add_vertex("q", "QC", vs("file") + DASHED, 0, 0, 120, 80)


def stack(d):
    for i, off in enumerate((0, 10, 20)):
        d.add_vertex(f"s{i}", "QC files" if i == 2 else "", vs("file"), off, off, 200, 80)


def flow(d):
    px = flag(d, "fl", "--batch trio", 0, 40) + 130
    d.add_vertex("p", "sayHello", vs("process"), px, 0, 220, 80)
    fx = px + 220 + S.GAP_H
    d.add_vertex("f", "trio-greetings.txt", vs("file"), fx, 0, 320, 80)
    d.add_edge("e1", "fl", "p", es("param"), R, L)
    d.add_edge("e2", "p", "f", es("data"), R, L)
    d.add_vertex("n", "Hello, Mateo!", vs("note"), fx + 320 + S.NOTE_GAP, 24, 170, 32)


def fail(d):
    d.add_vertex("p", "sayHello", vs("process"), 0, 0, 220, 80)
    d.add_vertex("f", "greetings.txt", vs("file") + DASHED, 440, 0, 260, 80)
    d.add_edge("e", "p", "f", es("data"), R, L)
    red = ("text;html=0;whiteSpace=nowrap;align=center;verticalAlign=middle;fontFamily=Helvetica;fontStyle=1;"
           f"fontColor={S.FAIL};")
    d.add_vertex("x", "×", red + "fontSize=60;", 310, 10, 40, 50)  # 5 px above the line puts the glyph on it
    d.add_vertex("w", "fails", red + "fontSize=22;", 290, 62, 80, 30)


def frame_and_group(d):
    side = 220 + 2 * S.FRAME_PAD
    for i, (role, box, cap) in enumerate((("frame", "TRIM", "for each sample"), ("group", "sayHello", "process calls"))):
        x = i * 400
        d.add_vertex(f"c{i}", "", vs(role), x, 0, side, 80 + 2 * S.FRAME_PAD)
        d.add_vertex(f"p{i}", box, vs("process"), x + S.FRAME_PAD, S.FRAME_PAD, 220, 80, parent=f"c{i}")
        d.add_vertex(f"t{i}", cap, vs("caption"), x, 140 + S.CAPTION_GAP_GROUP, side, S.CAPTION_H)


def captioned_channel(d):
    w = channel(d, 0, ("Mateo", "Raphael", "Celine"))
    d.add_vertex("c", "input channel", vs("caption"), 0, 80 + S.CAPTION_GAP, w, S.CAPTION_H)


def course_map(d):
    sm = "fontSize=22;"
    d.add_vertex("a", "names.csv", vs("file") + sm + "opacity=25;", 0, 60, 150, 80)
    d.add_vertex("b", "translate", vs("process") + sm, 200, 60, 150, 80)
    d.add_vertex("c", "collect", vs("process") + sm, 400, 60, 150, 80)
    d.add_edge("ab", "a", "b", es("data") + "opacity=25;", R, L)
    d.add_edge("bc", "b", "c", es("data"), R, L)
    d.add_vertex("br", "", vs("bracket-below"), 200, 160, 350, 14)
    d.add_vertex("t", "Part 3: Hello Workflow", vs("caption", size=22), 200, 182, 350, 30)
    d.add_vertex("y", "← you are here", vs("note", size=18), 560, 182, 160, 30)


def project_structure(d):
    W, M, C = S.ROLES["code-workflow"][1], S.ROLES["code-module"][1], S.CODE_STROKE
    box = f"strokeWidth={S.W_BOX};html=0;whiteSpace=nowrap;"
    name = vs("param") + "fontStyle=1;"
    d.add_vertex("main", "", f"shape=note;size=20;fillColor={S.CODE_FILL};strokeColor={W};container=1;collapsible=0;" + box,
                 0, 0, 470, 200)
    d.add_vertex("mn", "main.nf", name, 30, 24, 300, 34, parent="main")
    for i, (text, colour) in enumerate((("include { sayHello }", M), ("workflow { ... }", W))):
        y = 74 + i * 50
        d.add_vertex(f"b{i}", text, "rounded=0;codeBlock=1;fillColor=#ffffff;strokeColor=#ced4da;strokeWidth=1.5;"
                     f"fontFamily={S.CODE_FONT};fontSize={S.SIZE_CODE};fontColor={S.INK};align=left;spacingLeft=24;"
                     "html=0;whiteSpace=nowrap;", 30, y, 410, 40, parent="main")
        d.add_vertex(f"b{i}e", "", f"rounded=0;codeBlock=1;fillColor={colour};strokeColor={colour};strokeWidth=1;"
                     "html=0;whiteSpace=nowrap;", 30, y, 8, 40, parent="main")
    d.add_vertex("mods", "", f"shape=folder;tabWidth=110;tabHeight=18;tabPosition=left;fillColor={S.CODE_FILL};"
                 f"strokeColor={M};container=1;collapsible=0;" + box, 560, 0, 330, 200)
    d.add_vertex("mdn", "modules/", name, 590, 46, 260, 34, parent="mods")
    d.add_vertex("m0", "sayHello.nf", f"shape=note;size=14;fillColor=#ffffff;strokeColor={M};fontFamily={S.CODE_FONT};"
                 f"fontSize={S.SIZE_CODE};fontColor={S.INK};" + box, 590, 100, 270, 40, parent="mods")
    d.add_vertex("cfg", "nextflow.config", f"shape=note;size=16;fillColor={S.CODE_FILL};strokeColor={C};"
                 f"fontFamily={S.CODE_FONT};fontSize=22;fontColor={S.INK};align=left;spacingLeft=16;" + box, 0, 240, 260, 60)
    d.add_vertex("dir", "", vs("codedir"), 320, 240, 280, 110)
    d.add_vertex("sub", "local/", f"shape=folder;tabWidth=60;tabHeight=12;tabPosition=left;"
                 f"fillColor={S.ROLES['codesubdir'][0]};strokeColor={C};fontFamily={S.CODE_FONT};fontSize={S.SIZE_CODE};"
                 f"fontColor={S.INK};" + box, 340, 270, 240, 60)
    d.add_edge("lk", "b0", "m0", S.code_link_style(), R, L)


def light_and_dark(d):
    px = flag(d, "fl", "--batch trio", 0, 40) + 100
    d.add_vertex("p", "sayHello", vs("process"), px, 0, 200, 80)
    channel(d, px + 300, ("Mateo", "Celine"))
    d.add_edge("a", "fl", "p", es("param"), R, L)
    d.add_edge("b", "p", "ch", es("data"), R, L)


def text_sample(role, text, w, h=38, **kw):
    return svg(lambda d: d.add_vertex("t", text, vs(role, **kw), 0, 0, w, h))


# ---------------------------------------------------------------- page
def swatch(fill, stroke, label, values, text=S.INK, dashed=False, chip="Aa", chip_css=""):
    border = f"2.5px {'dashed' if dashed else 'solid'} {stroke}" if stroke else "none"
    return (f'<div class="sw"><div class="chip" style="background:{fill};border:{border};color:{text};{chip_css}">{chip}</div>'
            f'<div><b>{label}</b><code>{values}</code></div></div>')


def item(sample, title, spec):
    return f'<div class="it"><div class="smp">{sample}</div><div class="cap"><b>{title}</b><span>{spec}</span></div></div>'


def row(sample, title, spec):
    return f"<tr><td>{sample}</td><td><b>{title}</b><br><code>{spec}</code></td></tr>"


def page():
    P = S.ROLES
    ctx = Diagram(str(CONTEXT))
    x, y, w, h, body = ctx.render()
    context = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="{x} {y} {w} {h}" '
               f'style="height:200px;width:auto;display:block;margin:0 auto">{body}</svg>')
    fl = P["flag"][0]
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8"><style>
@page {{ size: A4; margin: 0 }}
* {{ box-sizing: border-box; -webkit-print-color-adjust: exact; print-color-adjust: exact }}
body {{ margin: 0; background: #fff; color: {S.INK}; font: 13px/1.4 Helvetica, Arial, sans-serif }}
/* laid out at 150 dpi (1240 x 1754 px), scaled to A4 for print */
.page {{ width: 1240px; height: 1754px; padding: 48px 60px 32px; display: flex; flex-direction: column; gap: 18px; overflow: hidden }}
@media print {{ .page {{ zoom: 0.6398 }} }}
header {{ display: flex; align-items: baseline; justify-content: space-between; border-bottom: 3px solid {P['process'][0]}; padding-bottom: 12px }}
h1 {{ font-size: 30px; margin: 0; letter-spacing: -.3px }}
header p {{ margin: 0; color: #5c5767 }}
h2 {{ font-size: 13px; text-transform: uppercase; letter-spacing: 1.2px; color: {P['process'][0]}; margin: 0 0 10px; padding-bottom: 5px; border-bottom: 1px solid #e3e6ea }}
.row {{ display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 0 48px }}
svg {{ max-width: 100%; height: auto }}
.sws {{ display: grid; grid-template-columns: repeat(5, 1fr); gap: 12px 16px }}
.sw {{ display: flex; gap: 10px; align-items: center }}
.chip {{ width: 54px; height: 38px; border-radius: 6px; display: grid; place-items: center; font-weight: 600; font-size: 15px; flex: none }}
.sw b, .cap b {{ display: block; font-size: 12.5px }}
code, .cap span {{ font: 11.5px/1.35 Menlo, monospace; color: #5c5767 }}
.sw code, .cap span {{ display: block }}
.cap span {{ font-family: Helvetica, Arial, sans-serif; max-width: 520px }}
.its {{ display: flex; flex-wrap: wrap; gap: 14px 26px; align-items: flex-end }}
.it {{ display: flex; flex-direction: column; gap: 6px }}
.smp {{ display: flex; align-items: center; min-height: 20px }}
.note {{ margin: 8px 0 0; font-size: 11.5px; color: #5c5767 }}
table {{ border-collapse: collapse; width: 100% }}
td {{ padding: 3px 8px 3px 0; vertical-align: middle; border-bottom: 1px solid #f0f1f3; font-size: 12px }}
td:first-child {{ width: 46% }}
.lay td:first-child {{ width: 34% }}
td code {{ font-size: 11px }}
.pair {{ display: grid; grid-template-columns: 1fr 1fr; gap: 12px }}
.pair > div {{ padding: 10px 12px; border: 1px solid #e3e6ea; border-radius: 6px }}
.pair small {{ display: block; font-size: 11px; color: {S.GROUP_STROKE}; margin-bottom: 6px }}
.pair .dk {{ background: #17191e; border-color: #17191e }}
.dk svg {{ filter: invert(1) hue-rotate(180deg) }}
.dk small {{ color: #a7adb7 }}
ul {{ margin: 10px 0 0; padding-left: 16px; font-size: 12px }}
li {{ margin: 2px 0 }}
footer {{ margin-top: auto; font-size: 11px; color: {S.GROUP_STROKE} }}
</style></head><body><div class="page">
<header><h1>Course diagram style guide</h1><p>Nextflow training · draw.io house style · samples at display size (50%)</p></header>

<section><h2>Colour</h2><div class="sws">
{swatch(P['process'][0], P['process'][1], 'Process', f"{P['process'][0]} / {P['process'][1]}", '#fff')}
{swatch(P['file'][0], P['file'][1], 'File', f"{P['file'][0]} / {P['file'][1]}")}
{swatch(P['channel'][0], P['channel'][1], 'Channel', f"{P['channel'][0]} / {P['channel'][1]}")}
{swatch(P['item'][0], P['item'][1], 'Item in a channel', f"{P['item'][0]} / {P['item'][1]}")}
{swatch('#fff', S.INK, 'Lines and text', S.INK)}
{swatch('#fff', S.GROUP_STROKE, 'Group outline', S.GROUP_STROKE, dashed=True)}
{swatch('#fff', None, 'Fail marker', S.FAIL, S.FAIL, chip='×')}
{swatch(S.CODE_FILL, S.CODE_STROKE, 'Project structure', f"{S.CODE_FILL} / {S.CODE_STROKE}")}
{swatch(fl, None, 'Command-line flag', f"{fl}, no outline", chip='--x', chip_css='border-radius:0;font:12px Menlo, monospace')}
</div><p class="note" style="font-size:12px">Processes are Nextflow green; data is the homepage Hello Nextflow blue. The roles differ in lightness as well as hue, so they stay distinct in greyscale, under colour blindness and under the dark-mode filter. Project structure never uses the pipeline colours: it is neutral grey, coloured by kind of code: workflow <b style="color:{P['code-workflow'][1]}">{P['code-workflow'][1]}</b>, modules <b style="color:{P['code-module'][1]}">{P['code-module'][1]}</b>, config <b style="color:{P['code-config'][1]}">{P['code-config'][1]}</b>.</p></section>

<section><h2>Boxes</h2><div class="its">
{item(svg(process), 'Process', f'Helvetica {S.SIZE_BOX}, white · {S.BOX_H} high')}
{item(svg(file), 'File', f'Helvetica {S.SIZE_BOX} · {S.BOX_H} high')}
{item(svg(side_output), 'Side output', 'QC, reports · dashed 6 4 · 120 wide')}
{item(svg(stack), 'Collected output', 'two copies offset 10 and 20 px')}
{item(svg(lambda d: channel(d, 0, ("Mateo", "Raphael", "Celine"))), 'Channel with items', f'items {S.ITEM_H} high, Helvetica {S.SIZE_ITEM} · padding and gaps {S.CHANNEL_PAD}')}
</div></section>

<div class="row">
<section><h2>Lines</h2><div class="its" style="flex-direction:column;align-items:flex-start">
{item(svg(flow), 'Flag, process, output, note', f'Parameter arrow {S.W_PARAM_ARROW} px, dashed {S.PARAM_DASH}, open head · data arrow {S.W_DATA_ARROW} px, filled head, stops {S.ARROW_GAP} px short · note {S.NOTE_GAP} px right of its box')}
{item(svg(fail), 'A step that fails', '× (60 px bold) on the arrow, the word “fails” under it · missing output dashed')}
{item(svg(frame_and_group), 'Frame and group', f'Frame {S.W_FRAME} px, {S.FRAME_PAD} px padding · group outline grey, dashed {S.GROUP_DASH} · caption {S.CAPTION_GAP_GROUP} px below')}
</div></section>

<section><h2>Text</h2><table>
{row(svg(process), 'Box label', f'Helvetica {S.SIZE_BOX} · items {S.SIZE_ITEM}')}
{row(svg(captioned_channel), 'Caption', f'Helvetica {S.SIZE_CAPTION} bold, sentence case · {S.CAPTION_GAP} below')}
{row(text_sample('caption', 'sayHello.out', 260, S.CAPTION_H, code=True), 'Caption naming code', f'Menlo {S.SIZE_CAPTION} bold')}
{row(svg(lambda d: flag(d, 'f', '--batch trio', 0, 0)), 'Command-line flag', f'Menlo {S.SIZE_PARAM} on {fl}, square, no outline · padding {S.FLAG_PAD} · {S.FLAG_H} high')}
{row(text_sample('param', 'batch_name', S.param_label_width('batch_name')), 'Process input name', f'Menlo {S.SIZE_PARAM}, no background')}
{row(text_sample('code', '.map { row -> row[0] }', 300, 30), 'Code beside an arrow', f'Menlo {S.SIZE_CODE}')}
{row(text_sample('note', 'Hello, Mateo!', 170, 32), 'Note (file contents)', f'Helvetica {S.SIZE_NOTE}')}
</table><p class="note">Only command-line flags get the grey block, so they read as something you type; process input names and operator code stay plain. Plain SVG text only, line breaks explicit. Example values everywhere (<code>--batch trio</code>), never placeholders. No handwritten fonts.</p></section>
</div>

<div class="row">
<section><h2>Project structure</h2>{svg(project_structure)}
<p class="note">Files are folded pages, directories are folders (one step darker per level; files white). Code cards list their blocks, each with a coloured bar. An <code>include</code> is a dotted grey line, no arrowhead.</p></section>
<section><h2>Course maps</h2>{svg(course_map)}
<p class="note">Compact overview: labels 22, gaps {S.GAP_MAP}, open brackets under each part. Outside the current part everything is at {S.FADED}% opacity, and “← you are here” follows the part's title.</p></section>
</div>

<div class="row">
<section><h2>Layout</h2><table class="lay">
<tr><td>Grid</td><td><code>{S.GRID} px; box edges or centres on it</code></td></tr>
<tr><td>Box / item height</td><td><code>{S.BOX_H} / {S.ITEM_H}</code></td></tr>
<tr><td>Gap between boxes</td><td><code>{S.GAP_H} across · {S.GAP_V} down · {S.STACK_GAP} in a stack</code></td></tr>
<tr><td>Arrow into a frame</td><td><code>{S.GAP_FRAME} (or {S.GAP_FRAME_PARAM} with a parameter)</code></td></tr>
<tr><td>Corner radius</td><td><code>box {S.ARC_BOX // 2} · channel {S.ARC_CHANNEL // 2} · frame 38–53 (concentric)</code></td></tr>
<tr><td>Two flags into one side</td><td><code>land at {S.FLAG_ENTRIES[0]} and {S.FLAG_ENTRIES[1]} of the box</code></td></tr>
</table></section>
<section><h2>Light and dark mode</h2><div class="pair">
<div><small>Light</small>{svg(light_and_dark, scale=.34)}</div>
<div class="dk"><small>Dark (site filter: invert + hue-rotate 180°)</small>{svg(light_and_dark, scale=.34)}</div>
</div><ul>
<li>Channels drawn explicitly only where the text is about how steps connect; elsewhere a file box stands in.</li>
<li>Name channels as the code does (<code>greetings_ch</code>). Never show code the text hasn't introduced.</li>
<li><code>check.py</code> enforces the rules; <code>--fix</code> sets corners, arrow gaps and flag blocks.</li>
</ul></section>
</div>

<section><h2>In context</h2>{context}
<p class="note"><code>{CONTEXT.name}</code> (Hello Nextflow, Part 3).</p></section>
<footer>Generated by <code>_scripts/diagrams/styleguide.py</code> from <code>house_style.py</code> · full rules in <code>_scripts/diagrams/README.md</code></footer>
</div></body></html>"""


def find_chrome():
    candidates = [os.environ.get("CHROME"),
                  "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                  "/Applications/Chromium.app/Contents/MacOS/Chromium",
                  *(shutil.which(n) for n in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser"))]
    for c in candidates:
        if c and os.path.exists(c):
            return c
    sys.exit("styleguide.py: Chrome or Chromium not found; set CHROME to its path")


def main():
    out = HERE / "styleguide.pdf"
    with tempfile.TemporaryDirectory() as tmp:
        src = pathlib.Path(tmp) / "styleguide.html"
        src.write_text(page(), encoding="utf-8")
        subprocess.run([find_chrome(), "--headless", "--disable-gpu", "--no-pdf-header-footer",
                        f"--print-to-pdf={out}", src.as_uri()], check=True, capture_output=True)
    print(f"wrote {out.relative_to(REPO)}")


if __name__ == "__main__":
    main()

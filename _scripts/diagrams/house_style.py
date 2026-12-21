"""House style for course diagrams (.drawio.svg).

Every rule the checker enforces and every value the converter writes comes from here,
so this file is the single place to change the style.
"""

GRID = 10

# ---------------------------------------------------------------- colours
INK = "#1e1e1e"  # all lines and default text
FAIL = "#c92a2a"  # the "×" and "fails" marker on a step that fails (never the only signal)

# role: (fill, stroke, text)
ROLES = {
    "process": ("#087f68", "#065647", "#ffffff"),  # Nextflow green
    "file": ("#e8f0fb", "#3b7ddd", INK),  # the homepage Hello Nextflow blue (--nf-dev-*)
    "channel": ("#b9d0f2", "#3b7ddd", INK),
    "item": ("#ffffff", "#3b7ddd", INK),  # a value (not a file) inside a channel
    "key": ("#d0e0f6", "#3b7ddd", INK),  # the key segment of a tuple item (bold text): between item white and channel blue, so keys stand out
    # symbolic items (small unlabelled boxes standing for channel items): two neutral shades tell
    # two kinds of item apart, e.g. originals (light) and translations (dark)
    "shade-light": ("#d9d9d9", "#3b7ddd", INK),
    "shade-dark": ("#8c8c8c", "#3b7ddd", INK),
    "flag": ("#eceff2", "none", INK),  # a command-line flag (--batch trio): a square grey block, like inline code
}
# project structure (code files and folders), kept neutral so it never reads as pipeline data
CODE_FILL, CODE_STROKE, CODE_BAR = "#f8f9fa", "#495057", "#e9ecef"
ROLES.update({
    "codefile": (CODE_FILL, CODE_STROKE, INK),  # page with a folded corner
    "codedir": ("#f1f3f5", CODE_STROKE, INK),  # folder with a tab
    "codesubdir": ("#e9ecef", CODE_STROKE, INK),  # a folder inside a folder: one step darker (files inside stay white)
    "codecard": ("#ffffff", CODE_STROKE, INK),  # a file shown as a small editor window (body)
    "codebar": (CODE_BAR, CODE_STROKE, INK),  # ...and its title bar
    # colour by what the code is (as a coloured edge on neutral boxes), so a file's parts can be traced
    "code-workflow": ("#f8f9fa", "#d55e00", INK),  # workflow code (main.nf): vermillion
    "code-module": ("#f8f9fa", "#9c36b5", INK),  # process code (modules): purple
    "code-config": ("#f8f9fa", "#495057", INK),  # configuration: grey
    "code-block": ("#ffffff", "#ced4da", INK),  # a block of code inside a file, with a coloured edge bar
    "code-edge-workflow": ("#d55e00", "#d55e00", INK),
    "code-edge-module": ("#9c36b5", "#9c36b5", INK),
    "code-edge-config": ("#495057", "#495057", INK),
})
CODE_KINDS = ("code-workflow", "code-module", "code-config")
# fills used by the old Excalidraw diagrams, mapped to roles by the converter
LEGACY_FILLS = {
    "#ffec99": "process",
    "#fff9db": "process",
    "#a5d8ff": "file",
    "#e7f5ff": "file",
    "#b2f2bb": "channel",
    "#ffffff": "item",
}

# ---------------------------------------------------------------- fonts
LABEL_FONT = "Helvetica"
CODE_FONT = "Menlo"
ALLOWED_FONTS = {LABEL_FONT, CODE_FONT}
FORBIDDEN_FONTS = ("Excalifont", "Virgil", "Xiaolai", "Comic Shanns", "Cascadia")
SIZE_BOX = 28  # labels in boxes
SIZE_ITEM = 22  # labels of items inside a channel
SIZE_NOTE = 22  # sample file contents next to a box
SIZE_CAPTION = 28  # captions under groups ("input channel"), bold, sentence case
CAPTION_H = 36
CAPTION_GAP = 40  # caption below the box or channel it describes
CAPTION_GAP_PROCESS = 25  # same, in a diagram of a single process definition (tighter, compact view)
CAPTION_GAP_GROUP = 15  # caption below a dashed group outline (the group padding already adds space)
SIZE_PARAM = 26  # parameter labels (--batch trio), Menlo
SIZE_CODE = 20  # code snippets, Menlo
FLAG_PAD = 28  # padding either side of a flag's text
FLAG_H = 44
FLAG_ENTRIES = (0.15, 0.85)  # two flags stacked on one side of a box land here, so the blocks don't touch
MENLO_ADVANCE = 0.602  # Menlo advance width per em (every glyph is the same width)
TEXT_SPACING_LEFT = 4

# ---------------------------------------------------------------- line weights
# diagrams are drawn ~1700 px wide and shown at <50% on the page, so draw heavy
W_DATA_ARROW = 3
W_PARAM_ARROW = 2.5
W_BOX = 2.5
W_FRAME = 2
ARROW_SIZE = 12
ARROW_GAP = 6  # an arrowhead stops this far short of the box it points at
PARAM_DASH = "4 2"
GROUP_DASH = "6 4"  # dashed group outline (e.g. "process calls")
GROUP_STROKE = "#868e96"

# ---------------------------------------------------------------- geometry
BOX_H = 80  # process and file boxes
ITEM_H = 50  # items inside a channel
GAP_H = 130  # horizontal gap for an arrow between two boxes
GAP_MAP = 50  # course maps (hello-course-map*): a compact overview, so boxes sit closer
FADED = 25  # opacity (%) of the parts of a course map that are not the current part
GAP_V = 70  # vertical gap for an arrow between two boxes
GAP_FRAME = 80  # gap for an arrow into or out of a frame...
GAP_FRAME_PARAM = 100  # ...when a parameter label or trunk sits in that gap
STACK_GAP = 40  # vertical gap between stacked boxes (fan-out outputs, parallel calls)
FRAME_PAD = 30
NOTE_GAP = 20  # note to the right of its box
CHANNEL_PAD = 15  # padding inside a channel around its items
ITEM_GAP = 15  # gap between items in a channel
BOX_SIDE_PAD = 38  # min padding each side of a box label

ARC_BOX = 16
ARC_CHANNEL = ARC_BOX + 2 * CHANNEL_PAD  # concentric with the items inside
ARC_FRAME = ARC_BOX + 2 * FRAME_PAD  # concentric with the boxes inside


def menlo_width(text, size=SIZE_PARAM):
    return len(text) * size * MENLO_ADVANCE


def flag_width(text):
    return 2 * FLAG_PAD + menlo_width(text)


def param_label_width(text, size=SIZE_PARAM):
    """Label cell width so the arrow starts one monospace space after the text."""
    return TEXT_SPACING_LEFT + menlo_width(text, size) + size * MENLO_ADVANCE


def _s(**kv):
    return "".join(f"{k}={v};" for k, v in kv.items())


BASE_TEXT = _s(html=0, whiteSpace="nowrap")


def vertex_style(role, size=None, code=False):
    """code=True: a caption that names a code object (sayHello.out) is set in the code font."""
    """draw.io style string for a vertex of the given role."""
    if role in CODE_KINDS:  # a coloured page (file), or a coloured block inside a file (shape="block")
        fill, stroke, text = ROLES[role]
        return "shape=note;size=22;" + _s(fillColor=fill, strokeColor=stroke, strokeWidth=W_BOX, fontFamily=CODE_FONT,
                                          fontSize=size or SIZE_ITEM, fontColor=text) + BASE_TEXT
    if role in ("codefile", "codedir", "codecard", "codebar"):
        fill, stroke, text = ROLES[role]
        base = _s(fillColor=fill, strokeColor=stroke, strokeWidth=W_BOX, fontFamily=CODE_FONT,
                  fontSize=size or SIZE_ITEM, fontColor=text) + BASE_TEXT
        if role == "codefile":
            return "shape=note;size=18;" + base
        if role == "codedir":
            return "shape=folder;tabWidth=70;tabHeight=14;tabPosition=left;" + base
        if role == "codecard":
            return "rounded=1;absoluteArcSize=1;arcSize=12;container=1;collapsible=0;recursiveResize=0;" + base
        return "align=left;spacingLeft=12;fontStyle=1;" + base
    if role == "flag":
        fill, stroke, text = ROLES[role]
        return "rounded=0;" + _s(fillColor=fill, strokeColor=stroke, fontFamily=CODE_FONT, fontSize=SIZE_PARAM,
                                 fontColor=text, align="left", spacingLeft=FLAG_PAD) + BASE_TEXT
    if role in ROLES:
        fill, stroke, text = ROLES[role]
        arc = ARC_CHANNEL if role == "channel" else ARC_BOX
        st = "rounded=1;" + _s(absoluteArcSize=1, arcSize=arc, fillColor=fill, strokeColor=stroke, strokeWidth=W_BOX,
                               fontFamily=LABEL_FONT, fontSize=size or (SIZE_ITEM if role == "item" else SIZE_BOX),
                               fontColor=text) + BASE_TEXT
        if role == "channel":
            st += _s(container=1, collapsible=0, recursiveResize=0)
        return st
    if role == "failmark":  # a ring around the part of a label that shows a failure (pair it with "X ..." text)
        return "ellipse;" + _s(fillColor="none", strokeColor=FAIL, strokeWidth=W_BOX) + BASE_TEXT
    if role == "frame":
        return "rounded=1;" + _s(absoluteArcSize=1, arcSize=ARC_FRAME, fillColor="none", strokeColor=INK,
                                 strokeWidth=W_FRAME, container=1, collapsible=0, recursiveResize=0) + BASE_TEXT
    if role == "group":
        return "rounded=1;" + _s(absoluteArcSize=1, arcSize=ARC_FRAME, fillColor="none", strokeColor=GROUP_STROKE,
                                 strokeWidth=W_FRAME, dashed=1, dashPattern=GROUP_DASH, container=1, collapsible=0,
                                 recursiveResize=0) + BASE_TEXT
    if role == "note":
        return "text;" + _s(align="left", verticalAlign="middle", spacing=0, spacingLeft=TEXT_SPACING_LEFT,
                            fontFamily=LABEL_FONT, fontSize=size or SIZE_NOTE, fontColor=INK) + BASE_TEXT
    if role == "caption":
        return "text;" + _s(align="center", verticalAlign="middle", fontFamily=LABEL_FONT,
                            fontSize=size or SIZE_CAPTION, fontStyle=1, fontColor=INK).replace(
                                f"fontFamily={LABEL_FONT}", f"fontFamily={CODE_FONT if code else LABEL_FONT}") + BASE_TEXT
    if role == "param":
        return "text;" + _s(align="left", verticalAlign="middle", spacing=0, spacingLeft=TEXT_SPACING_LEFT,
                            fontFamily=CODE_FONT, fontSize=size or SIZE_PARAM, fontColor=INK) + BASE_TEXT
    if role == "code":
        return "text;" + _s(align="left", verticalAlign="middle", spacing=0, spacingLeft=TEXT_SPACING_LEFT,
                            fontFamily=CODE_FONT, fontSize=size or SIZE_CODE, fontColor=INK) + BASE_TEXT
    if role == "transform":  # a wide hollow arrow for "turns into" (not a data-flow arrow)
        return f"shape=singleArrow;arrowWidth=0.5;arrowSize=0.35;fillColor=none;strokeColor={INK};strokeWidth={W_FRAME};" + BASE_TEXT
    if role in ("bracket-below", "bracket-above"):  # groups the steps of a course part (open towards the boxes)
        open_side = "top" if role == "bracket-below" else "bottom"
        return f"shape=partialRectangle;{open_side}=0;fillColor=none;strokeColor={INK};strokeWidth={W_FRAME};" + BASE_TEXT
    raise ValueError(role)


def code_link_style():
    """A code reference (e.g. an include pointing to its module file): thin, dotted, grey, no arrowhead."""
    return _s(edgeStyle="none", html=0, codeLink=1, strokeColor=GROUP_STROKE, strokeWidth=2, dashed=1, dashPattern="1 3",
              endArrow="none", startArrow="none")


def edge_style(kind="data", orthogonal=False):
    st = _s(edgeStyle="orthogonalEdgeStyle" if orthogonal else "none", html=0, strokeColor=INK, endSize=ARROW_SIZE,
            targetPerimeterSpacing=ARROW_GAP)
    if orthogonal:
        st += _s(rounded=1, arcSize=40)
    if kind == "param":
        return st + _s(strokeWidth=W_PARAM_ARROW, dashed=1, dashPattern=PARAM_DASH, endArrow="open", endFill=0)
    return st + _s(strokeWidth=W_DATA_ARROW, endArrow="classic", endFill=1)

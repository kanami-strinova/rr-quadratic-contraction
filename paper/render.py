"""Render the paper with ReportLab and vector math. Optional Windows layout for the preprint."""

import re
from functools import lru_cache
from pathlib import Path

from matplotlib import rcParams
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import MathTextParser
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

rcParams["mathtext.fontset"] = "stix"
parser = MathTextParser("path")
for nm, fn in [
    ("R", "times.ttf"),
    ("B", "timesbd.ttf"),
    ("S", "calibri.ttf"),
    ("H", "calibrib.ttf"),
    ("RI", "timesi.ttf"),
]:
    fm.registerFont(TTFont(nm, "C:/Windows/Fonts/" + fn))
W, H = A4
X = 56
width = W - 2 * X
ink = "#172F43"
body = "#15232C"
teal = "#006859"
muted = "#516C7D"


def label(x, y, s, font="R", pt=12, col=body, align="left"):
    c.setFillColor(HexColor(col))
    c.setFont(font, pt)
    {"left": c.drawString, "right": c.drawRightString, "center": c.drawCentredString}[align](
        x, H - y, s
    )


def box(x, y, w, h, col):
    c.setFillColor(HexColor(col))
    c.rect(x, H - y - h, w, h, fill=1, stroke=0)


@lru_cache(None)
def getmath(s, pt):
    return parser.parse("$" + s + "$", dpi=72, prop=FontProperties(size=pt))


@lru_cache(None)
def font(fp):
    f = Path(fp).stem
    fm.registerFont(TTFont(f, fp))
    return f


def formula(x, y, r, col=ink):
    for f, p, ch, dx, dy in r.glyphs:
        fn = font(f.fname)
        assert ch in fm.getFont(fn).face.charToGlyph, (ch, fn)
        label(x + dx, y - dy, chr(ch), fn, p, col)
    for dx, dy, w, h in r.rects:
        box(x + dx, y - dy - h, w, h, col)


def paragraph(s, y, pt, g, draw, ref=0, indent=0):
    link = None
    if ref:
        pt -= 0.25
        indent = 24
        s, link, tag = re.fullmatch(r"(.*) \\href\{(.+?)\}\{(.+?)\}", s).groups()
        s = s + " " + tag
        if draw:
            label(X, y + pt * 0.94, f"[{ref}]", "H", pt - 1, teal)
    fields = []
    mo = re.match(r"\\paragraph\{([^}]+)\} ", s)
    if mo:
        for word in mo.group(1).split():
            fields.append((fm.stringWidth(word, "B", pt), word, "B", teal))
        s = s[mo.end() :]
    for m in re.finditer(r"(?:\$(?:[^$]+?)\$|[^\s$]+)+", s):
        group = m.group()
        w = 0
        segs = []
        for piece in re.split(r"(\$.+?\$)", group):
            if not piece:
                continue
            if piece.startswith("$"):
                r = getmath(piece[1:-1], pt * 1.025)
                segs.append((r.width, r, None, ink))
                w += r.width
            else:
                face = "H" if link and piece == tag else "R"
                color = teal if face == "H" else body
                ww = fm.stringWidth(piece, face, pt)
                segs.append((ww, piece, face, color))
                w += ww
        fields.append((w, segs, "group", body))
    space = pt * 0.253
    lines = [[]]
    total = 0
    target = width - indent
    for item in fields:
        w = item[0]
        if total + w > target and lines[-1]:
            lines.append([])
            total = 0
        total += w + space
        lines[-1].append(item)
    if len(lines) > 1 and len(lines[-1]) == 1 and len(lines[-2]) > 4:
        lines[-1].insert(0, lines[-2].pop())
    for li, words in enumerate(lines):
        x = X + indent
        row = [seg for word in words for seg in (word[1] if word[2] == "group" else [word])]
        up = max([pt * 0.76] + [t.height - t.depth for _, t, f, _ in row if f is None])
        down = max([pt * 0.22] + [t.depth for _, t, f, _ in row if f is None])
        baseline = y + up + pt * 0.105 * g
        raw = sum(w for w, _, _, _ in words)
        gap = (
            space
            if li == len(lines) - 1
            else min((target - raw) / max(len(words) - 1, 1), space * 1.7)
        )
        if draw:
            for word in words:
                for w, t, f, col in word[1] if word[2] == "group" else [word]:
                    if f:
                        label(x, baseline, t, f, pt, col)
                    else:
                        formula(x, baseline, t)
                    if link and f == "H":
                        c.linkURL(
                            link,
                            (x, H - baseline - 2, x + w, H - baseline + pt),
                            relative=0,
                            thickness=0,
                        )
                    x += w
                x += gap
            assert x - gap <= W - X + 0.5, (x - gap, words)
        y = baseline + down + pt * 0.255 * g
    return y + (7 if not ref else 8.8) * g


def page(pg, blocks, pt, g, draw):
    y = 66
    title = blocks[0][0]
    section = blocks[0][1]
    if pg == 1:
        title = "Random reshuffling for convex quadratics"
    if draw:
        label(X, 34, "RANDOM RESHUFFLING     /     FINITE-TIME ANALYSIS", "H", 9.4, teal)
        label(W - X, 34, "PREPRINT    /    17 DEC 2026", "H", 9.4, muted, "right")
        box(X, 45, width, 0.7, "#C3D3D8")
        box(X, 793, width, 0.65, "#C3D3D8")
        label(X, 810, "Random reshuffling for convex quadratics", "S", 9.5, muted)
        label(W - X, 810, f"{pg:02d}   /   {len(pages):02d}", "H", 9.6, teal, "right")
        c.bookmarkPage(str(pg))
        c.addOutlineEntry(title, str(pg), 0)
    if pg == 1:
        if draw:
            label(X, 84, "Random reshuffling for convex quadratics", "H", 22.4, ink)
            label(X, 110, "ABSTRACT", "H", 10.3, teal)
        y = 119
    ref = 0
    for b, section in blocks:
        if section:
            if pg == 1:
                y += 4
            tx = b if section == -1 else f"{section}    {b}"
            if draw:
                label(X, y + 13, tx, "H", 17.8, ink)
            y += 24 + 5 * g
        elif b.startswith(r"\["):
            eq = b[2:-2].strip()
            size = pt * 1.135
            r = getmath(eq, size)
            if r.width > width - 10:
                r = getmath(eq, size * (width - 12) / r.width)
            pad = 3.1 * g
            if draw:
                formula((W - r.width) / 2, y + r.height - r.depth + pad, r)
            y += r.height + 2 * pad + 7 * g
        elif b.startswith(r"\item "):
            ref += 1
            y = paragraph(b[6:], y, pt, g, draw, ref)
        else:
            y = paragraph(b, y, pt, g, draw)

    if draw:
        c.showPage()
    return y


root = Path(__file__).resolve().parent
c = Canvas(str(root / "reshuffling.pdf"), pagesize=A4, invariant=1)
c.setTitle("Random reshuffling for convex quadratics")
c.setAuthor("Research preprint")
pages = re.split(r"% PAGE \d+\n", (root / "reshuffling.tex").read_text("utf8"))[1:]
sec = 0
for pg, src in enumerate(pages, 1):
    blocks = []
    for raw in src.strip().splitlines():
        b = raw.strip()
        if not b or b.startswith((r"\begin", r"\end", "%")):
            continue
        if b.startswith(r"\section"):
            sec += 1
            blocks.append((b[b.index("{") + 1 : -1], -1 if "*" in b else sec))
        else:
            blocks.append((b, 0))
    pt = 12.15
    while page(pg, blocks, pt, 0.81, False) > 771 and pt >= 10:
        pt = round(pt - 0.1, 2)
    lo, hi = 0.71, 1.55
    for _ in range(11):
        g = (lo + hi) / 2
        if page(pg, blocks, pt, g, False) > 771:
            hi = g
        else:
            lo = g
    y = page(pg, blocks, pt, lo, True)
    print(pg, pt, round(lo, 2), round(y, 2))
    assert y <= 782
c.save()

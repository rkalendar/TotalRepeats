#!/usr/bin/env python
"""Render a Markdown file (README.md or its translation) as a Word document.

The Word run guide shipped with TotalRepeats is built from the Markdown
documentation with this script, so it cannot drift from it:

    python tools/md2docx.py README.md TotalRepeats_Run_Guide.docx title=TotalRepeats "subtitle=Run Guide"

Requires python-docx (pip install python-docx). The Markdown subset handled is
the one the README uses: ATX headings, paragraphs with inline code / bold /
italic / links, bullet and numbered lists, pipe tables, fenced code blocks,
block quotes, horizontal rules, HTML <details>/<summary> wrappers (dropped),
badge lines (dropped) and the Markdown table of contents (dropped: Word's
navigation pane and the heading styles replace it).
"""
import re
import sys
from datetime import date

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor, Cm

CODE_FONT = "Consolas"
BODY_FONT = "Calibri"

INLINE = re.compile(r"(`[^`]+`|\*\*[^*]+\*\*|\*[^*]+\*|\[[^\]]+\]\([^)]+\)|<https?://[^>]+>)")
EMOJI = re.compile("[\U0001F300-\U0001FAFF☀-➿️]")


def shade(cell_or_par, fill):
    """Background colour for a table cell or a paragraph (hex without #)."""
    el = cell_or_par._tc if hasattr(cell_or_par, "_tc") else cell_or_par._p
    pr = el.get_or_add_tcPr() if hasattr(el, "get_or_add_tcPr") else el.get_or_add_pPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    pr.append(shd)


def add_inline(par, text, base_bold=False):
    """Write Markdown inline formatting into an existing paragraph."""
    text = EMOJI.sub("", text).replace("\\|", "|")
    for part in INLINE.split(text):
        if not part:
            continue
        if part.startswith("`"):
            r = par.add_run(part[1:-1])
            r.font.name = CODE_FONT
            r.font.size = Pt(9.5)
            r.font.color.rgb = RGBColor(0x8B, 0x1A, 0x1A)
        elif part.startswith("**"):
            r = par.add_run(part[2:-2])
            r.bold = True
        elif part.startswith("*"):
            r = par.add_run(part[1:-1])
            r.italic = True
        elif part.startswith("["):
            m = re.match(r"\[([^\]]+)\]\(([^)]+)\)", part)
            label, url = m.group(1), m.group(2)
            r = par.add_run(label)
            r.bold = base_bold
            if url.startswith("http"):
                r2 = par.add_run(" (" + url + ")")
                r2.font.size = Pt(9)
                r2.font.color.rgb = RGBColor(0x1F, 0x4E, 0x79)
        elif part.startswith("<http"):
            r = par.add_run(part[1:-1])
            r.font.color.rgb = RGBColor(0x1F, 0x4E, 0x79)
        else:
            r = par.add_run(part)
            r.bold = base_bold


def add_code(doc, lines):
    for line in lines or [""]:
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.left_indent = Cm(0.4)
        r = p.add_run(line.rstrip("\n"))
        r.font.name = CODE_FONT
        r.font.size = Pt(9)
        shade(p, "F2F2F2")
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def add_table(doc, rows):
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    cells = [r for r in cells if not all(re.fullmatch(r":?-{2,}:?", c or "") for c in r)]
    if not cells:
        return
    width = max(len(r) for r in cells)
    t = doc.add_table(rows=len(cells), cols=width)
    t.style = "Table Grid"
    for i, row in enumerate(cells):
        for j in range(width):
            cell = t.cell(i, j)
            cell.text = ""
            par = cell.paragraphs[0]
            par.paragraph_format.space_after = Pt(0)
            add_inline(par, row[j] if j < len(row) else "", base_bold=(i == 0))
            for r in par.runs:
                if r.font.size is None:
                    r.font.size = Pt(9.5)
            if i == 0:
                shade(cell, "DCE6F1")
    doc.add_paragraph().paragraph_format.space_after = Pt(2)


def convert(md_path, out_path, title=None, subtitle=None):
    src = open(md_path, encoding="utf-8").read().splitlines()
    doc = Document()
    st = doc.styles["Normal"]
    st.font.name = BODY_FONT
    st.font.size = Pt(10.5)
    for s in doc.sections:
        s.left_margin = s.right_margin = Cm(2.0)
        s.top_margin = s.bottom_margin = Cm(2.0)

    i = 0
    n = len(src)
    first_h1 = True
    in_toc = False
    para_buf = []

    def flush():
        if para_buf:
            p = doc.add_paragraph()
            add_inline(p, " ".join(s.strip() for s in para_buf))
            para_buf.clear()

    while i < n:
        line = src[i]
        s = line.strip()

        if s.startswith("```"):
            flush()
            block = []
            i += 1
            while i < n and not src[i].strip().startswith("```"):
                block.append(src[i])
                i += 1
            add_code(doc, block)
            i += 1
            continue

        if re.match(r"^#{1,6} ", s):
            flush()
            level = len(s) - len(s.lstrip("#"))
            text = s[level:].strip()
            in_toc = text.lower().startswith("table of contents") or text.lower().startswith("содержание") or text.lower().startswith("оглавление")
            if level == 1 and first_h1:
                first_h1 = False
                h = doc.add_paragraph()
                h.alignment = WD_ALIGN_PARAGRAPH.CENTER
                r = h.add_run(title or text)
                r.bold = True
                r.font.size = Pt(26)
                if subtitle:
                    sp = doc.add_paragraph()
                    sp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    rr = sp.add_run(subtitle)
                    rr.italic = True
                    rr.font.size = Pt(12)
                i += 1
                continue
            if in_toc:
                i += 1
                continue
            h = doc.add_heading(level=min(level, 4))
            add_inline(h, text)
            i += 1
            continue

        if in_toc:
            i += 1
            continue

        if s.startswith("<details") or s.startswith("</details") or s.startswith("<summary") or s.startswith("<p ") or s.startswith("</p>"):
            # <summary><strong>Windows</strong></summary> → a bold line
            m = re.search(r"<summary>(.*)</summary>", s)
            if m:
                flush()
                p = doc.add_paragraph()
                add_inline(p, re.sub(r"</?strong>", "**", m.group(1)))
            m = re.search(r"<em>(.*)</em>", s)
            if m:
                flush()
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                r = p.add_run(m.group(1))
                r.italic = True
            i += 1
            continue

        if s.startswith("[![") or s == "---" or s == "":
            flush()
            i += 1
            continue

        if s.startswith("|"):
            flush()
            rows = []
            while i < n and src[i].strip().startswith("|"):
                rows.append(src[i])
                i += 1
            add_table(doc, rows)
            continue

        if s.startswith(">"):
            flush()
            quote = []
            while i < n and src[i].strip().startswith(">"):
                q = src[i].strip()[1:].strip()
                if q.startswith("```"):
                    i += 1
                    code = []
                    while i < n and not src[i].strip()[1:].strip().startswith("```"):
                        code.append(src[i].strip()[1:].strip())
                        i += 1
                    quote.append("`" + " ".join(code) + "`")
                elif q:
                    quote.append(q)
                i += 1
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.8)
            add_inline(p, " ".join(quote))
            for r in p.runs:
                r.font.size = Pt(10)
            shade(p, "FFF8E1")
            continue

        m = re.match(r"^(\s*)([-*]|\d+\.)\s+(.*)$", line)
        if m:
            flush()
            indent, marker, text = m.groups()
            style = "List Number" if marker[0].isdigit() else "List Bullet"
            if len(indent) >= 2:
                style += " 2"
            p = doc.add_paragraph(style=style)
            # continuation lines of the same item
            i += 1
            while i < n and src[i].startswith((" " * (len(indent) + 2))) and src[i].strip() and not re.match(r"^\s*([-*]|\d+\.)\s+", src[i]):
                text += " " + src[i].strip()
                i += 1
            add_inline(p, text)
            continue

        para_buf.append(line)
        i += 1

    flush()
    foot = doc.add_paragraph()
    foot.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = foot.add_run("Generated from %s on %s with tools/md2docx.py" % (md_path.replace("\\", "/").split("/")[-1], date.today().isoformat()))
    r.italic = True
    r.font.size = Pt(8.5)
    doc.save(out_path)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    extra = dict(a.split("=", 1) for a in sys.argv[3:] if "=" in a)
    convert(sys.argv[1], sys.argv[2], title=extra.get("title"), subtitle=extra.get("subtitle"))

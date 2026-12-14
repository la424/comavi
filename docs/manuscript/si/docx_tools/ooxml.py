# -*- coding: utf-8 -*-
"""Stdlib OOXML run/paragraph/table helpers shared by the v13.1 builders (no python-docx)."""
import re
from xml.sax.saxutils import escape

SUP = '<w:vertAlign w:val="superscript"/>'
# Typographic tokens rendered as real Word superscripts.
SUP_TOKEN = re.compile(r"(²⁺|ᵃ|ᵇ|⁻[⁰¹²³⁴⁵⁶⁷⁸⁹]+)")
_DIG = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")


def sup_text(tok):
    if tok == "²⁺":
        return "2+"
    if tok in ("ᵃ", "ᵇ"):
        return {"ᵃ": "a", "ᵇ": "b"}[tok]
    return "−" + tok[1:].translate(_DIG)


def plain(s):
    """Text as Word will report it once tokens become superscript runs."""
    return SUP_TOKEN.sub(lambda m: sup_text(m.group(1)), s)


def runs_of(px):
    return re.findall(r"<w:r>.*?</w:r>", px, re.S)


def rpr_of(run):
    m = re.search(r"<w:rPr>.*?</w:rPr>", run, re.S)
    return m.group(0) if m else ""


def sup(rpr):
    return rpr.replace("</w:rPr>", SUP + "</w:rPr>") if rpr else "<w:rPr>" + SUP + "</w:rPr>"


def t(s):
    sp = ' xml:space="preserve"' if s != s.strip() else ""
    return "<w:t%s>%s</w:t>" % (sp, escape(s))


def make_runs(text, rpr):
    out = []
    for tok in SUP_TOKEN.split(text):
        if not tok:
            continue
        if SUP_TOKEN.fullmatch(tok):
            out.append("<w:r>%s%s</w:r>" % (sup(rpr), t(sup_text(tok))))
        else:
            out.append("<w:r>%s%s</w:r>" % (rpr, t(tok)))
    return "".join(out)


def ppr_of(px):
    return px[:px.index("<w:r>")] if "<w:r>" in px else px[:-len("</w:p>")]


def like(template, text):
    """New paragraph with the single-run template's pPr and rPr."""
    rs = runs_of(template)
    assert len(rs) == 1, "template must be single-run"
    return ppr_of(template) + make_runs(text, rpr_of(rs[0])) + "</w:p>"


def like2(template, lead, body):
    """Two-run caption paragraph (bold lead + body) cloned from a two-run template."""
    rs = runs_of(template)
    assert len(rs) == 2, "template must be two-run"
    return ppr_of(template) + make_runs(lead, rpr_of(rs[0])) + make_runs(body, rpr_of(rs[1])) + "</w:p>"


# ---------- tables (same cell XML as the v12.3 manuscript tables and S1 Text tables) ----------
def cell(text, width, fill, sz=17, header=False, bold=False, span=None):
    mar = 90 if header else 65
    tcpr = ('<w:tcPr><w:tcW w:type="dxa" w:w="%d"/>%s<w:shd w:fill="%s"/><w:tcMar><w:top w:w="%d" w:type="dxa"/>'
            '<w:bottom w:w="%d" w:type="dxa"/><w:left w:w="100" w:type="dxa"/><w:right w:w="100" w:type="dxa"/>'
            '</w:tcMar><w:vAlign w:val="center"/></w:tcPr>') % (
        width, '<w:gridSpan w:val="%d"/>' % span if span else "", fill, mar, mar)
    color = "FFFFFF" if header else "2B2D2F"
    rpr = '<w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial"/>%s<w:color w:val="%s"/><w:sz w:val="%d"/></w:rPr>' % (
        "<w:b/>" if (header or bold) else "", color, sz)
    return '<w:tc>%s<w:p><w:pPr><w:spacing w:before="0" w:after="0"/></w:pPr>%s</w:p></w:tc>' % (tcpr, make_runs(text, rpr))


def table(tblpr_from, widths, header, rows, sz=17):
    """tblPr copied verbatim from an existing table; header row navy; subheader tuples ('sub', text);
    data rows banded white / F5F7FA (band restarts after each subheader)."""
    head = tblpr_from[:tblpr_from.index("<w:tblGrid>")]
    grid = "<w:tblGrid>" + "".join('<w:gridCol w:w="%d"/>' % w for w in widths) + "</w:tblGrid>"
    out = ["<w:tr><w:trPr><w:tblHeader/></w:trPr>" + "".join(cell(h, w, "223354", sz, header=True)
                                                             for h, w in zip(header, widths)) + "</w:tr>"]
    band = 0
    for r in rows:
        if isinstance(r, tuple):
            out.append("<w:tr>" + cell(r[1], sum(widths), "EAEEF3", sz, bold=True, span=len(widths)) + "</w:tr>")
            band = 0
        else:
            assert len(r) == len(widths), r
            fill = "FFFFFF" if band % 2 == 0 else "F5F7FA"
            band += 1
            out.append("<w:tr>" + "".join(cell(c, w, fill, sz) for c, w in zip(r, widths)) + "</w:tr>")
    return head + grid + "".join(out) + "</w:tbl>"


def write_docx(src_zip, dst, document_xml, extra=None):
    """Copy every part of src_zip byte for byte (same order, dates, compression) except document.xml."""
    import zipfile
    zin = zipfile.ZipFile(src_zip)
    zout = zipfile.ZipFile(dst, "w")
    for info in zin.infolist():
        data = document_xml.encode("utf-8") if info.filename == "word/document.xml" else zin.read(info.filename)
        if extra and info.filename in extra:
            data = extra[info.filename]
        zi = zipfile.ZipInfo(info.filename, date_time=info.date_time)
        zi.compress_type = info.compress_type
        zi.external_attr = info.external_attr
        zout.writestr(zi, data)
    zout.close()

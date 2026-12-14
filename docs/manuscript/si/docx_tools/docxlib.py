"""Minimal, byte-preserving top-level parser for word/document.xml (stdlib only)."""
import re, html

def split_body(xml):
    b0 = xml.index("<w:body>") + len("<w:body>")
    b1 = xml.index("</w:body>")
    body = xml[b0:b1]
    items, i = [], 0
    while i < len(body):
        m = re.compile(r"<(w:p|w:tbl|w:sectPr|w:bookmarkStart|w:bookmarkEnd)\b").match(body, i)
        if not m:
            raise ValueError("unexpected body content at %d: %r" % (i, body[i:i+80]))
        tag = m.group(1)
        if body[m.end():].startswith("/>") or re.match(r"[^>]*/>", body[m.end():]) and not re.match(r"[^>]*[^/]>", body[m.end():].split("/>")[0] + "x"):
            pass
        # self-closing?
        close_sc = re.compile(r"<%s\b[^>]*/>" % tag).match(body, i)
        if close_sc:
            items.append((tag, body[i:close_sc.end()])); i = close_sc.end(); continue
        # nested-aware scan for matching end tag
        depth, j = 0, i
        pat = re.compile(r"<(/?)%s\b[^>]*?(/?)>" % tag)
        while True:
            t = pat.search(body, j)
            if t.group(1) == "":
                if t.group(2) != "/": depth += 1
            else:
                depth -= 1
            j = t.end()
            if depth == 0: break
        items.append((tag, body[i:j])); i = j
    return xml[:b0], items, xml[b1:]

def ptext(px):
    return html.unescape("".join(re.findall(r"<w:t(?:\s[^>]*)?>([^<]*)</w:t>", px)))

def pstyle(px):
    m = re.search(r'<w:pStyle w:val="([^"]+)"', px); return m.group(1) if m else ""

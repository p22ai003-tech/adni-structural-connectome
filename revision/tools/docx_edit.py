"""Apply tracked-looking edits to a .docx in place (no Word revisions, just colour).

Styles:  blue = added text (dark blue 002060, highlight removed)
         del  = superseded text (red C00000 + strikethrough)
         todo = still needs the authors (yellow highlight, black)

Operations (JSON list), each scoped to the FIRST paragraph whose text contains `find`
(or `para` if given, to disambiguate):
  {"op":"replace",       "find":str, "new":[[style,text],...]}
  {"op":"strike_insert", "find":str, "new":[[style,text],...]}   old text -> red strike, new after it
  {"op":"insert_after",  "find":str, "new":[[style,text],...]}
  {"op":"new_para_after","find":str, "new":[[style,text],...]}   clones the paragraph's pPr
  {"op":"table_row",     "first_cell":str, "cells":[str|null,...]} blue values into cells 2..n
  {"op":"new_ref_before","find":str, "new":[[style,text],...]}   new paragraph BEFORE the matching one
  {"op":"strike_para",   "find":str}                             whole paragraph struck (grey)
  {"op":"table_row_strike", "first_cell":str, ["second_cell":str,] "cells":[str|null,...]}  per cell: old struck, new red
  {"op":"strike_table",  "header":str}                           every run of the table whose first row contains header
"""
import copy, json, shutil, sys, zipfile
from lxml import etree

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
XML = "http://www.w3.org/XML/1998/namespace"
NS = {"w": W}
q = lambda t: "{%s}%s" % (W, t)
BLUE, RED = "FF0000", "808080"  # added = red, superseded = grey strike (user, 2026-10-24)


def run_text(r):
    out = []
    for ch in r:
        tag = etree.QName(ch).localname
        if tag == "t":
            out.append(ch.text or "")
        elif tag == "tab":
            out.append("\t")
        elif tag in ("br", "cr"):
            out.append("\n")
    return "".join(out)


def is_plain(r):
    return all(etree.QName(ch).localname in ("rPr", "t") for ch in r)


def para_runs(p):
    return [r for r in p if etree.QName(r).localname == "r"]


def para_text(p):
    return "".join(run_text(r) for r in para_runs(p))


def set_text(r, text):
    for t in r.findall("w:t", NS):
        r.remove(t)
    t = etree.SubElement(r, q("t"))
    t.text = text
    t.set("{%s}space" % XML, "preserve")


def style_run(r, style):
    rpr = r.find("w:rPr", NS)
    if rpr is None:
        rpr = etree.Element(q("rPr"))
        r.insert(0, rpr)
    for tag in ("highlight", "color", "strike"):
        for e in rpr.findall("w:" + tag, NS):
            rpr.remove(e)
    if style == "blue":
        c = etree.SubElement(rpr, q("color")); c.set(q("val"), BLUE)
    elif style == "del":
        etree.SubElement(rpr, q("strike"))
        c = etree.SubElement(rpr, q("color")); c.set(q("val"), RED)
    elif style == "todo":
        h = etree.SubElement(rpr, q("highlight")); h.set(q("val"), "yellow")
    # rPr children must stay in schema order: keep it simple by moving color/strike/highlight
    # to the end, which Word accepts for these elements in practice.


def make_run(template, text, style):
    r = etree.Element(q("r"))
    if template is not None and template.find("w:rPr", NS) is not None:
        r.append(copy.deepcopy(template.find("w:rPr", NS)))
    set_text(r, text)
    style_run(r, style)
    return r


def split_at(p, pos):
    """Ensure a run boundary at character offset `pos` of the paragraph; return run index after it."""
    off = 0
    for i, r in enumerate(para_runs(p)):
        t = run_text(r); n = len(t)
        if off == pos:
            return r
        if off < pos < off + n:
            if not is_plain(r):
                raise ValueError("cannot split a non-plain run")
            k = pos - off
            r2 = copy.deepcopy(r)
            set_text(r, t[:k]); set_text(r2, t[k:])
            r.addnext(r2)
            return r2
        off += n
    return None  # pos == end of paragraph


def span_runs(p, start, end):
    first = split_at(p, start)
    split_at(p, end)
    runs, off = [], 0
    for r in para_runs(p):
        n = len(run_text(r))
        if off >= start and off + n <= end and n:
            runs.append(r)
        off += n
    return runs


def find_para(paras, needle, scope=None, exact=False):
    for p in paras:
        t = para_text(p)
        if exact:
            if t.strip() == needle:
                return p
            continue
        if needle in t and (scope is None or scope in t):
            return p
    raise KeyError("not found: %r" % needle[:80])


def apply(doc, ops, log):
    body = doc.find("w:body", NS)
    for op in ops:
        paras = list(body.iter(q("p")))
        kind = op["op"]
        try:
            if kind == "table_row":
                for tr in body.iter(q("tr")):
                    cells = tr.findall("w:tc", NS)
                    if cells and "".join(cells[0].itertext()).strip().startswith(op["first_cell"]):
                        for tc, val in zip(cells[1:], op["cells"]):
                            if val is None:
                                continue
                            p = tc.find(".//w:p", NS); runs = para_runs(p)
                            tmpl = runs[0] if runs else None
                            for r in runs:
                                p.remove(r)
                            p.append(make_run(tmpl, val, "blue"))
                        log.append(("ok", kind, op["first_cell"]))
                        break
                else:
                    raise KeyError(op["first_cell"])
                continue
            if kind == "table_row_strike":       # old cell text struck (grey), new value added in red, per cell
                ctext = lambda c: "".join(c.itertext()).strip()
                for tr in body.iter(q("tr")):
                    cells = tr.findall("w:tc", NS)
                    if cells and ctext(cells[0]).startswith(op["first_cell"]) and (
                            op.get("second_cell") is None or (len(cells) > 1 and ctext(cells[1]) == op["second_cell"])):
                        for tc, val in zip(cells, op["cells"]):
                            if val is None:
                                continue
                            p = tc.find(".//w:p", NS); runs = para_runs(p)
                            tmpl = runs[0] if runs else None
                            if "".join(run_text(r) for r in runs).strip() == val.strip():
                                continue                     # unchanged value: leave it as it is
                            if any(run_text(r).strip() for r in runs):
                                for r in runs:
                                    style_run(r, "del")
                                p.append(make_run(tmpl, " " + val, "blue"))
                            else:
                                p.append(make_run(tmpl, val, "blue"))
                        log.append(("ok", kind, op["first_cell"]))
                        break
                else:
                    raise KeyError(op["first_cell"])
                continue
            if kind == "strike_table":               # every run of the table whose first row contains `header`
                for tbl in body.iter(q("tbl")):
                    first = tbl.find("w:tr", NS)
                    if first is not None and op["header"] in "".join(first.itertext()):
                        for r in tbl.iter(q("r")):
                            style_run(r, "del")
                        log.append(("ok", kind, op["header"])); break
                else:
                    raise KeyError(op["header"])
                continue
            p = find_para(paras, op["find"], op.get("para"), op.get("exact", False))
            text = para_text(p)
            if kind == "strike_para":                # the whole paragraph becomes superseded text
                for r in para_runs(p):
                    style_run(r, "del")
                log.append(("ok", kind, op["find"][:60])); continue
            if kind in ("new_para_after", "new_ref_before"):
                np_ = etree.Element(q("p"))
                if p.find("w:pPr", NS) is not None:
                    np_.append(copy.deepcopy(p.find("w:pPr", NS)))
                tmpl = para_runs(p)[0] if para_runs(p) else None
                for style, t in op["new"]:
                    np_.append(make_run(tmpl, t, style))
                (p.addnext if kind == "new_para_after" else p.addprevious)(np_)
                log.append(("ok", kind, op["find"][:60])); continue
            s = text.index(op["find"]); e = s + len(op["find"])
            runs = span_runs(p, s, e)
            if not runs:
                raise ValueError("empty span")
            tmpl = runs[0]
            new_runs = [make_run(tmpl, t, st) for st, t in op.get("new", [])]
            if kind == "replace":
                anchor = runs[-1]
                for nr in reversed(new_runs):
                    anchor.addnext(nr)
                for r in runs:
                    p.remove(r)
            elif kind == "strike_insert":
                for r in runs:
                    style_run(r, "del")
                anchor = runs[-1]
                for nr in reversed(new_runs):
                    anchor.addnext(nr)
            elif kind == "insert_after":
                anchor = runs[-1]
                for nr in reversed(new_runs):
                    anchor.addnext(nr)
            log.append(("ok", kind, op["find"][:60]))
        except Exception as ex:  # keep going, report at the end
            log.append(("FAIL", kind, "%s :: %s" % (op.get("find", op.get("first_cell", ""))[:60], ex)))


RPR_ORDER = ["rStyle", "rFonts", "b", "bCs", "i", "iCs", "caps", "smallCaps", "strike", "dstrike", "outline",
             "shadow", "emboss", "imprint", "noProof", "snapToGrid", "vanish", "webHidden", "color", "spacing",
             "w", "kern", "position", "sz", "szCs", "highlight", "u", "effect", "bdr", "shd", "fitText",
             "vertAlign", "rtl", "cs", "em", "lang", "eastAsianLayout", "specVanish", "oMath", "rPrChange"]


def normalise_rpr(doc):
    """Word rejects rPr children out of schema order; sort every rPr (stable for unknown tags)."""
    rank = {t: i for i, t in enumerate(RPR_ORDER)}
    n = 0
    for rpr in doc.iter(q("rPr")):
        kids = list(rpr)
        order = sorted(kids, key=lambda e: rank.get(etree.QName(e).localname, len(rank)))
        if order != kids:
            for e in kids:
                rpr.remove(e)
            for e in order:
                rpr.append(e)
            n += 1
    return n


def main(path, ops_path):
    import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import iit_chain
    iit_chain.assert_work_copy(path)     # never edits a Word file in place: iit_chain.py work-copy, then publish
    ops = json.load(open(ops_path))
    zin = zipfile.ZipFile(path)
    doc = etree.fromstring(zin.read("word/document.xml"))
    log = []
    apply(doc, ops, log)
    print("rPr reordered:", normalise_rpr(doc))
    tmp = path + ".tmp"
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for item in zin.infolist():
            data = zin.read(item.filename)
            if item.filename == "word/document.xml":
                data = etree.tostring(doc, xml_declaration=True, encoding="UTF-8", standalone=True)
            zout.writestr(item, data)
    zin.close()
    shutil.move(tmp, path)
    for row in log:
        print(*row, sep="  |  ")
    fails = sum(1 for r in log if r[0] == "FAIL")
    print("ops:", len(log), "failed:", fails)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

"""Colour-marked edits on a Word file, for review by eye.

Removed text: red, struck through. Modified text: the old wording struck through in purple, followed by the new wording in
purple. Added text: green. Nothing else in the file changes: untouched paragraphs keep their XML byte for byte, and every
other part of the package is copied unchanged (checked by verify()).

Edits are given per paragraph (located by a substring that occurs in exactly one paragraph of the original, or by '=' +
the paragraph's full text). Positions are computed on the paragraph's original text and applied from the end backwards, so
edits in one paragraph never see each other's insertions.
"""
import copy
import re
import zipfile
from pathlib import Path

from lxml import etree

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
XMLNS = "http://www.w3.org/XML/1998/namespace"
q = lambda t: "{%s}%s" % (W, t)
RED, PURPLE, GREEN = "FF0000", "7030A0", "00B050"
RPR_ORDER = ["rStyle", "rFonts", "b", "bCs", "i", "iCs", "caps", "smallCaps", "strike", "dstrike", "outline", "shadow", "emboss",
             "imprint", "noProof", "snapToGrid", "vanish", "webHidden", "color", "spacing", "w", "kern", "position", "sz", "szCs",
             "highlight", "u", "effect", "bdr", "shd", "fitText", "vertAlign", "rtl", "cs", "em", "lang", "eastAsianLayout",
             "specVanish", "oMath"]


def need(c, m):
    if not c:
        raise SystemExit("CHECK FAILED: " + m)


def _put(rpr, el):
    """insert el into rPr at its schema position (replacing an element of the same name)"""
    name = etree.QName(el).localname
    for old in rpr.findall(q(name)):
        rpr.remove(old)
    k = RPR_ORDER.index(name)
    pos = len(rpr)
    for i, ch in enumerate(rpr):
        ln = etree.QName(ch).localname
        if ln in RPR_ORDER and RPR_ORDER.index(ln) > k:
            pos = i
            break
    rpr.insert(pos, el)


def _style_run(r, color, strike):
    rpr = r.find(q("rPr"))
    if rpr is None:
        rpr = etree.Element(q("rPr"))
        r.insert(0, rpr)
    for tag in ("strike", "dstrike"):
        for e in rpr.findall(q(tag)):
            rpr.remove(e)
    c = etree.Element(q("color"))
    c.set(q("val"), color)
    _put(rpr, c)
    if strike:
        _put(rpr, etree.Element(q("strike")))


class Marked:
    def __init__(self, path):
        self.path = Path(path)
        z = zipfile.ZipFile(path)
        self.names = z.namelist()
        self.infos = {n: z.getinfo(n) for n in self.names}
        self.files = {n: z.read(n) for n in self.names}
        self.doc = etree.fromstring(self.files["word/document.xml"])
        self.orig_doc = etree.fromstring(self.files["word/document.xml"])
        self.P = list(self.doc.iter(q("p")))
        self.orig_text = [self.ptxt(p) for p in self.P]
        self.orig_xml = [etree.tostring(p) for p in self.P]
        self.plan = {}                     # paragraph index -> list of edits
        self.new_pars = []                 # (after index, text, template index)
        self.log = []

    # -------------------------------------------------------------------------------------------- text
    @staticmethod
    def runs(p):
        return [r for r in p.iter(q("r"))]

    @staticmethod
    def rtxt(r):
        out = []
        for ch in r:
            if ch.tag == q("t"):
                out.append(ch.text or "")
            elif ch.tag == q("tab"):
                out.append("\t")
        return "".join(out)

    def ptxt(self, p):
        return "".join(self.rtxt(r) for r in self.runs(p))

    def text_runs(self, p):
        out, pos = [], 0
        for r in self.runs(p):
            t = self.rtxt(r)
            out.append((r, pos, pos + len(t)))
            pos += len(t)
        return out

    # -------------------------------------------------------------------------------------------- planning
    def find(self, key):
        if key.startswith("="):
            hits = [i for i, t in enumerate(self.orig_text) if t.strip() == key[1:]]
        else:
            hits = [i for i, t in enumerate(self.orig_text) if key in t]
        need(len(hits) == 1, f"{len(hits)} paragraphs match key {key[:90]!r}")
        return hits[0]

    def _span(self, i, s, pre="", post=""):
        t = self.orig_text[i]
        k = pre + s + post
        need(t.count(k) == 1, f"{t.count(k)} occurrences of {k[:90]!r} in paragraph {t[:70]!r}")
        a = t.index(k) + len(pre)
        return a, a + len(s)

    def rep(self, fid, key, old, new, why="", pre="", post=""):
        i = self.find(key); a, b = self._span(i, old, pre, post)
        self.plan.setdefault(i, []).append(("rep", a, b, new)); self.log.append((fid, i, "Modified", old, new, why))

    def dele(self, fid, key, old, why="", pre="", post=""):
        i = self.find(key); a, b = self._span(i, old, pre, post)
        self.plan.setdefault(i, []).append(("del", a, b, "")); self.log.append((fid, i, "Removed", old, "", why))

    def add(self, fid, key, after, new, why="", before=None):
        i = self.find(key)
        if before is not None:
            a, _ = self._span(i, before); pos = a
        else:
            _, pos = self._span(i, after)
        self.plan.setdefault(i, []).append(("add", pos, pos, new)); self.log.append((fid, i, "Added", "", new, why))

    def add_par(self, fid, after_key, text, template_key=None, why=""):
        i = self.find(after_key)
        tpl = self.find(template_key) if template_key else i
        self.new_pars.append((i, text, tpl)); self.log.append((fid, i, "Added paragraph", "", text, why))

    # -------------------------------------------------------------------------------------------- applying
    def _split(self, p, off):
        for r, a, b in self.text_runs(p):
            if a < off < b:
                kids = [etree.QName(c).localname for c in r]
                need(all(k in ("rPr", "t", "lastRenderedPageBreak") for k in kids) and kids.count("t") == 1,
                     f"cannot split run with {kids}")
                t = self.rtxt(r)
                r2 = copy.deepcopy(r)
                for e in r2.findall(q("lastRenderedPageBreak")):
                    r2.remove(e)
                r.find(q("t")).text = t[:off - a]; r.find(q("t")).set("{%s}space" % XMLNS, "preserve")
                r2.find(q("t")).text = t[off - a:]; r2.find(q("t")).set("{%s}space" % XMLNS, "preserve")
                r.addnext(r2)
                return

    def _new_run(self, text, ref, color):
        r = etree.Element(q("r"))
        rp = ref.find(q("rPr")) if ref is not None else None
        if rp is not None:
            r.append(copy.deepcopy(rp))
        _style_run(r, color, False)
        t = etree.SubElement(r, q("t")); t.text = text; t.set("{%s}space" % XMLNS, "preserve")
        return r

    @staticmethod
    def _place_after(anchor, new):
        par = anchor.getparent()
        if par.tag == q("hyperlink") and anchor is par.findall(q("r"))[-1]:
            par.addnext(new)                   # never inside a link
        else:
            anchor.addnext(new)

    def apply(self):
        for i, edits in self.plan.items():
            p = self.P[i]
            spans = sorted([(a, b) for k, a, b, _ in edits if k != "add"])
            for (a1, b1), (a2, b2) in zip(spans, spans[1:]):
                need(b1 <= a2, f"overlapping edits in paragraph {self.orig_text[i][:60]!r}")
            # descending position; at equal position the range is marked first, so an insertion there lands before it
            for kind, a, b, new in sorted(edits, key=lambda e: (e[1], 0 if e[0] == "add" else 1), reverse=True):
                if kind == "add":
                    self._split(p, a)
                    prev = [r for r, x, y in self.text_runs(p) if y == a and y > x]
                    if prev:
                        self._place_after(prev[-1], self._new_run(new, prev[-1], GREEN))
                    else:
                        nxt = [r for r, x, y in self.text_runs(p) if x == a and y > x][0]
                        nxt.addprevious(self._new_run(new, nxt, GREEN))
                    continue
                self._split(p, a); self._split(p, b)
                cov = [r for r, x, y in self.text_runs(p) if x >= a and y <= b and y > x]
                need(cov and "".join(self.rtxt(r) for r in cov) == self.orig_text[i][a:b], "run cover mismatch")
                for r in cov:
                    _style_run(r, RED if kind == "del" else PURPLE, True)
                if kind == "rep":
                    self._place_after(cov[-1], self._new_run(new, cov[-1], PURPLE))
        # new paragraphs (after their anchor, in the order given)
        for i, text, tpl in sorted(self.new_pars, key=lambda x: x[0], reverse=True):
            src = self.P[tpl]
            np_ = etree.Element(q("p"))
            ppr = src.find(q("pPr"))
            if ppr is not None:
                np_.append(copy.deepcopy(ppr))
            ref = next((r for r in self.runs(src) if self.rtxt(r)), None)
            np_.append(self._new_run(text, ref, GREEN))
            self.P[i].addnext(np_)

    # -------------------------------------------------------------------------------------------- checks
    def verify(self):
        """original text recoverable from every paragraph; final text holds every new text; untouched paragraphs identical"""
        P2 = list(self.doc.iter(q("p")))
        orig_ids = {id(p) for p in self.P}
        kept = [p for p in P2 if id(p) in orig_ids]
        need(len(kept) == len(self.P), "paragraph count")

        def color(r):
            c = r.find(f"{q('rPr')}/{q('color')}")
            return c.get(q("val")) if c is not None else None

        def struck(r):
            return r.find(f"{q('rPr')}/{q('strike')}") is not None

        n_same = 0
        for k, p in enumerate(kept):
            rs = self.runs(p)
            before = "".join(self.rtxt(r) for r in rs if not (color(r) == GREEN or (color(r) == PURPLE and not struck(r))))
            need(before == self.orig_text[k], f"original text not recoverable in {self.orig_text[k][:70]!r}")
            if k not in self.plan:
                need(etree.tostring(p) == self.orig_xml[k], f"untouched paragraph changed: {self.orig_text[k][:70]!r}")
                n_same += 1
            else:
                after = "".join(self.rtxt(r) for r in rs if not struck(r))
                for kind, a, b, new in self.plan[k]:
                    if new:
                        need(new in after, f"new text missing: {new[:60]!r}")
        added = [p for p in P2 if id(p) not in orig_ids]
        need(len(added) == len(self.new_pars), "added paragraph count")
        for p in added:
            need(all(color(r) == GREEN for r in self.runs(p)), "added paragraph not all green")
        # the original contained no coloured or struck text, so the marks are unambiguous
        for r in self.orig_doc.iter(q("r")):
            need(r.find(f"{q('rPr')}/{q('color')}") is None and r.find(f"{q('rPr')}/{q('strike')}") is None,
                 "the original already has coloured or struck text")
        return dict(paragraphs=len(self.P), untouched=n_same, edited=len(self.plan), added_paragraphs=len(added))

    def final_text(self):
        def keep(r):
            return r.find(f"{q('rPr')}/{q('strike')}") is None
        return ["".join(self.rtxt(r) for r in self.runs(p) if keep(r)) for p in self.doc.iter(q("p"))]

    def write(self, out):
        out = Path(out)
        need(not out.exists(), f"{out.name} exists; never overwrite a Word file")
        self.files["word/document.xml"] = etree.tostring(self.doc, xml_declaration=True, encoding="UTF-8", standalone=True)
        with zipfile.ZipFile(out, "x", zipfile.ZIP_DEFLATED) as z:
            for n in self.names:
                z.writestr(self.infos[n], self.files[n])
        zo, zn = zipfile.ZipFile(self.path), zipfile.ZipFile(out)
        need(zo.namelist() == zn.namelist(), "package parts differ")
        for n in zo.namelist():
            if n != "word/document.xml":
                need(zo.read(n) == zn.read(n), f"part changed: {n}")

    # -------------------------------------------------------------------------------------------- location labels
    def where(self, i):
        heads = []
        for k in range(i, -1, -1):
            p = self.P[k]
            s = p.find(f"{q('pPr')}/{q('pStyle')}")
            if s is not None and s.get(q("val")).lower().startswith("heading"):
                heads.append(self.orig_text[k].strip()); break
        t = self.orig_text[i].strip()
        s = self.P[i].find(f"{q('pPr')}/{q('pStyle')}")
        if s is not None and s.get(q("val")).lower().startswith("heading"):
            return f"Heading “{t}”"
        if i < 12 and not heads:
            return "Title page"
        m = re.match(r"^(Figure|Table) (\d+)\.", t)
        if m:
            return f"{m.group(1)} {m.group(2)} caption"
        sec = heads[0] if heads else "Front matter"
        words = " ".join(t.split()[:6])
        return f"{sec} — paragraph beginning “{words}…”"

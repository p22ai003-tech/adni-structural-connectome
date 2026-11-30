"""Second round on the authors' edited manuscript: format the inserted length-trend table as Table 4 in the style of the other
tables, renumber the later tables, cite the new table, and carry the renumbering (and the DKT slopes the table relies on) into the
Supplementary Information.

    python -I it7_rev4.py <n>

Inputs (read-only): docs/iit_dipanjan/Manuscript_ImagingNeuroscience_marked_rev3_m.docx (the authors' file) and
iteration_7_changes/Supplementary_Information_marked.docx. Outputs: iteration7_drafts/Manuscript_ImagingNeuroscience_marked_rev4_<n>.docx
and Supplementary_Information_marked_rev2_<n>.docx.

Pages 1 to 18 of the authors' file do not change: every body element before the paragraph that starts "Treating length as
continuous" is byte-identical, and so is the part of that paragraph that sits on page 18 (before its rendered page break).
Marks as before: purple = modified (old struck, new after it), green = added.
"""
import copy
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from lxml import etree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from it7_mark import GREEN, PURPLE, XMLNS, Marked, _style_run, need, q

U = Path("/home/ec2-user/exp/docs/iit_dipanjan")
MS_IN = U / "Manuscript_ImagingNeuroscience_marked_rev3_m.docx"
SI_IN = U / "iteration_7_changes/Supplementary_Information_marked.docx"
OUT = U / "iteration7_drafts"
DKT = Path("/data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/scan/phase5/dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv")
W14 = "{http://schemas.microsoft.com/office/word/2010/wordml}"
if len(sys.argv) != 2 or not sys.argv[1].isdigit():
    sys.exit(__doc__)
N = sys.argv[1]


def color(r):
    c = r.find(f"{q('rPr')}/{q('color')}")
    return c.get(q("val")) if c is not None else None


def struck(r):
    return r.find(f"{q('rPr')}/{q('strike')}") is not None


def ptext(e):
    return "".join(t.text or "" for t in e.iter(q("t")))


class Tracked(Marked):
    """Marked, for a file that already carries marks: it remembers the runs it creates, so the check can tell them apart."""
    def __init__(self, path):
        super().__init__(path)
        self.created = set()

    def _new_run(self, text, ref, color_):
        r = super()._new_run(text, ref, color_)
        self.created.add(r)
        return r

    def rep_at(self, fid, i, a, b, new, why=""):
        self.plan.setdefault(i, []).append(("rep", a, b, new))
        self.log.append((fid, i, "Modified", self.orig_text[i][a:b], new, why))

    def live_flags(self, i):
        """per character of the original paragraph text: True where the run is struck through"""
        out = []
        for r in self.runs(self.P[i]):
            out += [struck(r)] * len(self.rtxt(r))
        return out

    def check(self, removed=(), appended=()):
        alive = {id(p) for p in self.doc.iter(q("p"))}
        same = 0
        for k, p in enumerate(self.P):
            if k in removed:
                need(id(p) not in alive, "a replaced paragraph is still present"); continue
            need(id(p) in alive, f"paragraph lost: {self.orig_text[k][:70]!r}")
            rs = self.runs(p)
            before = "".join(self.rtxt(r) for r in rs if r not in self.created)
            need(before == self.orig_text[k], f"original text not recoverable: {self.orig_text[k][:70]!r}")
            for r in rs:
                if r in self.created:
                    need(color(r) in (GREEN, PURPLE) and not struck(r), "a new run is not marked")
            if k in self.plan or k in appended:
                after = "".join(self.rtxt(r) for r in rs if not struck(r))
                for kind, a, b, new in self.plan.get(k, []):
                    need(new in after, f"new text missing: {new[:60]!r}")
                    old = [r for r in rs if r not in self.created and struck(r) and color(r) == PURPLE]
                    need(old, "replaced text not struck in purple")
            else:
                need(etree.tostring(p) == self.orig_xml[k], f"untouched paragraph changed: {self.orig_text[k][:70]!r}")
                same += 1
        return same

    def renumber(self, fid, start, pattern, mapping, why):
        """mark every live (not struck) match of pattern's group 1 in paragraphs from index start on; returns the matches"""
        hits = []
        for i in range(start, len(self.P)):
            t = self.orig_text[i]
            fl = None
            for m in re.finditer(pattern, t):
                fl = fl or self.live_flags(i)
                a, b = m.span(1)
                if any(fl[a:b]):
                    continue
                self.rep_at(fid, i, a, b, mapping[m.group(1)], why)
                hits.append((i, t[max(0, a - 45):b + 25]))
        return hits


# ---------------------------------------------------------------------------------------------------- new XML built from templates
def strip_ids(e):
    for x in e.iter():
        for a in [a for a in x.attrib if a.startswith(W14)]:
            del x.attrib[a]
    for br in list(e.iter(q("lastRenderedPageBreak"))):
        br.getparent().remove(br)
    return e


def set_jc(p, jc):
    ppr = p.find(q("pPr"))
    if ppr is None:
        ppr = etree.Element(q("pPr")); p.insert(0, ppr)
    for x in ppr.findall(q("jc")):
        ppr.remove(x)
    el = etree.Element(q("jc")); el.set(q("val"), jc)
    rpr = ppr.find(q("rPr"))
    rpr.addprevious(el) if rpr is not None else ppr.append(el)


def one_run_par(tpl_p, texts, jc=None):
    """a copy of tpl_p (paragraph and run formatting) holding the given texts, one per template run, all green"""
    p = strip_ids(copy.deepcopy(tpl_p))
    rs = p.findall(q("r"))
    need(len(rs) >= len(texts), "template paragraph has too few runs")
    for r in rs[len(texts):]:
        p.remove(r)
    for r, s in zip(rs, texts):
        for t in r.findall(q("t"))[1:]:
            r.remove(t)
        t = r.find(q("t")); t.text = s; t.set("{%s}space" % XMLNS, "preserve")
        _style_run(r, GREEN, False)
    if jc:
        set_jc(p, jc)
    return p


def build_table(tpl_tbl, header, rows, widths, align):
    """a table with the template's table, row and cell properties: header row, body rows, last row (bottom rule); green text"""
    trs = tpl_tbl.findall(q("tr"))
    need(len(trs) >= 3, "template table needs a header, a body and a last row")
    need(len(header) == len(widths) == len(align) and all(len(r) == len(widths) for r in rows), "table shape")
    t = etree.Element(q("tbl"))
    t.append(copy.deepcopy(tpl_tbl.find(q("tblPr"))))
    t.find(f"{q('tblPr')}/{q('tblW')}").set(q("w"), str(sum(widths)))
    g = etree.SubElement(t, q("tblGrid"))
    for w in widths:
        etree.SubElement(g, q("gridCol")).set(q("w"), str(w))

    def row(src, cells):
        tr = etree.SubElement(t, q("tr"))
        if src.find(q("trPr")) is not None:
            tr.append(copy.deepcopy(src.find(q("trPr"))))
        tcs = src.findall(q("tc"))
        for txt, w, jc in zip(cells, widths, align):
            tc = strip_ids(copy.deepcopy(tcs[0] if jc == "left" else tcs[1]))
            tcw = tc.find(f"{q('tcPr')}/{q('tcW')}"); tcw.set(q("w"), str(w)); tcw.set(q("type"), "dxa")
            ps = tc.findall(q("p"))
            need(len(ps) == 1, "template cell has one paragraph")
            ps[0].getparent().replace(ps[0], one_run_par(ps[0], [txt], jc))
            tr.append(tc)

    row(trs[0], header)
    for k, r in enumerate(rows):
        row(trs[-1] if k == len(rows) - 1 else trs[1], r)
    return t


def all_green(e):
    rs = list(e.iter(q("r")))
    return bool(rs) and all(color(r) == GREEN and not struck(r) for r in rs)


# =========================================================================================================== manuscript
M = Tracked(MS_IN)
body = M.doc.find(q("body"))
kids = list(body)
start = next(i for i, ch in enumerate(kids) if ch.tag == q("p") and ptext(ch).startswith("Treating length as continuous"))
frozen = [etree.tostring(ch) for ch in kids[:start]]
lp = kids[start]
need(sum(1 for _ in lp.iter(q("lastRenderedPageBreak"))) == 1, "one rendered page break in the length paragraph")
cut = next(k for k, ch in enumerate(lp) if ch.find(q("lastRenderedPageBreak")) is not None)
page18_part = [etree.tostring(ch) for ch in lp[:cut]]
n18 = len("".join(ptext(ch) for ch in lp[:cut]))
need(ptext(lp)[:n18].endswith("MD and RD effects were larger "), "page 18 ends mid-sentence")
p_start = next(i for i, p in enumerate(M.P) if p is lp)

# 1. cite the new table; the sentence also has to cover the DKT slopes that survive correction
OLD = "the slopes that survived correction, limbic MD and RD, favoured shorter connections."
NEW = ("every slope that survived correction was an MD or RD slope favouring shorter connections: limbic with AAL3, and "
       "whole-brain and limbic in CN versus AD with DKT (Table 4; Supplementary Table S34).")
M.rep("Table 4 cited", "Treating length as continuous (Fig. 4", OLD, NEW,
      "The new Table 4 is cited; with DKT, MD and RD slopes in CN versus AD also survive correction (whole brain and limbic)")
need(M.orig_text[p_start].index(OLD) > n18, "the changed sentence is on page 19")

# 2. renumber the later tables (captions and citations); struck wording and the new table's own caption stay as they are
cap_pi = next(i for i, t in enumerate(M.orig_text) if t.startswith("Table 4. Direction"))
hits = M.renumber("Renumbering", p_start, r"(?<!Supplementary )\bTables? ([4-7])\b(?!\. Direction)",
                  {"4": "5", "5": "6", "6": "7", "7": "8"}, "A new Table 4 was inserted in Section 3.3")
need(all(i != cap_pi for i, _ in hits), "the new caption is not renumbered")
need(len(hits) == 9, f"renumbered {len(hits)} table numbers (expected 9)")
M.apply()

# 3. the inserted table, formatted like Table 3 (caption, three-rule table, note)
kids = list(body)
cap_i = next(i for i, ch in enumerate(kids) if ch is M.P[cap_pi])
old_tbl = kids[cap_i + 1]
need(old_tbl.tag == q("tbl"), "the inserted table follows its caption")
removed = {cap_pi} | {i for i, p in enumerate(M.P) if any(p is x for x in old_tbl.iter(q("p")))}
rows = [[ptext(c) for c in tr.findall(q("tc"))] for tr in old_tbl.findall(q("tr"))]
need(len(rows) == 8 and all(len(r) == 7 for r in rows), "inserted table shape")
t3 = next(i for i, ch in enumerate(kids) if ch.tag == q("p") and ptext(ch).startswith("Table 3. Short"))
need(kids[t3 + 1].tag == q("tbl") and ptext(kids[t3 + 2]).startswith("Mean absolute Cliff"), "Table 3 layout")
cap = one_run_par(kids[t3], ["Table 4. ", "Direction of the length trends across analyses (primary sample)."])
tbl = build_table(kids[t3 + 1], rows[0], rows[1:], [1800, 880, 1060, 1250, 1100, 1560, 1376],
                  ["left", "left", "left", "center", "center", "left", "left"])
NOTE = ("Slope: rank-based change in Cliff's δ per doubling of edge length, with δ signed so that positive values indicate "
        "abnormality in the later group; a negative slope means larger effects on shorter connections and a positive slope larger "
        "effects on longer connections. Ranges and counts are over the measures listed and the three contrasts (CN–MCI, CN–AD, "
        "MCI–AD); Direction counts the slopes of that sign. p, permutation test; q, Benjamini–Hochberg over the 12 slope tests "
        "of each region and analysis (four measures in three contrasts). Primary sample (CN 316, MCI 176, AD 97), adjusted for "
        "age, sex and education. Distance between region centres: Supplementary Table S26 and Supplementary Fig. S4; each "
        "participant's mean streamline length with AAL3: Supplementary Table S43; DKT: Supplementary Table S34 and "
        "Supplementary Fig. S8.")
note = one_run_par(kids[t3 + 2], [NOTE])
kids[cap_i].getparent().replace(kids[cap_i], cap)
old_tbl.getparent().replace(old_tbl, tbl)
tbl.addnext(note)

# --- checks
kids2 = list(body)
for k, x in enumerate(frozen):
    need(etree.tostring(kids2[k]) == x, f"body element {k} (pages 1 to 18) changed")
need([etree.tostring(ch) for ch in kids2[start][:cut]] == page18_part, "the page 18 part of the length paragraph changed")
for e in (cap, tbl, note):
    need(all_green(e), "new table parts are green")
same = M.check(removed=removed)
fin = "\n".join(M.final_text())
caps = re.findall(r"^Table (\d)\. ", fin, flags=re.M)
need(caps == [str(k) for k in range(1, 9)], f"table captions in the final text: {caps}")
first = []
for m in re.finditer(r"(?<!Supplementary )\bTables? (\d)\b(?!\. )", fin):
    if int(m.group(1)) not in first:
        first.append(int(m.group(1)))
need(first == list(range(1, 9)), f"tables are first cited in the order {first}")
out_ms = OUT / f"Manuscript_ImagingNeuroscience_marked_rev4_{N}.docx"
M.write(out_ms)
print(f"manuscript: {len(M.P)} paragraphs, {same} byte-identical, {len(M.plan)} edited, {len(removed)} replaced (old table) -> {out_ms.name}")
for i, ctx in hits:
    print(f"   renumbered P{i:04d}: ...{ctx}")

# =========================================================================================================== supplementary
S = Tracked(SI_IN)
si_hits = S.renumber("Renumbering", 0, r"(?<!Supplementary )\bTable (7)\b", {"7": "8"}, "Main-text Table 7 is now Table 8")
S.apply()

# DKT slopes as panel (e) of Supplementary Table S34
d = pd.read_csv(DKT)


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p)
    r = p[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(r, 1); return out


def sg(x):
    s = f"{x:+.4f}" if abs(x) < 0.001 else f"{x:+.3f}"
    return s.replace("-", "−")


def pf(x):
    return "< 0.001" if x < 0.001 else f"{x:.3f}"


srows, vals = [], {}
for reg in ("Whole brain", "Limbic"):
    x = d[d.region == reg].copy()
    need(len(x) == 12, f"{reg}: 12 slope tests")
    x["q"] = bh(x.I_delta_p.values)
    for ct in ("CN-MCI", "CN-AD", "MCI-AD"):
        for ms in ("MD", "AxD", "RD", "FA"):
            r = x[(x.contrast == ct) & (x.measure == ms)].iloc[0]
            vals[(reg, ct, ms)] = r
            srows.append([reg, ct.replace("-", "–"), ms, f"{sg(r.I_delta)} [{sg(r.I_delta_lo)}, {sg(r.I_delta_hi)}]",
                          pf(r.I_delta_p), pf(r.q), f"{sg(r.lmm_coef)} ({pf(r.lmm_p)})"])
# what the main text and Table 4 say about DKT must follow from these rows
wb = {k: v for k, v in vals.items() if k[0] == "Whole brain"}
mdrd = [v for k, v in wb.items() if k[2] in ("MD", "RD")]
fax = [v for k, v in wb.items() if k[2] in ("FA", "AxD")]
need(sg(min(v.I_delta for v in mdrd)) == "−0.052" and sg(max(v.I_delta for v in mdrd)) == "−0.024", "Table 4 DKT MD/RD range")
need(sum(v.I_delta_p < 0.05 for v in mdrd) == 5 and all(v.I_delta < 0 for v in mdrd), "Table 4 DKT MD/RD: 6 negative, 5 with p < 0.05")
need(sg(min(v.I_delta for v in fax)) == "−0.029" and sg(max(v.I_delta for v in fax)) == "+0.006", "Table 4 DKT FA/AxD range")
need(sum(v.I_delta < 0 for v in fax) == 4 and not any(v.I_delta_p < 0.05 for v in fax), "Table 4 DKT FA/AxD: 4 of 6 negative, none p < 0.05")
surv = sorted((k[0], k[1], k[2]) for k, v in vals.items() if v.q < 0.05)
need(surv == [("Limbic", "CN-AD", "MD"), ("Limbic", "CN-AD", "RD"), ("Whole brain", "CN-AD", "MD"), ("Whole brain", "CN-AD", "RD")],
     f"DKT slopes surviving correction: {surv}")
need(all(vals[k].I_delta < 0 for k in surv), "DKT survivors favour shorter connections")
need(f"{vals[('Whole brain', 'CN-AD', 'MD')].q:.3f}" == "0.039" and f"{vals[('Whole brain', 'CN-AD', 'RD')].q:.3f}" == "0.006", "Table 4 DKT q")
need(sum(v.lmm_p < 0.05 for v in wb.values()) == 8 and all(v.lmm_coef < 0 for v in wb.values() if v.lmm_p < 0.05),
     "main text: mixed-model interaction p < 0.05 in 8 of 12 whole-brain tests, all negative")

sk = list(S.doc.find(q("body")))
di = next(i for i, ch in enumerate(sk) if ch.tag == q("p") and ptext(ch).startswith("(d) Exception edges, short minus long"))
d_tbl, d_note = sk[di + 1], sk[di + 2]
need(d_tbl.tag == q("tbl") and ptext(d_note).startswith("(a) Primary analysis (C2) under each variant"), "S34 layout")
lab = one_run_par(sk[di], ["(e) Length slopes with the DKT parcellation"])
s_tbl = build_table(d_tbl, ["Region", "Contrast", "Measure", "Rank-based slope [95% CI]", "p (permutation)", "q (BH)",
                            "Mixed model: interaction (p)"], srows, [1250, 900, 800, 2300, 1300, 1188, 1900],
                    ["left", "center", "center", "center", "center", "center", "center"])
d_tbl.addnext(lab)
lab.addnext(s_tbl)
NOTE_E = (" (e) Length slopes with the DKT parcellation, computed as in Supplementary Table S26 but with edge length = each "
          "participant's mean streamline length (ten bins at the control deciles), because no MNI atlas of DKT was available: "
          "rank-based slope of Cliff's δ per doubling of length with its 95% subject-level bootstrap interval, its permutation p, "
          "Benjamini–Hochberg q over the 12 slope tests of each region, and the mixed model's diagnosis × length interaction "
          "(control-SD units per doubling) with its p. Signed as in Supplementary Table S26: negative = shorter edges more "
          "affected. Primary sample (CN 316, MCI 176, AD 97), adjusted for age, sex and education. q < 0.05: MD and RD in CN–AD, "
          f"whole brain ({pf(vals[('Whole brain', 'CN-AD', 'MD')].q)} and {pf(vals[('Whole brain', 'CN-AD', 'RD')].q)}) and "
          f"limbic ({pf(vals[('Limbic', 'CN-AD', 'MD')].q)} and {pf(vals[('Limbic', 'CN-AD', 'RD')].q)}). Supplementary Fig. S8 "
          "plots the slopes.")
last = d_note.findall(q("r"))[-1]
last.addnext(S._new_run(NOTE_E, last, GREEN))
note_pi = next(i for i, p in enumerate(S.P) if p is d_note)
for e in (lab, s_tbl):
    need(all_green(e), "new panel is green")
si_same = S.check(appended={note_pi})
sfin = "\n".join(S.final_text())
need(not re.search(r"(?<!Supplementary )\bTable 7\b", sfin), "a live reference to main-text Table 7 is left")
need(len(re.findall(r"(?<!Supplementary )\bTable 8\b", sfin)) == len(si_hits), "every renumbered reference reads Table 8")
need(len(si_hits) >= 15, f"renumbered {len(si_hits)} references in the Supplementary Information")
out_si = OUT / f"Supplementary_Information_marked_rev2_{N}.docx"
S.write(out_si)
print(f"supplement: {len(S.P)} paragraphs, {si_same} byte-identical, {len(si_hits)} references 7 -> 8, S34(e) {len(srows)} rows -> {out_si.name}")
for i, ctx in si_hits:
    print(f"   P{i:04d}: ...{ctx}")

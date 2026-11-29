"""Iteration 5 (labels at scan) — additions to the revised manuscript (_8) that are not text edits: the new Table 7 (Phase 4) after
the struck old one, and the six revised figures (Phase 6, redrawn on labels at scan: chain.P(6)/fig_ms*_it5.png) after the old figure
pages, all in red; old figure labels are marked as superseded. Run after docx_edit.py has applied chain.P(7)/ops_it5.json.
Iteration-5 copy of tools/iteration4/it4_ms_post.py; changes: reads chain.P(7)/ms_post_it5.json (written by it5_ms_text.py) instead
of ms_post_it4.json; refuses to run outside run_it5_chain.sh (P7 must be the iteration-5 folder); before saving, the red (new) text of
the finished working copy is checked with it5_set.check_text (identifiers, gendered pronouns, the wording rules) and for Phase 7b /
Phase 8 / within-site wording (Sir's own text and the struck grey text are exempt); everything else is unchanged.
Iteration-4 history:
Fix round of 6 Nov: Table 7, the new rows of Tables 1 and 5 and the figure order come from <root>/phase7/ms_post_it4.json
(written by it4_ms_text.py from the chain's tables); the word counts on the title page are recounted from the finished live
text; double spaces left where struck and new text meet are reduced to one."""
import sys as _sys; from pathlib import Path as _Path; _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
_sys.path.insert(0, str(_Path(__file__).resolve().parent))          # it5_set
import iit_chain as chain; chain.boot()      # IIT_ROOT and the chain settings; no effect when IIT_ROOT is unset
import copy, json, re, sys
from pathlib import Path
from docx import Document
from docx.shared import Pt, RGBColor, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

if len(sys.argv) < 2: raise SystemExit("usage: it4_ms_post.py <working copy>")
chain.assert_work_copy(sys.argv[1])     # never edits a Word file in place
D = Path(sys.argv[1])
N = json.load(open(chain.P(7) / "numbers.json")); RED = RGBColor(0xFF, 0, 0); GREY = RGBColor(0x80, 0x80, 0x80)
if "iteration5_docs" not in str(chain.P(7)):
    raise SystemExit(f"it5_ms_post.py runs only through tools/iteration5/run_it5_chain.sh (P7 {chain.P(7)})")
POST = json.load(open(chain.P(7) / "ms_post_it5.json"))
doc = Document(D); body = doc.element.body
sg = lambda x: f"{x:+.3f}".replace("-", "−")


def red_par(text, bold=False, italic=False, size=None, align=None):
    p = doc.add_paragraph(); r = p.add_run(text); r.font.color.rgb = RED; r.bold = bold; r.italic = italic
    if size: r.font.size = Pt(size)
    if align: p.alignment = align
    return p


def after(anchor_el, els):
    for el in els:
        anchor_el.addnext(el); anchor_el = el
    return anchor_el


def is_struck(r):
    rpr = r.find(qn("w:rPr"))
    if rpr is None: return False
    s = rpr.find(qn("w:strike"))
    return s is not None and s.get(qn("w:val")) not in ("0", "false")


def run_text(r):
    return "".join((t.text or "") if t.tag == qn("w:t") else "\t" if t.tag == qn("w:tab") else "" for t in r)


def live_text(p_el):
    return "".join(run_text(r) for r in p_el.iter(qn("w:r")) if not is_struck(r))


def set_cell_red(tc, text, bold=None):
    """replace a copied cell's content by one red run (the first run's format kept, strike removed)"""
    ps = tc.findall(qn("w:p"))
    for extra in ps[1:]: tc.remove(extra)
    p = ps[0]; runs = p.findall(qn("w:r")); tmpl = copy.deepcopy(runs[0]) if runs else None
    for r in runs: p.remove(r)
    for r in list(p):
        if r.tag != qn("w:pPr"): p.remove(r)
    r = tmpl if tmpl is not None else p.makeelement(qn("w:r"), {})
    for ch in list(r):
        if ch.tag != qn("w:rPr"): r.remove(ch)
    rpr = r.find(qn("w:rPr"))
    if rpr is None: rpr = r.makeelement(qn("w:rPr"), {}); r.insert(0, rpr)
    for tag in ("w:strike", "w:color", "w:highlight"):
        for e in rpr.findall(qn(tag)): rpr.remove(e)
    if bold is not None:
        for e in rpr.findall(qn("w:b")): rpr.remove(e)
    c = rpr.makeelement(qn("w:color"), {qn("w:val"): "FF0000"}); rpr.append(c)
    t = r.makeelement(qn("w:t"), {}); t.text = text; t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve"); r.append(t)
    p.append(r)


def add_row_after(tbl, after_tr, cells):
    new = copy.deepcopy(after_tr)
    for tc, val in zip(new.findall(qn("w:tc")), cells):
        set_cell_red(tc, val)
    after_tr.addnext(new)
    return new


def first_cell_live(tr):
    tcs = tr.findall(qn("w:tc"))
    return " ".join(live_text(p) for p in tcs[0].iter(qn("w:p"))).strip() if tcs else ""


# ---------------- new Table 7
note = next(p for p in doc.paragraphs if p.text.startswith("One-vs-rest Extra Trees model."))
T7 = POST["table7"]
hdr = T7["header"]
t = doc.add_table(rows=1, cols=len(hdr)); t.style = doc.tables[0].style
for i, h in enumerate(hdr):
    r = t.rows[0].cells[i].paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(8); r.font.color.rgb = RED
for vals in T7["rows"]:
    cells = t.add_row().cells
    for i, x in enumerate(vals):
        r = cells[i].paragraphs[0].add_run(x); r.font.size = Pt(8); r.font.color.rgb = RED
cap = red_par(T7["title"], bold=True)
nt = red_par(T7["note"], size=9)
after(note._p, [cap._p, t._tbl, nt._p])

# ---------------- Table 1: new rows (ADNI-4, education, the primary sample's demographics)
t1 = next((tb for tb in doc.tables if any("ADNI-2 protocol, n" in first_cell_live(tr) for tr in tb._tbl.findall(qn("w:tr")))), None)
if t1 is None: raise SystemExit("Table 1 not found")
for anchor_txt, cells in POST["table1_rows"]:
    trs = t1._tbl.findall(qn("w:tr"))
    anc = next((tr for tr in trs if first_cell_live(tr).endswith(anchor_txt) or first_cell_live(tr) == anchor_txt), None)
    if anc is None: raise SystemExit(f"Table 1 row not found: {anchor_txt}")
    add_row_after(t1._tbl, anc, cells)
# ---------------- Table 5: the further core edges expressed in every participant
if POST["table5_extra"]:
    t5 = next((tb for tb in doc.tables if "Participants (%)" in " ".join(live_text(p) for p in tb._tbl.findall(qn("w:tr"))[0].iter(qn("w:p")))), None)
    if t5 is None: raise SystemExit("Table 5 not found")
    last = t5._tbl.findall(qn("w:tr"))[-1]
    for cells in POST["table5_extra"]:
        last = add_row_after(t5._tbl, last, cells)

# ---------------- revised figures after the old figure pages
labels = [p for p in doc.paragraphs if p.text.strip() in {f"Figure {k}." for k in range(1, 10)}]
for p in labels:
    k = int(p.text.strip().split()[1].rstrip("."))
    r = p.add_run(f" [superseded: moves to the supplement as Fig. S{k}; the revised figures are at the end]" if k <= 2 else
                  f" [superseded: see the revised Figure {k} at the end]" if k <= 6 else " [removed in the revision]")
    r.font.color.rgb = RED; r.font.size = Pt(9)
FIGS = [tuple(x) for x in POST["figures"]]
els = [red_par("Revised figures (replace Figures 1–9; legends in the Figure captions section)", bold=True)._p]
for png, lab in FIGS:
    doc.add_picture(str(chain.P(6) / png), width=Cm(16)); doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    els += [doc.paragraphs[-1]._p, red_par(lab, bold=True)._p]
anchor = labels[-1]._p if labels else doc.paragraphs[-1]._p
after(anchor, els)
# ---------------- references cited by the revised methods: new entries (red), each placed by its alphabetical neighbour
NEW_REFS = [   # (anchor entry start, "before"/"after", entry text)
    ("Andersson JLR, Sotiropoulos SN.", "before", "Andersson JLR, Skare S, Ashburner J. How to correct susceptibility distortions in spin-echo echo-planar images: "
     "Application to diffusion tensor imaging. NeuroImage. 2003:20:870–888. https://doi.org/10.1016/S1053-8119(03)00336-7"),
    ("Babiloni C,", "before", "Andersson JLR, Graham MS, Zsoldos E, Sotiropoulos SN. Incorporating outlier detection and replacement into a "
     "non-parametric framework for movement and distortion correction of diffusion MR images. NeuroImage. 2016:141:556–572. "
     "https://doi.org/10.1016/j.neuroimage.2016.06.058"),
    ("Babiloni C,", "before", "Avants BB, Epstein CL, Grossman M, Gee JC. Symmetric diffeomorphic image registration with cross-correlation: "
     "Evaluating automated labeling of elderly and neurodegenerative brain. Med Image Anal. 2008:12:26–41. https://doi.org/10.1016/j.media.2007.06.004"),
    ("Hughes CP,", "before", "Fortin JP, Parker D, Tunç B, Watanabe T, Elliott MA, Ruparel K, Roalf DR, Satterthwaite TD, Gur RC, Gur RE, et al. "
     "Harmonization of multi-site diffusion tensor imaging data. NeuroImage. 2017:161:149–170. https://doi.org/10.1016/j.neuroimage.2017.08.047"),
    ("Hughes CP,", "before", "Greve DN, Fischl B. Accurate and robust brain image alignment using boundary-based registration. NeuroImage. "
     "2009:48:63–72. https://doi.org/10.1016/j.neuroimage.2009.06.060"),
    ("Hughes CP,", "before", "Henschel L, Conjeti S, Estrada S, Diers K, Fischl B, Reuter M. FastSurfer – A fast and accurate deep learning based "
     "neuroimaging pipeline. NeuroImage. 2020:219:117012. https://doi.org/10.1016/j.neuroimage.2020.117012"),
    ("Kellner E,", "before", "Johnson WE, Li C, Rabinovic A. Adjusting batch effects in microarray expression data using empirical Bayes methods. "
     "Biostatistics. 2007:8:118–127. https://doi.org/10.1093/biostatistics/kxj037"),
    ("López-Sanz D,", "before", "Klein A, Tourville J. 101 labeled brain images and a consistent human cortical labeling protocol. Front Neurosci. "
     "2012:6:171. https://doi.org/10.3389/fnins.2012.00171"),
    ("López-Sanz D,", "before", "Li X, Morgan PS, Ashburner J, Smith J, Rorden C. The first step for neuroimaging data analysis: DICOM to NIfTI "
     "conversion. J Neurosci Methods. 2016:264:47–56. https://doi.org/10.1016/j.jneumeth.2016.03.001"),
    ("Morris JC.", "before", "Mohs RC, Knopman D, Petersen RC, Ferris SH, Ernesto C, Grundman M, Sano M, Bieliauskas L, Geldmacher D, Clark C, et al. "
     "Development of cognitive instruments for use in clinical trials of antidementia drugs: Additions to the Alzheimer's Disease Assessment "
     "Scale that broaden its scope. Alzheimer Dis Assoc Disord. 1997:11 Suppl 2:S13–S21. https://doi.org/10.1097/00002093-199700112-00003"),
    ("Pierpaoli C,", "before", "Pfeffer RI, Kurosaki TT, Harrah CH, Chance JM, Filos S. Measurement of functional activities in older adults in the "
     "community. J Gerontol. 1982:37:323–329. https://doi.org/10.1093/geronj/37.3.323"),
    ("Smith RE, Tournier JD, Calamante F, Connelly A. Anatomically", "before", "Schilling KG, Blaber J, Huo Y, Newton A, Hansen C, Nath V, Shafer AT, "
     "Williams O, Resnick SM, Rogers B, et al. Synthesized b0 for diffusion distortion correction (Synb0-DisCo). Magn Reson Imaging. "
     "2019:64:62–70. https://doi.org/10.1016/j.mri.2019.05.008"),
    # fix round 4: the prediction permutation test is the Smith procedure of this paper (not Freedman and Lane 1983, which permutes the
    # residuals of the outcome); placed after Wheeler-Kingshott, before Yeo
    ("Yeo BTT,", "before", "Winkler AM, Ridgway GR, Webster MA, Smith SM, Nichols TE. Permutation inference for the general linear model. "
     "NeuroImage. 2014:92:381–397. https://doi.org/10.1016/j.neuroimage.2014.01.060"),
]
_pr = doc.paragraphs
_ir = next((i for i, p in enumerate(_pr) if p.text.strip() == "References"), None)
if _ir is not None:
    _ie = next((i for i in range(_ir + 1, len(_pr)) if _pr[i].text.strip() in ("Tables", "Figure captions")), len(_pr))
    _refs = _pr[_ir + 1:_ie]
    have = {p.text.strip()[:60] for p in _refs}
    for anchor, where, text in NEW_REFS:
        if text[:60] in have:
            continue
        ap = next((p for p in _refs if p.text.strip().startswith(anchor)), None)
        if ap is None:
            raise SystemExit(f"reference anchor not found: {anchor}")
        el = copy.deepcopy(ap._p)
        for r in list(el):
            if r.tag != el.tag.replace("}p", "}pPr"):
                el.remove(r)
        from docx.text.paragraph import Paragraph
        np_ = Paragraph(el, ap._parent); run = np_.add_run(text); run.font.color.rgb = RED
        if ap.runs:
            run.font.name, run.font.size = ap.runs[0].font.name, ap.runs[0].font.size
        (ap._p.addprevious if where == "before" else ap._p.addnext)(el)
    print("references added:", sum(1 for a, w, t in NEW_REFS if t[:60] not in have))

# ---------------- references: strike entries no longer cited in the live text; list citations without an entry
from docx.enum.text import WD_COLOR_INDEX
paras = doc.paragraphs
live = lambda p: "".join(r.text for r in p.runs if not r.font.strike)
i_ref = next((i for i, p in enumerate(paras) if p.text.strip() == "References"), None)
if i_ref is not None:
    i_end = next((i for i in range(i_ref + 1, len(paras)) if (paras[i].style is not None and paras[i].style.name.startswith("Heading")) or paras[i].text.strip() in ("Tables", "Figure captions")), len(paras))
    body_txt = " ".join(live(p) for i, p in enumerate(paras) if not (i_ref < i < i_end))
    body_txt += " " + " ".join(live(cp) for t in doc.tables for row in t.rows for c in row.cells for cp in c.paragraphs)
    keys, struck = set(), []
    for p in paras[i_ref + 1:i_end]:
        t = p.text.strip()
        if not t or all(r.font.strike for r in p.runs if r.text.strip()): continue
        head = t.split(",")[0].split(".")[0]; toks = head.split()
        surname = " ".join(toks[:-1]) if len(toks) > 1 else head
        ym = re.search(r"[.?]\s((?:19|20)\d{2})[:;.]", t)
        if not ym: continue
        year = ym.group(1); keys.add((surname.split()[-1], year))
        cited = re.search(rf"{re.escape(surname)}(?: et al\.| and [A-Z][\w'’\-]+(?: [A-Z][\w'’\-]+)?)?,? {year}", body_txt)
        if not cited:
            for r in p.runs:
                r.font.strike = True; r.font.color.rgb = GREY
            struck.append(f"{surname} {year}")
    cites = set(re.findall(r"(?<![\w\-])([A-ZÀ-Ý][\w'’\-]+)(?: et al\.| and [A-ZÀ-Ý][\w'’\-]+)? ((?:19|20)\d{2})\b", body_txt))
    missing = sorted({f"{a} {y}" for a, y in cites if (a, y) not in keys and a.split("-")[-1] not in {k[0].split("-")[-1] for k in keys if k[1] == y}
                      and a not in ("ADNI", "Table", "Figure", "Fig", "Supplementary")})
    if "Andersson et al. 2016" in body_txt and not any(p.text.startswith("Andersson JLR, Graham") for p in paras[i_ref + 1:i_end]):
        missing.append("Andersson et al. 2016 (eddy outlier replacement; not the Andersson and Sotiropoulos 2016 entry)")
    hp = paras[i_ref]
    if missing:
        r = hp.add_run(" [references to add: " + "; ".join(missing) + "]"); r.font.highlight_color = WD_COLOR_INDEX.YELLOW
    print(f"references: {len(struck)} uncited struck ({'; '.join(struck)}); {len(missing)} cited without an entry")


# ---------------- single spaces where struck and new text meet (live text only; edited paragraphs only)
def tidy_spaces(p_el):
    runs = [r for r in p_el.iter(qn("w:r"))]
    edited = any(is_struck(r) for r in runs) or any((r.find(qn("w:rPr")) is not None and r.find(qn("w:rPr")).find(qn("w:color")) is not None
                                                     and r.find(qn("w:rPr")).find(qn("w:color")).get(qn("w:val")) == "FF0000") for r in runs)
    if not edited: return 0
    n, prev = 0, ""                 # prev: the live text so far
    for r in runs:
        if is_struck(r): continue
        for t in r.findall(qn("w:t")):
            s = t.text or ""
            if not s: continue
            if (prev == "" or prev.endswith(" ")) and s.startswith(" "):
                s2 = s.lstrip(" ")
                if s2 != s: n += 1; t.text = s2; s = s2
            while "  " in s:
                s = s.replace("  ", " "); t.text = s; n += 1
            prev += s
    # no trailing space at the end of an edited paragraph's live text
    for r in reversed(runs):
        if is_struck(r): continue
        ts = [t for t in r.findall(qn("w:t")) if t.text]
        if not ts: continue
        if ts[-1].text.endswith(" ") and ts[-1].text.strip():
            ts[-1].text = ts[-1].text.rstrip(" "); n += 1
        break
    return n


n_sp = sum(tidy_spaces(p) for p in body.iter(qn("w:p")))
print("spaces tidied at struck/new junctions:", n_sp)


# ---------------- title page: abstract and main-text word counts from the finished live text
def is_heading(p): return p.style is not None and p.style.name.startswith("Heading")


paras = doc.paragraphs
idx = lambda txt: next(i for i, p in enumerate(paras) if is_heading(p) and live(p).strip() == txt)
words = lambda p: len(live(p).split())
i_abs, i_int, i_lim, i_ack = idx("Abstract"), idx("Introduction"), idx("Limitations"), idx("Acknowledgments")
i_kw = next(i for i in range(i_abs + 1, len(paras)) if live(paras[i]).strip().startswith("Key words"))
n_abs = sum(words(p) for p in paras[i_abs + 1:i_kw])
n_main = sum(words(p) for p in paras[i_int + 1:i_lim] if not is_heading(p))
n_all = sum(words(p) for p in paras[i_int + 1:i_ack] if not is_heading(p))
wp = next(p for p in paras if live(p).strip().startswith("Word counts:"))


def strike_insert_in(p, old, new):
    """strike the live occurrence of `old` in paragraph p (grey) and add `new` after it in red"""
    p_el = p._p; runs = [r for r in p_el.findall(qn("w:r"))]
    txt, spans = "", []
    for r in runs:
        s = run_text(r); spans.append((len(txt), len(txt) + len(s), r)); txt += s
    pos = None
    for m in re.finditer(re.escape(old), txt):        # the occurrence in live (not struck) runs
        if not any(a <= m.start() < b and is_struck(r) for a, b, r in spans): pos = m.start(); break
    if pos is None: return False
    end = pos + len(old)

    def split(at):
        for a, b, r in [(a, b, r) for a, b, r in spans]:
            if a < at < b:
                k = at - a; ts = r.findall(qn("w:t"))
                if len(ts) != 1: return
                r2 = copy.deepcopy(r); ts[0].text = (ts[0].text or "")[:k]; r2.findall(qn("w:t"))[0].text = (r2.findall(qn("w:t"))[0].text or "")[k:]
                for t_ in (ts[0], r2.findall(qn("w:t"))[0]): t_.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
                r.addnext(r2); return
    split(pos); runs = [r for r in p_el.findall(qn("w:r"))]
    txt, spans = "", []
    for r in runs:
        s = run_text(r); spans.append((len(txt), len(txt) + len(s), r)); txt += s
    split(end); runs = [r for r in p_el.findall(qn("w:r"))]
    txt, spans = "", []
    for r in runs:
        s = run_text(r); spans.append((len(txt), len(txt) + len(s), r)); txt += s
    inside = [r for a, b, r in spans if a >= pos and b <= end and b > a]
    if not inside: return False
    for r in inside:
        rpr = r.find(qn("w:rPr"))
        if rpr is None: rpr = r.makeelement(qn("w:rPr"), {}); r.insert(0, rpr)
        for tag in ("w:strike", "w:color", "w:highlight"):
            for e in rpr.findall(qn(tag)): rpr.remove(e)
        rpr.append(rpr.makeelement(qn("w:strike"), {})); rpr.append(rpr.makeelement(qn("w:color"), {qn("w:val"): "808080"}))
    nr = copy.deepcopy(inside[-1]); rpr = nr.find(qn("w:rPr"))
    for tag in ("w:strike", "w:color"):
        for e in rpr.findall(qn(tag)): rpr.remove(e)
    rpr.append(rpr.makeelement(qn("w:color"), {qn("w:val"): "FF0000"}))
    for ch in list(nr):
        if ch.tag != qn("w:rPr"): nr.remove(ch)
    tt = nr.makeelement(qn("w:t"), {}); tt.text = new; tt.set("{http://www.w3.org/XML/1998/namespace}space", "preserve"); nr.append(tt)
    inside[-1].addnext(nr)
    return True


m_abs = re.search(r"abstract, ([\d,]+) words", live(wp)); m_main = re.search(r"\(Introduction to Discussion\), ([\d,]+) words", live(wp))
ok1 = m_abs is not None and strike_insert_in(wp, f"{m_abs.group(1)} words", f"{n_abs:,} words")
ok2 = m_main is not None and strike_insert_in(wp, f"{m_main.group(1)} words", f"{n_main:,} words ({n_all:,} including Limitations and Conclusion)")
if not (ok1 and ok2):
    r = wp.add_run(" [update the abstract and main-text word counts]"); r.font.highlight_color = WD_COLOR_INDEX.YELLOW
print(f"word counts: abstract {n_abs}, main text {n_main} ({n_all} with Limitations and Conclusion)" + ("" if ok1 and ok2 else "  [NOT REPLACED]"))
if n_abs > 200: print(f"WARNING: abstract has {n_abs} words (Cerebral Cortex: at most 200)")


# ---------------- iteration 5: the red (new) text of the finished copy, checked before saving (Sir's text and struck text exempt)
def red_runs_text():
    out = []
    for p_el in body.iter(qn("w:p")):
        t = ""
        for r in p_el.iter(qn("w:r")):
            rpr = r.find(qn("w:rPr")); c = rpr.find(qn("w:color")) if rpr is not None else None
            if c is not None and c.get(qn("w:val")) == "FF0000" and not is_struck(r):
                t += run_text(r)
        if t.strip():
            out.append(t)
    return out


import it5_set
_red = red_runs_text()
_bad = it5_set.check_text(_red, "manuscript (red text)")
_bad += [f"Phase 7b / Phase 8 / within-site wording: {t[:120]!r}" for t in _red
         if re.search(r"within[- ]site|one truth|deciding analysis|Phase 7|Phase 8|network specificity|prognos|HC3", t, re.I)]
if _bad:
    raise SystemExit("IT5 RED-TEXT GUARD (finished copy): " + " | ".join(_bad[:12]))
print(f"red text checked: {len(_red)} paragraphs with new text, no identifier, pronoun, wording-rule or Phase 7b/8 hit")
doc.save(D); print("table 7 and", len(FIGS), "figures added to", D.name)

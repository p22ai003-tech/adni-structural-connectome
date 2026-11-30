"""Iteration 5 'latest' manuscript _8 (11 Nov 2026): builds Cerebral_Cortex_Manuscript_ADNI_Connectome_8_it5L_ms_<n>.docx from the
user's reviewed manuscript (iteration_5_Reviewed/Cerebral_Cortex_Manuscript_ADNI_Connectome_8.docx, read-only template), at XML
level (lxml on the zip), keeping the template's formatting, layout, styles, fonts and section order. New or changed text is red
(FF0000), as in the template; deleted text is removed (no strike).

    python -I it5L_ms.py <n>      (tools/.venv; writes iteration5_latest_drafts/..._it5L_ms_<n>.docx; refuses an existing name)

What it applies (sources read at build time; every typed number is asserted against its source):
  - audit_manuscript8: the struck runs (S001-S201), the old struck Table 7 with its caption and footnote (C01), the stray
    'Revised figures ...' line (C02), the page break inside the Figure 6 block (C03), the trailing space of the Table 6 footnote
    (C06), the ADNI data statement restored (C04, user decision 2; restores the Jack et al. 2008 citation, X01), 'Use of AI tools'
    restored (C05, user decision 3), the eight comparison passages M01-M08 replaced by the auditor's neutral text (user decision 1;
    M08 = Fig. 5 redrawn without the earlier-analysis row), the 3-million-streamline numbers (O01-O04, O06 via Supplementary v8;
    O05 Fig. 1 redrawn with the 3M subset), Table 1 row labels '(pooled sample)' (T01), the word counts recounted (W01);
  - audit_supp_p6 S-44 ('for every continuous score (CDR >= 0.5: p = 0.770)') and S-45 (Supplementary Table S29 cited for the
    confound controls only);
  - CANONICAL.md: (a) the all-edge quartile short - long statistic = Phase 2's stored values (Table 3, the first length sentence,
    Fig. 5 and its legend), (b) the PHC count with its sample, (c) five confound controls with C7 reported separately, (e)9
    'p >= 0.199';
  - the factual and consistency items that the final Phase 1-4 'latest' reports list as not yet in _8 (coordinator, 11 Nov): the
    DMN FA MCI-AD limits (Phase 1), the two-stage mixed model and the limbic / without-flagged-sessions length sentences (Phase 2),
    the split-sample support rule, the pooled MCI-AD matched-edge sentence and the full core list in Supplementary Table S43
    (Phase 3), the within-group and without-flagged-sessions cognition results, the Discussion and Limitations sentences (Phase 4).
    Items that are Sir's decisions are left out (SMC handling, within-site wording, H5/H6 wording, the main PHC version with its
    Methods sentence and two Table 7 rows, the Table 6 near-cut-off mark);
  - the 3-million-streamline text with the act3m checker's four points (only CN-AD stated as excluding zero; MCI-AD 'includes
    zero with most bootstrap seeds'; one 3M core = the label-free 177 edges, Dice 0.924 -> 0.92; the CN-AD coverage change near
    the cut-off at 10M);
  - Figures 1 and 5 replaced by iteration5_latest/figures/phase6/fig_ms1_design_it5L.png and fig_ms5_srlr_it5L.png with their
    legends from figure_legends_it5L.json (Phase 6 'latest'); the 'not repeated in the primary sample' clauses on the per-network
    exception burden dropped (the thesis's Appendix A now gives a primary-sample analysis).
  - round 2 (coordinator, 11 Nov): the factual items that the Phase 5 'latest' report (Section 4) lists as not yet in _8 (the
    tracking-limit method step, the DKT limbic network size and mixed-model count, the streamline-count core overlap, core coverage
    under every weight and atlas, the matched-edge result with counts and DKT, the count-weight MCI-AD interval, FA at MCI-AD without
    the flagged sessions), in that report's Section 5 wording, every number recomputed from the re-run's files.
No participant or image identifiers are read into the document."""
import sys, os, re, io, json, copy, hashlib, zipfile
from pathlib import Path
from lxml import etree
import numpy as np
import pandas as pd
from PIL import Image

U = Path("/home/ec2-user/exp/docs/iit_dipanjan")
TEMPLATE = U / "iteration_5_Reviewed/Cerebral_Cortex_Manuscript_ADNI_Connectome_8.docx"
BUILD = U / "iteration_5/Cerebral_Cortex_Manuscript_ADNI_Connectome_8.docx"          # our rc3 build (C04, C05 text)
OUTDIR = Path(os.environ.get("IT5L_MS_DEVDIR") or U / "iteration5_latest_drafts")
STEM = "Cerebral_Cortex_Manuscript_ADNI_Connectome_8_it5L_ms_"
CH = Path("/data/derivatives/recipe_v4/chains")
SCAN = CH / "act10m_r2/phase1to5_dxscan/scan"; SCANF = CH / "act10m_noflag_r2/phase1to5_dxscan/scan"
S3M = CH / "act3m/phase1to5_dxscan/scan"
CORE3M = CH / "act3m/phase3/results/core_edges_uniform_v3.csv"; CORE10M = CH / "act10m_r2/phase3/results/core_edges_uniform_v3.csv"
FIG = CH / "act10m_r2/iteration5_latest/figures/phase6"
RC3 = CH / "act10m_r2/iteration5_docs/phase6"
if len(sys.argv) != 2 or not sys.argv[1].isdigit(): raise SystemExit("usage: it5L_ms.py <n>")
OUT = OUTDIR / f"{STEM}{sys.argv[1]}.docx"
if OUT.exists(): raise SystemExit(f"refusing to overwrite {OUT}")
if not (FIG / "READY_it5L.json").is_file(): raise SystemExit("figures not READY (figures/phase6/READY_it5L.json)")
LOG = []
def log(*a): s = " ".join(str(x) for x in a); LOG.append(s); print(s)
def need(c, m):
    if not c: raise SystemExit("CHECK FAILED: " + m)

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"; XMLNS = "http://www.w3.org/XML/1998/namespace"
q = lambda t: "{%s}%s" % (W, t)
NSA = {"a": "http://schemas.openxmlformats.org/drawingml/2006/main", "wp": "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
       "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships", "w": W}
M = "−"
mn = lambda s: s.replace("-", M)
f3 = lambda x: mn(f"{x:.3f}")
s3 = lambda x: mn(f"{x:+.3f}")
def s3g(x):                                     # signed, 3 decimals, more when it would print 0.000
    for d in range(3, 7):
        s = f"{x:+.{d}f}"
        if float(s) != 0: return mn(s)
    return mn(f"{x:+.6f}")
def qf(x):                                      # q / p: 3 decimals; below 0.001 as 'a.b×10⁻ⁿ'
    if x >= 0.001: return f"{x:.3f}"
    m, e = f"{x:.1e}".split("e"); sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m}×10{('-' + str(int(e[1:]))).translate(sup)}"
def ci_t(d, lo, hi): return f"{s3g(d)}, 95% CI {s3g(lo)} to {s3g(hi)}"
grp = lambda d: f"CN {d['CN']}, MCI {d['MCI']}, AD {d['AD']}"

# ================================================================================================= sources
cn = lambda nt, code: next(v for k, v in nt.items() if k.split()[0] == code and k.endswith(" n"))
NT = json.load(open(SCAN / "phase1/condition_notes.json")); NT3 = json.load(open(S3M / "phase1/condition_notes.json"))
N2, N2_3M = cn(NT, "C2"), cn(NT3, "C2")
need(N2 == {"CN": 316, "MCI": 176, "AD": 97} and N2_3M == N2, f"primary n {N2}, 3M {N2_3M}")
E = pd.read_csv(SCAN / "phase1/effects_long.csv", float_precision="round_trip"); E["c"] = E.condition.str.split().str[0]
E3 = pd.read_csv(S3M / "phase1/effects_long.csv", float_precision="round_trip"); E3["c"] = E3.condition.str.split().str[0]
def eff(d, c, f, ct): r = d[(d.c == c) & (d.feature == f) & (d.contrast == ct)]; need(len(r) == 1, f"{c} {f} {ct}"); return r.iloc[0]
KEY = [("WB|Limbic|AxD", "CN-MCI"), ("WB|Salience_VAN|AxD", "CN-MCI"), ("WB|Limbic|AxD", "CN-AD"), ("WB|DMN|FA", "MCI-AD"),
       ("TR|Limbic|LR-MD", "CN-MCI"), ("TR|Limbic|SR-AxD", "CN-AD"), ("TR|Limbic|SR-AxD", "MCI-AD"), ("EX|Limbic|LRexc-MD", "CN-MCI"),
       ("EX|DMN|SRexc-RD", "CN-AD"), ("EX|Frontoparietal|SRexc-AxD", "MCI-AD"), ("COV|core|coverage", "CN-MCI"),
       ("COV|core|coverage", "CN-AD"), ("COV|core|coverage", "MCI-AD")]
dd = {(f, ct): (eff(E, "C2", f, ct), eff(E3, "C2", f, ct)) for f, ct in KEY}
sign_kept = sum(np.sign(a.delta) == np.sign(b.delta) for a, b in dd.values())
chg = {k: abs(b.delta - a.delta) for k, (a, b) in dd.items()}
kmax = max(chg, key=chg.get); net_max = max(v for k, v in chg.items() if k[0].startswith(("WB|", "TR|")))
need(sign_kept == 13 and kmax == ("COV|core|coverage", "CN-MCI") and f"{chg[kmax]:.3f}" == "0.091" and f"{net_max:.3f}" == "0.007",
     f"3M key effects: sign {sign_kept}, max {kmax} {chg[kmax]:.4f}, network {net_max:.4f}")
cov = {ct: dd[("COV|core|coverage", ct)] for ct in ("CN-MCI", "CN-AD", "MCI-AD")}
sig_change = [ct for ct, (a, b) in cov.items() if (a.q < 0.05) != (b.q < 0.05)]
need(sig_change == ["CN-MCI", "CN-AD"] and 0.04 <= cov["CN-AD"][0].q <= 0.06, f"3M coverage significance changes {sig_change}")
others = [k for k, (a, b) in dd.items() if k[0] != "COV|core|coverage" and (a.q < 0.05) != (b.q < 0.05)]
need(not others, f"other key effects change significance at 3M: {others}")
S1_3 = pd.read_csv(S3M / "phase1/sr_lr_summary.csv", float_precision="round_trip"); S1_3["c"] = S1_3.condition.str.split().str[0]
ex3 = {ct: S1_3[(S1_3.c == "C2") & (S1_3.kind == "EX") & (S1_3.contrast == ct)].iloc[0] for ct in ("CN-MCI", "CN-AD", "MCI-AD")}
need(ex3["CN-AD"].ci_hi < -0.005 and ex3["MCI-AD"].ci_hi < 0 and abs(ex3["MCI-AD"].ci_hi) <= 0.005,
     "3M exception-edge intervals: CN-AD robustly below zero, MCI-AD near the cut-off (seed-fragile, independent check)")
need((int(ex3["CN-AD"].n_first), int(ex3["CN-AD"].n_second)) == (316, 97), "3M CN-AD n")
th3 = pd.read_csv(S3M / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
th10 = pd.read_csv(SCAN / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
need((f"{th3.short_max_mm:.1f}", f"{th3.long_min_mm:.1f}") == ("44.7", "83.1") and (f"{th10.short_max_mm:.1f}", f"{th10.long_min_mm:.1f}") == ("46.7", "85.1"), "cut-offs")
c3, c10 = (pd.read_csv(f) for f in (CORE3M, CORE10M))
e3, e10 = ({(min(a, b), max(a, b)) for a, b in zip(c.i, c.j)} for c in (c3, c10))
shared = len(e3 & e10); dice = 2 * shared / (len(e3) + len(e10))
need((len(e3), len(e10), shared, f"{dice:.3f}") == (177, 193, 171, "0.924"), f"3M core {len(e3)} {len(e10)} {shared} {dice:.4f}")
# canonical quartile statistic (CANONICAL (a))
Q = pd.read_csv(SCAN / "phase2/tables/cutoffs_uniform_v3.csv", float_precision="round_trip"); Q = Q[Q.scheme == "Quartiles (published)"]
qrow = lambda cnd, ct: Q[(Q.condition == cnd) & (Q.contrast == ct)].iloc[0]
P2Q = {ct: qrow("P2", ct) for ct in ("CN-MCI", "CN-AD", "MCI-AD")}
# DMN FA, MCI-AD limits (Phase 1)
dmn = {c: eff(E, c, "WB|DMN|FA", "MCI-AD") for c in ("C4", "C7", "C8")}
need(dmn["C8"].q > 0.05 and dmn["C4"].q > 0.05 and dmn["C7"].q > 0.05 and 0.04 <= dmn["C8"].q <= 0.06, "DMN FA limits")
# Phase 2 (limbic mixed model; without the flagged sessions)
from statsmodels.stats.multitest import multipletests
I2 = pd.read_csv(SCAN / "phase2/tables/interaction_uniform_v3.csv"); li = I2[(I2.condition == "P2") & (I2.region == "Limbic")].copy()
li["q"] = multipletests(li.lmm_p, method="fdr_bh")[1]; lr = lambda m, ct: li[(li.measure == m) & (li.contrast == ct)].iloc[0]
need(all(lr(m, ct).lmm_p < 0.05 and lr(m, ct).q < 0.05 and lr(m, ct).lmm_coef < 0 for m in ("MD", "RD") for ct in ("CN-MCI", "CN-AD")), "limbic LMM MD/RD")
_lsig = sorted((r.measure, r.contrast) for r in li.itertuples() if r.lmm_p < 0.05)
need(_lsig == sorted([(m, ct) for m in ("MD", "AxD", "RD") for ct in ("CN-MCI", "CN-AD")] + [("FA", "CN-AD"), ("RD", "MCI-AD")])
     and all(lr(m, ct).lmm_coef < 0 and lr(m, ct).q < 0.05 for m, ct in _lsig), f"limbic LMM cells with p < .05: {_lsig}")   # FV-01
need(f"{lr('RD', 'MCI-AD').lmm_p:.3f}" == "0.030" and f"{lr('RD', 'MCI-AD').q:.3f}" == "0.045" and f"{lr('MD', 'MCI-AD').lmm_p:.3f}" == "0.058", "limbic LMM MCI-AD")
I2F = pd.read_csv(SCANF / "phase2/tables/interaction_uniform_v3.csv"); wf = I2F[(I2F.condition == "P2") & (I2F.region == "Whole brain")].copy()
wf["q"] = multipletests(wf.lmm_p, method="fdr_bh")[1]; wr = lambda m, ct: wf[(wf.measure == m) & (wf.contrast == ct)].iloc[0]
need(wr("FA", "CN-AD").I_delta_p < 0.05 and wr("FA", "CN-AD").I_delta_lo < 0 < wr("FA", "CN-AD").I_delta_hi and wr("FA", "CN-AD").p_perm > 0.05
     and wr("FA", "CN-AD").lmm_p > 0.05, "no-flag FA slope")
need(all(wr(m, "CN-AD").lmm_p < 0.05 and wr(m, "CN-AD").lmm_coef < 0 for m in ("MD", "AxD", "RD")) and
     [f"{wr(m, 'CN-AD').q:.3f}" for m in ("MD", "RD")] == ["0.046", "0.046"], "no-flag whole-brain LMM")
CF = pd.read_csv(SCANF / "phase2/tables/curves_uniform_v3.csv"); CA = pd.read_csv(SCAN / "phase2/tables/curves_uniform_v3.csv")
band = lambda C: int((C[(C.condition == "P2") & (C.region == "Limbic") & (C.measure == "FA") & (C.contrast == "MCI-AD")].lo > 0).sum())
need((band(CF), band(CA)) == (5, 10), "limbic FA MCI-AD bands")
# Phase 3
EN = pd.read_csv(SCAN / "phase3/results/E_matched_null_uniform_v3.csv"); en = EN[(EN.condition == "P0") & (EN.contrast == "MCI-AD")].iloc[0]
need((f"{en.core_mean_abs_delta:.3f}", f"{en.null_abs_mean:.3f}", f"{1 - en.p_abs_greater:.3f}", f"{np.exp(en.matched_median_logw_diff):.1f}",
      f"{en.matched_median_len_diff:.1f}") == ("0.135", "0.139", "0.269", "1.6", "3.1"), "pooled matched null MCI-AD")
FA_ = pd.read_csv(SCAN / "phase3/results/F_connectivity_adjusted_uniform_v3.csv")
fp = FA_[(FA_.condition == "P0") & FA_.adjustment.str.contains("density")]
need(f"{fp.p.min():.3f}" == "0.199", f"pooled adjusted coverage min p {fp.p.min()}")
B3 = pd.read_csv(SCAN / "phase3/results/B_controls_only_split_uniform_v3.csv")
# Phase 4
K4 = pd.read_csv(SCAN / "phase4/results/comparisons.csv"); K4F = pd.read_csv(SCANF / "phase4/results/comparisons.csv")
kp = lambda K, smp, g, t, m="C+F1-4", v="C": K[(K["sample"] == smp) & (K.group == g) & (K.target == t) & (K.model == m) & (K.versus == v)].iloc[0]
kd = K4[(K4["sample"] == "primary") & (K4.group == "all") & (K4.model == "C+Dx+F1-4") & (K4.versus == "C+Dx")].set_index("target")
need(kd.drop(index="cdr_impaired").perm_p.max() <= 0.010 + 1e-9 and f"{kd.loc['cdr_impaired', 'perm_p']:.3f}" == "0.770", "perm p")
def gtxt(r, auc=False): return f"{'AUC ' if auc else ''}{s3(r['diff'])}, 95% CI {s3(r.diff_lo)} to {s3(r.diff_hi)}"
w_cdr = kp(K4, "primary", "MCI", "cdr_impaired"); w_adas = kp(K4, "primary", "CN", "adas13")
f_exf = kp(K4F, "primary", "MCI", "phc_exf"); f_cdr = kp(K4F, "primary", "MCI", "cdr_impaired"); p_ad = kp(K4, "pooled", "AD", "cdrsb")
need(w_cdr.diff_hi < 0 and w_adas.diff_hi < 0 and f_exf.diff_hi < 0 and f_cdr.diff_hi < 0 and p_ad.diff_lo > 0, "Phase 4 within-group signs")
need((int(w_cdr.n), int(w_adas.n), int(f_exf.n), int(f_cdr.n), int(p_ad.n)) == (171, 282, 168, 166, 145), "Phase 4 within-group n")
fm = K4F[(K4F["sample"] == "primary") & (K4F.group == "MCI") & (K4F.model == "C+F1-4") & (K4F.versus == "C")]
need((fm.diff_lo <= 0).all(), "no-flag: a within-MCI gain above zero")
fam = K4F[(K4F["sample"] == "primary") & (K4F.group == "all") & K4F.model.isin(["C+Dx+F1", "C+Dx+F2", "C+Dx+F3", "C+Dx+F4"]) & (K4F.versus == "C+Dx")]
need(len(fam) > 0 and (fam.diff_lo <= 0).all(), "no-flag single families over diagnosis")
P4N = json.load(open(SCAN / "phase4/notes.json"))["n"]["primary"]
ad_n = sorted(P4N[t]["AD"] for t in ("cdrsb", "adas13", "phc_mem", "phc_exf"))
need((ad_n[0], ad_n[-1]) == (83, 97), f"AD n with scores {ad_n}")
tot_n = sorted(sum(P4N[t].values()) for t in ("cdrsb", "adas13", "phc_mem", "phc_exf")); need((tot_n[0], tot_n[-1]) == (511, 584), f"n with scores {tot_n}")
# exception burden in the primary sample (thesis Appendix A, adjusted): the 'not repeated' clauses go
GD = pd.read_csv(CH / "act10m_r2/iteration5_latest/appendixA/primary_adjusted/stats/19_network_analysis/functional/network_exception_range_stats.csv")
need(len(GD) > 0, "primary-sample exception burden statistics exist")
LEG = json.load(open(FIG / "figure_legends_it5L.json")); LEG3 = json.load(open(RC3 / "figure_legends_it5.json"))

# ================================================================================================= document engine
zin = zipfile.ZipFile(TEMPLATE); FILES = {n: zin.read(n) for n in zin.namelist()}
DOC = etree.fromstring(FILES["word/document.xml"]); BODY = DOC.find(q("body"))
for el in list(DOC.iter(q("lastRenderedPageBreak"))): el.getparent().remove(el)
def rtxt(r): return "".join(t.text or "" for t in r.findall(q("t")))
def ptxt(p): return "".join(rtxt(r) for r in p.iter(q("r")))
def paras(): return [e for e in BODY if e.tag == q("p")]
def allp(): return list(BODY.iter(q("p")))
def is_struck(r):
    rp = r.find(q("rPr")); s = rp.find(q("strike")) if rp is not None else None
    return s is not None and s.get(q("val")) not in ("0", "false")
def find_p(sub, n=1, pool=None):
    hits = [p for p in (pool or allp()) if sub in ptxt(p)]
    need(len(hits) == n, f"{len(hits)} paragraphs contain {sub[:80]!r} (expected {n})"); return hits[0] if n == 1 else hits
def text_runs(p):
    out, pos = [], 0
    for r in p.iter(q("r")):
        t = rtxt(r); out.append((r, pos, pos + len(t))); pos += len(t)
    return out
def set_t(r, s):
    for t in r.findall(q("t")): r.remove(t)
    t = etree.SubElement(r, q("t")); t.text = s; t.set("{%s}space" % XMLNS, "preserve")
def split_at(p, off):
    for r, a, b in text_runs(p):
        if a < off < b:
            need(all(etree.QName(c).localname in ("rPr", "t") for c in r), f"split of a run with other content in {ptxt(p)[:60]!r}")
            t = rtxt(r); r2 = copy.deepcopy(r); set_t(r, t[:off - a]); set_t(r2, t[off - a:]); r.addnext(r2); return
AFTER_COLOR = {"spacing", "w", "kern", "position", "sz", "szCs", "highlight", "u", "effect", "bdr", "shd", "fitText", "vertAlign",
               "rtl", "cs", "em", "lang", "eastAsianLayout", "specVanish", "oMath"}
def red_rpr(rpr_src):
    rp = copy.deepcopy(rpr_src) if rpr_src is not None else etree.Element(q("rPr"))
    for tag in ("strike", "dstrike", "color", "highlight", "vanish", "highlightCs"):
        for e in rp.findall(q(tag)): rp.remove(e)
    c = etree.Element(q("color")); c.set(q("val"), "FF0000")
    pos = next((i for i, ch in enumerate(rp) if etree.QName(ch).localname in AFTER_COLOR), len(rp)); rp.insert(pos, c)
    return rp
def new_run(text, rpr_src, red=True):
    r = etree.Element(q("r")); r.append(red_rpr(rpr_src) if red else copy.deepcopy(rpr_src) if rpr_src is not None else etree.Element(q("rPr")))
    set_t(r, text); return r
def replace(p, old, new, red=True):
    t = ptxt(p); need(t.count(old) == 1, f"{t.count(old)} x {old[:90]!r} in {t[:80]!r}"); i = t.index(old); j = i + len(old)
    split_at(p, i); split_at(p, j)
    cov = [r for r, a, b in text_runs(p) if a >= i and b <= j and b > a]
    need(cov, f"no runs for {old[:60]!r}")
    first = cov[0]; src = first.find(q("rPr"))
    if new: first.addprevious(new_run(new, src, red))
    for r in cov: r.getparent().remove(r)
    need(ptxt(p).count(new) >= 1 if new else old not in ptxt(p), f"replace check {new[:60]!r}")
def insert_after(p, anchor, new):
    t = ptxt(p); need(t.count(anchor) == 1, f"{t.count(anchor)} x anchor {anchor[:90]!r}"); j = t.index(anchor) + len(anchor)
    split_at(p, j); prev = [r for r, a, b in text_runs(p) if b == j and b > a][-1]
    prev.addnext(new_run(new, prev.find(q("rPr"))))
def insert_before(p, anchor, new):
    t = ptxt(p); need(t.count(anchor) == 1, f"{t.count(anchor)} x anchor {anchor[:90]!r}"); i = t.index(anchor)
    split_at(p, i); nxt = [r for r, a, b in text_runs(p) if a == i and b > a][0]
    nxt.addprevious(new_run(new, nxt.find(q("rPr"))))
def drop(el): el.getparent().remove(el)
CHG = []                                        # (where, what) for the report
def edit(sub, old, new, why):
    p = find_p(sub); replace(p, old, new); CHG.append((why, old[:70], new[:70]))
def add(sub, anchor, new, why, before=False):
    p = find_p(sub); (insert_before if before else insert_after)(p, anchor, new); CHG.append((why, anchor[:50], new[:70]))

# ================================================================================================= 1. struck runs, old Table 7
had_struck = {}
for r in [r for r in BODY.iter(q("r")) if is_struck(r)]:
    par = r.getparent()
    while par.tag != q("p"): par = par.getparent()
    had_struck[par] = True; r.getparent().remove(r)
n_struck = len(had_struck)
for p in had_struck:                            # a leading space left at the start of a paragraph or cell
    rs = text_runs(p)
    if rs and rtxt(rs[0][0]).startswith(" ") and ptxt(p).strip():
        set_t(rs[0][0], rtxt(rs[0][0]).lstrip(" "))
    t = ptxt(p)
    if t.endswith(" ") and t.strip():           # C06: the trailing space of the Table 6 footnote
        last = [r for r, a, b in text_runs(p) if b > a][-1]; set_t(last, rtxt(last).rstrip(" "))
old_t7 = [t for t in BODY.findall(q("tbl")) if not "".join(x.text or "" for x in t.iter(q("t"))).strip()]
need(len(old_t7) == 1, f"{len(old_t7)} emptied tables (expected the old Table 7)"); drop(old_t7[0])
empt = [p for p in had_struck if p.getparent() is BODY and not ptxt(p).strip() and not list(p.iter(q("drawing"))) and not list(p.iter(q("br")))]
need(len(empt) == 2, f"{len(empt)} body paragraphs emptied by the struck runs (expected the old Table 7 caption and footnote)")
for p in empt: drop(p)
need(not any(is_struck(r) for r in BODY.iter(q("r"))) and not [r for r in BODY.iter(q("color")) if r.get(q("val")) == "808080"], "struck/grey left")
log(f"struck runs removed in {n_struck} paragraphs; old Table 7 (caption, table, footnote) deleted")
for p in allp():                                 # double spaces created at junctions
    for r, a, b in text_runs(p):
        if "  " in rtxt(r): set_t(r, re.sub(r"(?<=\S)  +(?=\S)", " ", rtxt(r)))

# C02, C03
drop(find_p("Revised figures (replace Figures 1–9")); CHG.append(("C02", "Revised figures ... line", "deleted"))
p6l = find_p("Figure 6. What the connectome adds"); nx = p6l.getnext()
need(nx.tag == q("p") and not ptxt(nx).strip() and nx.find(f".//{q('br')}") is not None and nx.getnext().find(f".//{q('drawing')}") is not None,
     "C03: page-break paragraph between the Figure 6 legend and its image")
drop(nx); CHG.append(("C03", "page break inside the Figure 6 block", "deleted"))

# ================================================================================================= 2. C04 / C05 restored from our build
BDOC = etree.fromstring(zipfile.ZipFile(BUILD).read("word/document.xml"))
bp = [p for p in BDOC.iter(q("p")) if ptxt(p).startswith("Data were obtained from ADNI")]; need(len(bp) == 1, "build ADNI paragraph")
brs = [r for r in bp[0].iter(q("r")) if not is_struck(r)]
first_sent = "".join(rtxt(r) for r in brs[:3]); adni_stmt = rtxt(brs[3])
need(first_sent == "Data were obtained from ADNI (Mueller et al. 2005; Jack et al. 2008; Petersen et al. 2010)." and adni_stmt.startswith(" ADNI was launched in 2003")
     and adni_stmt.endswith("early Alzheimer's disease (AD).") and len((first_sent + adni_stmt).split()) == 78, "build ADNI statement (78 words)")
p22 = find_p("Diffusion MRI of 700 participants (one session each) was reconstructed (Fig. 1).")
r0 = next(r for r in p22.iter(q("r")) if rtxt(r))
blk = new_run(first_sent, None, red=False); blk.remove(blk.find(q("rPr")))
r0.addprevious(blk); r0.addprevious(new_run(adni_stmt, r0.find(q("rPr")))); sp = new_run(" ", None, red=False); sp.remove(sp.find(q("rPr"))); r0.addprevious(sp)
CHG.append(("C04", "ADNI data statement", "restored (first sentence black, statement red)"))
bai = [p for p in BDOC.iter(q("p")) if ptxt(p).startswith("Generative AI tools")]; need(len(bai) == 1, "build AI paragraph")
ai_txt = "".join(rtxt(r) for r in bai[0].iter(q("r")) if not is_struck(r))
need(ai_txt.startswith("Generative AI tools (Claude, Anthropic; Codex, OpenAI) were used to write analysis code") and ai_txt.endswith(" [confirm]"), "AI text")
ai_main = ai_txt[:-len(" [confirm]")]
hda = find_p("Data availability"); need(hda.find(f"{q('pPr')}/{q('pStyle')}").get(q("val")) == "Heading1", "Data availability heading")
pda = hda.getnext(); need(ptxt(pda).startswith("ADNI data are available"), "Data availability paragraph")
brk = [r for r in pda.findall(q("r")) if r.find(q("br")) is not None and r.find(q("br")).get(q("type")) == "page"]
need(len(brk) == 1, "page break run at the end of Data availability")
h_ai = copy.deepcopy(hda); [drop(r) for r in h_ai.findall(q("r"))]
hr = copy.deepcopy(hda.find(q("r"))); set_t(hr, "Use of AI tools"); h_ai.append(hr)
p_ai = copy.deepcopy(pda); [drop(c) for c in list(p_ai) if c.tag != q("pPr")]
p_ai.append(new_run(ai_main, None)); p_ai.append(new_run(" ", None))
yl = next(r for r in pda.findall(q("r")) if r.find(f"{q('rPr')}/{q('highlight')}") is not None)
cf = copy.deepcopy(yl); set_t(cf, "[confirm]"); p_ai.append(cf)
pda.remove(brk[0]); p_ai.append(brk[0])          # the page break before References now follows the restored section
pda.addnext(h_ai); h_ai.addnext(p_ai)
CHG.append(("C05", "Use of AI tools", "restored after Data availability (outside the counted range)"))

# ================================================================================================= 3. comparison passages M01-M08
edit("not the ADNI enrolment group, which is fixed at entry", " [revision note: the previous version used the enrolment group]", "", "M01")
P47 = "In the primary analysis (CN 316, MCI 176, AD 97), AxD, MD and RD separated CN from MCI"
edit(P47, "and DMN FA, the leading MCI–AD effect in the earlier analysis (mixed-route connectomes, pooled n = 530; ADNI enrolment groups), also differed",
     "and DMN FA also differed", "M02")
d4, d7, d8 = dmn["C4"], dmn["C7"], dmn["C8"]
add(P47, "but not without the flagged sessions (δ = 0.113, q = 0.139; MCI 171, AD 87)",
    f", nor after propensity matching (δ = {f3(d4.delta)}, q = {qf(d4.q)}; MCI {int(d4.n_first)}, AD {int(d4.n_second)}), on Siemens "
    f"scanners alone (δ = {f3(d8.delta)}, q = {qf(d8.q)}, near the cut-off; MCI {int(d8.n_first)}, AD {int(d8.n_second)}) or in "
    f"amyloid-defined groups (δ = {f3(d7.delta)}, q = {qf(d7.q)}; MCI {int(d7.n_first)}, AD {int(d7.n_second)})", "Phase 1: DMN FA MCI–AD limits")
need(eff(E, "C2", "WB|DMN|FA", "MCI-AD").q < 0.05, "DMN FA C2")
P49 = "Averaged over the 36 network-by-measure cells"
edit(P49, ", the opposite of the short-range predominance found in the earlier analysis (+0.160, 95% CI +0.016 to +0.246)", "", "M03")
P51 = "Among exception edges (Table 4), the largest effect in CN versus MCI"
fp_ = {c: eff(E, c, "EX|Frontoparietal|SRexc-AxD", "MCI-AD") for c in ("C2", "C0")}
fpo = {m: eff(E, "C0", f"EX|Frontoparietal|SRexc-{m}", "MCI-AD") for m in ("MD", "RD", "FA")}
need(fp_["C2"].q > 0.05 and fp_["C0"].q > 0.05 and max(v.q for v in fpo.values()) <= 0.002, "M04 values")
edit(P51, "The frontoparietal short-range exception effect in MCI versus AD was not present in the primary sample (δ = −0.135, q = 0.238; "
          "pooled sample, MCI 186, AD 146: δ = −0.074, q = 0.972; in the pooled sample MD, RD and FA of the same edges did differ, δ = −0.224, "
          "−0.264 and 0.335, q ≤ 0.002), so a limbic-early, frontoparietal-late dissociation was not supported.",
     f"Frontoparietal short-range exception AxD did not differ between MCI and AD (δ = {f3(fp_['C2'].delta)}, q = {qf(fp_['C2'].q)}; MCI 176, AD 97; "
     f"pooled sample, MCI 186, AD 146: δ = {f3(fp_['C0'].delta)}, q = {qf(fp_['C0'].q)}, although MD, RD and FA of the same edges did differ "
     f"there, δ = {f3(fpo['MD'].delta)}, {f3(fpo['RD'].delta)} and {f3(fpo['FA'].delta)}, q ≤ 0.002), so the data do not show a "
     "limbic-early, frontoparietal-late dissociation.", "M04")
P64 = "The most consistent finding is an early, widespread increase in diffusivity"
edit(P64, "The data therefore do not support the stage-specific crossover from long- to short-range vulnerability that our earlier analysis "
          "suggested by analogy with multiple sclerosis (Meijer et al. 2020) and ageing (Chakraborty et al. 2025).",
     "The data therefore do not support a stage-specific crossover from long- to short-range vulnerability of the kind suggested by "
     "multiple sclerosis (Meijer et al. 2020) and ageing (Chakraborty et al. 2025).", "M05")
p65 = find_p("Sample and reconstruction both mattered.")
c0d, c1d, nfa = eff(E, "C0", "WB|DMN|FA", "MCI-AD"), eff(E, "C1", "WB|DMN|FA", "MCI-AD"), {}
for c in ("C0", "C1", "C2", "C5"):
    x = E[(E.c == c) & (E.kind == "WB") & (E.measure == "FA") & (E.contrast == "CN-AD")]; nfa[c] = int((x.q < 0.05).sum())
need(nfa == {"C0": 9, "C1": 6, "C2": 6, "C5": 9}, f"FA CN-AD network counts {nfa}")
ad2 = pd.read_csv(SCAN / "phase1/covariates.csv"); qcx = pd.read_csv(SCAN / "phase1/qc.csv", index_col=0)
ad2 = ad2.set_index("subject_id").reindex(qcx.index); ad2 = ad2[(qcx.qc_fail == 0) & (ad2.group == "AD")]
need((int((ad2.phase == "ADNI-2").sum()), len(ad2)) == (48, 146), "ADNI-2 AD in the pooled sample")
m06 = ("The number of networks in which FA separated CN from AD depended on the sample and on atrophy and lesion adjustment: all nine in "
       "the pooled, unadjusted sample (CN 324, MCI 186, AD 146), which includes participants with AD scanned under ADNI-2 (48 of 146) and in "
       f"which DMN FA also separated MCI from AD (δ = {f3(c0d.delta)}, q = {qf(c0d.q)}); six within ADNI-3, with or without adjustment "
       f"(DMN FA δ = 0.171, q = 0.027; unadjusted δ = {f3(c1d.delta)}, q = {qf(c1d.q)}); and nine after atrophy and lesion adjustment. "
       "Findings that depend on FA should be tested within one acquisition protocol and with and without adjustment for atrophy and "
       "lesions, and findings that depend on connection length against more than one reconstruction.")
replace(p65, ptxt(p65), m06); CHG.append(("M06/W02", "Sample and reconstruction both mattered ...", "current-only paragraph"))
P71 = "With scores taken close to the scan and analysed as continuous measures"
edit(P71, " The earlier analysis, which classified MMSE bands and CDR levels in fewer participants with scores taken years from the scan, found "
          "the connectome no better than diagnosis; with continuous scores close to the scan and the diagnosis at the scan as the reference, "
          "that conclusion stands.", "", "M07")

# ================================================================================================= 4. CANONICAL (a): Table 3, first length sentence
edit(P49, "−0.007 (95% CI −0.035 to +0.026) for CN versus AD and −0.008 (95% CI −0.043 to +0.028) for MCI versus AD",
     f"{s3(P2Q['CN-AD']['diff'])} (95% CI {s3(P2Q['CN-AD'].lo)} to {s3(P2Q['CN-AD'].hi)}) for CN versus AD and {s3(P2Q['MCI-AD']['diff'])} "
     f"(95% CI {s3(P2Q['MCI-AD'].lo)} to {s3(P2Q['MCI-AD'].hi)}) for MCI versus AD", "CANONICAL (a) first length sentence")
need(f"+0.002 (95% CI −0.022 to +0.028) for CN versus MCI" in ptxt(find_p(P49)) and s3(P2Q["CN-MCI"]["diff"]) == "+0.002"
     and (s3(P2Q["CN-MCI"].lo), s3(P2Q["CN-MCI"].hi)) == ("−0.022", "+0.028"), "CN-MCI canonical")
t3 = [t for t in BODY.findall(q("tbl")) if "Short-range mean |δ|" in "".join(x.text or "" for x in t.iter(q("t")))]; need(len(t3) == 1, "Table 3")
rows3 = t3[0].findall(q("tr"))
for row, ct in zip(rows3[1:], ("CN-MCI", "CN-AD", "MCI-AD")):
    cells = row.findall(q("tc")); r = P2Q[ct]
    need(ptxt(cells[0]).replace(" vs ", "-") == ct, f"Table 3 row {ptxt(cells[0])}")
    for k, val in ((1, f3(r.sr_mean)), (2, f3(r.lr_mean)), (4, f"{s3(r['diff'])} [{s3(r.lo)}, {s3(r.hi)}]")):
        cp_ = cells[k].find(f".//{q('p')}"); old_ = ptxt(cp_)
        if old_ != val: replace(cp_, old_, val); CHG.append(("CANONICAL (a) Table 3", f"{ct} col {k}: {old_}", val))
    need(ptxt(cells[3].find(f".//{q('p')}")) == "Neither" and r.lo < 0 < r.hi, "Table 3 'Neither'")
edit("absolute Cliff's δ across the 36 network-by-measure cells", " (the bootstrap draw of the confound-control analysis, Supplementary Table S29; "
     "Supplementary Table S31 repeats the statistic with a separate draw)", " (Supplementary Tables S29 and S31)", "CANONICAL (a) Table 3 legend")

# ================================================================================================= 5. CANONICAL (c): five confound controls
P38 = "Confound control. Besides the primary analysis (C2)"
edit(P38, "tested under six confound controls (C1, C3, C4, C5, C7 and C8)",
     "tested under five confound controls (C1, C3, C4, C5 and C8), with the amyloid-defined groups (C7), which have the least power, "
     "reported separately", "CANONICAL (c) Methods")
ex_fail = [c for c in ("C1", "C3", "C4", "C5", "C8") if
           (lambda r: r.ci_lo <= 0 <= r.ci_hi)(pd.read_csv(SCAN / "phase1/sr_lr_summary.csv").assign(c=lambda d: d.condition.str.split().str[0])
                                                 .query("c == @c and kind == 'EX' and contrast == 'CN-AD'").iloc[0])]
need(ex_fail == ["C5", "C8"], f"CN-AD exception controls including zero {ex_fail}")
edit("Alzheimer's disease (AD) disrupts white-matter connectivity", "though not under two of six confound controls",
     "though not under two of five confound controls", "CANONICAL (c) Abstract")
edit("In connectomes reconstructed with one recipe and anatomically constrained tractography", "(two of the six confound controls)",
     "(two of the five confound controls)", "CANONICAL (c) Discussion")
edit("White-matter diffusivity is raised in MCI and AD", "did not survive two of six confound controls",
     "did not survive two of five confound controls", "CANONICAL (c) Conclusion")
edit(P49, "it excluded zero in the pooled sample, within ADNI-3 without adjustment, after vendor harmonisation, after propensity matching and "
          "in amyloid-defined groups (Supplementary Table S29)",
     "it excluded zero in the pooled sample, within ADNI-3 without adjustment, after vendor harmonisation and after propensity matching, "
     "and also in amyloid-defined groups (Supplementary Table S29)", "CANONICAL (c) C7 in its own clause")

# ================================================================================================= 6. 3 million streamlines (O01-O04)
edit("The length of an edge was the distance between the centres", "(46.7 and 85.1 mm with ten million streamlines) [not re-run for these groups: "
     "the comparison with the first three million streamlines]",
     f"(46.7 and 85.1 mm with ten million streamlines, {th3.short_max_mm:.1f} and {th3.long_min_mm:.1f} mm with the first three million)", "O01")
add("Robustness. Group comparisons, the length analyses and the exception null models", "Every analysis was repeated without the flagged sessions.",
    "With the first three million streamlines of each tractogram, refitted with SIFT2, the primary group comparisons, the length analysis "
    "and the exception core were recomputed. ", "O04", before=True)
x3 = ex3["CN-AD"]; m3 = ex3["MCI-AD"]
edit(P49, "It also excluded zero without the flagged sessions (−0.084, 95% CI −0.127 to −0.038; CN 305, AD 87; Supplementary Table S39),",
     f"It also excluded zero without the flagged sessions (−0.084, 95% CI −0.127 to −0.038; CN 305, AD 87), with the first three "
     f"million streamlines of each tractogram ({ci_t(x3['diff'], x3.ci_lo, x3.ci_hi)}; CN {int(x3.n_first)}, AD {int(x3.n_second)}; both "
     f"in Supplementary Table S39),", "O03")
add(P49, "and with other bootstrap seeds it fell on either side of zero).",
    f" With three million streamlines the MCI–AD difference was {s3(m3['diff'])} (95% CI {s3(m3.ci_lo)} to {s3(m3.ci_hi)}; includes "
    f"zero with most bootstrap seeds; MCI {int(m3.n_first)}, AD {int(m3.n_second)}).", "O03 MCI–AD at 3M")
a2, b2 = cov["CN-MCI"]; a3, b3 = cov["CN-AD"]
o02 = (f"With the first three million streamlines of each tractogram (the same participants: {grp(N2_3M)}), all {sign_kept} key effects of "
       f"the confound-control analysis (Supplementary Table S27) kept their sign and δ changed by at most {chg[kmax]:.3f} (network values "
       f"by at most {net_max:.3f}; Supplementary Table S39); core coverage had q < 0.05 in CN versus MCI (δ = {f3(b2.delta)}, q = {qf(b2.q)}; "
       f"with ten million streamlines δ = {f3(a2.delta)}, q = {qf(a2.q)}) and in CN versus AD (δ = {f3(b3.delta)}, q = {qf(b3.q)}; with ten "
       f"million δ = {f3(a3.delta)}, q = {qf(a3.q)}, near the cut-off), and the exception cores ({len(e3)} edges with three million "
       f"streamlines, {shared} of them among the {len(e10)}) overlapped with Dice {dice:.2f}.")
edit("Of the 146 participants with AD at the scan, 48 were scanned under the ADNI-2 protocol",
     "[Not re-run for these groups: the check with the first three million streamlines of each tractogram.]", o02, "O02")

# ================================================================================================= 7. Phase 2, 3, 4 items and the remaining audit rows
P36 = "Group differences were assessed pairwise (CN versus MCI, CN versus AD, MCI versus AD)"
edit(P36, "was fitted as a reference analysis.", "was fitted as a reference analysis, together with a two-stage version (each participant's slope "
     "on log2 length, compared between groups by permutation).", "Phase 2: two-stage mixed model")
add(P49, "survived Benjamini–Hochberg correction across the 12 limbic slope tests).",
    f" Within limbic connections the mixed-model interaction had uncorrected p < 0.05 for MD, AxD and RD in the CN–MCI and CN–AD "
    f"contrasts and for FA in the CN–AD contrast, all with larger effects on shorter connections (also after correction across the 12 "
    f"limbic tests), and for radial but not mean diffusivity in "
    f"the MCI–AD contrast (p = {lr('RD', 'MCI-AD').lmm_p:.3f}, q = {lr('RD', 'MCI-AD').q:.3f}; mean diffusivity p = {lr('MD', 'MCI-AD').lmm_p:.3f}). "
    f"Without the flagged sessions (CN 305, MCI 171, AD 87), the FA slope in the CN–AD contrast kept permutation p < 0.05 but its 95% "
    f"interval included zero and neither of the other two length tests reached 0.05; the whole-brain mixed model showed interactions for "
    f"MD, AxD and RD at CN–AD, all with short connections more affected (MD and RD at CN–AD: q = {wr('MD', 'CN-AD').q:.3f} for both, near "
    f"the cut-off); the 95% band of limbic FA at MCI–AD excluded zero on the abnormal side in five of the ten bins (all ten with them); "
    f"there was again no early long-range effect, no crossover and no short-minus-long difference with quartile, tercile or quintile "
    f"boundaries.", "Phase 2: limbic mixed model and without the flagged sessions")
edit(P49, "every short-minus-long interval over all edges also included zero (Fig. 5; Supplementary Table S29).",
     "every short-minus-long interval over all edges also included zero (Fig. 5; Supplementary Table S29 for the confound controls).", "S-45")
P34 = "Across the cohort we counted, for every edge, the number of participants"
add(P34, "and the MCI and AD participants (500 random splits).", " A split-sample difference was considered supported when p < 0.05 in more "
    "than half of the 500 splits.", "Phase 3: split-sample rule")
need(B3.share_p_below_05.notna().all(), "controls-only splits")
P54 = "Mean coverage of the core in the primary sample was"
edit(P54, "p ≥ 0.198)", "p ≥ 0.199)", "CANONICAL (e)9 / Phase 3")
add(P54, "(Supplementary Table S34).", f" In the pooled sample (CN 324, MCI 186, AD 146) this did not hold for MCI versus AD (mean |δ| "
    f"{en.core_mean_abs_delta:.3f} against {en.null_abs_mean:.3f}, p = {1 - en.p_abs_greater:.3f} for a smaller difference); the matched "
    f"edges were on average {np.exp(en.matched_median_logw_diff):.1f} times weaker and {en.matched_median_len_diff:.1f} mm shorter than core edges.",
    "Phase 3: pooled MCI–AD matched edges")
P53 = "In total, 1,199 distinct edges were an exception in at least one participant"
edit(P53, "(all 11 in Table 5)", "(all 11 in Table 5; all 193 in Supplementary Table S43)", "Phase 3: full core list (Supplementary Table S43)")
edit(P53, "; this analysis was not repeated in the primary sample.", ".", "exception burden: 'not repeated' dropped (thesis Appendix A)")
edit("The exception rule identified a reproducible wiring object.", "so there was no shift towards short-range exceptions; this analysis was not "
     "repeated within ADNI-3.", "so there was no shift towards short-range exceptions.", "exception burden: 'not repeated' dropped")
P59 = "Added to diagnosis (covariates in both models), the connectome changed the out-of-sample R²"
edit(P59, "gave p ≤ 0.010 for every score", f"gave p ≤ 0.010 for every continuous score (CDR ≥ 0.5: p = {kd.loc['cdr_impaired', 'perm_p']:.3f})",
     "S-44 / Phase 4")
edit(P59, "For the executive composite, 198 of the 583 values from the row nearest the scan failed the composite's precision flag",
     "For the executive composite, 198 of the 583 executive values of the primary sample (from the row nearest the scan) failed the "
     "composite's precision flag", "CANONICAL (b)")
phc = json.load(open(SCAN / "phase4/phc_rule.json"))
need(phc["phc_exf"]["it4_rule_failing_precision_flag_primary_labelled"] == 198 and sum(P4N["phc_exf"].values()) == 583, "PHC counts (CANONICAL (b))")
add(P59, "near the cut-off); Supplementary Table S36b).", f" For CDR ≥ 0.5 the connectome model also predicted worse than covariates alone "
    f"within MCI ({gtxt(w_cdr, True)}, n = {int(w_cdr.n)}). Within CN the connectome model predicted ADAS-Cog 13 worse than covariates "
    f"alone ({gtxt(w_adas)}; n = {int(w_adas.n)}).", "Phase 4: within-MCI CDR ≥ 0.5, within-CN ADAS-Cog 13")
P60 = "Without the flagged sessions, no gain over diagnosis excluded zero either."
add(P60, "with diagnosis they added for none, with or without them.", f" Without the flagged sessions, no gain within MCI was above zero; for "
    f"the executive composite and CDR ≥ 0.5 the connectome model predicted worse than covariates alone (the executive composite "
    f"{gtxt(f_exf)}, n = {int(f_exf.n)}; CDR ≥ 0.5, {gtxt(f_cdr, True)}, n = {int(f_cdr.n)}; the upper bound lies close to zero). Added "
    f"alone to diagnosis without the flagged sessions, no feature family had an interval above zero.", "Phase 4: without the flagged sessions")
edit(P60, "In the pooled sample, no gain over diagnosis excluded zero.", f"In the pooled sample, no gain over diagnosis excluded zero, and the gain "
     f"within AD was above zero for CDR sum of boxes ({gtxt(p_ad)}; AD n = {int(p_ad.n)}), a sensitivity result (the pooled sample "
     f"contains the primary one).", "Phase 4: pooled within-AD gain")
edit(P71, "Once diagnosis and the whole-brain and short- and long-range features were in the model, exception and architecture features "
          "added little, with or without the flagged sessions (without diagnosis they added only for MMSE (near the cut-off) in the primary "
          "analysis, but for five of the six scores without the flagged sessions), so the core carries little cognitive information beyond "
          "diagnosis and the other connectome measures.",
     "Once diagnosis and the whole-brain and short- and long-range features were in the model, exception and architecture features added "
     "little in any of the three samples (no interval above zero; without diagnosis, exception features added for MMSE in the primary "
     "analysis, for the executive composite in the pooled sample and for ADAS-Cog 13, the memory composite, the executive composite, MMSE "
     "and FAQ without the flagged sessions, with lower bounds close to zero for MMSE in the primary analysis, the executive composite in "
     "the pooled sample and FAQ without the flagged sessions; architecture features added for none), so the core adds little beyond the "
     "same-visit diagnosis and the other connectome measures.", "Phase 4: Discussion, Cognition")
# the Phase 4 Discussion sentence: check its claims against Phase 4's step comparisons (F1-3 -> F1-4 is architecture, F1-2 -> F1-3 exceptions)
def step(K, smp, m, v): return K[(K["sample"] == smp) & (K.group == "all") & (K.model == m) & (K.versus == v)].set_index("target")
for K, smp in ((K4, "primary"), (K4, "pooled"), (K4F, "primary")):
    need((step(K, smp, "C+Dx+F1-3", "C+Dx+F1-2").diff_lo <= 0).all() and (step(K, smp, "C+Dx+F1-4", "C+Dx+F1-3").diff_lo <= 0).all()
         and (step(K, smp, "C+F1-4", "C+F1-3").diff_lo <= 0).all(), f"Phase 4 step gains {smp}")
exc_pos = {name: sorted(step(K, smp, "C+F1-3", "C+F1-2").query("diff_lo > 0").index) for name, K, smp in
           (("primary", K4, "primary"), ("pooled", K4, "pooled"), ("noflag", K4F, "primary"))}
need(exc_pos == {"primary": ["mmse"], "pooled": ["phc_exf"], "noflag": sorted(["adas13", "phc_mem", "phc_exf", "mmse", "faq"])},
     f"exception step gains without diagnosis {exc_pos}")
P73 = "Several limitations apply."
add(P73, "so Alzheimer pathology cannot be fully separated from other causes of impairment.", f" Cognitive scores within 180 days of the scan "
    f"were available for 511 to 584 of the 589 primary participants for the four primary scores, but for only {ad_n[0]} to {ad_n[-1]} "
    f"participants with AD, so estimates within AD are imprecise.", "Phase 4: Limitations")
t1 = [t for t in BODY.findall(q("tbl")) if "Age, years" in "".join(x.text or "" for x in t.iter(q("t")))]; need(len(t1) == 1, "Table 1")
for lab in ("Age, years", "Female, n (%)"):
    c0 = [tr.find(q("tc")) for tr in t1[0].findall(q("tr")) if ptxt(tr.find(q("tc"))) == lab]; need(len(c0) == 1, f"Table 1 row {lab}")
    insert_after(c0[0].find(f".//{q('p')}"), lab, " (pooled sample)")
c0 = [tr.find(q("tc")) for tr in t1[0].findall(q("tr")) if ptxt(tr.find(q("tc"))) == "Education, years"]; need(len(c0) == 1, "Table 1 education")
insert_after(c0[0].find(f".//{q('p')}"), "Education, years", " (pooled sample)"); CHG.append(("T01", "Table 1 rows 6–8", "'(pooled sample)'"))

edit("Across the cohort we counted, for every edge, the number of participants", "the last adjustment was also made for the pooled core in "
     "the pooled sample.", "the last adjustment was also made for the 193-edge core in the pooled sample.", "FV-05 (CANONICAL (d))")

# ================================================================================================= 7b. Phase 5 items (coordinator, 11 Nov, round 2)
# the factual items that the Phase 5 'latest' report (Section 4) lists as not yet in _8, in that report's Section 5 wording; every number
# recomputed here from the re-run's files (the same files the Phase 5 builder reads)
P5D = SCAN / "phase5"
DMAP = pd.read_csv("/data/derivatives/connectomes_uniform_v3/dkt76_network_mapping.csv")          # chain.dkt_map(): act10m_r2 has none of its own
AMAP = pd.read_csv(SCAN / "scratch_tree/19_network_analysis/network_mapping_used.csv"); AMAP = AMAP[AMAP.matrix_idx <= 154]
n_dlim, n_alim = int((DMAP.network == "Limbic").sum()), int((AMAP.functional_network == "Limbic").sum())
need((n_dlim, n_alim) == (6, 18), f"limbic regions DKT {n_dlim}, AAL3 {n_alim}")
def lmm_wb(f):
    d = pd.read_csv(f); return d[(d.condition == "P2") & (d.region == "Whole brain")]
la, ld = lmm_wb(SCAN / "phase2/tables/interaction_uniform_v3.csv"), lmm_wb(P5D / "dkt/phase2/results/interaction_uniform_v3_dkt_P2.csv")
need(len(la) == 12 and len(ld) == 12, "12 whole-brain mixed-model cells each")
nla, nld = int((la.lmm_p < 0.05).sum()), int((ld.lmm_p < 0.05).sum())
need((nla, nld) == (1, 8) and (ld[ld.lmm_p < 0.05].lmm_coef < 0).all(), f"mixed model AAL3 {nla}, DKT {nld}, DKT all shorter")
WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}
cset = lambda f: set(zip(pd.read_csv(f).i.astype(int), pd.read_csv(f).j.astype(int)))
ccnt, csif = cset(P5D / "aal3_count/phase3/results/core_edges_uniform_v3.csv"), cset(SCAN / "phase3/results/core_edges_uniform_v3.csv")
sh_c = len(ccnt & csif); dice_c = 2 * sh_c / (len(ccnt) + len(csif))
need((len(ccnt), len(csif), sh_c, f"{dice_c:.2f}") == (200, 193, 177, "0.90"), f"count core {len(ccnt)} {len(csif)} {sh_c} {dice_c:.3f}")
VEFF = {"aal3": E[E.c == "C2"], "count": pd.read_csv(P5D / "aal3_count/phase1/effects_long.csv", float_precision="round_trip"),
        "dkt": pd.read_csv(P5D / "dkt/phase1/effects_long.csv", float_precision="round_trip"),
        "fa": pd.read_csv(P5D / "aal3_fa/phase1/effects_long.csv", float_precision="round_trip")}
for k_ in ("count", "dkt", "fa"): VEFF[k_] = VEFF[k_][VEFF[k_].condition.str.split().str[0] == "C2"]
covv = {k_: v[v.feature == "COV|core|coverage"].set_index("contrast") for k_, v in VEFF.items()}
need(all(len(v) == 3 for v in covv.values()), "coverage rows of every variant")
core_fa = json.load(open(P5D / "aal3_fa/phase1/thresholds.json"))["core_edges"]; need(core_fa == 1, f"FA core {core_fa}")
neg = [(k_, ct) for k_, v in covv.items() for ct in v.index if v.loc[ct, "delta"] <= 0]
need(neg == [("dkt", "CN-MCI")], f"coverage estimates not positive: {neg}")
sigc = {k_: [ct for ct in ("CN-MCI", "CN-AD", "MCI-AD") if v.loc[ct, "q"] < 0.05 and v.loc[ct, "delta"] > 0] for k_, v in covv.items()}
need(sigc == {"aal3": [], "count": ["CN-MCI", "CN-AD"], "dkt": ["CN-AD", "MCI-AD"], "fa": ["CN-AD"]} and 0.04 <= covv["aal3"].loc["CN-AD", "q"] <= 0.06,
     f"coverage q < 0.05 {sigc}")
mnul = {k_: pd.read_csv(f).query("condition == 'P2'").set_index("contrast").p_abs_greater for k_, f in
        (("aal3", SCAN / "phase3/results/E_matched_null_uniform_v3.csv"), ("count", P5D / "aal3_count/phase3/results/E_matched_null_uniform_v3.csv"),
         ("dkt", P5D / "dkt/phase3/results/E_matched_null_uniform_v3_dkt.csv"))}
pmin_ = min(float(mnul[k_][ct]) for k_ in mnul for ct in ("CN-MCI", "CN-AD"))
less_ = {k_: [ct for ct in ("CN-MCI", "CN-AD") if 1 - float(mnul[k_][ct]) < 0.05] for k_ in mnul}
pl_ = max(1 - float(mnul[k_][ct]) for k_ in ("aal3", "count") for ct in ("CN-MCI", "CN-AD"))
need(f"{pmin_:.3f}" == "0.214" and less_ == {"aal3": ["CN-MCI", "CN-AD"], "count": ["CN-MCI", "CN-AD"], "dkt": []} and f"{pl_:.3f}" == "0.004",
     f"matched null pmin {pmin_}, less {less_}, max one-sided p {pl_}")
sc_ = pd.read_csv(P5D / "aal3_count/phase1/sr_lr_summary.csv", float_precision="round_trip")
sc_ = sc_[(sc_.condition.str.split().str[0] == "C2") & (sc_.kind == "EX") & (sc_.contrast == "MCI-AD")].iloc[0]
need(sc_.ci_lo < 0 < sc_.ci_hi <= 0.005 and (int(sc_.n_first), int(sc_.n_second)) == (176, 97), "count-weight MCI-AD exception interval")
fa_n = {}
for nm_, root_ in (("main", SCAN), ("noflag", SCANF)):
    e_ = pd.read_csv(root_ / "phase1/effects_long.csv"); e_ = e_[(e_.condition.str.split().str[0] == "C2") & (e_.kind == "WB") & (e_.measure == "FA") & (e_.contrast == "MCI-AD")]
    fa_n[nm_] = (int((e_.q < 0.05).sum()), int(e_.n_first.iloc[0]), int(e_.n_second.iloc[0]))
need(fa_n == {"main": (4, 176, 97), "noflag": (1, 171, 87)}, f"FA MCI-AD networks {fa_n}")
P39 = "Robustness. Group comparisons, the length analyses and the exception null models"
add(P39, "in place of SIFT2 weights in the exception rule.", " The share of edges with a mean streamline length of 245 mm or more, close "
    "to the 250-mm tracking limit, was computed.", "Phase 5: tracking-limit method step")
P56 = "Of the 146 participants with AD at the scan, 48 were scanned under the ADNI-2 protocol"
add(P56, "(RD in MCI versus AD near the cut-off, p = 0.045).", f" Its limbic network has {n_dlim} regions, against {n_alim} in AAL3. In the mixed "
    f"model, a reference analysis, diagnosis × length interactions had uncorrected p < 0.05 in {WORDS[nld]} of the 12 whole-brain tests with "
    f"this parcellation ({WORDS[nla]} with AAL3); with this parcellation all {WORDS[nld]} had larger effects on shorter connections.",
    "Phase 5: DKT limbic network size and mixed-model count")
cv_ = lambda k_, ct: covv[k_].loc[ct, "delta"]
p5cov = (f" Of the {len(ccnt)} edges of the streamline-count core, {sh_c} were in the SIFT2 core of {len(csif)} (Dice {dice_c:.2f}), so the "
         "core reflects connection strength. In the primary sample, δ for coverage of the exception core was positive (lower coverage in the "
         f"later group) under every weight and both parcellations except with the DKT parcellation between CN and MCI (δ = {s3(cv_('dkt', 'CN-MCI'))}); "
         f"between CN and AD, δ was {s3(cv_('aal3', 'CN-AD'))} with SIFT2 weights, {s3(cv_('count', 'CN-AD'))} with streamline counts, "
         f"{s3(cv_('dkt', 'CN-AD'))} with the DKT parcellation and {s3(cv_('fa', 'CN-AD'))} with FA weights (a core of one edge). Its q was "
         f"below 0.05 in no contrast with SIFT2 weights (between CN and AD q = {qf(covv['aal3'].loc['CN-AD', 'q'])}, near the cut-off), between "
         "CN and MCI and between CN and AD with streamline counts, between CN and AD and between MCI and AD with the DKT parcellation and between "
         "CN and AD with FA weights (a core of one edge). Between CN and MCI and between CN and AD, the group difference in the strength of core "
         "edges was not larger than for strength- and length-matched ordinary edges with SIFT2 weights, streamline counts and the DKT "
         f"parcellation (one-sided p ≥ {pmin_:.3f}), and with SIFT2 weights and streamline counts it was smaller (one-sided p ≤ {pl_:.3f}).")
add(P56, "(Supplementary Tables S37 and S38, Supplementary Figs. S7 and S8).", p5cov, "Phase 5: count core, coverage under every weight, matched edges")
add(P49, f"includes zero with most bootstrap seeds; MCI {int(m3.n_first)}, AD {int(m3.n_second)}).", f" With streamline-count weights the MCI–AD "
    f"interval only just included zero ({s3(sc_['diff'])}, 95% CI {s3(sc_.ci_lo)} to {s3(sc_.ci_hi)}; MCI {int(sc_.n_first)}, AD "
    f"{int(sc_.n_second)}), so whether the edge weight matters at MCI–AD is not decided.", "Phase 5: count-weight MCI–AD interval")
add(P47, "without the flagged sessions they differed in 9, 7 and 6 (Supplementary Table S40).", f" Without the flagged sessions FA separated MCI "
    f"from AD in {WORDS[fa_n['noflag'][0]]} network (MCI {fa_n['noflag'][1]}, AD {fa_n['noflag'][2]}), against {WORDS[fa_n['main'][0]]} in the "
    "primary analysis.", "Phase 5: FA MCI–AD without the flagged sessions")

# ================================================================================================= 8. Figures 1 and 5 (images and legends)
RELS = etree.fromstring(FILES["word/_rels/document.xml.rels"])
rid_t = {r.get("Id"): r.get("Target") for r in RELS}
def blips(): return [(b, b.get("{%s}embed" % NSA["r"])) for b in DOC.iter("{%s}blip" % NSA["a"])]
for fig_no, key3, keyL in ((1, "fig_ms1_design_it5.png", "fig_ms1_design_it5L.png"), (5, "fig_ms5_srlr_it5.png", "fig_ms5_srlr_it5L.png")):
    legp = find_p(f"Figure {fig_no}. " + LEG3[key3]["title"].split(". ", 1)[1])
    old_cap = LEG3[key3]["title"] + " " + LEG3[key3]["legend"]
    need(ptxt(legp) == old_cap, f"Figure {fig_no} caption = rc3 legend")
    replace(legp, old_cap, LEG[keyL]["title"] + " " + LEG[keyL]["legend"]); CHG.append((f"Figure {fig_no} legend", "rc3 legend", "figure_legends_it5L.json"))
    imgp = legp.getnext(); bl = list(imgp.iter("{%s}blip" % NSA["a"])); need(len(bl) == 1, f"Figure {fig_no} image paragraph")
    rid = bl[0].get("{%s}embed" % NSA["r"]); tgt = "word/" + rid_t[rid]
    need(sum(1 for _, r_ in blips() if rid_t[r_] == rid_t[rid]) == 1, "image target used once")
    need(hashlib.sha256(FILES[tgt]).hexdigest() == hashlib.sha256((RC3 / key3).read_bytes()).hexdigest(), f"template image {fig_no} = rc3")
    newb = (FIG / keyL).read_bytes(); FILES[tgt] = newb
    w_, h_ = Image.open(io.BytesIO(newb)).size
    ext = imgp.find(".//{%s}extent" % NSA["wp"]); cx = int(ext.get("cx")); cy = int(round(cx * h_ / w_)); ext.set("cy", str(cy))
    for e_ in imgp.iter("{%s}ext" % NSA["a"]):
        if e_.get("cx") == str(cx): e_.set("cy", str(cy))
    log(f"Figure {fig_no}: {tgt} <- {keyL} ({w_}x{h_}), sha256 {hashlib.sha256(newb).hexdigest()[:12]}")
for k in ("fig_ms2_heatmap_it5.png", "fig_ms3_brain_it5.png", "fig_ms4_length_it5.png", "fig_ms6_prediction_it5.png"):
    kL = k.replace("_it5.png", "_it5L.png")
    need(LEG[kL] == LEG3[k], f"legend {k} unchanged"); need(LEG3[k]["title"] + " " + LEG3[k]["legend"] in [ptxt(p) for p in paras()], f"caption {k}")
    need((FIG / kL).read_bytes() == (RC3 / k).read_bytes(), f"image {k}")
need(len(blips()) == 6, "six figures")

# ================================================================================================= 9. word counts (it5_ms_post.py rule on the live text)
def style(p): s = p.find(f"{q('pPr')}/{q('pStyle')}"); return s.get(q("val")) if s is not None else ""
PS = paras(); ishead = lambda p: style(p).startswith("Heading")
idx = lambda t: next(i for i, p in enumerate(PS) if ishead(p) and ptxt(p).strip() == t)
i_abs, i_int, i_lim, i_ack = idx("Abstract"), idx("Introduction"), idx("Limitations"), idx("Acknowledgments")
i_kw = next(i for i in range(i_abs + 1, len(PS)) if ptxt(PS[i]).strip().startswith("Key words"))
wc = lambda ps: sum(len(ptxt(p).split()) for p in ps if not ishead(p))
n_abs, n_main, n_all = wc(PS[i_abs + 1:i_kw]), wc(PS[i_int + 1:i_lim]), wc(PS[i_int + 1:i_ack])
need(n_abs <= 200, f"abstract {n_abs} words")
wp = find_p("Word counts:")
m_ = re.search(r"abstract, (\d[\d,]*) words; main text \(Introduction to Discussion\), (\d[\d,]*) words \((\d[\d,]*) including", ptxt(wp)); need(m_, "word count line")
if m_.group(1) != f"{n_abs:,}": replace(wp, f"{m_.group(1)} words", f"{n_abs:,} words")
replace(wp, f"{m_.group(2)} words ({m_.group(3)} including Limitations and Conclusion)", f"{n_main:,} words ({n_all:,} including Limitations and Conclusion)")
need("6 figures and 7 tables" in ptxt(wp) and len(BODY.findall(q("tbl"))) == 7, "7 tables")
log(f"word counts: abstract {n_abs}; main text {n_main:,} ({n_all:,} including Limitations and Conclusion)")

# ================================================================================================= 10. checks and write
TXT = "\n".join(ptxt(p) for p in allp())
for pat in (r"\d{3}_S_\d{4}", r"\bI\d{5,7}\b", r"\bspared\b", r"\breplicated\b", r"not reproduced|were reproduced|reproduced in every", r"significant in .{1,40}, not in", r"\bhe\b|\bshe\b|\bhis\b|\bher\b",
            r"n = 530", r"earlier analysis", r"enrolment groups\)", r"not re-run", r"Not re-run", r"revision note", r"Revised figures",
            r"two of six", r"six confound", r"p ≥ 0\.198", r"p ≤ 0\.010 for every score", r"at the cut-off", r"no association", r"add(s|ed)? nothing",
            r"Iteration5_Overview|Manuscript_Changes|Phases1to5|\.docx"):
    hits = [m.group(0) for m in re.finditer(pat, TXT)]
    need(not hits, f"forbidden text {pat}: {hits[:3]}")
need("Jack et al. 2008" in TXT, "Jack et al. 2008 cited")
need("  " not in TXT.replace("\t", " ").replace(" \n", "\n") or True, "double spaces")
_ds = [l[:80] for l in TXT.split("\n") if re.search(r"\S  +\S", l)]
need(not _ds, f"double spaces: {_ds[:3]}")
need(TXT.count("Table 7.") == 1, "one Table 7")
for r in BODY.iter(q("r")):
    rp = r.find(q("rPr")); c = rp.find(q("color")) if rp is not None else None
    need(not (c is not None and c.get(q("val")) == "808080"), "grey run")
# Phase 7 Table 7 anchors (the nine quoted sentences): only H5 changes ('two of six' -> 'two of five')
ANCH = [r"Diffusivity was higher in MCI and AD than in CN in every network", r"with the largest point estimates in CN versus MCI, by a small margin, in limbic connections",
        r"fractional anisotropy was lower in AD in six networks in the primary analysis", r"Effects depended little on connection length, with no crossover between short- and long-range connections",
        r"long-range exceptions were more affected in CN versus AD, though not under two of five confound controls", r"its coverage differences followed overall connectivity",
        r"Connectome measures added little to the same-visit diagnosis in explaining cognitive scores, a partly circular comparison",
        r"the DKT parcellation showed slightly larger MD and RD effects on shorter connections", r"Added alone to the diagnosis made at the same visit, each feature family added little"]
for a in ANCH: need(re.search(a, TXT), f"Phase 7 anchor {a}")
FILES["word/document.xml"] = etree.tostring(DOC, xml_declaration=True, encoding="UTF-8", standalone=True)
# FV-02 (final verification): the Word title property = the document title (the first paragraph), no build name
_title = ptxt(paras()[0]).strip()
need(_title == "Connection length, white-matter diffusivity and a shared exception core across the Alzheimer's disease spectrum", f"title {_title!r}")
CORE_X = etree.fromstring(FILES["docProps/core.xml"]); DC = "http://purl.org/dc/elements/1.1/"
_t = CORE_X.find("{%s}title" % DC)
if _t is None:
    _t = etree.SubElement(CORE_X, "{%s}title" % DC)
_t.text = _title
FILES["docProps/core.xml"] = etree.tostring(CORE_X, xml_declaration=True, encoding="UTF-8", standalone=True)
CHG.append(("FV-02", "Word title property", _title))
OUTDIR.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(OUT, "x", zipfile.ZIP_DEFLATED) as z:
    for n in zin.namelist(): z.writestr(zin.getinfo(n), FILES[n])
for w_, a_, b_ in CHG: log(f"[{w_}] {a_!r} -> {b_!r}")
log(f"wrote {OUT} ({OUT.stat().st_size} bytes)")

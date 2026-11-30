"""The 3-million-streamline chain (act3m) re-run on labels = ADNI diagnosis at the diffusion scan: every number the documents
quote from it, iteration 4 (enrolment groups, act3m frozen) -> labels at scan (act3m/phase1to5_dxscan/scan), with the
10-million values they are compared with (act10m_r2 frozen -> act10m_r2/phase1to5_dxscan/scan, the main analysis of the
iteration-5 documents), and the rule-based answers ('verdicts') that the builders derive from them.

  p15_act3m_compare.py                   -> chains/act3m/phase1to5_dxscan/COMPARISON.md + comparison/*.csv
  P15_SELFTEST=1 p15_act3m_compare.py    -> the switch-off runs (act3m 'off' and act10m_r2 'off') in place of the scan runs, written
                                            to act3m/phase1to5_dxscan/off/compare_selftest/: no number and no answer may change

What the documents read from act3m (grep of tools/iteration4 and tools/iteration5; the iteration-5 builders print 'not re-run'):
  it4_p5.py   (Phase 5 report: Section 3.4 paragraph, table and note, Section 4 bullets, Section 6 manuscript text, Appendix B):
              phase1/effects_long.csv (C2 rows of the 13 key effects), phase1/sr_lr_summary.csv (C2 exception-edge rows),
              phase2/tables/cutoffs_uniform_v3.csv (P2 quartile short minus long and its cut-offs),
              phase2/tables/interaction_uniform_v3.csv (P2 whole-brain slopes), phase3/results/core_edges_uniform_v3.csv (core).
  it4_supp.py (Supplementary Tables S39(a), S39(b), S40, the S39 legend, the S25 note): phase1/effects_long.csv,
              phase1/sr_lr_summary.csv, phase1/qc.csv, phase1/condition_notes.json, phase3/results/core_edges_uniform_v3.csv.
  it4_ms_text.py (manuscript): phase1/effects_long.csv, phase1/sr_lr_summary.csv, phase1/qc.csv, phase2/tables/notes_uniform_v3.json
              (class boundaries), phase3/results/core_edges_uniform_v3.csv.
  it4_thesis.py (thesis): phase1/effects_long.csv, phase1/sr_lr_summary.csv, phase1/qc.csv, phase3/results/core_edges_uniform_v3.csv
              and summary_uniform_v3.json.
  No document reads act3m's Phase 4, its Phase 5, its condition C5 or phase5/act (FREEZE.md, 6 Nov 08:55 IST).
Formats and rules are the builders' own (it5_p5.py, it5_supp.py, it5_ms_text.py, it5_thesis.py; copied here, nothing imported).
Counts and aggregate statistics only; no identifiers are written.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

CHAINS = Path("/data/derivatives/recipe_v4/chains")
A3, A10 = CHAINS / "act3m", CHAINS / "act10m_r2"
RUN3 = A3 / "phase1to5_dxscan"
SELFTEST = os.environ.get("P15_SELFTEST") == "1"
NEWMODE = "off" if SELFTEST else "scan"
OUTB = RUN3 / "off/compare_selftest" if SELFTEST else RUN3
OUT = OUTB / "comparison"
VERS = ("3M old", "3M new", "10M old", "10M new")
CT = ["CN-MCI", "CN-AD", "MCI-AD"]
GR = ("CN", "MCI", "AD")
MEAS = ["MD", "AxD", "RD", "FA"]
MINUS = "−"
SRC = "uniform_v3"
NNET = 9


def P(ver: str, k: int) -> Path:
    root = A3 if ver.startswith("3M") else A10
    return root / "phase1to5_dxscan" / NEWMODE / f"phase{k}" if ver.endswith("new") else root / f"phase{k}"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------ formats (copied, not imported)
def sgn(x, nd=3):                                   # it5_p5.py
    return f"{x:+.{nd}f}".replace("-", MINUS)


def fq5(q):                                         # it5_p5.py fq: q as the phase-5 tables print it
    return "" if not np.isfinite(q) else (f"{q:.3f}" if q >= 0.001 else f"{q:.0e}").replace("-", MINUS)


def tq(q):                                          # it5_p5.py: four decimals next to .05
    return f"{q:.4f}" if np.isfinite(q) and 0.0495 <= q < 0.0505 else fq5(q)


def tcell(d, q):                                    # it5_p5.py: 'δ (q)' of the Section 3.4 table
    return "" if not np.isfinite(d) else f"{sgn(d)} ({tq(q)})"


def fb(x):                                          # it5_p5.py: an interval bound
    if not np.isfinite(x):
        return ""
    if x == 0:
        return "0.000"
    for nd in range(3, 9):
        if round(x, nd) != 0:
            return sgn(x, nd)
    return sgn(x, 8)


def ci5(v):                                         # it5_p5.py ci
    return f"{fb(v[0])} [{fb(v[1])}, {fb(v[2])}]"


def dfmt(new, old):                                 # it5_p5.py: 'Difference' column
    d = new - old
    shown = round(round(new, 3) - round(old, 3), 3)
    if round(d, 3) == shown:
        return "0.000" if shown == 0 else sgn(d)
    if abs(d) < 0.005:
        return sgn(d, 4) if round(d, 4) != 0 else "0.000"
    return sgn(d)


def fp5(p):                                         # it5_p5.py fp
    return "< 0.001" if p < 0.001 else f"{p:.3f}"


def excl0(v):
    return (v[1] > 0 and v[2] > 0) or (v[1] < 0 and v[2] < 0)


def nstr(n):
    return f"CN {n['CN']}, MCI {n['MCI']}, AD {n['AD']}"


def num_s(x, nd=3, sign=True, grow=False):          # it5_supp.py num
    if x is None or not np.isfinite(x): return ""
    if x == 0: return f"{0:.{nd}f}"
    d = nd
    while grow and d < 6 and round(abs(x), d) == 0: d += 1
    return (f"{x:+.{d}f}" if sign else f"{x:.{d}f}").replace("-", MINUS)


def fq_s(q):                                        # it5_supp.py fq
    if q is None or not np.isfinite(q): return ""
    if q < 0.001:
        m, e = f"{q:.1e}".split("e")
        return "< 0.001" if (m, e) == ("1.0", "-03") else f"{m}e{e.replace('-', MINUS)}"
    return f"{q:.4f}" if 0.0495 <= q < 0.0505 else f"{q:.3f}"


def ci_s(d, lo, hi):                                # it5_supp.py ci
    return f"{num_s(d, grow=True)} [{num_s(lo, grow=True)}, {num_s(hi, grow=True)}]"


def sgb(x):                                         # it5_ms_text.py: a confidence-interval bound
    for d in (3, 4, 5):
        s = f"{x:+.{d}f}"
        if s.strip("+-").strip("0.") or d == 5:
            return s.replace("-", MINUS)


def qf_ms(q):                                       # it5_ms_text.py qf
    if not np.isfinite(q): return "n/a"
    if q < 0.001:
        m, e = f"{q:.1e}".split("e"); return f"{m}×10" + str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{q:.4f}" if f"{q:.3f}" == "0.050" else f"{q:.3f}"


def mi(x): return f"{x:.3f}".replace("-", MINUS)
def sg(x): return f"{x:+.3f}".replace("-", MINUS)
def sgc(x): return (f"{x:+.4f}" if abs(x) < 0.0005 else f"{x:+.3f}").replace("-", MINUS)      # it5_thesis.py
def cif(v, lo, hi): return f"{sg(v)}, 95% CI {sgc(lo)} to {sgc(hi)}" + (f" [unrounded estimate {v:+.5f}]" if abs(v) < 0.0005 else "")   # it5_thesis.py
def ci2_ms(v, lo, hi): return f"{sg(v)}, 95% CI {sgb(lo)} to {sgb(hi)}"                         # it5_ms_text.py ci2
def dash(ct): return ct.replace("-", "–")
def lst(xs): xs = list(xs); return "" if not xs else xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]
def vs(ct): return ct.replace("-", " versus ")


def near(v=None, q=None):
    """'near a cut-off', the independent checker's rule (it5_set.fragile): p or q in 0.04-0.06, or an interval bound within 0.005 of 0."""
    if q is not None and np.isfinite(q) and 0.04 <= q <= 0.06:
        return True
    return v is not None and min(abs(v[1]), abs(v[2])) <= 0.005


# ------------------------------------------------------------------------------------------------ readers (it5_p5.py / it5_supp.py)
def effects(ver):
    e = pd.read_csv(P(ver, 1) / "effects_long.csv")
    return e.assign(c=e.condition.astype(str).str.split().str[0])


def c2(ver):
    e = EL[ver]; e = e[e.c == "C2"]
    return {(r.feature, r.contrast): (float(r.delta), float(r.q), int(r.n_first), int(r.n_second)) for r in e.itertuples(index=False)}


def group_n(eff):
    n = {}
    for (_, ct), v in eff.items():
        a, b = ct.split("-")
        n[a], n[b] = max(n.get(a, 0), v[2]), max(n.get(b, 0), v[3])
    return {g: n[g] for g in GR}


def cond_n(ver, c="C2"):
    n = json.load(open(P(ver, 1) / "condition_notes.json"))
    return next(v for k, v in n.items() if k.startswith(c + " ") and k.endswith(" n"))


def srlr(ver):
    d = pd.read_csv(P(ver, 1) / "sr_lr_summary.csv")
    d = d[d.condition.astype(str).str.split().str[0] == "C2"]
    return {(r.kind, r.contrast): r for r in d.itertuples(index=False)}


def quartile(ver):
    c = pd.read_csv(P(ver, 2) / "tables/cutoffs_uniform_v3.csv")
    c = c[(c.condition == "P2") & c.scheme.str.startswith("Quartiles")]
    return ({r.contrast: (float(r.diff), float(r.lo), float(r.hi)) for r in c.itertuples(index=False)},
            (float(c.short_max_mm.iloc[0]), float(c.long_min_mm.iloc[0])))


def notes_q(ver):
    s = json.load(open(P(ver, 2) / f"tables/notes_{SRC}.json"))["P2"]["schemes"]
    return next(v for k, v in s.items() if k.startswith("Quartiles"))


def slopes(ver, region="Whole brain"):
    d = pd.read_csv(P(ver, 2) / "tables/interaction_uniform_v3.csv")
    d = d[(d.condition == "P2") & (d.region == region)]
    return {(r.measure, r.contrast): (float(r.I_delta), float(r.I_delta_lo), float(r.I_delta_hi), float(r.I_delta_p))
            for r in d.itertuples(index=False)}


def core(ver):
    c = pd.read_csv(P(ver, 3) / "results/core_edges_uniform_v3.csv")
    return set(zip(c.i.astype(int), c.j.astype(int)))


def p3_n(ver):
    s = json.load(open(P(ver, 3) / "results/summary_uniform_v3.json"))
    return s["n_P0"], s["n_P2"]


def split_p0(ver):
    s = pd.read_csv(P(ver, 3) / "results/C_split_half_uniform_v3.csv")
    return float(s[(s.condition == "P0") & (s["sample"] == "whole sample")].dice_median.iloc[0])


def dice(a, b):
    return 2 * len(a & b) / max(len(a) + len(b), 1)


def net_counts(eff):
    return {m: [sum(1 for (f, c), v in eff.items() if f.startswith("WB|") and f.split("|")[2] == m and c == ct and v[1] < 0.05) for ct in CT]
            for m in MEAS}


# ------------------------------------------------------------------------------------------------ the effect lists of the documents
KEY = [("Limbic AxD, CN–MCI", "WB|Limbic|AxD", "CN-MCI"), ("Salience AxD, CN–MCI", "WB|Salience_VAN|AxD", "CN-MCI"),
       ("Limbic AxD, CN–AD", "WB|Limbic|AxD", "CN-AD"), ("DMN FA, MCI–AD", "WB|DMN|FA", "MCI-AD"),
       ("Limbic LR-MD, CN–MCI", "TR|Limbic|LR-MD", "CN-MCI"), ("Limbic SR-AxD, CN–AD", "TR|Limbic|SR-AxD", "CN-AD"),
       ("Limbic SR-AxD, MCI–AD", "TR|Limbic|SR-AxD", "MCI-AD"), ("Limbic LRexc-MD, CN–MCI", "EX|Limbic|LRexc-MD", "CN-MCI"),
       ("DMN SRexc-RD, CN–AD", "EX|DMN|SRexc-RD", "CN-AD"), ("Frontoparietal SRexc-AxD, MCI–AD", "EX|Frontoparietal|SRexc-AxD", "MCI-AD"),
       ("Core coverage, CN–MCI", "COV|core|coverage", "CN-MCI"), ("Core coverage, CN–AD", "COV|core|coverage", "CN-AD"),
       ("Core coverage, MCI–AD", "COV|core|coverage", "MCI-AD")]                  # it5_p5.py KEY = it5_supp.py KEY = it5_ms_text.py K13
KX = [(f, ct) for _, f, ct in KEY]
KEYS39 = [("Limbic AxD", "WB|Limbic|AxD"), ("Subcortical AxD", "WB|Subcortical|AxD"), ("Salience AxD", "WB|Salience_VAN|AxD"),
          ("Limbic MD", "WB|Limbic|MD"), ("Limbic FA", "WB|Limbic|FA"), ("DMN FA", "WB|DMN|FA"), ("Limbic LR-MD", "TR|Limbic|LR-MD"),
          ("Limbic SR-AxD", "TR|Limbic|SR-AxD"), ("Limbic LRexc-MD", "EX|Limbic|LRexc-MD"), ("DMN SRexc-RD", "EX|DMN|SRexc-RD"),
          ("Salience LRexc-AxD", "EX|Salience_VAN|LRexc-AxD"), ("Frontoparietal SRexc-AxD", "EX|Frontoparietal|SRexc-AxD"),
          ("Core coverage", "COV|core|coverage")]                                 # it5_supp.py KEYS (Table S39(a))
NAME = {"WB|Limbic|AxD": "limbic AxD", "WB|Salience_VAN|AxD": "salience AxD", "WB|DMN|FA": "DMN FA",
        "TR|Limbic|LR-MD": "limbic long-range MD", "TR|Limbic|SR-AxD": "limbic short-range AxD",
        "EX|Limbic|LRexc-MD": "limbic long-range exception MD", "EX|DMN|SRexc-RD": "DMN short-range exception RD",
        "EX|Frontoparietal|SRexc-AxD": "frontoparietal short-range exception AxD", "COV|core|coverage": "core coverage"}
MSNAME = {"WB|Limbic|AxD": "limbic axial diffusivity", "WB|Salience_VAN|AxD": "salience-network axial diffusivity",
          "WB|DMN|FA": "default-mode FA", "TR|Limbic|LR-MD": "limbic long-range mean diffusivity",
          "TR|Limbic|SR-AxD": "limbic short-range axial diffusivity", "EX|Limbic|LRexc-MD": "limbic long-range exception mean diffusivity",
          "EX|DMN|SRexc-RD": "default-mode short-range exception radial diffusivity",
          "EX|Frontoparietal|SRexc-AxD": "frontoparietal short-range exception axial diffusivity", "COV|core|coverage": "core coverage"}
NETN = {"Visual": "visual", "Somatomotor": "somatomotor", "DorsalAttention": "dorsal attention", "Salience_VAN": "salience/ventral attention",
        "Limbic": "limbic", "Frontoparietal": "frontoparietal", "DMN": "default mode", "Subcortical": "subcortical",
        "Cerebellar": "cerebellar"}                                              # it5_ms_text.py NETN (manuscript label LBL)


def lab(x): return f"{NAME[x[0]]} at {dash(x[1])}"
def ms_lab(x): return f"the {MSNAME[x[0]]} difference between {x[1].split('-')[0]} and {x[1].split('-')[1]}"
def ms_lbl(x): return (f"core coverage in {vs(x[1])}" if x[0].startswith("COV") else
                       f"{NETN.get(x[0].split('|')[1], x[0].split('|')[1])} {x[0].split('|')[2]} in {vs(x[1])}")


# ------------------------------------------------------------------------------------------------ load
for v in VERS:
    for k in (1, 2, 3):
        if not P(v, k).is_dir():
            raise SystemExit(f"missing {P(v, k)}")
EL = {v: effects(v) for v in VERS}
E = {v: c2(v) for v in VERS}
N = {v: group_n(E[v]) for v in VERS}
for v in VERS:
    nc = {g: int(cond_n(v)[g]) for g in GR}
    if N[v] != nc:
        raise SystemExit(f"{v}: C2 n from the effects {N[v]} differs from condition_notes {nc}")
SR = {v: srlr(v) for v in VERS}
Q = {v: quartile(v) for v in VERS}
QN = {v: notes_q(v) for v in VERS}
S = {v: slopes(v) for v in VERS}
K = {v: core(v) for v in VERS}
NP3 = {v: p3_n(v) for v in VERS}
SPL = {v: split_p0(v) for v in VERS}
NETC = {v: net_counts(E[v]) for v in VERS}
QC = {v: pd.read_csv(P(v, 1) / "qc.csv", index_col=0) for v in VERS}
COV = {v: pd.read_csv(P(v, 1) / "covariates.csv").set_index("subject_id") for v in VERS}
for v in VERS:
    if sorted(QC[v].index) != sorted(COV[v].index):
        raise SystemExit(f"{v}: qc.csv and covariates.csv hold different participants")

# the label-free exception core of the 671 participants not enrolled with SMC (the thesis's 'core of the same 671 subjects'):
# iteration 4's Phase 3 core, whose P0 sample was all of them (checked); the labels-at-scan Phase 3 core uses those with a label
for v in ("3M old", "10M old"):
    if sum(NP3[v][0].values()) != int((QC[v].in_cohort == 1).sum()):
        raise SystemExit(f"{v}: the iteration-4 P0 core was not defined in all participants of the analysis cohort")
LF = {"3M": K["3M old"], "10M": K["10M old"]}
N_COHORT = int((QC["3M old"].in_cohort == 1).sum())


def tree_of(ver):
    root = A3 if ver.startswith("3M") else A10
    return root / "phase1to5_dxscan" / NEWMODE / "scratch_tree" if ver.endswith("new") and not SELFTEST else root / "analysis_tree"


def p1_core(ver):
    """The core whose coverage Phase 1 measures (COV|core|coverage; p1_features.py): edges that are an exception in more than half of
    the analysis tree's master cohort (all 671, whatever their label), from tree stage 17's edge-level exception flags."""
    t = tree_of(ver)
    e = pd.read_csv(t / "17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv", usecols=["subject_id", "i", "j", "exception_flag"])
    e = e[e.exception_flag == 1]
    n = pd.read_csv(t / "00_master/master_cohort.csv", usecols=["subject_id"]).subject_id.nunique()
    f = e.groupby(["i", "j"]).subject_id.nunique() / n
    return set((int(a), int(b)) for a, b in f[f > 0.5].index), int(n)


K1 = {v: p1_core(v) for v in VERS}


# ------------------------------------------------------------------------------------------------ one comparison (3M vs 10M) per labels
def block(a3, a10):
    """Everything Section 3.4 / S39 / S40 / the manuscript / the thesis computes from one (3M, 10M) pair of versions."""
    E3, EM = E[a3], E[a10]
    D3 = {x: E3[x][0] - EM[x][0] for x in KX if x in E3 and x in EM}
    if len(D3) != len(KX):
        raise SystemExit(f"{a3}/{a10}: a key effect is missing")
    NETX = [x for x in D3 if x[0].startswith(("WB|", "TR|"))]
    EC = [x for x in D3 if x[0].startswith(("EX|", "COV|"))]
    flip = [x for x in D3 if np.sign(E3[x][0]) != np.sign(EM[x][0])]
    status = [x for x in D3 if (E3[x][1] < 0.05) != (EM[x][1] < 0.05)]
    Q3, CUT3 = Q[a3]; Q10, CUT10 = Q[a10]
    S3, S10 = S[a3], S[a10]
    SR3 = {ct: SR[a3][("EX", ct)] for ct in CT}; SRA = {ct: SR[a10][("EX", ct)] for ct in CT}
    TR3 = {ct: SR[a3][("TR", ct)] for ct in CT}; TRA = {ct: SR[a10][("TR", ct)] for ct in CT}
    trip = lambda r: (r.diff, r.ci_lo, r.ci_hi)
    K3, K10 = K[a3], K[a10]
    dc = dice(K3, K10)
    return dict(E3=E3, EM=EM, D3=D3, mx_net=max(abs(D3[x]) for x in NETX), arg_ec=max(EC, key=lambda x: abs(D3[x])), flip=flip,
                status=status, Q3=Q3, Q10=Q10, CUT3=CUT3, CUT10=CUT10, S3=S3, S10=S10, dsl=max(abs(S3[x][0] - S10[x][0]) for x in S10),
                nsl3=sum(S3[x][3] < 0.05 for x in S3), nsl10=sum(S10[x][3] < 0.05 for x in S10), SR3=SR3, SRA=SRA, TR3=TR3, TRA=TRA,
                ex3=[ct for ct in CT if excl0(trip(SR3[ct]))], exa=[ct for ct in CT if excl0(trip(SRA[ct]))],
                K3=K3, K10=K10, shared=len(K3 & K10), dice=dc, split=SPL[a10],
                ov=("overlap as closely as two random halves of the pooled sample do" if round(dc, 2) >= round(SPL[a10], 2) else
                    "overlap largely" if dc >= 0.8 else "overlap only partly"),
                srz=all(not excl0(Qx[ct]) for Qx in (Q10, Q3) for ct in CT), mx13=max(abs(D3[x]) for x in KX),
                same13=sum(np.sign(E3[x][0]) == np.sign(EM[x][0]) for x in KX),
                tr3_equal=all(not excl0(trip(TR3[ct])) for ct in CT), m3_wide=all(NETC[a3][m][0] == NNET for m in ("AxD", "MD")),
                n3=N[a3], nm=N[a10])


B_OLD, B_NEW = block("3M old", "10M old"), block("3M new", "10M new")


def qc_story(a3, a10):
    """The participants of the 3M and 10M primary samples (counts only): QC differences and the labels of those who differ."""
    q10, q3, c3 = QC[a10], QC[a3].reindex(QC[a10].index), COV[a3].reindex(QC[a10].index)
    coh = q10.in_cohort == 1
    p10, p3 = coh & (q10.qc_fail == 0), coh & (q3.qc_fail == 0)
    only3, only10 = p3 & ~p10, p10 & ~p3
    r1 = q10.index[q10.qc_reason.astype(str).str.startswith("R1")]
    return dict(qc_pass_10m=int(p10.sum()), qc_pass_3m=int(p3.sum()), pass_only_at_3m=int(only3.sum()), pass_only_at_10m=int(only10.sum()),
                group_of_pass_only_at_3m=c3[only3].group.astype(str).value_counts().to_dict(),
                n_r1_10m=len(r1), r1_pass_at_3m=int((QC[a3].reindex(r1).qc_fail == 0).sum()),
                qc_exclusions_3m_beyond_r0=int((QC[a3].qc_fail.eq(1) & ~QC[a3].qc_reason.fillna("").astype(str).str.startswith("R0")).sum()),
                n3_minus_n10={g: N[a3][g] - N[a10][g] for g in GR})


QS_OLD, QS_NEW = qc_story("3M old", "10M old"), qc_story("3M new", "10M new")


# ------------------------------------------------------------------------------------------------ rows: old -> new
ROWS = []


def put(doc, where, quantity, old, new, kind="number", note=""):
    ROWS.append(dict(document=doc, location=where, quantity=quantity, iteration4=str(old), labels_at_scan=str(new),
                     changed="yes" if str(old) != str(new) else "no", kind=kind, note=note))


P5D, SUPD, MSD, THD = "Phase5_Robustness", "Supplementary_Information", "Manuscript", "Thesis"
for v in ("3M", "10M"):
    put("all", "samples", f"primary sample (C2), {v}", nstr(N[f"{v} old"]), nstr(N[f"{v} new"]))
    put("all", "samples", f"pooled sample of Phase 3 (P0; its core), {v}", nstr(NP3[f"{v} old"][0]), nstr(NP3[f"{v} new"][0]))
    put("all", "samples", f"primary sample of Phases 2-3 (P2), {v}", nstr(NP3[f"{v} old"][1]), nstr(NP3[f"{v} new"][1]))


def why_n3(qs):
    """it4_p5.py N3_WHY / it4_ms_text.py _plus1: why the 3M and 10M primary samples differ (or that they are the same people)."""
    if qs["n3_minus_n10"] == {"CN": 1, "MCI": 0, "AD": 0} and qs["pass_only_at_3m"] == 1 and qs["group_of_pass_only_at_3m"].get("CN") == 1:
        return "the 3-million chain keeps the one CN session that quality control removes at 10 million (whole-brain median MD above the far-out fence)"
    if all(v == 0 for v in qs["n3_minus_n10"].values()):
        extra = (f"; the {qs['pass_only_at_3m']} session that quality control removes only at 10 million has no diagnosis at its scan "
                 f"({qs['group_of_pass_only_at_3m']})" if qs["pass_only_at_3m"] and not any(g in GR for g in qs["group_of_pass_only_at_3m"]) else "")
        return "same n as at 10 million (no 'why' clause)" + extra
    return f"differs: {qs['n3_minus_n10']}"


put(P5D, "3.4 paragraph (s0); Section 4 bullet; Section 6", "3-million primary sample", nstr(N["3M old"]), nstr(N["3M new"]))
put(P5D, "3.4 paragraph (s0)", "10-million primary sample (main)", nstr(N["10M old"]), nstr(N["10M new"]))
put(P5D, "3.4 paragraph (s0)", "why the two samples differ (N3_WHY)", why_n3(QS_OLD), why_n3(QS_NEW), kind="text")


def p34(b):
    """Section 3.4: paragraph numbers and the note (it5_p5.py / it4_p5.py logic)."""
    E3, EM, D3 = b["E3"], b["EM"], b["D3"]
    x = b["arg_ec"]
    n3d = [f"{lab(y)}: {EM[y][2]}/{EM[y][3]} and {E3[y][2]}/{E3[y][3]}" for y in D3
           if (EM[y][2], EM[y][3]) != (b["nm"][y[1].split('-')[0]], b["nm"][y[1].split('-')[1]])
           or (E3[y][2], E3[y][3]) != (b["n3"][y[1].split('-')[0]], b["n3"][y[1].split('-')[1]])]
    return {
        "s1 largest |δ change|, network values": f"{b['mx_net']:.3f}",
        "s1 largest |δ change|, exception and coverage values": f"{abs(D3[x]):.3f} ({lab(x)}, {sgn(EM[x][0])} at 10 million, {sgn(E3[x][0])} at 3 million)",
        "s2 key effects that change sign": "; ".join(lab(y) for y in b["flip"]) or "none (every key effect keeps its sign)",
        "s2 key effects whose significance (q < 0.05) differs": "; ".join(
            f"{lab(y)}: 10 million {sgn(EM[y][0])} (q {tq(EM[y][1])}), 3 million {sgn(E3[y][0])} (q {tq(E3[y][1])})" for y in b["status"]) or "none",
        "s3 short − long (quartile cut-offs) includes zero in every contrast at both counts": "yes" if b["srz"] else "no",
        "s3 short − long (quartile cut-offs), 10 million and 3 million": ", ".join(f"{dash(ct)} {fb(b['Q10'][ct][0])} and {fb(b['Q3'][ct][0])}" for ct in CT),
        "s3 whole-brain slopes: largest |difference| per doubling of length": f"{b['dsl']:.3f}",
        "s3 whole-brain slopes with permutation p < 0.05: 10 million; 3 million": f"{b['nsl10']} of {len(b['S10'])}; {b['nsl3']} of {len(b['S3'])}",
        "s3x exception-edge short − long (C2) excludes zero, 10 million": ", ".join(dash(c) for c in b["exa"]) or "none",
        "s3x exception-edge short − long (C2) excludes zero, 3 million": ", ".join(dash(c) for c in b["ex3"]) or "none",
        "s4 pooled-sample cores: 10M edges / 3M edges / shared / Dice": f"{len(b['K10'])} / {len(b['K3'])} / {b['shared']} / {b['dice']:.2f}",
        "s4 overlap wording (rule: against the 10M split-half Dice; >= 0.8 'largely')": f"{b['ov']} (split-half median Dice {b['split']:.2f})",
        "note: quartile cut-offs (mm), 10 million; 3 million": f"{b['CUT10'][0]:.1f}/{b['CUT10'][1]:.1f}; {b['CUT3'][0]:.1f}/{b['CUT3'][1]:.1f}",
        "note: why the cut-offs differ": (
            "the cut-offs are lower at 3 million because long edges are absent more often there"
            if b["CUT3"][0] < b["CUT10"][0] and b["CUT3"][1] < b["CUT10"][1] else
            "the cut-offs are higher at 3 million because short edges are absent more often there"
            if b["CUT3"][0] > b["CUT10"][0] and b["CUT3"][1] > b["CUT10"][1] else "the cut-offs differ only because the edges present differ"),
        "note: exception values in participants with such edges (10M and 3M n)": "; ".join(n3d) or "none"}


PO, PN = p34(B_OLD), p34(B_NEW)
for k in PO:
    put(P5D, "3.4 paragraph / table note", k, PO[k], PN[k], kind="text" if ("wording" in k or "why" in k) else "number")


def p34_table(b):
    E3, EM = b["E3"], b["EM"]
    tr = lambda r: (r.diff, r.ci_lo, r.ci_hi)
    rows = [{"Quantity": KEY[KX.index(x)][0], "10 million (main)": tcell(*EM[x][:2]), "3 million": tcell(*E3[x][:2]),
             "Difference": dfmt(E3[x][0], EM[x][0])} for x in KX]
    rows += [{"Quantity": f"Short − long, all edges (P2), {dash(ct)}", "10 million (main)": ci5(b["Q10"][ct]), "3 million": ci5(b["Q3"][ct]),
              "Difference": dfmt(b["Q3"][ct][0], b["Q10"][ct][0])} for ct in CT]
    rows += [{"Quantity": f"Short − long, exception edges (C2), {dash(ct)}", "10 million (main)": ci5(tr(b["SRA"][ct])),
              "3 million": ci5(tr(b["SR3"][ct])), "Difference": dfmt(b["SR3"][ct].diff, b["SRA"][ct].diff)} for ct in CT]
    rows += [{"Quantity": "Whole-brain slopes with permutation p < 0.05", "10 million (main)": f"{b['nsl10']} of {len(b['S10'])}",
              "3 million": f"{b['nsl3']} of {len(b['S3'])}", "Difference": f"largest {b['dsl']:.3f}"},
             {"Quantity": "Core edges (pooled sample)", "10 million (main)": str(len(b["K10"])), "3 million": str(len(b["K3"])),
              "Difference": f"{b['shared']} shared, Dice {b['dice']:.2f}"}]
    return pd.DataFrame(rows)


T34_OLD, T34_NEW = p34_table(B_OLD), p34_table(B_NEW)
for (_, ro), (_, rn) in zip(T34_OLD.iterrows(), T34_NEW.iterrows()):
    for col in ("10 million (main)", "3 million", "Difference"):
        put(P5D, "3.4 table", f"{ro.Quantity}: {col}", ro[col], rn[col])


def appb(b):
    return pd.DataFrame([{"Measure": m, "Contrast": dash(ct), "10 million (main)": f"{ci5(b['S10'][(m, ct)][:3])} p {fp5(b['S10'][(m, ct)][3])}",
                          "3 million": f"{ci5(b['S3'][(m, ct)][:3])} p {fp5(b['S3'][(m, ct)][3])}",
                          "Difference": dfmt(b["S3"][(m, ct)][0], b["S10"][(m, ct)][0])} for ct in CT for m in MEAS])


AB_OLD, AB_NEW = appb(B_OLD), appb(B_NEW)
for (_, ro), (_, rn) in zip(AB_OLD.iterrows(), AB_NEW.iterrows()):
    for col in ("10 million (main)", "3 million", "Difference"):
        put(P5D, "Appendix B", f"{ro.Measure} {ro.Contrast}: {col}", ro[col], rn[col])
put(P5D, "Appendix B note", "n: 10 million; 3 million", f"{nstr(N['10M old'])}; {nstr(N['3M old'])}", f"{nstr(N['10M new'])}; {nstr(N['3M new'])}")


def status_txt(b, x):
    E3, EM = b["E3"], b["EM"]; up = E3[x][1] < 0.05
    return (f"{lab(x)} reaches q < 0.05 at {'3' if up else '10'} million ({sgn((E3 if up else EM)[x][0])}, q {tq((E3 if up else EM)[x][1])}) "
            f"but not at {'10' if up else '3'} million ({sgn((EM if up else E3)[x][0])}, q {tq((EM if up else E3)[x][1])})")


def srl(D, ex):
    return "; ".join(f"{ci5((D[ct].diff, D[ct].ci_lo, D[ct].ci_hi))}; {ct.split('-')[0]} {int(D[ct].n_first)}, {ct.split('-')[1]} {int(D[ct].n_second)}"
                     for ct in ex)


def bullets(b):
    """it4_p5.py Section 4 bullets that name 3 million."""
    st = b["status"]
    mx_all = max(abs(v) for v in b["D3"].values())
    if not b["flip"] and len(st) <= 1:
        bl = (f"Mention that the results hold with 3 million streamlines ({nstr(b['n3'])}; largest change in a key δ {mx_all:.3f}; "
              f"pooled-sample cores {b['shared']} edges shared, Dice {b['dice']:.2f})" + (", except that " + status_txt(b, st[0]) if st else "") + ".")
    else:
        bl = (f"Report that with 3 million streamlines ({nstr(b['n3'])}) {len(b['flip'])} key effects change sign and {len(st)} change significance"
              + (": " + "; ".join(status_txt(b, x) for x in st) if st else "") + ".")
    ex3, exa = b["ex3"], b["exa"]
    exb = ("with 3 million streamlines it " + (f"excludes zero at {' and '.join(dash(c) for c in ex3)} ({srl(b['SR3'], ex3)})" if ex3 else
                                                "includes zero in every contrast")
           + ((f", as at 10 million ({srl(b['SRA'], exa)})" if exa else ", as at 10 million") if ex3 == exa else
              f" (10 million: {'excludes zero at ' + ' and '.join(dash(c) for c in exa) if exa else 'includes zero in every contrast'})"))
    return {"bullet 'Mention that the results hold with 3 million streamlines' / 'Report that ...'": bl,
            "bullet on the exception-edge short − long (its 3-million part)": exb}


BO, BN = bullets(B_OLD), bullets(B_NEW)
for k in BO:
    put(P5D, "Section 4 (suggested changes)", k, BO[k], BN[k], kind="text")


def p5_ms(b):
    """it4_p5.py Section 6 (suggested manuscript text): the two Results sentences on 3 million."""
    st = b["status"]
    mx_all = max(abs(v) for v in b["D3"].values())
    s1 = (f"With 3 million instead of 10 million streamlines (primary sample {nstr(b['n3'])}), the effect sizes of the leading effects "
          f"changed by at most {mx_all:.2f} and the exception cores of the pooled sample overlapped with a Dice coefficient of {b['dice']:.2f}"
          + (", although " + " and ".join(ms_lab(x) for x in st) + " reached q < 0.05 at one streamline count only" if st else "") + ".")
    f2 = lambda D, ct: (f"{fb(D[ct].diff)}, 95% CI {fb(D[ct].ci_lo)} to {fb(D[ct].ci_hi)}; {ct.split('-')[0]} {int(D[ct].n_first)}, "
                        f"{ct.split('-')[1]} {int(D[ct].n_second)}")
    ex3, exa = b["ex3"], b["exa"]
    btw = lambda c: f"between {c.split('-')[0]} and {c.split('-')[1]}"
    if ex3:
        d = (", with larger long-range effects" if all(b["SR3"][c].diff < 0 for c in ex3) else
             ", with larger short-range effects" if all(b["SR3"][c].diff > 0 for c in ex3) else "")
        vals = f2(b["SR3"], ex3[0]) if len(ex3) == 1 else "; ".join(f"{btw(c)} {f2(b['SR3'], c)}" for c in ex3)
        part = f"excluded zero {' and '.join(btw(c) for c in ex3)}{d} ({vals})"
    else:
        part = "included zero in every contrast" + (" (" + "; ".join(f"{btw(c)} {f2(b['SR3'], c)}" for c in exa) + ")" if exa else "")
    tail = ((", as with 10 million" + ((" (" + (f2(b["SRA"], exa[0]) if len(exa) == 1 else "; ".join(f"{btw(c)} {f2(b['SRA'], c)}" for c in exa))
                                         + ")") if exa else "")) if ex3 == exa else
            f" (10 million: {'excluded zero ' + ' and '.join(btw(c) for c in exa) if exa else 'included zero in every contrast'})")
    s2 = "With 3 million streamlines, the difference between short- and long-range exception effects " + part + tail + "."
    return {"Results sentence: leading effects and core Dice at 3 million": s1, "Results sentence: exception-edge short − long at 3 million": s2}


MO, MN = p5_ms(B_OLD), p5_ms(B_NEW)
for k in MO:
    put(P5D, "Section 6 (suggested manuscript text)", k, MO[k], MN[k], kind="text")


# ---- Supplementary Table S39(a), its legend, S39(b), S40, the S25 note (it4_supp.py logic, it5_supp.py formats)
def getd(ver, f, ct):
    e = EL[ver]; r = e[(e.c == "C2") & (e.feature == f) & (e.contrast == ct)]
    return (float(r.delta.iloc[0]), float(r.q.iloc[0]), int(r.n_first.iloc[0]), int(r.n_second.iloc[0])) if len(r) else (np.nan, np.nan, None, None)


def dq(ver, f, ct):
    d = getd(ver, f, ct)
    return "n/a" if not np.isfinite(d[0]) else f"{num_s(d[0])} ({fq_s(d[1])})"


S39A = []
for lab_, f in KEYS39:
    for ct in CT:
        star = " *" if (f, ct) in KX else ""
        dn = getd("3M new", f, ct)
        S39A.append({"Effect": lab_, "Contrast": dash(ct) + star, "Main analysis (10 million), labels at scan": dq("10M new", f, ct),
                     "Three million, iteration 4": dq("3M old", f, ct), "Three million, labels at scan": dq("3M new", f, ct),
                     "q near 0.05 (0.04-0.06), 3M labels at scan": "yes" if near(q=dn[1]) else ""})
        put(SUPD, "Table S39(a), column 'Three million streamlines'", f"{lab_} {dash(ct)}{star}", dq("3M old", f, ct), dq("3M new", f, ct))
S39A = pd.DataFrame(S39A)


def s39_legend(a3, a10, b, k3, k10):
    nf = lambda ver: (getd(ver, "WB|Limbic|AxD", "CN-MCI")[2], getd(ver, "WB|Limbic|AxD", "CN-MCI")[3], getd(ver, "WB|Limbic|AxD", "CN-AD")[3])
    tri = lambda ver, f: (getd(ver, f, "CN-MCI")[2], getd(ver, f, "CN-MCI")[3], getd(ver, f, "CN-AD")[3])
    red = [f"{lab_}: {'/'.join(str(v) for v in tri(a3, f))}" + ("" if tri(a3, f) != nf(a3) else " (full)")
           for lab_, f in KEYS39 if f.startswith(("EX", "COV")) and (tri(a3, f) != nf(a3) or tri(a10, f) != nf(a10))]
    return {"S39 legend: δ changed by at most ... with three million streamlines (13 leading effects, against the main analysis)":
                f"{max(abs(getd(a10, f, ct)[0] - getd(a3, f, ct)[0]) for f, ct in KX):.3f}",
            "S39 legend: leading effects that kept their sign": f"{sum(np.sign(getd(a10, f, ct)[0]) == np.sign(getd(a3, f, ct)[0]) for f, ct in KX)} of {len(KX)}",
            "S39 legend: exception core with three million streamlines (label-free cores of the 671; recommended)":
                f"{len(k3)} edges, Dice {dice(k3, k10):.2f} with the {len(k10)}-edge main core ({len(k3 & k10)} shared, Dice {dice(k3, k10):.3f})",
            "S39 legend, alternative: Phase 3 pooled-sample cores (labels at scan: the participants with a label)":
                f"{len(b['K3'])} edges, Dice {b['dice']:.2f} with the {len(b['K10'])}-edge main core ({b['shared']} shared, Dice {b['dice']:.3f})",
            "S39/S40 legends: n (CN/MCI/AD), three million": "/".join(str(v) for v in nf(a3)),
            "S39 legend: exception effects with fewer participants, three-million arm (n CN/MCI/AD; listed when any arm differs)":
                "; ".join(red) or "none"}


LO, LN = s39_legend("3M old", "10M old", B_OLD, LF["3M"], LF["10M"]), s39_legend("3M new", "10M new", B_NEW, LF["3M"], LF["10M"])
for k in LO:
    put(SUPD, "Table S39 legend", k, LO[k], LN[k])


SEEDF = RUN3 / "independent_check/outputs2/c3_seed_summary.txt"
SEED = {}
if SEEDF.is_file() and not SELFTEST:
    for _l in SEEDF.read_text().splitlines():
        _m = re.match(r"(\S+)\s+EX\s+(\S+)\s+diff \S+\s+own seeds n=(\d+): upper (\S+)\.\.(\S+),.*upper>=0 in (\d+)/(\d+)", _l)
        if _m:
            SEED[(_m.group(1), _m.group(2))] = dict(n=int(_m.group(3)), lo=_m.group(4), hi=_m.group(5), incl=int(_m.group(6)))


def seed_txt(ver, ct):
    """The independent check's bootstrap with other seeds (B = 2,000 each) for an exception-edge interval of the scan runs."""
    s = SEED.get(({"3M new": "3M_scan", "10M new": "10M_scan"}.get(ver, ""), ct))
    if not s:
        return ""
    r = SR[ver][("EX", ct)]
    chain_excl = excl0((r.diff, r.ci_lo, r.ci_hi))                 # the chain's interval (seed 20261024)
    verdict = ((" - SEED-FRAGILE: 'excludes zero' holds only with the chain's seed" if s["incl"] > s["n"] / 2 else
                " - seed-fragile" if s["incl"] else " - robust") if chain_excl else
               (" - robust (includes zero with every seed, as with the chain's)" if s["incl"] == s["n"] else " - seed-fragile"))
    return f"other seeds (independent check): interval includes zero in {s['incl']} of {s['n']}, upper bound {s['lo']} to {s['hi']}" + verdict


def s39b(ver):
    out = []
    for ct in CT:
        r = SR[ver][("EX", ct)]; g1, g2 = ct.split("-")
        out.append({"Contrast": dash(ct), "SR mean |δ|": f"{r.sr_mean:.3f}", "LR mean |δ|": f"{r.lr_mean:.3f}",
                    "SR − LR [95% CI]": ci_s(r.diff, r.ci_lo, r.ci_hi), "SR > LR cells": f"{int(r.sr_gt_lr)}/{int(r.n_cells)}",
                    "n": f"{g1} {int(r.n_first)}, {g2} {int(r.n_second)}",
                    "95% interval": "below zero" if r.ci_hi < 0 else "above zero" if r.ci_lo > 0 else "includes zero",
                    "near a cut-off (a bound within 0.005 of zero)": "yes" if near((r.diff, r.ci_lo, r.ci_hi)) else "no",
                    "other bootstrap seeds": seed_txt(ver, ct)})
    return pd.DataFrame(out)


S39B_OLD, S39B_NEW = s39b("3M old"), s39b("3M new")
for (_, ro), (_, rn) in zip(S39B_OLD.iterrows(), S39B_NEW.iterrows()):
    for col in S39B_OLD.columns[1:]:
        put(SUPD, "Table S39(b), rows 'Three million streamlines'", f"{ro.Contrast}: {col}", ro[col], rn[col])
S40 = pd.DataFrame([{"Measure": m, "Main analysis, labels at scan": " / ".join(str(x) for x in NETC["10M new"][m]),
                     "Three million, iteration 4": " / ".join(str(x) for x in NETC["3M old"][m]),
                     "Three million, labels at scan": " / ".join(str(x) for x in NETC["3M new"][m])} for m in ("AxD", "MD", "RD", "FA")])
for r in S40.itertuples(index=False):
    put(SUPD, "Table S40, column 'Three million streamlines'", f"{r.Measure} (CN–MCI / CN–AD / MCI–AD)", r[2], r[3])
put(SUPD, "Table S25 note (exclusions)", "session(s) removed by QC at 10 million: pass QC at 3 million / their group at 3 million",
    f"{QS_OLD['r1_pass_at_3m']} of {QS_OLD['n_r1_10m']} / {QS_OLD['group_of_pass_only_at_3m']}",
    f"{QS_NEW['r1_pass_at_3m']} of {QS_NEW['n_r1_10m']} / {QS_NEW['group_of_pass_only_at_3m']}", kind="text",
    note="iteration 4: 'within the fence and part of the primary sample'; labels at scan: within the fence but without a diagnosis "
         "at its scan, so in no group comparison (part of the label-free definitions only)")

# ---- manuscript (it4_ms_text.py logic)
put(MSD, "Methods, EDR classes", "class boundaries with the first three million (mm)",
    f"{QN['3M old'][0]:.1f} and {QN['3M old'][1]:.1f}", f"{QN['3M new'][0]:.1f} and {QN['3M new'][1]:.1f}")
put(MSD, "Methods, EDR classes", "class boundaries with ten million (mm; already in the document)",
    f"{QN['10M old'][0]:.1f} and {QN['10M old'][1]:.1f}", f"{QN['10M new'][0]:.1f} and {QN['10M new'][1]:.1f}")
for ct in ("CN-AD", "CN-MCI", "MCI-AD"):
    ro, rn = B_OLD["SR3"][ct], B_NEW["SR3"][ct]
    put(MSD, "Results, length paragraph (exception edges; robustness list)", f"three million: exception short − long {dash(ct)} (n)",
        f"{ci2_ms(ro.diff, ro.ci_lo, ro.ci_hi)}; {ct.split('-')[0]} {int(ro.n_first)}, {ct.split('-')[1]} {int(ro.n_second)}"
        f" [{'excludes' if excl0((ro.diff, ro.ci_lo, ro.ci_hi)) else 'includes'} zero]",
        f"{ci2_ms(rn.diff, rn.ci_lo, rn.ci_hi)}; {ct.split('-')[0]} {int(rn.n_first)}, {ct.split('-')[1]} {int(rn.n_second)}"
        f" [{'excludes' if excl0((rn.diff, rn.ci_lo, rn.ci_hi)) else 'includes'} zero]")


def ms_robust(b, qs, dice_core):
    """it4_ms_text.py: the three-million sentence of the Results robustness paragraph (now the '[Not re-run ...]' marker)."""
    st = b["status"]; E3 = b["E3"]
    sigw = lambda x: "became significant" if E3[x][1] < 0.05 else "lost significance"
    plus1 = qs["n3_minus_n10"] == {"CN": 1, "MCI": 0, "AD": 0} and qs["pass_only_at_3m"] == 1
    pre = ("the same participants plus the CN session that the MD fence excluded at ten million streamlines but not at three million: "
           if plus1 else "the same participants: " if b["n3"] == b["nm"] else "")
    return (f"With the first three million streamlines of each tractogram ({pre}{nstr(b['n3'])}), "
            + (f"all {len(KX)}" if b["same13"] == len(KX) else f"{b['same13']} of the {len(KX)}")
            + f" key effects of the confound-control analysis (Supplementary Table S27) kept their sign and δ changed by at most {b['mx13']:.3f} "
              "(Supplementary Table S39)"
            + ("; " + lst([f"{ms_lbl(x)} {sigw(x)} (δ = {mi(E3[x][0])}, q = {qf_ms(E3[x][1])})" for x in st]) if st else "; none changed significance")
            + f"; the cores overlapped with Dice {dice_core:.2f}.")


put(MSD, "Results, robustness paragraph (in place of '[Not re-run for these groups: the check with the first three million ...]')",
    "three-million sentence", ms_robust(B_OLD, QS_OLD, dice(LF['3M'], LF['10M'])), ms_robust(B_NEW, QS_NEW, dice(LF['3M'], LF['10M'])), kind="text")

# ---- thesis (it4_thesis.py logic)
for m in ("AxD", "MD", "RD", "FA"):
    put(THD, "Results, network counts (three million)", f"{m}: networks with q < 0.05 (CN–MCI / CN–AD / MCI–AD)",
        " / ".join(str(x) for x in NETC["3M old"][m]), " / ".join(str(x) for x in NETC["3M new"][m]))
put(THD, "Results, network counts (three million)", "n", nstr(N["3M old"]), nstr(N["3M new"]))
for ct in CT:
    ro, rn = B_OLD["TR3"][ct], B_NEW["TR3"][ct]
    put(THD, "Results, short − long over all edges (Phase 1, C2), three million", dash(ct), cif(ro.diff, ro.ci_lo, ro.ci_hi), cif(rn.diff, rn.ci_lo, rn.ci_hi))
put(THD, "Results, short − long over all edges, three million", "every interval includes zero ('every interval also includes zero')",
    "yes" if B_OLD["tr3_equal"] else "no", "yes" if B_NEW["tr3_equal"] else "no", kind="verdict")
ro, rn = B_OLD["SR3"]["CN-AD"], B_NEW["SR3"]["CN-AD"]
put(THD, "Results, exception CN–AD robustness list", "with three million streamlines (exception short − long, CN–AD; n)",
    f"{cif(ro.diff, ro.ci_lo, ro.ci_hi)}; CN {int(ro.n_first)}, AD {int(ro.n_second)}", f"{cif(rn.diff, rn.ci_lo, rn.ci_hi)}; CN {int(rn.n_first)}, AD {int(rn.n_second)}")
for ct in CT:
    xo, xn = B_OLD["E3"][("COV|core|coverage", ct)], B_NEW["E3"][("COV|core|coverage", ct)]
    put(THD, "Results, coverage with other core definitions (three million)", f"core coverage {dash(ct)}: δ, q (n)",
        f"δ = {mi(xo[0])}, q = {qf_ms(xo[1])}; {ct.split('-')[0]} {xo[2]}, {ct.split('-')[1]} {xo[3]}",
        f"δ = {mi(xn[0])}, q = {qf_ms(xn[1])}; {ct.split('-')[0]} {xn[2]}, {ct.split('-')[1]} {xn[3]}")
put(THD, "Results and Discussion", "CN–MCI core coverage significant with three million (m3_mci)",
    "yes" if B_OLD["E3"][("COV|core|coverage", "CN-MCI")][1] < 0.05 else "no",
    "yes" if B_NEW["E3"][("COV|core|coverage", "CN-MCI")][1] < 0.05 else "no", kind="verdict")
put(THD, "Discussion", "AxD and MD separate CN from MCI in every network with three million (m3_wide)",
    "yes" if B_OLD["m3_wide"] else "no", "yes" if B_NEW["m3_wide"] else "no", kind="verdict")
put(THD, "Results, exception core (T82, kept in iteration 5)", "label-free core of the 671 at 3 million (Dice with the 10-million label-free core)",
    f"{len(LF['3M'])} edges (Dice {dice(LF['3M'], LF['10M']):.2f} with the {len(LF['10M'])}-edge core)",
    f"{len(LF['3M'])} edges (Dice {dice(LF['3M'], LF['10M']):.2f} with the {len(LF['10M'])}-edge core)", note="label-free: the same files, nothing to change")
put("all", "exception core", "Phase 3 pooled-sample core (P0) at 3M vs 10M (edges; participants it is defined in)",
    f"{len(K['3M old'])} vs {len(K['10M old'])} ({sum(NP3['3M old'][0].values())} participants)",
    f"{len(K['3M new'])} vs {len(K['10M new'])} ({sum(NP3['3M new'][0].values())} participants)")
put("all", "exception core", "3M Phase 3 pooled-sample core = the label-free 671 core (same edges)", "yes",
    "yes" if K["3M new"] == LF["3M"] else f"no ({len(K['3M new'] & LF['3M'])} shared; {len(K['3M new'])} vs {len(LF['3M'])})", kind="verdict")

# ---- rule-based answers of the documents (verdicts), old -> new
VERD = [("every key effect keeps its sign at 3 million (13 key effects)", not B_OLD["flip"], not B_NEW["flip"]),
        ("number of key effects whose significance (q < 0.05) differs between 10 and 3 million", len(B_OLD["status"]), len(B_NEW["status"])),
        ("Phase 5 Section 4 bullet", "mention that the results hold" if not B_OLD["flip"] and len(B_OLD["status"]) <= 1 else "report the changes",
         "mention that the results hold" if not B_NEW["flip"] and len(B_NEW["status"]) <= 1 else "report the changes"),
        ("P2 quartile short − long includes zero in every contrast at both counts", B_OLD["srz"], B_NEW["srz"]),
        ("whole-brain slopes with permutation p < 0.05 at 3 million (of 12)", B_OLD["nsl3"], B_NEW["nsl3"]),
        ("exception-edge short − long (C2) excludes zero at 3 million in", ", ".join(dash(c) for c in B_OLD["ex3"]) or "none",
         ", ".join(dash(c) for c in B_NEW["ex3"]) or "none"),
        ("exception-edge short − long: the same contrasts exclude zero at 3 and 10 million", B_OLD["ex3"] == B_OLD["exa"], B_NEW["ex3"] == B_NEW["exa"]),
        ("pooled-sample core overlap wording", B_OLD["ov"], B_NEW["ov"]),
        ("3M primary sample = 10M primary sample + the session QC removes at 10M", QS_OLD["n3_minus_n10"] == {"CN": 1, "MCI": 0, "AD": 0},
         QS_NEW["n3_minus_n10"] == {"CN": 1, "MCI": 0, "AD": 0}),
        ("3M and 10M primary samples have the same n", B_OLD["n3"] == B_OLD["nm"], B_NEW["n3"] == B_NEW["nm"])]
for k, o, n in VERD:
    put("all", "rule-based answers", k, o, n, kind="verdict")

# ---- Phase 1 verdict matrix at 3 million (holds / weakened / reversed against the published estimate): not quoted for 3 million
VM = {}
for v in ("3M old", "3M new"):
    VM[v] = pd.read_csv(P(v, 1) / "tables/verdict_matrix.csv", index_col=0)["C2"]
VMT = pd.DataFrame({"Iteration 4": VM["3M old"], "Labels at scan": VM["3M new"]})
VMT["Changed"] = np.where(VMT["Iteration 4"] != VMT["Labels at scan"], "yes", "no")
VMT["Note"] = ["'reversed' rests on the MCI–AD exception-edge interval: " + seed_txt("3M new", "MCI-AD") if ("exceptions, MCI" in i and seed_txt("3M new", "MCI-AD")) else ""
               for i in VMT.index]

# ---- near-cut-off values (the checker's rule) at 3 million, labels at scan
FRAG = []
for x in KX:
    d = E["3M new"][x]
    if near(q=d[1]):
        FRAG.append(f"{lab(x)}: δ {sgn(d[0])}, q {tq(d[1])}")
for ct in CT:
    r = SR["3M new"][("EX", ct)]
    if near((r.diff, r.ci_lo, r.ci_hi)):
        FRAG.append(f"exception-edge short − long {dash(ct)}: {ci5((r.diff, r.ci_lo, r.ci_hi))}")
    r = SR["3M new"][("TR", ct)]
    if near((r.diff, r.ci_lo, r.ci_hi)):
        FRAG.append(f"all-edge short − long (Phase 1) {dash(ct)}: {ci5((r.diff, r.ci_lo, r.ci_hi))}")
    v = Q["3M new"][0][ct]
    if near(v):
        FRAG.append(f"P2 quartile short − long {dash(ct)}: {ci5(v)}")
for x, v in S["3M new"].items():
    if near(v[:3], q=v[3]):
        FRAG.append(f"whole-brain slope {x[0]} {dash(x[1])}: {ci5(v[:3])} p {fp5(v[3])}")

# ------------------------------------------------------------------------------------------------ write the CSVs
OUT.mkdir(parents=True, exist_ok=True)
_S3, _S10 = f"act3m/phase1to5_dxscan/{NEWMODE}", f"act10m_r2/phase1to5_dxscan/{NEWMODE}"
_EF = f"{_S3}/phase1/effects_long.csv (C2); 10M: {_S10}/phase1/effects_long.csv (C2); iteration 4: act3m/phase1, act10m_r2/phase1"


def source_of(r):
    """The file each document number is read from (labels at scan; iteration 4 = the same file in the frozen root)."""
    loc, q = r["location"], r["quantity"]
    ql = q.lower()
    rules = [
        (lambda: "sentence" in ql or ql.startswith("bullet 'mention"), f"{_EF}; cores: {_S3}/phase3/results/core_edges_uniform_v3.csv and {_S10}/phase3/results/core_edges_uniform_v3.csv"),
        (lambda: "fewer participants" in ql, f"{_S3}/phase1/effects_long.csv (C2, n_first/n_second of the exception effects)"),
        (lambda: "Appendix B" in loc or "slope" in q, f"{_S3}/phase2/tables/interaction_uniform_v3.csv (P2, Whole brain); 10M: {_S10}/phase2/tables/interaction_uniform_v3.csv"),
        (lambda: "all edges (P2)" in q or "quartile" in q.lower() and "short" in q, f"{_S3}/phase2/tables/cutoffs_uniform_v3.csv (P2, Quartiles); 10M: {_S10}/phase2/tables/cutoffs_uniform_v3.csv"),
        (lambda: "class boundaries" in q or "cut-offs" in q, f"{_S3}/phase2/tables/notes_uniform_v3.json and cutoffs_uniform_v3.csv (P2 quartiles) = {_S3}/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv"),
        (lambda: "over all edges" in loc or "over all edges" in q or "all-edge" in q, f"{_S3}/phase1/sr_lr_summary.csv (C2, kind TR)"),
        (lambda: "exception" in ql and ("short − long" in ql or "excludes zero" in ql) or "S39(b)" in loc,
         f"{_S3}/phase1/sr_lr_summary.csv (C2, kind EX); 10M: {_S10}/phase1/sr_lr_summary.csv"),
        (lambda: "bullet on the exception" in q or "exception-edge short − long at 3 million" in q, f"{_S3}/phase1/sr_lr_summary.csv (C2, kind EX); 10M: {_S10}/phase1/sr_lr_summary.csv"),
        (lambda: "core" in q.lower() and ("edges" in q or "Dice" in q or "core edges" in q.lower() or "label-free" in q or "pooled-sample core" in q or "= the label-free" in q),
         f"{_S3}/phase3/results/core_edges_uniform_v3.csv (+ summary_uniform_v3.json n_P0); 10M: {_S10}/phase3/results/core_edges_uniform_v3.csv; "
         "label-free: act3m/phase3 and act10m_r2/phase3 (frozen, P0 = 671)"),
        (lambda: "Table S25" in loc or "N3_WHY" in q or "QC" in q, f"{_S3}/phase1/qc.csv and covariates.csv; 10M: {_S10}/phase1/qc.csv"),
        (lambda: "networks with q" in q or "network counts" in loc or "Table S40" in loc or "m3_wide" in q, f"{_S3}/phase1/effects_long.csv (C2, kind WB, q < 0.05)"),
        (lambda: "sample" in q or q == "n" or "n:" in q or "n (CN/MCI/AD)" in q, f"{_S3}/phase1/condition_notes.json ('C2 ... n'), phase3/results/summary_uniform_v3.json (n_P0, n_P2)"),
        (lambda: "split-half" in q or "overlap wording" in q, f"{_S3}/phase3/results/core_edges_uniform_v3.csv; 10M split-half Dice: {_S10}/phase3/results/C_split_half_uniform_v3.csv"),
    ]
    for cond, s in rules:
        if cond():
            return s
    return _EF                                   # key effects, coverage, S39(a), sentences built from the C2 effects


R = pd.DataFrame(ROWS)
R["source"] = [source_of(r) for _, r in R.iterrows()]
_mad = seed_txt("3M new", "MCI-AD")
_q10 = E["10M new"][("COV|core|coverage", "CN-AD")][1]
for i, r in R.iterrows():
    v = str(r.labels_at_scan)
    if _mad and "kind EX" in r.source and ("MCI–AD" in v or "MCI and AD" in v or "MCI–AD" in r.quantity):
        R.at[i, "note"] = (str(r.note) + "; " if r.note else "") + "MCI–AD at 3 million: " + _mad
    if "coverage" in v and ("q 0.056" in v or "q = 0.056" in v):
        R.at[i, "note"] = (str(r.note) + "; " if r.note else "") + f"CN–AD coverage changes status from 10M q {tq(_q10)} (near the cut-off) to 3M q < 0.05"
if (R.source == "").any():
    raise SystemExit("a document number without a source")
R.to_csv(OUT / "document_numbers.csv", index=False)
T34_OLD.to_csv(OUT / "phase5_s34_table_iteration4.csv", index=False); T34_NEW.to_csv(OUT / "phase5_s34_table_labels_at_scan.csv", index=False)
AB_OLD.to_csv(OUT / "phase5_appendixB_iteration4.csv", index=False); AB_NEW.to_csv(OUT / "phase5_appendixB_labels_at_scan.csv", index=False)
S39A.to_csv(OUT / "supp_S39a.csv", index=False)
S39B_OLD.to_csv(OUT / "supp_S39b_iteration4.csv", index=False); S39B_NEW.to_csv(OUT / "supp_S39b_labels_at_scan.csv", index=False)
S40.to_csv(OUT / "supp_S40.csv", index=False)
VMT.to_csv(OUT / "phase1_verdicts_C2_3M.csv")
pd.DataFrame([dict(version=v, feature=x[0], contrast=x[1], delta=E[v][x][0], q=E[v][x][1], n_first=E[v][x][2], n_second=E[v][x][3])
              for v in VERS for x in KX]).to_csv(OUT / "key_effects_raw.csv", index=False)
pd.DataFrame([dict(version=v, kind=kind, contrast=ct, sr_mean=r.sr_mean, lr_mean=r.lr_mean, diff=r.diff, ci_lo=r.ci_lo, ci_hi=r.ci_hi,
                   sr_gt_lr=r.sr_gt_lr, n_cells=r.n_cells, n_first=r.n_first, n_second=r.n_second)
              for v in VERS for (kind, ct), r in SR[v].items()]).to_csv(OUT / "sr_lr_raw.csv", index=False)
pd.DataFrame([dict(version=v, measure=m, contrast=ct, slope=S[v][(m, ct)][0], lo=S[v][(m, ct)][1], hi=S[v][(m, ct)][2], p_perm=S[v][(m, ct)][3])
              for v in VERS for m in MEAS for ct in CT]).to_csv(OUT / "slopes_raw.csv", index=False)
pd.DataFrame([dict(version=v, contrast=ct, diff=Q[v][0][ct][0], lo=Q[v][0][ct][1], hi=Q[v][0][ct][2], short_max_mm=Q[v][1][0],
                   long_min_mm=Q[v][1][1]) for v in VERS for ct in CT]).to_csv(OUT / "p2_quartiles_raw.csv", index=False)
summary = dict(selftest=SELFTEST, built_utc=time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()), rows=len(R),
               changed=int((R.changed == "yes").sum()), changed_verdicts=int(((R.changed == "yes") & (R.kind == "verdict")).sum()),
               n=N, n_p0={v: NP3[v][0] for v in VERS}, cutoffs={v: Q[v][1] for v in VERS}, core_sizes={v: len(K[v]) for v in VERS},
               qc_story={"iteration4": QS_OLD, "labels_at_scan": QS_NEW}, near_cut_off_3m_labels_at_scan=FRAG,
               inputs_sha256={str(P(v, k) / f): sha(P(v, k) / f) for v in VERS for k, f in
                              ((1, "effects_long.csv"), (1, "sr_lr_summary.csv"), (1, "qc.csv"), (2, "tables/cutoffs_uniform_v3.csv"),
                               (2, "tables/interaction_uniform_v3.csv"), (2, f"tables/notes_{SRC}.json"), (3, "results/core_edges_uniform_v3.csv"))})
(OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
print(json.dumps({k: summary[k] for k in ("selftest", "rows", "changed", "changed_verdicts")}, indent=1))
if SELFTEST:
    if summary["changed"] or (VMT.Changed == "yes").any():
        print(R[R.changed == "yes"][["location", "quantity", "iteration4", "labels_at_scan"]].to_string(max_colwidth=80))
        sys.exit(1)
    (OUTB / "SELFTEST.md").write_text(f"Self-test of p15_act3m_compare.py ({summary['built_utc']} UTC): the switch-off runs of act3m and act10m_r2 "
                                      f"in place of the scan runs; {len(R)} rows, 0 changed; Phase 1 verdicts at C2 unchanged.\n")
    sys.exit(0)


# ------------------------------------------------------------------------------------------------ COMPARISON.md
def md_table(df, cols=None):
    cols = cols or list(df.columns)
    out = ["| " + " | ".join(str(c).replace("|", "\\|") for c in cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]).replace("|", "\\|") for c in cols) + " |")
    return "\n".join(out)


def ledger(mode):
    f = RUN3 / mode / "logs/ledger.tsv"
    if not f.is_file():
        return None
    L = pd.read_csv(f, sep="\t")
    L["start"] = pd.to_datetime(L.started_utc); L["end"] = L.start + pd.to_timedelta(L.seconds, unit="s")
    return dict(mode=mode, stages=len(L), failed=int((L.exit != 0).sum()), first_start_utc=str(L.start.min())[:19],
                last_end_utc=str(L.end.max())[:19], wall_min=round((L.end.max() - L.start.min()).total_seconds() / 60, 1),
                stage_seconds_sum_h=round(L.seconds.sum() / 3600, 2),
                p4_engine_s=int(L[L.stage == "p4engine"].seconds.max()) if (L.stage == "p4engine").any() else "",
                p1_engine_max_s=int(L[L.stage.str.startswith("p1_engine")].seconds.max()))


RT = pd.DataFrame([x for x in (ledger("off"), ledger("scan")) if x])
VER = json.load(open(RUN3 / "off/verify/verify_summary.json")) if (RUN3 / "off/verify/verify_summary.json").is_file() else {}
VF = pd.read_csv(RUN3 / "off/verify/verify_files.csv") if (RUN3 / "off/verify/verify_files.csv").is_file() else None
TREE = {m: json.load(open(RUN3 / m / f / "tree_record.json")) for m, f in (("off", "tree_check"), ("scan", "scratch_tree"))}
MAN = RUN3 / "frozen_manifest/compare_before_off_vs_after_scan.json"
MANJ = json.load(open(MAN)) if MAN.is_file() else None
SELF = (RUN3 / "off/compare_selftest/SELFTEST.md").read_text().strip() if (RUN3 / "off/compare_selftest/SELFTEST.md").is_file() else "not run"

L = []
L.append("# The 3-million-streamline check (act3m), Phases 1–5 re-run on labels = ADNI diagnosis at the diffusion scan\n")
L.append(f"Built by `tools/phase1to5_dxscan/p15_act3m_compare.py` ({summary['built_utc']} UTC). Iteration 4 = `act3m/phase1..phase5` "
         "(frozen; enrolment groups); labels at scan = `act3m/phase1to5_dxscan/scan/` (Phases 1–3; see §1 for "
         "Phases 4–5). The 10-million values that the documents compare with are `act10m_r2/phase1..phase5` (iteration 4) and "
         "`act10m_r2/phase1to5_dxscan/scan/` (labels at scan: the main analysis of the iteration-5 documents). Same procedure as "
         "`act10m_r2/phase1to5_dxscan/` (COMPARISON.md there): the same label-switched copies, guard, seeds and settings; only the "
         "label changes. No document was edited; the integrator puts the numbers in. Counts only, no identifiers.\n")
L.append("Full rows: `comparison/document_numbers.csv` (document, location, quantity, iteration 4, labels at scan, changed, source file; then the audit items with their ids); tables in "
         "the documents' own formats: `phase5_s34_table_*.csv`, `phase5_appendixB_*.csv`, `supp_S39a.csv`, `supp_S39b_*.csv`, "
         "`supp_S40.csv`; raw values: `key_effects_raw.csv`, `sr_lr_raw.csv`, `slopes_raw.csv`, `p2_quartiles_raw.csv`; "
         "`phase1_verdicts_C2_3M.csv`; `summary.json` (with the sha256 of every input).\n")
bn = B_NEW
_st = lambda bb: lst(f"{lab(x)} ({sgn(bb['EM'][x][0])}, q {tq(bb['EM'][x][1])} at 10 million; {sgn(bb['E3'][x][0])}, q {tq(bb['E3'][x][1])} at 3 million)"
                     for x in bb["status"]) or "none"
_ex = lambda bb: lst(f"{dash(c)} {ci5((bb['SR3'][c].diff, bb['SR3'][c].ci_lo, bb['SR3'][c].ci_hi))}" for c in bb["ex3"]) or "none"
L.append("## Headline (labels at scan; iteration 4 in brackets)\n")
L.append("\n".join([
    f"- Samples: the 3-million primary sample is {nstr(N['3M new'])} ([{nstr(N['3M old'])}]), the same participants as at 10 million "
    "(the session that quality control removes at 10 million passes it at 3 million but has no diagnosis at its scan).",
    f"- 13 key effects: {bn['same13']} of 13 keep their sign ([{B_OLD['same13']} of 13]); the largest |δ change| is {bn['mx13']:.3f} "
    f"([{B_OLD['mx13']:.3f}]), network values at most {bn['mx_net']:.3f} ([{B_OLD['mx_net']:.3f}]); significance (q < 0.05) differs for "
    f"{len(bn['status'])} ([{len(B_OLD['status'])}]): {_st(bn)}.",
    f"- Exception-edge short − long (C2) at 3 million: interval below zero at {_ex(bn)} ([{_ex(B_OLD)}]); 10 million: "
    f"{lst(dash(c) for c in bn['exa']) or 'none'}."
    + (f" MCI–AD at 3 million: {seed_txt('3M new', 'MCI-AD')}; CN–AD at 3 million: {seed_txt('3M new', 'CN-AD')}." if SEED else ""),
    f"- P2 quartile short − long includes zero in every contrast at both counts: {'yes' if bn['srz'] else 'no'} ([{'yes' if B_OLD['srz'] else 'no'}]); "
    f"whole-brain slopes with permutation p < 0.05: {bn['nsl3']} of 12 at 3 million, {bn['nsl10']} of 12 at 10 million "
    f"([{B_OLD['nsl3']}; {B_OLD['nsl10']}]).",
    f"- Network counts at 3 million (q < 0.05, CN–MCI / CN–AD / MCI–AD): "
    + "; ".join(f"{m} {' / '.join(str(v) for v in NETC['3M new'][m])}" for m in ("AxD", "MD", "RD", "FA"))
    + " ([" + "; ".join(f"{m} {' / '.join(str(v) for v in NETC['3M old'][m])}" for m in ("AxD", "MD", "RD", "FA")) + "]).",
    f"- Class boundaries at 3 million: {QN['3M new'][0]:.1f} / {QN['3M new'][1]:.1f} mm ([{QN['3M old'][0]:.1f} / {QN['3M old'][1]:.1f}]).",
    f"- Exception core at 3 million: label-free core of the {N_COHORT}: {len(LF['3M'])} edges, {len(LF['3M'] & LF['10M'])} shared with the "
    f"{len(LF['10M'])}-edge 10-million core, Dice {dice(LF['3M'], LF['10M']):.3f} (unchanged: it uses no diagnosis); the labels-at-scan "
    f"pooled-sample core (Phase 3, {sum(NP3['3M new'][0].values())} with a label): {len(K['3M new'])} edges, {bn['shared']} shared with "
    f"the 10-million one ({len(K['10M new'])}), Dice {bn['dice']:.3f}. Recommended for the manuscript, S39 legend and thesis: the "
    f"label-free {len(LF['3M'])} (the coverage effects are coverage of that core; the independent check agrees); both Dice print as 0.92.",
    f"- Rule-based wording that changes: the Phase 5 Section 4 bullet becomes "
    f"'{'mention that the results hold' if not bn['flip'] and len(bn['status']) <= 1 else 'report the changes'}' "
    f"([{'mention that the results hold' if not B_OLD['flip'] and len(B_OLD['status']) <= 1 else 'report the changes'}]) "
    "under its own rule (at most one significance change for 'hold'); see §7 for every rule-based answer.",
    f"- Near a cut-off: {lst(FRAG) or 'none'}. The 10-million CN–AD core coverage that turns significant at 3 million has q "
    f"{tq(E['10M new'][('COV|core|coverage', 'CN-AD')][1])} at 10 million."]) + "\n")
L.append("## 1. What was re-run\n")
L.append("**Switch off (reproduction): all of iteration 4's Phases 1–5 on act3m** (114 stages, as for the main chains): tree stages "
         "17/19/20 (p15_tree.py), Phase 1 (covariates, features, audit, 13 conditions, merge, tables), Phase 2 (edges, P0/P2/P10/P11, "
         "tables), Phase 3 (engine, tables), Phase 4 (data, engine P = 500 × 20 repeats, tables), Phase 5 (DKT, streamline-count and FA "
         "weights, AAL3 check, cap 245 mm, tables). **Labels at scan: the tree (stages 17/19/20) and Phases 1–3** (27 stages). "
         "**Phases 4–5 on labels at scan were not run**, by decision (11 Nov): no document and no audit item reads act3m's Phase 4 or "
         "Phase 5 (FREEZE.md 6 Nov 08:55 IST: the streamline-count check reads only C2, P2 and the core of act3m; §6 below lists every "
         "audit item with its source, all in Phases 1–3). The empty folders `scan/phase4`, `scan/phase4_phcfix` and `scan/phase5/*` were "
         "made by the driver and hold nothing. If they are ever wanted, note that the server is now a c6a.16xlarge (AMD EPYC 7R13, "
         "Zen 3), not act3m's c7a (Zen 4), so Phase 4's tied PHC visits would not follow act3m's kernel dispatch (the main chains' issue "
         "in reverse). Not re-run in either mode: notebooks, document builders, Phase 6, the DKT region-to-network map (a fixed input), "
         "and `p5_act` (ACT against no-ACT at 3 million; no-ACT was dropped on 6 Nov and no document reads it).\n")
L.append("What the documents use from act3m (grep of tools/iteration4 and tools/iteration5): C2 rows of `phase1/effects_long.csv` "
         "(key effects, S39(a), network counts), C2 rows of `phase1/sr_lr_summary.csv` (exception edges; all edges in the thesis), "
         "`phase1/qc.csv` and `condition_notes.json` (samples), `phase2/tables/cutoffs_uniform_v3.csv`, `interaction_uniform_v3.csv` and "
         "`notes_uniform_v3.json` (P2 quartile short − long, slopes, class boundaries), `phase3/results/core_edges_uniform_v3.csv` and "
         "`summary_uniform_v3.json` (core). Nothing from act3m's Phase 4, Phase 5, C5 or `phase5/act`.\n")
L.append("## 2. Method choices (named)\n")
L.append("- **Labels, unlabelled participants, guard:** as in the main re-run (COMPARISON.md §3 there): `cohort/dx_at_scan/dx_at_scan.csv`; "
         "the 15 participants without a CN/MCI/AD label at the scan keep their rows for every label-free definition and leave every "
         "computation that reads the label; the 29 enrolment-SMC participants stay held out.\n"
         f"- **CN-derived thresholds at 3 million** rebuilt with the CN at the scan (tree stage 17, 324 CN of 671): short ≤ "
         f"{TREE['scan']['thresholds']['short_max_mm']:.3f} mm / long > {TREE['scan']['thresholds']['long_min_mm']:.3f} mm (iteration 4: "
         f"{TREE['scan']['thresholds_iteration4']['short_max_mm']:.3f} / {TREE['scan']['thresholds_iteration4']['long_min_mm']:.3f}).\n"
         "- **Same code, seeds, settings** as act3m's own launch: the label-switched copies in `tools/phase1to5_dxscan/` driven by "
         "`p15_act3m_run.py` (a copy of `p15_run.py`); B = 2,000, R = 500, Phase 4 P = 500 and 20 repeats, BLAS threads 1, IIT_JOBS = 16 "
         "(act3m's launch; Phase 4 results do not depend on it).\n"
         "- **CPU kernels NOT pinned** (unlike the main re-run). The _r2 roots ran on a c6a.16xlarge (Zen 3), so their re-run pinned "
         "numpy/OpenBLAS to Zen 3. act3m ran on 6 Nov 02:34–04:03 IST (inside the overnight driver's 00:01–04:03 window), when the server was a c7a.48xlarge (FREEZE.md: c7a.48xlarge from "
         "4 Nov 08:37 IST, resized to c6a.16xlarge on 6 Nov 08:11 IST): AMD EPYC 9R14 (Zen 4, AVX-512), the CPU of this machine now, so the "
         "native kernel dispatch is act3m's own. A first switch-off start WITH the Zen-3 pinning (kept in `_aborted/off_isa_pinned_zen3/`) "
         "did not reproduce act3m byte for byte: last-bit noise (≤ 7e-14) in many Phase 1–3 files and 7 tied PHC values in "
         "`phase4/p4_data.csv` (the tie-break of iteration 4's report B1/B2); it was stopped and the off run restarted unpinned.\n"
         "- **FastSurfer source:** act3m's own, `/data/derivatives/fastsurfer` (the chain default it ran with on 5–6 Nov), in both runs, "
         "so that the switch-off run can reproduce act3m and the scan run changes only the labels. As for the frozen root (FREEZE.md, "
         "6 Nov 08:10 IST) act3m's C5 rows, the p1_audit volume flags and Phase 5's 'holds k/7' tallies are therefore not to be quoted; "
         "no document quotes them.\n"
         f"- **Exception core.** The labels-at-scan Phase 3 core (pooled sample P0) is defined in the {sum(NP3['3M new'][0].values())} participants "
         f"with a label (iteration 4: all {N_COHORT}). The thesis's label-free core of the {N_COHORT} participants not enrolled with SMC is "
         f"iteration 4's file (P0 = all {N_COHORT}): {len(LF['3M'])} edges at 3 million, Dice {dice(LF['3M'], LF['10M']):.2f} with the "
         f"{len(LF['10M'])}-edge 10-million core; it uses no diagnosis and stays as printed. The labels-at-scan 3-million core "
         + ("has the same edges." if K["3M new"] == LF["3M"] else
            f"differs from it ({len(K['3M new'])} edges, {len(K['3M new'] & LF['3M'])} shared).") + "\n")
L.append("## 3. Reproduction check (switch OFF) and run times\n")
L.append(f"Tree (p15_tree.py act3m off → `off/tree_check`): thresholds {TREE['off']['thresholds']['short_max_mm']:.8f} / "
         f"{TREE['off']['thresholds']['long_min_mm']:.8f} mm = act3m's; "
         + "; ".join(f"{k}: {v if isinstance(v, str) else ('equal in every cell after parsing' if v.get('equal') else 'DIFFERS')}"
                     for k, v in TREE["off"]["comparison_with_iteration4_tree"].items())
         + ". Not byte-identical, because p15_tree.py reads and rewrites them with pandas: the architecture table (last-digit differences "
           "<= 1e-16 in three fraction columns) and the copied `00_master/master_cohort.csv` (one density cell, 5.6e-17; not in the "
           "tree record's list; found by the independent check). Every Phase 1–5 output is byte-identical regardless (below).\n")
if VER:
    vt = pd.DataFrame([{"Phase": k, **v} for k, v in VER.items()]).fillna(0)
    for c in vt.columns[1:]:
        vt[c] = vt[c].astype(int)
    L.append("Files per status (`p15_verify.py act3m`; per file in `off/verify/verify_files.csv`):\n")
    L.append(md_table(vt) + "\n")
    if VF is not None:
        npd = VF[VF.status == "not produced"].file.astype(str)
        _cat = {"p5_act (ACT vs no-ACT, not re-run)": int((VF[VF.status == "not produced"].file.astype(str).str.contains("act/|tables/act_")).sum()),
                "notebook figures (.png)": int(npd.str.endswith(".png").sum()), "logs (.log)": int(npd.str.endswith(".log").sum()),
                "feature stamps (.features_stamp)": int(npd.str.endswith(".features_stamp").sum())}
        L.append(f"'not produced' = {len(npd)} files of the frozen folders written by the chain's notebooks, logs and `p5_act`: "
                 + "; ".join(f"{k} {v}" for k, v in _cat.items()) + f" (sum {sum(_cat.values())}); 'new' = phc_rule.json (counts of "
                 f"the PHC rule); 'DIFFERS': {int((VF.status == 'DIFFERS').sum())}.\n")
L.append(f"Compare self-test (P15_SELFTEST=1, switch-off runs in place of the scan runs): {SELF}\n")
if MANJ:
    L.append(f"Frozen manifest (size + mtime of every file of act3m's frozen folders and inputs/act3m), before the off run vs after the "
             f"scan run: {MANJ['total_differences']} differences.\n")
if len(RT):
    L.append("Run times (UTC; nice 15, at most 24 processes):\n")
    L.append(md_table(RT) + "\n")
L.append("## 4. Samples (n per group)\n")
st = []
for v in ("3M", "10M"):
    for lab_, ver in (("iteration 4", f"{v} old"), ("labels at scan", f"{v} new")):
        st.append({"Streamlines": v, "Labels": lab_, "C2 primary": nstr(N[ver]), "P0 pooled (Phase 3 core)": nstr(NP3[ver][0]),
                   "P2 (Phases 2–3)": nstr(NP3[ver][1])})
L.append(md_table(pd.DataFrame(st)) + "\n")
L.append(f"Quality control: at 10 million {QS_NEW['n_r1_10m']} session is removed by the far-out MD fence; at 3 million it passes "
         f"({QS_NEW['r1_pass_at_3m']} of {QS_NEW['n_r1_10m']}) and no other session is removed (exclusions beyond R0 at 3 million: "
         f"{QS_NEW['qc_exclusions_3m_beyond_r0']}). In iteration 4 that session was CN, so the 3-million primary sample had one CN more "
         f"(CN 321 against 320); on labels at scan it has no diagnosis at its scan ({QS_NEW['group_of_pass_only_at_3m']}), so the "
         f"3-million and 10-million primary samples are the same {sum(N['3M new'].values())} participants "
         f"(3M − 10M: {QS_NEW['n3_minus_n10']}).\n")
L.append("## 5. The numbers the documents quote, iteration 4 → labels at scan\n")
L.append("Formats are each document's own. 'Iteration 4' is what iteration 4's documents printed (enrolment groups); the iteration-5 "
         "documents print 'not re-run on labels at scan' in these places. The 10-million column is already in the iteration-5 documents.\n")
L.append("### 5.1 Supplementary Information\n")
L.append("**Table S39(a), column 'Three million streamlines'** (δ (q), C2, primary sample; * = one of the 13 leading effects):\n")
L.append(md_table(S39A) + "\n")
for where in ("Table S39 legend",):
    sub = R[(R.document == SUPD) & (R.location == where)]
    L.append("**" + where + ":**\n")
    L.append(md_table(sub[["quantity", "iteration4", "labels_at_scan", "changed"]]) + "\n")
L.append("**Table S39(b), rows 'Three million streamlines'** (exception edges, short minus long, C2):\n")
L.append("Iteration 4:\n\n" + md_table(S39B_OLD) + "\n")
L.append("Labels at scan:\n\n" + md_table(S39B_NEW) + "\n")
L.append("**Table S40, column 'Three million streamlines'** (networks of 9 with q < 0.05, CN–MCI / CN–AD / MCI–AD):\n")
L.append(md_table(S40) + "\n")
sub = R[(R.document == SUPD) & (R.location.str.startswith("Table S25"))]
L.append("**Table S25 note and the introduction:** " + "; ".join(f"{r.quantity}: {r.iteration4} → {r.labels_at_scan} ({r.note})" for r in sub.itertuples())
         + ". The introduction's 'their repeat with the first three million streamlines ... was not re-run on labels at scan' and the "
           "titles of S39/S40 '(the latter not re-run on labels at scan)' lose that clause.\n")
L.append("### 5.2 Phase 5 report\n")
L.append(f"**Section 3.4 paragraph and table note** (n: 3 million {nstr(N['3M new'])}; 10 million {nstr(N['10M new'])}):\n")
sub = R[(R.document == P5D) & R.location.str.startswith(("3.4 paragraph", "3.4 table note"))]
L.append(md_table(sub[["quantity", "iteration4", "labels_at_scan", "changed"]]) + "\n")
L.append("**Section 3.4 table**, iteration 4:\n\n" + md_table(T34_OLD) + "\n")
L.append("**Section 3.4 table**, labels at scan:\n\n" + md_table(T34_NEW) + "\n")
L.append(f"**Appendix B** (whole-brain slopes per doubling of length, P2; n 10 million {nstr(N['10M new'])}, 3 million {nstr(N['3M new'])}), "
         "iteration 4:\n\n" + md_table(AB_OLD) + "\n")
L.append("**Appendix B**, labels at scan:\n\n" + md_table(AB_NEW) + "\n")
sub = R[(R.document == P5D) & R.location.str.startswith(("Section 4", "Section 6"))]
L.append("**Section 4 bullets and Section 6 (suggested manuscript text)**, as the iteration-4 builder words them:\n")
for r in sub.itertuples():
    L.append(f"- {r.quantity}:\n  - iteration 4: {r.iteration4}\n  - labels at scan: {r.labels_at_scan}" + (f"\n  - note: {r.note}" if isinstance(r.note, str) and r.note else ""))
L.append("\nThe objective line ('Streamline count: ... Not re-run on labels at scan'), the methodology bullet, the Section 4 'not re-run' "
         "bullet and the Section 5 'not re-run' line can again describe the comparison (key C2 effects, exception-edge short − long, "
         "P2 short − long and slopes, pooled-sample core), now on labels at scan.\n")
L.append("### 5.3 Manuscript\n")
sub = R[R.document == MSD]
for r in sub.itertuples():
    L.append(f"- {r.location} — {r.quantity}:\n  - iteration 4: {r.iteration4}\n  - labels at scan: {r.labels_at_scan}" + (f"\n  - note: {r.note}" if isinstance(r.note, str) and r.note else ""))
L.append("\nWhere the iteration-5 manuscript has '[not re-run for these groups: the comparison with the first three million streamlines]' "
         "(Methods, class boundaries) and '[Not re-run for these groups: the check with the first three million streamlines of each "
         "tractogram.]' (Results, robustness paragraph), the values above replace the markers; the exception-edge robustness list of the "
         "length paragraph can again include 'with three million streamlines'. The revision note's 'Two checks ... were not re-run on "
         "labels at scan, the re-run of the earlier classifier and the check with the first three million streamlines' (thesis; and any "
         "such sentence in the manuscript) then names only the classifier.\n")
L.append("### 5.4 Thesis\n")
sub = R[R.document == THD]
for r in sub.itertuples():
    L.append(f"- {r.location} — {r.quantity}:\n  - iteration 4: {r.iteration4}\n  - labels at scan: {r.labels_at_scan}" + (f" ({r.note})" if r.note else ""))
L.append("\nThe thesis sentences that now say 'The check with the first three million streamlines of each tractogram was not re-run on "
         "labels at scan' (Results: network counts; short − long over all edges) and the coverage/Discussion lists that leave 3 million "
         "out can take these values; the core sentence ('177 edges (Dice 0.92 with the 193-edge core); this core is label-free ... and the "
         "other three-million-streamline checks were not re-run') keeps its numbers and loses the 'not re-run' clause.\n")
S3N, S10N = "act3m/phase1to5_dxscan/scan", "act10m_r2/phase1to5_dxscan/scan"
if any(abs(a - b) > 1e-6 for a, b in zip(QN["3M new"], (TREE["scan"]["thresholds"]["short_max_mm"], TREE["scan"]["thresholds"]["long_min_mm"]))):
    raise SystemExit("the 3-million class boundaries of Phase 2's notes differ from the scratch tree's stage-17 thresholds")
AUD = []


def aud(i, where, what, old, new, src):
    AUD.append({"Audit id": i, "Location": where, "Quantity": what, "Iteration 4 (enrolment)": old, "Labels at scan": new, "Source (chains/...)": src})


EFF = f"{S3N}/phase1/effects_long.csv (C2 rows); 10 million: {S10N}/phase1/effects_long.csv"
aud("O01", "Manuscript, Methods, connection-length classes (P0030)", "CN quartile boundaries with the first three million (short ≤ / long >, mm)",
    f"{QN['3M old'][0]:.1f} and {QN['3M old'][1]:.1f} ({QN['3M old'][0]:.5f} / {QN['3M old'][1]:.5f})",
    f"{QN['3M new'][0]:.1f} and {QN['3M new'][1]:.1f} ({QN['3M new'][0]:.5f} / {QN['3M new'][1]:.5f})",
    f"{S3N}/phase2/tables/notes_uniform_v3.json (P2 schemes, 'Quartiles (published)') = {S3N}/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv "
    "(CN at the scan, 324 of 671)")
aud("O02 / F20", "Manuscript, Results, robustness (P0056); thesis Methods", "3-million primary sample (C2)", nstr(N["3M old"]), nstr(N["3M new"]),
    f"{S3N}/phase1/condition_notes.json ('C2 ... n') = n columns of effects_long.csv")
x13 = max(KX, key=lambda x: abs(B_NEW["D3"][x])); x13o = max(KX, key=lambda x: abs(B_OLD["D3"][x]))
aud("O02", "Manuscript, Results, robustness", "13 key effects (S27): kept their sign; largest |δ change| (3 million − 10 million)",
    f"{B_OLD['same13']} of 13; {B_OLD['mx13']:.3f} ({lab(x13o)})", f"{B_NEW['same13']} of 13; {B_NEW['mx13']:.3f} ({lab(x13)})", EFF)
aud("O02", "Manuscript, Results, robustness", "key effects whose significance (q < 0.05) differs between 10 and 3 million (δ, q)",
    "; ".join(f"{ms_lbl(x)}: 3M δ = {mi(B_OLD['E3'][x][0])}, q = {qf_ms(B_OLD['E3'][x][1])} (10M δ = {mi(B_OLD['EM'][x][0])}, q = {qf_ms(B_OLD['EM'][x][1])})"
              for x in B_OLD["status"]) or "none",
    "; ".join(f"{ms_lbl(x)}: 3M δ = {mi(B_NEW['E3'][x][0])}, q = {qf_ms(B_NEW['E3'][x][1])} (10M δ = {mi(B_NEW['EM'][x][0])}, q = {qf_ms(B_NEW['EM'][x][1])})"
              for x in B_NEW["status"]) + (f"; the CN–AD change starts from 10M q {tq(E['10M new'][('COV|core|coverage', 'CN-AD')][1])} "
                                            "(near the cut-off)" if ("COV|core|coverage", "CN-AD") in B_NEW["status"] else "") or "none", EFF)
aud("O02", "Manuscript, Results, robustness; S39 legend; thesis T82", "Dice of the 3-million and 10-million exception cores: label-free cores of the 671 (recommended: the cores the documents define, and the core whose coverage Phase 1 measures)",
    f"{dice(LF['3M'], LF['10M']):.3f} ({len(LF['3M'])} and {len(LF['10M'])} edges, {len(LF['3M'] & LF['10M'])} shared; both defined in {N_COHORT})",
    f"{dice(LF['3M'], LF['10M']):.3f} ({len(LF['3M'])} and {len(LF['10M'])} edges, {len(LF['3M'] & LF['10M'])} shared; both defined in {N_COHORT}; label-free, unchanged)",
    "act3m/phase3/results/core_edges_uniform_v3.csv and act10m_r2/phase3/results/core_edges_uniform_v3.csv (frozen; P0 = all 671)")
aud("O02 (alternative)", "Phase 5 report §3.4 row 'Core edges (pooled sample)'", "Dice of the Phase 3 pooled-sample cores (labels at scan: the participants with a label)",
    f"{B_OLD['dice']:.3f} ({len(B_OLD['K3'])} and {len(B_OLD['K10'])} edges, {B_OLD['shared']} shared; both defined in {sum(NP3['3M old'][0].values())})",
    f"{B_NEW['dice']:.3f} ({len(B_NEW['K3'])} and {len(B_NEW['K10'])} edges, {B_NEW['shared']} shared; both defined in {sum(NP3['3M new'][0].values())})",
    f"{S3N}/phase3/results/core_edges_uniform_v3.csv and {S10N}/phase3/results/core_edges_uniform_v3.csv")
aud("O02", "Manuscript, Results, robustness", "the sentence in place of the marker (iteration-4 builder logic)", ms_robust(B_OLD, QS_OLD, dice(LF['3M'], LF['10M'])), ms_robust(B_NEW, QS_NEW, dice(LF['3M'], LF['10M'])),
    "the rows above")
for ct in ("CN-AD", "MCI-AD", "CN-MCI"):
    ro, rn = B_OLD["SR3"][ct], B_NEW["SR3"][ct]
    exo = lambda r: "excludes zero" if excl0((r.diff, r.ci_lo, r.ci_hi)) else "includes zero"
    aud("O03 / F22" if ct != "CN-MCI" else "F22 (for completeness)", "Manuscript Results length paragraph (P0049); thesis exception list; S39(b)",
        f"exception-edge short − long with three million, {dash(ct)} (C2)",
        f"{ci2_ms(ro.diff, ro.ci_lo, ro.ci_hi)}; {ct.split('-')[0]} {int(ro.n_first)}, {ct.split('-')[1]} {int(ro.n_second)} ({exo(ro)})",
        f"{ci2_ms(rn.diff, rn.ci_lo, rn.ci_hi)}; {ct.split('-')[0]} {int(rn.n_first)}, {ct.split('-')[1]} {int(rn.n_second)} ({exo(rn)}"
        + (", a bound within 0.005 of zero" if near((rn.diff, rn.ci_lo, rn.ci_hi)) else "") + ")"
        + (f"; {seed_txt('3M new', ct)}" if seed_txt("3M new", ct) else ""),
        f"{S3N}/phase1/sr_lr_summary.csv (C2, kind EX)")
aud("O04", "Manuscript, Methods, Robustness (P0039)", "the Methods sentence ('... the primary group comparisons, the length analysis and the exception core "
    "were recomputed')", "present", "true again for labels at scan (no number)", "this re-run")
aud("O05", "Manuscript Figure 1 (Robustness box) and legend", "'3M of the 10M streamlines' in the box", "listed", "optional; needs a new Phase 6 build (not part of this task)", "-")
aud("O06", "Supplementary S39, S40 (titles, 'Three million streamlines' columns) and the introduction", "every 3-million cell",
    "see §5.1", "see §5.1", f"{S3N}/phase1/effects_long.csv (C2), {S3N}/phase1/sr_lr_summary.csv (C2, EX)")
for m in ("AxD", "MD", "RD", "FA"):
    aud("F21 / S40", "Thesis Findings 'Diffusivity is abnormal from the outset'; Supplementary S40", f"{m}: networks (of 9) with q < 0.05, CN–MCI / CN–AD / MCI–AD",
        " / ".join(str(x) for x in NETC["3M old"][m]), " / ".join(str(x) for x in NETC["3M new"][m]), f"{S3N}/phase1/effects_long.csv (C2, kind WB, q < 0.05)")
for ct in CT:
    ro, rn = B_OLD["TR3"][ct], B_NEW["TR3"][ct]
    aud("F22", "Thesis Findings 'Short- and long-range effects are similar'", f"all-edge short − long (mean |δ|, Phase 1 statistic, C2), {dash(ct)}",
        cif(ro.diff, ro.ci_lo, ro.ci_hi), cif(rn.diff, rn.ci_lo, rn.ci_hi) + (" (a bound within 0.005 of zero)" if near((rn.diff, rn.ci_lo, rn.ci_hi)) else ""),
        f"{S3N}/phase1/sr_lr_summary.csv (C2, kind TR)")
for ct in CT:
    ro, rn = B_OLD["Q3"][ct], B_NEW["Q3"][ct]
    aud("Phase 5 §3.4 (not in the audits)", "Phase 5 report, §3.4 table", f"all-edge short − long, Phase 2 cut-off analysis (P2, quartiles), {dash(ct)}",
        ci5(ro), ci5(rn), f"{S3N}/phase2/tables/cutoffs_uniform_v3.csv (P2, 'Quartiles (published)')")
aud("F23", "Thesis 'A stable core on an individual background'", "label-free core of the 671 at 3 million: edges; shared with the 193-edge 10-million core; Dice",
    f"{len(LF['3M'])}; {len(LF['3M'] & LF['10M'])}; {dice(LF['3M'], LF['10M']):.3f}", f"{len(LF['3M'])}; {len(LF['3M'] & LF['10M'])}; {dice(LF['3M'], LF['10M']):.3f} (label-free: confirmed, unchanged)",
    "act3m/phase3/results/core_edges_uniform_v3.csv and act10m_r2/phase3/results/core_edges_uniform_v3.csv (frozen; both P0 = all 671)")
aud("F23", "(for the record)", "labels-at-scan Phase 3 core at 3 million (defined in the labelled participants of P0)",
    f"{len(K['3M old'])} edges ({sum(NP3['3M old'][0].values())} participants)",
    f"{len(K['3M new'])} edges ({sum(NP3['3M new'][0].values())} participants); " + ("the same edges as the label-free core" if K["3M new"] == LF["3M"] else
                                                                                       f"{len(K['3M new'] & LF['3M'])} shared with the label-free core"),
    f"{S3N}/phase3/results/core_edges_uniform_v3.csv")
aud("F23", "(for the record)", "the core whose coverage Phase 1 measures at 3 million (exception in > half of the tree's 671; label-free)",
    f"{len(K1['3M old'][0])} edges (of {K1['3M old'][1]}); = Phase 3 label-free core: {'yes' if K1['3M old'][0] == LF['3M'] else 'no'}",
    f"{len(K1['3M new'][0])} edges (of {K1['3M new'][1]}); = Phase 3 label-free core: {'yes' if K1['3M new'][0] == LF['3M'] else 'no'}",
    f"{S3N}/scratch_tree/17_edr_exceptions/edr_exception_edge_level_fd_sum_len_mean.csv (exception flags are within-participant)")
for ct in CT:
    xo, xn = B_OLD["E3"][("COV|core|coverage", ct)], B_NEW["E3"][("COV|core|coverage", ct)]
    aud("F23 / F24", "Thesis coverage paragraph and Discussion; S39(a) 'Core coverage'", f"coverage of the 3-million core, {dash(ct)} (C2; δ, q, n)",
        f"δ = {mi(xo[0])}, q = {qf_ms(xo[1])}; {ct.split('-')[0]} {xo[2]}, {ct.split('-')[1]} {xo[3]}",
        f"δ = {mi(xn[0])}, q = {qf_ms(xn[1])}; {ct.split('-')[0]} {xn[2]}, {ct.split('-')[1]} {xn[3]}" + (" (q near 0.05)" if near(q=xn[1]) else ""),
        f"{S3N}/phase1/effects_long.csv (C2, COV|core|coverage)")
aud("F24", "Thesis Discussion, paragraph 1", "AxD and MD separate CN from MCI in every network with three million",
    "yes" if B_OLD["m3_wide"] else "no", "yes" if B_NEW["m3_wide"] else "no", f"{S3N}/phase1/effects_long.csv (C2, WB)")
aud("F24", "Thesis Discussion, paragraph 3", "CN–MCI coverage difference (q < 0.05) with three million",
    "yes" if B_OLD["E3"][("COV|core|coverage", "CN-MCI")][1] < 0.05 else "no", "yes" if B_NEW["E3"][("COV|core|coverage", "CN-MCI")][1] < 0.05 else "no",
    f"{S3N}/phase1/effects_long.csv (C2, COV|core|coverage)")
aud("F19", "Thesis revision note", "checks not re-run on labels at scan", "the earlier classifier and the 3-million check", "the earlier classifier only (no number)", "-")
aud("F25 / W01", "Thesis, manuscript _8, supplement v8; manuscript word counts", "the same 3-million numbers in all three documents; recount words after the "
    "markers are replaced", "-", "-", "-")
AUDT = pd.DataFrame(AUD)
AUDT.to_csv(OUT / "audit_items.csv", index=False)
_ad = AUDT.rename(columns={"Location": "location", "Quantity": "quantity", "Iteration 4 (enrolment)": "iteration4",
                           "Labels at scan": "labels_at_scan", "Source (chains/...)": "source", "Audit id": "audit_id"})
_ad = _ad.assign(document="audit item", changed=np.where(_ad.iteration4.astype(str) != _ad.labels_at_scan.astype(str), "yes", "no"), kind="audit", note="")
R2 = pd.concat([R.assign(audit_id=""), _ad[R.columns.tolist() + ["audit_id"]]], ignore_index=True)
R2.to_csv(OUT / "document_numbers.csv", index=False)       # every document number with its source, then the audit items (ids O01-O06, F19-F25)
L.append("## 6. The audit items (audit_manuscript8 O01–O06, audit_thesis F19–F25): value on labels at scan and its source\n")
L.append("Every quantity the audits ask for was computed for act3m in iteration 4 as well (same files, same code); none is a new analysis. "
         "Sources are under /data/derivatives/recipe_v4/chains/. Full table also in `comparison/audit_items.csv`.\n")
L.append(md_table(AUDT) + "\n")
L.append("## 7. Rule-based answers (verdicts), iteration 4 → labels at scan\n")
sub = R[R.kind == "verdict"]
L.append(md_table(sub[["document", "location", "quantity", "iteration4", "labels_at_scan", "changed", "note"]]) + "\n")
L.append("Phase 1 verdicts at 3 million (C2 column of `phase1/tables/verdict_matrix.csv`: holds / weakened / reversed against the published "
         "estimate; computed by the chain, not quoted by the documents for 3 million):\n")
L.append(md_table(VMT.reset_index().rename(columns={"index": "Finding"})) + "\n")
L.append("## 8. Values near a cut-off at 3 million, labels at scan (the checker's rule: q or p 0.04–0.06, or an interval bound within "
         "0.005 of zero)\n")
_e3 = EL["3M new"]; _e3 = _e3[_e3.c == "C2"]
_nq = int(((_e3.q >= 0.04) & (_e3.q <= 0.06)).sum())
FRAG2 = FRAG + [f"10-million side of the CN–AD core coverage change: q {tq(E['10M new'][('COV|core|coverage', 'CN-AD')][1])} at 10 million "
                "(3 million q " + tq(E['3M new'][('COV|core|coverage', 'CN-AD')][1]) + ")"]
L.append(("\n".join(f"- {x}" for x in FRAG2)) + "\n")
L.append(f"Of all {len(_e3)} C2 rows at 3 million, {_nq} have q in 0.04–0.06; none of them is quoted for 3 million (key effects, S39(a) and "
         "the whole-brain rows behind S40 are not among them unless listed above).\n")
if SEED:
    L.append("**Bootstrap seeds (independent check, `independent_check/outputs2/c3_seed_summary.txt`; chain seed 20261024 reproduced exactly):**\n")
    L.append("\n".join(f"- {k[0].replace('_scan', '')} {dash(k[1])}: {seed_txt(k[0].replace('_scan', ' new'), k[1])}" for k in sorted(SEED)) + "\n")
    L.append("So at 3 million only CN–AD is a robust 'excludes zero'; MCI–AD's −0.055 [−0.106, −0.001] should be worded with its upper bound "
             "at zero (e.g. 'includes zero with most bootstrap seeds'), and the 3-million rows that say MCI–AD 'excludes zero' / 'below "
             "zero' / 'reversed' (§5, §6 O03/F22, §7) carry that note.\n")
L.append("## 9. Notes for the integrator\n")
L.append("- `tools/iteration5/it5_supp.py` stops when `act3m/phase1to5_dxscan` exists (its lines 73-74, by design): S25, S39, S40 and the "
         "introduction must be revisited with the numbers above.\n"
         "- `tools/iteration5/it5_thesis.py` keeps the label-free 3-million core from `act3m/phase3` (K3M_OK checks P0 = 671); "
         "that file is unchanged by this re-run. The labels-at-scan Phase 3 core of the scan run is defined in the labelled participants.\n"
         "- The 10-million values are those of `act10m_r2/phase1to5_dxscan/scan` (already in the iteration-5 documents); every "
         "'Difference' is 3 million − 10 million from the unrounded values, on labels at scan for both.\n"
         f"- **Which 3-million core (a choice to name).** At 10 million the labels-at-scan pooled-sample core ({sum(NP3['10M new'][0].values())}) "
         f"and the label-free core of the {N_COHORT} have the same {len(K['10M new'])} edges, so the documents never had to choose. At 3 million "
         f"they differ: label-free {len(LF['3M'])} edges (Dice {dice(LF['3M'], LF['10M']):.3f} with the 10-million core), pooled sample with a "
         f"label {len(K['3M new'])} edges ({len(K['3M new'] & LF['3M'])} of them in the label-free core; Dice {B_NEW['dice']:.3f} with the "
         "10-million pooled-sample core). Both Dice values print as "
         f"{dice(LF['3M'], LF['10M']):.2f}/{B_NEW['dice']:.2f}. The manuscript, the supplement and the thesis define the core in the "
         f"{N_COHORT} participants not enrolled with SMC, so the label-free {len(LF['3M'])} is the consistent number there (thesis T82 as "
         "printed; S39 legend; the manuscript's Dice); the Phase 5 report's §3.4 row 'Core edges (pooled sample)' is built from Phase 3's "
         f"pooled-sample cores ({len(K['3M new'])} at 3 million); if it keeps {len(K['3M new'])} / {B_NEW['shared']}, its note should say "
         f"'pooled sample with a diagnosis at the scan', or it can switch to the label-free {len(LF['3M'])} / {len(LF['3M'] & LF['10M'])}. "
         "Phase 1's core coverage (S39(a), the thesis's coverage sentences) is coverage of the label-free core, so a '176 edges' next to it "
         "would be inconsistent (independent check, item 4.2). This file therefore gives the label-free core in the S39 legend row, the "
         "manuscript sentence and audit O02, and the pooled-sample core only in the Phase 5 §3.4 rows and the 'alternative' rows.\n"
         "- **S39 legend wording on labels at scan.** n (CN/MCI/AD) three million "
         + "/".join(str(N["3M new"][g]) for g in GR) + "; the iteration-4 clause '(the one CN session left out by the far-out MD fence "
         "with ten million streamlines is within the fence with three million and included)' no longer applies (that session has no "
         "diagnosis at its scan). Exception-edge n of the three-million arm: " + LN["S39 legend: exception effects with fewer participants, "
         "three-million arm (n CN/MCI/AD; listed when any arm differs)"] + ". S39(b) on labels at scan: at 3 million the interval lies below "
         "zero at " + (lst(dash(c) for c in B_NEW["ex3"]) or "no contrast") + "; MCI–AD's upper bound "
         f"({fb(B_NEW['SR3']['MCI-AD'].ci_hi)}) is within 0.005 of zero, like the 10-million MCI–AD interval that the documents call near "
         "the cut-off and seed-fragile (seed fragility at 3 million: see the independent check).\n")
(RUN3 / "COMPARISON.md").write_text("\n".join(L) + "\n")
print(f"wrote {RUN3 / 'COMPARISON.md'}")

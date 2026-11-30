"""Shared bits for the iteration-5 copies of the iteration-4 document set (it5_p1..it5_p6, it5_p6_figures, it5_ms_*, it5_supp*,
it5_thesis): Phases 1-5 re-run on labels at scan (ADNI diagnosis at the diffusion scan, decision 'A', 9 Nov 2026).

Run every builder through run_it5_chain.sh, which sets the locations (see its header). This module adds
  - the paths the iteration-4 builders do not have: iteration 4's frozen roots (IT4, IT4F; only for 'What changed since
    iteration 4'), the flagged-out chain root and tree (FLAG_CHAIN, FLAG_TREE), the PHC-fix runs (PHCFIX, FLAG_PHCFIX), the
    comparison of the re-run (CMP; comparison(k) = phase<k>_comparison.csv);
  - label_counts(): n per group per sample, iteration 4 against labels at scan, read from both roots' covariates.csv and qc.csv;
  - frag_label(): the independent checker's 'near a cut-off' rule, copied from it5_p15.py (which copied
    independent_check/code/c6_fragile.py);
  - guard(doc, name): refuses a document with participant/image identifiers, gendered pronouns, 'spared', 'replicated',
    'significant in X, not in Y' (BRIEF.md wording rules), or text left over from iteration 4's 'since iteration 3' framing;
  - leak_hits(text): every place where an iteration-4 (enrolment-group) sample size appears, for the checks.
Read-only on every analysis folder. Python: tools/.venv (documents) or .venv_connectome_app (figures); only pandas/numpy/re here.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import pandas as pd

C = Path("/data/derivatives/recipe_v4/chains")
IT4 = Path(os.environ.get("IIT5_IT4_ROOT", C / "act10m_r2"))                    # iteration 4, enrolment groups (frozen)
IT4F = Path(os.environ.get("IIT5_IT4_FLAG_ROOT", C / "act10m_noflag_r2"))
SCAN = IT4 / "phase1to5_dxscan/scan"; SCANF = IT4F / "phase1to5_dxscan/scan"
FLAG_CHAIN = Path(os.environ.get("IIT5_FLAG_CHAIN", C / "act10m_noflag_r2"))   # chain_settings.json, connectomes (label-free)
FLAG_TREE = Path(os.environ.get("IIT5_FLAG_AROOT", SCANF / "scratch_tree"))
PHCFIX = Path(os.environ.get("IIT5_P4_PHCFIX", SCAN / "phase4_phcfix"))
FLAG_PHCFIX = Path(os.environ.get("IIT5_FLAG_P4_PHCFIX", SCANF / "phase4_phcfix"))
CMP = Path(os.environ.get("IIT5_CMP", IT4 / "phase1to5_dxscan"))
G = ("CN", "MCI", "AD")

LABEL_DEF = ("ADNI's diagnosis at the visit nearest the diffusion scan (within 180 days; otherwise the diagnosis shared by the "
             "visits before and after the scan); dementia due to another cause is left out")
LABEL_SHORT = "labels at scan (ADNI's diagnosis at the diffusion scan)"
IT4_SHORT = "iteration 4 (ADNI enrolment groups)"


def it4(k: int) -> Path:
    return IT4 / f"phase{k}"


def it4f(k: int) -> Path:
    return IT4F / f"phase{k}"


def comparison(k: int) -> pd.DataFrame:
    return pd.read_csv(CMP / f"comparison/phase{k}_comparison.csv")


# ----------------------------------------------------------------------------------------------- samples
def _frame(phase1: Path) -> pd.DataFrame:
    cov = pd.read_csv(phase1 / "covariates.csv").set_index("subject_id")
    qc = pd.read_csv(phase1 / "qc.csv", index_col=0).reindex(cov.index)
    return cov.assign(qc_fail=qc.qc_fail)


def label_counts(it4_p1: Path | None = None, scan_p1: Path | None = None, primary_phase: str = "ADNI-3") -> dict:
    """n per group: primary (ADNI-3, after QC), pooled (all after QC), for iteration 4 and labels at scan, from the two
    covariates.csv files (same participants and sessions; only 'group' differs); plus how many primary participants change
    group and how many have no usable diagnosis at the scan. Sources: <phase1>/covariates.csv, <phase1>/qc.csv."""
    a = _frame(it4_p1 or it4(1)); b = _frame(scan_p1 or SCAN / "phase1")
    if list(a.index) != list(b.index):
        raise SystemExit("label_counts: the two covariates files do not hold the same participants")
    out = {}
    for name, keep in (("primary", (a.qc_fail == 0) & (a.phase == primary_phase)), ("pooled", a.qc_fail == 0)):
        ga, gb = a.group[keep], b.group[keep]
        out[name] = dict(it4={g: int((ga == g).sum()) for g in G}, scan={g: int((gb == g).sum()) for g in G})
        out[name]["it4_n"] = sum(out[name]["it4"].values()); out[name]["scan_n"] = sum(out[name]["scan"].values())
        both = ga.isin(G) & gb.isin(G)
        out[name]["changed"] = int((both & (ga != gb)).sum())
        out[name]["no_label"] = int((ga.isin(G) & ~gb.isin(G)).sum())
    return out


def nfmt(d: dict) -> str:
    return f"CN {d['CN']}, MCI {d['MCI']}, AD {d['AD']}"


# ----------------------------------------------------------------------------------------------- fragile rule (copied logic)
NUM = r"([−+-]?\d+\.\d+|\d+e[−-]\d+)"
SEED_FRAGILE = {(1, "primary (C2)", "F3 SR−LR, exceptions, MCI–AD"), (5, "primary", "SR−LR exception edges, MCI–AD: Rebuilt, AAL3 (main)")}


def _fl(s):
    return float(s.replace("−", "-"))


def deciding(phase, finding, s):
    s = str(s)
    ci = re.search(r"\[" + NUM + r", " + NUM + r"\]", s)
    if phase == 1 or (phase == 5 and "key effect" in finding) or (phase == 5 and "cap 245" in finding and "slopes" not in finding):
        m = re.search(r"\(\s*" + NUM + r"\)", s)
        if "SR−LR" in finding or "SR−LR" in s:
            return ("ci", _fl(ci.group(1)), _fl(ci.group(2))) if ci else None
        return ("q", _fl(m.group(1))) if m else None
    if phase in (2, 5):
        if ("slope" in finding or s.startswith("slope")) and ci:
            m = re.search(r"p " + NUM, s)
            return ("p", _fl(m.group(1))) if m else None
        if ci:
            return ("ci", _fl(ci.group(1)), _fl(ci.group(2)))
        return None
    if phase == 3:
        m = re.search(r"p\(≥\) " + NUM, s) or re.search(r"\bp " + NUM, s)
        return ("p", _fl(m.group(1))) if m else None
    if phase == 4:
        return ("ci", _fl(ci.group(1)), _fl(ci.group(2))) if ci else None


def fragile(d, k=None):
    if d is None:
        return False
    if d[0] in ("p", "q"):
        v = d[1]
        return 0.04 <= v <= 0.06 or (0.94 <= v <= 0.96 if (d[0] == "p" and k in (None, 3)) else False)
    return min(abs(d[1]), abs(d[2])) <= 0.005


def frag_label(k: int, row) -> str:
    """'yes (both)', 'yes (iteration 4 side)', 'yes (labels at scan)' or '' (+ '; seed-fragile'), for a comparison row."""
    a = fragile(deciding(k, row["finding"], row["iteration4_numbers"]), k)
    b = fragile(deciding(k, row["finding"], row["scan_numbers"]), k)
    s = {(True, True): "yes (both)", (True, False): "yes (iteration 4 side)", (False, True): "yes (labels at scan)"}.get((a, b), "")
    if (k, row["sample"], row["finding"]) in SEED_FRAGILE:
        s = (s + "; " if s else "") + "seed-fragile"
    return s


# ----------------------------------------------------------------------------------------------- wording and identifiers
ID_RE = re.compile(r"\d{3}_S_\d{4}|\bI\d{5,7}\b")
PRON_RE = re.compile(r"\b(he|him|his|she|her|hers|himself|herself)\b", re.I)
WORDING = [(re.compile(r"\bspar(e|ed|es|ing)\b", re.I), "never 'spared'"),
           (re.compile(r"\breplicat(e|ed|es|ing|ion|ions)\b", re.I), "never 'replicated' for overlapping samples"),
           (re.compile(r"\bsignificant in\b[^.;]{0,80}?\bnot in\b", re.I), "never 'significant in X, not in Y'"),
           (re.compile(r"\bno association\b", re.I), "never 'no association' for the gain over diagnosis"),
           (re.compile(r"since iteration 3|Iteration 3 against iteration 4", re.I), "iteration-4 framing left in an iteration-5 document")]


def doc_texts(doc) -> list[str]:
    """every paragraph of body, tables (nested too), headers and footers"""
    out = []

    def cells(tables):
        for t in tables:
            for row in t.rows:
                for c in row.cells:
                    out.extend(p.text for p in c.paragraphs)
                    cells(c.tables)
    out.extend(p.text for p in doc.paragraphs)
    cells(doc.tables)
    for s in doc.sections:
        for part in (s.header, s.footer):
            out.extend(p.text for p in part.paragraphs)
    return out


def check_text(lines, name: str, exempt=lambda line: False, pronouns=True) -> list[str]:
    bad = []
    for ln in lines:
        if ID_RE.search(ln):
            bad.append(f"identifier-like text: {ID_RE.search(ln).group(0)!r}")
        if exempt(ln):
            continue
        if pronouns and PRON_RE.search(ln):
            bad.append(f"gendered pronoun {PRON_RE.search(ln).group(0)!r} in: {ln[:120]!r}")
        for rx, why in WORDING:
            if rx.search(ln):
                bad.append(f"{why}: {ln[:160]!r}")
    return bad


def guard(doc, name: str, exempt=lambda line: False, pronouns=True) -> None:
    """refuse the build (SystemExit) on any finding; call just before chain.save_new / publish"""
    bad = check_text(doc_texts(doc), name, exempt, pronouns)
    if bad:
        raise SystemExit(f"IT5 WORDING GUARD ({name}): " + " | ".join(bad[:12]) + (f" | ... {len(bad)} in all" if len(bad) > 12 else ""))


# ----------------------------------------------------------------------------------------------- leak scan (for checks)
IT4_SIZES = [r"\b603\b", r"\b320\b", r"\b221\b", r"\b62\b", r"\b671\b", r"\b331\b", r"\b230\b", r"\b110\b",
             r"\b577\b", r"\b311\b", r"\b210\b", r"\b56\b", r"320\s*/\s*221\s*/\s*62", r"CN 320", r"MCI 221", r"AD 62"]


def leak_hits(text: str, width: int = 70) -> list[str]:
    hits = []
    for pat in (r"CN 320|MCI 221|AD 62\b|320\s*/\s*221\s*/\s*62|\b603\b|\b671\b|\b577\b|331\s*/\s*230\s*/\s*110|311\s*/\s*210\s*/\s*56"
                r"|CN 331|MCI 230|AD 110\b|CN 311|MCI 210|AD 56\b|enrol",):
        for m in re.finditer(pat, text):
            hits.append(text[max(0, m.start() - width): m.end() + width].replace("\n", " "))
    return hits

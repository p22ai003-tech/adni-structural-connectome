"""Shared bits for the iteration-5 'latest' Phase 1-4 builder copies (it5L_p1.py .. it5L_p4.py; 10 Nov 2026).

The user's decisions of 10 Nov (tools/iteration5/BRIEF_latest.md) for these four reports:
  - every iteration-4 comparison goes (the 'What changed since iteration 4' sections, Phase 1's Appendix D, comparison clauses,
    columns and rows), after the current facts that lived only there are moved into the results;
  - the published n = 530 analysis that the verdicts are judged against stays, labelled 'the published claim tested';
  - no reference to the three removed documents (Iteration5_Overview, Manuscript_Changes_for_Sir, Phases1to5_Relabelled);
    one report cites another by its title, never by its file name;
  - Sections 4 and 6 keep their headings; their content is a statement of what manuscript _8 already holds plus only what it
    does not hold yet; within-site questions point to question (a) of the Phase 7 report.
The cross-document choices are in /data/derivatives/recipe_v4/chains/act10m_r2/iteration5_latest/CANONICAL.md; the builders
follow it.

This module gives
  - TITLES (each report's title, as its Heading 0 prints it) and P7_REF / QA_REF (how a report cites the Phase 7 report and its
    open question (a));
  - CANON: the canonical source files of CANONICAL.md (quartile short-minus-long statistic, PHC counts, cut-offs, ...);
  - finalize_properties(doc, title): the Word file properties (title = the report title, no build name; no author, no
    python-docx template comment or thumbnail);
  - latest_guard(doc, name, allow=()): refuses the build on a removed-document name, a .docx file name, an iteration-4
    comparison phrase, an enrolment-group sample size, or a wording the audit corrected. 'allow' = regexes of lines exempted
    from the comparison / sample-size rules only (never from the removed-document and file-name rules); every allowed line is
    printed so the checker sees it.
Read-only; no analysis. Python: tools/.venv.
"""
from __future__ import annotations

import datetime
import re
from pathlib import Path

C = Path("/data/derivatives/recipe_v4/chains")
SCAN = C / "act10m_r2/phase1to5_dxscan/scan"
SCANF = C / "act10m_noflag_r2/phase1to5_dxscan/scan"
CANONICAL_MD = C / "act10m_r2/iteration5_latest/CANONICAL.md"

TITLES = {
    1: "Phase 1 — Confound control",
    2: "Phase 2 — A direct test of the length claim",
    3: "Phase 3 — Null models for the exceptions and the shared core",
    4: "Phase 4 — Does the connectome add to diagnosis in explaining cognition?",
    5: "Phase 5 — Robustness",           # not built here (waits for the 3-million-streamline re-run); for citations only
    7: "Phase 7 — Which findings hold on the diagnosis at the scan, and where exactly?",
}
P7_TITLE = TITLES[7]
P7_REF = f"the Phase 7 report ('{P7_TITLE}')"                       # first citation in a report; later: 'the Phase 7 report'
QA_REF = ("open question (a) of the Phase 7 report (Section 7, 'Should Phases 1–5 move to within-site comparisons?')")

# canonical sources (CANONICAL.md); every builder that prints these numbers reads them from here
CANON = {
    "quartile_sr_lr": SCAN / "phase2/tables/cutoffs_uniform_v3.csv",          # scheme 'Quartiles (published)', P2 / P0
    "quartile_sr_lr_noflag": SCANF / "phase2/tables/cutoffs_uniform_v3.csv",  # the same without the flagged sessions
    "phc_rule": SCAN / "phase4/phc_rule.json",
    "cutoffs": SCAN / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv",
    "cutoffs_noflag": SCANF / "scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv",
}

REMOVED = re.compile(r"Iteration5_Overview|Manuscript_Changes_for_Sir|Phases1to5_Relabelled|Phase7_Report|"
                     r"Manuscript Changes for Sir|Phases 1 to 5 Relabelled", re.I)
FILENAME = re.compile(r"\b[\w./-]+\.(?:docx|md|csv|json|py|npz|png|txt|xlsx)\b", re.I)   # a file name in the text
COMPARISON = [
    r"since iteration [34]", r"What changed since", r"[Ii]teration 4, enrolment", r"[Ii]teration 4 \(enrolment",
    r"\(iteration 4[,;:)]", r"[Ii]teration 4, C2", r"iteration 4 side", r"[Ii]teration 4 against", r"against iteration 4",
    r"than in iteration 4", r"in iteration 4\b", r"Iteration 4's (?:finding|result|comparison|value)", r"both labellings",
    r"enrolment groups:", r"\bwas '(?:weakened|holds|reversed)' in iteration", r"Appendix D\b", r"Section 5 compares",
    r"labels at scan leave it unchanged", r"new since iteration", r"To be merged in Phase 7", r"\bas before\b",
    r"\bchange(?:s|d)? group\b", r"[Rr]elabel", r"unchanged since iteration",
]
SIZES = [r"(?<![.\d])603\b", r"CN 320\b", r"MCI 221\b", r"\bAD 62\b", r"(?<![.\d])577\b", r"CN 311\b", r"MCI 210\b", r"CN 331\b",
         r"MCI 230\b", r"\bAD 110\b", r"320\s*/\s*221\s*/\s*62", r"331\s*/\s*230\s*/\s*110", r"311\s*/\s*210\s*/\s*56",
         r"46\.638", r"84\.982", r"46\.649", r"85\.057"]
WORDING = [(r"\bthe professor\b", "Sir, not 'the professor'"),
           (r"\badd(?:s|ed)? nothing\b", "'add little', not 'add nothing' (an interval that includes zero is not no information)"),
           (r"18 of 18", "the fair count of the coverage differences (cores defined in all participants), not '18 of 18'"),
           (r"\b(?:sit|sits|lies|lie|is|are) at the cut-off\b|, at the cut-off\b", "'near the cut-off', not 'at the cut-off'")]


def doc_texts(doc) -> list[str]:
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


def latest_guard(doc, name: str, allow=()) -> None:
    allow_rx = [re.compile(a) for a in allow]
    bad, allowed = [], []
    for ln in doc_texts(doc):
        if REMOVED.search(ln):
            bad.append(f"removed document named: {ln[:160]!r}")
        if FILENAME.search(ln):
            bad.append(f"file name cited (use the document title): {FILENAME.search(ln).group(0)!r} in {ln[:120]!r}")
        for rx, why in WORDING:
            if re.search(rx, ln):
                bad.append(f"{why}: {ln[:160]!r}")
        hits = [rx for rx in COMPARISON + SIZES if re.search(rx, ln)]
        if hits:
            if any(a.search(ln) for a in allow_rx):
                allowed.append(ln)
            else:
                bad.append(f"comparison or enrolment-group size ({hits[0]}): {ln[:160]!r}")
    for ln in allowed:
        print(f"latest_guard ({name}): allowed line: {ln[:200]!r}")
    if bad:
        raise SystemExit(f"IT5L GUARD ({name}): " + " | ".join(bad[:12]) + (f" | ... {len(bad)} in all" if len(bad) > 12 else ""))
    print(f"latest_guard ({name}): no removed-document, file-name, comparison or corrected-wording hit")


def finalize_properties(doc, title: str) -> None:
    """Title = the report title (no build name); python-docx's template author, comment, dates and thumbnail removed."""
    from docx.opc.constants import RELATIONSHIP_TYPE as RT
    cp = doc.core_properties
    cp.title = title
    cp.author = cp.last_modified_by = cp.comments = cp.subject = cp.keywords = cp.category = ""
    cp.created = cp.modified = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0, tzinfo=None)
    cp.revision = 1
    pkg = doc.part.package
    for rid, rel in list(pkg.rels.items()):
        if rel.reltype == RT.THUMBNAIL:
            del pkg.rels[rid]; getattr(pkg.rels, "_target_parts_by_rId", {}).pop(rid, None)


# ----------------------------------------------------------------------------------------------- manuscript _8 / Supplementary v8
# Sections 4 and 5 of the reports say what manuscript _8 (and Supplementary Information v8) already hold and what they do not hold
# yet. Each such statement rests on an anchor phrase that is asserted at build time in the CURRENT text of the user's reviewed
# copies (struck runs left out): present for 'already in _8', absent for 'not yet in _8'.
REVIEWED = Path("/home/ec2-user/exp/docs/iit_dipanjan/iteration_5_Reviewed")
# 11 Nov (round 2): the anchors are checked against the LATEST drafts when IT5L_MS8 / IT5L_SUPP8 name them (the manuscript _8 and
# Supplementary v8 'latest' drafts); unset, the user's reviewed copies as before. The build prints which copies it read.
import os as _os
MS8 = Path(_os.environ.get("IT5L_MS8") or REVIEWED / "Cerebral_Cortex_Manuscript_ADNI_Connectome_8.docx")
SUPP8 = Path(_os.environ.get("IT5L_SUPP8") or REVIEWED / "Supplementary_Information_v8.docx")
for _f in (MS8, SUPP8):
    if not _f.is_file():
        raise SystemExit(f"it5L_set: {_f} does not exist (IT5L_MS8 / IT5L_SUPP8)")
print(f"it5L_set: manuscript _8 anchors from {MS8.name}; Supplementary v8 anchors from {SUPP8.name}")
_TXT: dict = {}


def ms8_text(which: str = "ms") -> str:
    if which not in _TXT:
        from docx import Document
        import narrative_guard
        f = {"ms": MS8, "supp": SUPP8}[which]
        _TXT[which] = re.sub(r"\s+", " ", " ".join(narrative_guard.live_text(Document(str(f)))))
    return _TXT[which]


def ms8_require(needles, which: str = "ms") -> None:
    """Every anchor must be in the current text (an 'already in manuscript _8' statement rests on it)."""
    miss = [n for n in needles if n not in ms8_text(which)]
    if miss:
        raise SystemExit(f"IT5L: not in the current {'manuscript _8' if which == 'ms' else 'Supplementary v8'} text: {miss}")


def ms8_absent(needles, which: str = "ms") -> None:
    """No anchor may be in the current text (a 'not yet in manuscript _8' statement rests on it)."""
    found = [n for n in needles if n in ms8_text(which)]
    if found:
        raise SystemExit(f"IT5L: already in the current {'manuscript _8' if which == 'ms' else 'Supplementary v8'} text: {found}")

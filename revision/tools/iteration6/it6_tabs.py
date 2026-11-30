"""Iteration 6, workstream W6: the tables of the post hoc analyses added in the revision, read from the analyses' run outputs.

Used by two builders, so that both documents print the same numbers:
  - it6_supp.py  (Supplementary Information v9): Supplementary Tables S44-S50 = s44() ... s50() (title, legend, parts);
  - it6_p11.py   (Phase 11 report): the same part functions for its Results and Appendix tables, plus get()/const()/quote() for
                 the numbers in its prose. The Phase 11 builder calls setup(reg=..., track=...) so that every printed number is
                 registered in its numbers ledger with its source file, column and row key, and every file read is recorded.
Every cell is read from a run output under CH/iteration6/<ID>/ (or, for the iteration-5 analysis the new runs are compared with,
from the labels-at-scan run under CH/phase1to5_dxscan/scan), never retyped. A few statements come from the independent
re-analyses' reports (checks/CHECK_*.md); they are read with regular expressions from those reports' text.
B2 (tract-segment CSF control) is read only when tools/iteration6/B2/RESULTS_B2.md exists (b2_available()).
Read only; no identifiers are read or printed. Of the per-participant outputs only A2_per_participant.csv is read (row position,
group and per-participant values, no identifiers), for the median edge density. Python: tools/.venv.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

CH = Path("/data/derivatives/recipe_v4/chains/act10m_r2")
I6 = CH / "iteration6"
SCAN = CH / "phase1to5_dxscan/scan"
T6 = Path("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6")
A1R, A2R, A3R, A4R, A5R, B1R = (I6 / "A1/results", I6 / "A2/results", I6 / "A3/tables_real", I6 / "A4/tables_run",
                                I6 / "A5/run", I6 / "B1/run")
PATHS = {"B2R": I6 / "B2", "RES_B2": T6 / "B2/RESULTS_B2.md", "CHK_B2": T6 / "checks/CHECK_B2.md"}
CHK12, CHK51, CHK34 = T6 / "checks/CHECK_A1_A2.md", T6 / "checks/CHECK_A5_B1.md", T6 / "checks/CHECK_A3_A4.md"
P4CMP = SCAN / "phase4/results/comparisons.csv"
SPEC = {k: T6 / k / f"SPEC_{k}.json" for k in ("A1", "A2", "A3", "A4", "A5", "B1", "B2")}
SPECMD = {k: T6 / k / f"SPEC_{k}.md" for k in ("A1", "A2", "A3", "A4", "A5", "B1", "B2")}

MINUS = "−"
CT = ["CN-MCI", "CN-AD", "MCI-AD"]
CTN = {c: c.replace("-", "–") for c in CT}
ARROW = {c: c.replace("-", "→") for c in CT}
GR = ["CN", "MCI", "AD"]

# ============================================================================================ hooks: ledger and sources
_HOOK = {"reg": None, "track": None}
_CACHE: dict = {}


def setup(reg=None, track=None, b2_dir=None, b2_results=None, b2_check=None):
    """reg(printed, value, source, column, key, how) and track(path) come from the Phase 11 builder; b2_* only for test builds"""
    _HOOK["reg"], _HOOK["track"] = reg, track
    if b2_dir is not None:
        PATHS["B2R"] = Path(b2_dir)
    if b2_results is not None:
        PATHS["RES_B2"] = Path(b2_results)
    if b2_check is not None:
        PATHS["CHK_B2"] = Path(b2_check)


def _track(p):
    if _HOOK["track"] is not None:
        _HOOK["track"](p)


def rd(p) -> pd.DataFrame:
    p = Path(p)
    if ("csv", p) not in _CACHE:
        _track(p)
        _CACHE[("csv", p)] = pd.read_csv(p, keep_default_na=True)
    return _CACHE[("csv", p)]


def js(p):
    p = Path(p)
    if ("json", p) not in _CACHE:
        _track(p)
        _CACHE[("json", p)] = json.loads(p.read_text())
    return _CACHE[("json", p)]


def txt(p) -> str:
    """a record's text, whitespace-normalised"""
    p = Path(p)
    if ("txt", p) not in _CACHE:
        _track(p)
        _CACHE[("txt", p)] = re.sub(r"\s+", " ", p.read_text())
    return _CACHE[("txt", p)]


def reg(printed, value, source, column=None, key=None, how=None) -> str:
    if _HOOK["reg"] is not None:
        _HOOK["reg"](str(printed), value, str(source), column, key, how)
    return str(printed)


def const(printed, value, source, how) -> str:
    return reg(printed, value, source, None, None, how)


def found(pattern, source, group=1, what="read from the record"):
    """a regex match in a record's text (whitespace-normalised); refuses when absent"""
    m = re.search(pattern, txt(source))
    if not m:
        raise SystemExit(f"it6_tabs: pattern {pattern!r} not found in {source} ({what})")
    return m if group is None else m.group(group)


def quote(printed, source, needle=None, what="quoted from the record") -> str:
    nd = re.sub(r"\s+", " ", printed if needle is None else needle)
    if nd not in txt(source):
        raise SystemExit(f"it6_tabs: {nd!r} not found in {source} ({what})")
    return reg(printed, nd, source, None, None, what)


def spec(k, path, fmt=str, how=None) -> str:
    """a value of a pre-specified analysis plan (SPEC_<k>.json), registered"""
    x = js(SPEC[k])
    for part in path.split("."):
        x = x[int(part)] if isinstance(x, list) else x[part]
    return reg(fmt(x), x, SPEC[k], path, None, how or "pre-specified value")


def specv(k, path):
    x = js(SPEC[k])
    for part in path.split("."):
        x = x[int(part)] if isinstance(x, list) else x[part]
    return x


# ============================================================================================ formats (as the Supplement's)
def num(x, nd=3, sign=True, grow=False):
    """x with nd decimals and a true minus; with grow, a non-zero value that rounds to zero gets more decimals (up to six)"""
    if x is None or not np.isfinite(x):
        return ""
    if x == 0:
        return f"{0:.{nd}f}"
    d = nd
    while grow and d < 6 and round(abs(x), d) == 0:
        d += 1
    return (f"{x:+.{d}f}" if sign else f"{x:.{d}f}").replace("-", MINUS)


def numnear(x, nd=3, sign=True, grow=False):
    """as num, but four decimals where three would print a magnitude of 0.050 (an equivalence margin or the 0.05 line)"""
    if x is not None and np.isfinite(x) and nd == 3 and 0.0495 <= abs(x) < 0.0505:
        return num(x, 4, sign, False)
    return num(x, nd, sign, grow)


def fq(q):
    """q or p of a rank test: two significant digits below 0.001, four decimals where it would print 0.050, three otherwise"""
    if q is None or not np.isfinite(q):
        return ""
    if q < 0.001:
        m, e = f"{q:.1e}".split("e")
        return f"{m}e{e.replace('-', MINUS)}"
    return f"{q:.4f}" if 0.0495 <= q < 0.0505 else f"{q:.3f}"


def fperm(p, nperm):
    """a permutation p with (1 + count) / (nperm + 1): '≤ x' at the smallest attainable value; 4 decimals for 10,000
    permutations, 3 for 500"""
    if p is None or not np.isfinite(p):
        return ""
    pmin = 1.0 / (nperm + 1)
    d = 4 if nperm >= 5000 else 3
    if p <= pmin * (1 + 1e-9):
        return f"≤ {pmin:.{d}f}" if d == 4 else f"{p:.{d}f}"
    return f"{p:.{d}f}"


def pct(x, nd=None):
    v = 100 * float(x)
    if nd is None:
        return f"{v:.1f}%" if (99.5 <= v < 100 or 0 < v < 0.5) else f"{v:.1f}%".replace(".0%", "%") if v == round(v) else f"{v:.1f}%"
    return f"{v:.{nd}f}%"


def lst(xs, conj="and"):
    xs = [x for x in xs if x]
    return "" if not xs else xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + f" {conj} " + xs[-1]


def one(df, **w) -> pd.Series:
    m = np.ones(len(df), bool)
    for k, v in w.items():
        m &= (df[k].astype(str) == str(v)).values
    r = df[m]
    if len(r) != 1:
        raise SystemExit(f"it6_tabs: {w} matches {len(r)} rows (expected 1)")
    return r.iloc[0]


class R:
    """one row of a source table: formats a cell and registers it (file, column, row key)"""

    def __init__(self, path, keys=None, **w):
        self.path = str(path)
        self.row = one(rd(path), **w)
        self.key = {k: (self.row[k] if k in self.row.index else w.get(k)) for k in (keys or list(w))}

    def v(self, col):
        return float(self.row[col])

    def x(self, col, nd=3, sign=True, grow=True, scale=1.0, near=False, how=None):
        raw = float(self.row[col])
        s = (numnear if near else num)(raw * scale, nd, sign, grow)
        h = how if scale == 1.0 else ((how + "; ") if how else "") + f"value x {scale:g}"
        return reg(s, raw, self.path, col, self.key, h)

    def q(self, col, how="q or p value"):
        raw = float(self.row[col])
        return reg(fq(raw), raw, self.path, col, self.key, how)

    def perm(self, col, nperm, how="permutation p"):
        raw = float(self.row[col])
        return reg(fperm(raw, nperm), raw, self.path, col, self.key, how)

    def n(self, col, how="count"):
        raw = float(self.row[col])
        return reg(f"{int(round(raw)):,}", int(round(raw)), self.path, col, self.key, how)

    def pc(self, col, nd=1, how="share x 100"):
        raw = float(self.row[col])
        return reg(f"{100 * raw:.{nd}f}%", raw, self.path, col, self.key, how)

    def s(self, col, how="text cell"):
        return reg(str(self.row[col]).replace("-", "–") if col == "contrast" else str(self.row[col]), str(self.row[col]),
                   self.path, col, self.key, how)

    def ci(self, est, lo, hi, nd=3, scale=1.0, sign=True, near=False):
        return (f"{self.x(est, nd, sign, True, scale, near)} [{self.x(lo, nd, sign, True, scale, near)}, "
                f"{self.x(hi, nd, sign, True, scale, near)}]")

    def iv(self, lo, hi, nd=3, scale=1.0, near=False):
        return f"[{self.x(lo, nd, True, True, scale, near)}, {self.x(hi, nd, True, True, scale, near)}]"


def get(path, col, nd=3, sign=True, grow=True, scale=1.0, near=False, **w) -> str:
    return R(path, **w).x(col, nd, sign, grow, scale, near)


def getq(path, col, **w) -> str:
    return R(path, **w).q(col)


def getn(path, col, **w) -> str:
    return R(path, **w).n(col)


def val(path, col, **w) -> float:
    return float(one(rd(path), **w)[col])


# ============================================================================================ names
CORE = {"EDR": "Exception core", "a_topN_weight": "(a) top N_i by SIFT2 weight", "b_fixedN_weight": "(b) top N by SIFT2 weight",
        "c_topN_residual": "(c) top N_i by residual log weight"}
LEVEL = {"cov": "age, sex, education", "cov_conn": "+ density, total SIFT2"}
RULER = {"MNI": "MNI distance (paper)", "PP": "streamline, per participant", "CTRL": "streamline, fixed from controls"}
SCORE = {"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "Memory composite", "phc_exf": "Executive composite",
         "mmse": "MMSE", "faq": "FAQ", "cdr_impaired": "CDR ≥ 0.5 (AUC)"}
PRIMARY_SCORES = ["cdrsb", "adas13", "phc_mem", "phc_exf"]
NET = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar"]
NETN = {"Salience_VAN": "Salience", "DorsalAttention": "Dorsal attention"}
MEAS = ["FA", "MD", "RD", "AxD"]
COND4 = {"C0": "C0 pooled", "C1": "C1 ADNI-3, unadjusted", "C2": "C2 primary", "C3": "C3 + vendor ComBat",
         "C4": "C4 propensity-matched", "C5": "C5 + MTL volume + WMH", "C6": "C6 consistent edges",
         "C7": "C7 amyloid-defined groups", "C8": "C8 Siemens only", "C2site": "C2 + site fixed effects (within site)"}


def nets(n):
    return NETN.get(n, n)


# ============================================================================================ A1: strongest-edges comparator (S44)
A1F = {k: A1R / f"A1_{k}.csv" for k in ("cores", "coverage_c2", "delta_difference", "controls_only", "within_site",
                                         "participant_jaccard")}
A1RUN = A1R / "RUN_RECORD.json"
CORES = ["EDR", "a_topN_weight", "b_fixedN_weight", "c_topN_residual"]


def a1_run(path, fmt=str):
    x = js(A1RUN)
    for part in path.split("."):
        x = x[part]
    return reg(fmt(x), x, A1RUN, path, None, "run record")


def a1_cores():
    p = A1F["cores"]
    rows = []
    for c in CORES:
        r = R(p, core=c)
        ex = c == "EDR"
        rows.append({"Core": CORE[c], "Edges": r.n("size"),
                     "Shared with the exception core": "—" if ex else r.n("shared_with_EDR"),
                     "Jaccard": "—" if ex else r.x("jaccard_with_EDR", 3, sign=False),
                     "Dice": "—" if ex else r.x("dice_with_EDR", 3, sign=False),
                     "Short / mid / long": f"{r.n('n_short')} / {r.n('n_mid')} / {r.n('n_long')}",
                     "Within-network": r.n("within_network"),
                     "Median MNI distance (mm)": r.x("median_length_mm", 1, sign=False)})
    return pd.DataFrame(rows)


def a1_coverage():
    p = A1F["coverage_c2"]
    rows = []
    for c in CORES:
        for lev in ("cov", "cov_conn"):
            r1, r2 = R(p, core=c, level=lev, contrast="CN-MCI"), R(p, core=c, level=lev, contrast="CN-AD")
            d = {"Core": CORE[c], "Adjusted for": LEVEL[lev],
                 "Mean coverage CN / MCI / AD": (f"{r1.x('mean_coverage_first', 4, sign=False)} / "
                                                 f"{r1.x('mean_coverage_second', 4, sign=False)} / {r2.x('mean_coverage_second', 4, sign=False)}")
                 if lev == "cov" else "(as above)"}
            for ct in CT:
                r = R(p, core=c, level=lev, contrast=ct)
                d[CTN[ct]] = f"{r.ci('delta', 'boot_lo', 'boot_hi')}; p {r.q('p')}; q {r.q('q')}"
            rows.append(d)
    return pd.DataFrame(rows)


def a1_delta():
    p = A1F["delta_difference"]
    rows = []
    for c in CORES[1:]:
        for lev in ("cov", "cov_conn"):
            d = {"Comparator": CORE[c], "Adjusted for": LEVEL[lev]}
            role = {R(p, comparator=c, level=lev, contrast=ct).row["role"] for ct in CT}
            assert len(role) == 1
            d["Role"] = role.pop()
            for ct in CT:
                r = R(p, comparator=c, level=lev, contrast=ct)
                d[CTN[ct]] = (f"{r.x('delta_EDR')} vs {r.x('delta_comparator')}: "
                              f"{r.ci('diff', 'boot_lo', 'boot_hi')}")
            rows.append(d)
    return pd.DataFrame(rows)


def a1_controls():
    p = A1F["controls_only"]
    rows = []
    for c in CORES:
        for lev in ("cov", "cov_conn"):
            r0 = R(p, core=c, level=lev, contrast="CN-MCI")
            d = {"Core": CORE[c], "Adjusted for": LEVEL[lev],
                 "Core size; Jaccard with full-sample core (medians)":
                     f"{r0.x('core_size_median', 1 if float(r0.row['core_size_median']) % 1 else 0, sign=False)}; "
                     f"{r0.x('jaccard_with_full_sample_core_median', 3, sign=False)}"}
            for ct in CT:
                r = R(p, core=c, level=lev, contrast=ct)
                d[CTN[ct]] = f"{r.ci('delta_median', 'delta_lo', 'delta_hi')}; p < 0.05 in {r.pc('share_p_below_05')}"
            rows.append(d)
    for c in CORES[1:]:
        for lev in ("cov", "cov_conn"):
            d = {"Core": f"Exception core minus {CORE[c]}", "Adjusted for": LEVEL[lev],
                 "Core size; Jaccard with full-sample core (medians)": "—"}
            for ct in CT:
                r = R(p, core=f"EDR minus {c}", level=lev, contrast=ct)
                d[CTN[ct]] = f"{r.ci('delta_median', 'delta_lo', 'delta_hi')}; Δδ > 0 in {r.pc('share_diff_gt0')}"
            rows.append(d)
    return pd.DataFrame(rows)


def a1_within():
    p = A1F["within_site"]
    rows = []
    for c in CORES:
        for lev in ("cov", "cov_conn"):
            d = {"Quantity": f"Coverage, {CORE[c].lower() if c == 'EDR' else CORE[c]} (percentage points)",
                 "Adjusted for": LEVEL[lev]}
            for ct in CT:
                r = R(p, quantity=f"coverage {c}", level=lev, contrast=ct)
                d[CTN[ct]] = r.ci("est", "lo", "hi", nd=2)
            rows.append(d)
    for c in CORES[1:]:
        for lev in ("cov", "cov_conn"):
            d = {"Quantity": f"SMD, exception core minus {CORE[c]} (SD of controls)", "Adjusted for": LEVEL[lev]}
            for ct in CT:
                r = R(p, quantity=f"SMD EDR minus SMD {c}", level=lev, contrast=ct)
                d[CTN[ct]] = r.ci("est", "lo", "hi", nd=2)
            rows.append(d)
    return pd.DataFrame(rows)


def a1_jaccard():
    p = A1F["participant_jaccard"]
    rows = []
    for c in CORES[1:]:
        d = {"Comparator": CORE[c]}
        for g in GR + ["all 671"]:
            r = R(p, comparator=c, group=g)
            d[f"{'All' if g.startswith('all') else g}: median [IQR]"] = (f"{r.x('median', 3, sign=False)} "
                                                                        f"[{r.x('q1', 3, sign=False)}, {r.x('q3', 3, sign=False)}]")
        for ct in CT:
            r = R(p, comparator=c, group=f"C2 {ct}")
            d[f"δ {CTN[ct]}"] = f"{r.x('delta')} (q {r.q('q')})"
        rows.append(d)
    return pd.DataFrame(rows)


def a1_check_reruns():
    m = found(r"That CN–AD call holds in (\d+) of (\d+) reruns with other seeds", CHK12, group=None, what="A1 CN-AD call over reruns")
    return (const(m.group(1), int(m.group(1)), CHK12, "independent re-analysis: reruns with other seeds giving the CN-AD call"),
            const(m.group(2), int(m.group(2)), CHK12, "independent re-analysis: reruns with other seeds"))


def a1_secondary_counts():
    """the 15 secondary rows: how many intervals include 0 clearly, and the one at the boundary (upper end within 0.005 of 0)"""
    d = rd(A1F["delta_difference"])
    sec = d[d.role == "secondary"]
    inc = sec[(sec.boot_lo < 0) & (sec.boot_hi > 0)]
    edge = inc[inc.boot_hi.abs() < 0.005]
    assert len(sec) == 15 and len(inc) == 15 and len(edge) == 1, (len(sec), len(inc), len(edge))
    e = edge.iloc[0]
    return dict(n_sec=const(str(len(sec)), len(sec), A1F["delta_difference"], "rows with role secondary"),
                n_clear=const(str(len(inc) - len(edge)), len(inc) - len(edge), A1F["delta_difference"],
                              "secondary rows whose interval includes 0 with both ends more than 0.005 from 0"),
                comparator=e.comparator, level=e.level, contrast=e.contrast,
                hi=get(A1F["delta_difference"], "boot_hi", grow=True, comparator=e.comparator, level=e.level, contrast=e.contrast))


def s44():
    run = js(A1RUN)
    n671 = a1_run("n_core_definition")
    Nf = a1_run("N_fixed")
    lo_, hi_ = a1_run("exceptions_671.min"), a1_run("exceptions_671.max")
    B, Rn = a1_run("B", lambda v: f"{v:,}"), a1_run("R")
    nP = run["n_primary"]
    sizes = {c: getn(A1F["cores"], "size", core=c) for c in CORES}
    k1, k2 = a1_check_reruns()
    sc = a1_secondary_counts()
    dAD = R(A1F["delta_difference"], comparator="a_topN_weight", level="cov", contrast="CN-AD")
    half = const(f"{run['n_primary']['CN'] // 2}", run["n_primary"]["CN"] // 2, A1RUN, "half of the primary CN")
    legend = (
        "Post hoc analysis. Exception core: the " + sizes["EDR"] + " edges that are EDR exceptions (SIFT2 weight above the mean + 3 SD "
        "of the participant's length bin) in more than half of the " + n671 + " participants not enrolled with subjective memory "
        "concern (Supplementary Table S43). Comparator cores are built the same way from each participant's strongest edges "
        "instead of the exceptions: (a) the participant's N_i edges with the largest SIFT2 weight, N_i = the participant's number "
        "of exceptions; (b) the N = " + Nf + " edges with the largest weight for everyone (the median exception count; range "
        + lo_ + "–" + hi_ + "); (c) the N_i edges with the largest residual of log weight on MNI distance from the participant's "
        "own distance fit ('strong for its length' without the bin rule). Variants (a) and (b) give the same " + sizes["a_topN_weight"]
        + "-edge core; their coverage values differ because the per-participant sets differ. Short / mid / long: MNI distance "
        "≤ " + spec("A1", "length_classes.short_max_mm", lambda v: f"{v:.1f}") + " mm / between / > "
        + spec("A1", "length_classes.long_min_mm", lambda v: f"{v:.1f}") + " mm (control quartiles). Coverage: the share of a core's edges that are in the participant's "
        "set of the same type. Group differences: primary sample (ADNI-3; " + f"CN {nP['CN']}, MCI {nP['MCI']}, AD {nP['AD']}" + "), "
        "adjusted for age, sex and education, or also for edge density and log total SIFT2 ('+ density, total SIFT2'), as the "
        "primary analysis (C2); Cliff's δ, positive = lower coverage in the later group; Brunner–Munzel p; q, Benjamini–Hochberg "
        "over the three contrasts; 95% intervals from " + B + " group-stratified participant resamples with the cores held fixed, "
        "so they cover sampling of the compared participants, not of the core definition (the controls-only splits cover the "
        "definition). (c) Δδ = δ(exception core) − δ(comparator core) from the same resamples (paired). Pre-specified reading of "
        "the decision row (comparator (a), adjusted for age, sex and education): an interval entirely below 0 means the "
        "strongest-edges core has the larger δ; an interval that includes 0 means the two cores' coverage differences cannot be "
        "told apart; no claim of disease specificity is made for either core. Reading: CN–MCI and MCI–AD cannot be told apart; at "
        "CN–AD the strongest-edges core has the larger δ (" + dAD.x("delta_comparator") + " against " + dAD.x("delta_EDR") + "). In an "
        "independent re-analysis with separately written code this CN–AD call held in " + k1 + " of " + k2 + " repetitions of the "
        "bootstrap with other random seeds. Of the " + sc["n_sec"] + " secondary rows, " + sc["n_clear"] + " include 0; one "
        "(comparator (a), adjusted for density and total SIFT2, CN–AD; upper end " + sc["hi"] + ") is at the boundary. "
        "(d) Controls-only cores: each core type defined in a random " + half + " of the " + str(nP["CN"]) + " controls and coverage "
        "compared between the other " + half + " controls and all MCI and AD participants, " + Rn + " splits (the same splits for all "
        "cores); medians and 2.5–97.5% ranges over the splits; 'p < 0.05 in' = share of splits (supported when more than half). "
        "(e) Within site: least squares with site fixed effects and HC3 errors, later − earlier; coverage in percentage points "
        "(negative = lower coverage in the later group) and the difference in standardised mean differences, exception core minus "
        "comparator, in SD of the controls (positive = the comparator's coverage is lower in the later group by more); reported "
        "beside the across-site rows, not part of the reading. (f) Per-participant Jaccard of the exception set with each "
        "strongest-edges set; δ by the same group comparison (descriptive).")
    return dict(title="Supplementary Table S44. Strongest-edges comparator for the exception core.", legend=legend,
                parts=[("(a) Cores", a1_cores(), 6.5), ("(b) Coverage and its group differences", a1_coverage(), 6.0),
                       ("(c) Difference in δ, exception core minus comparator: δ(exception) vs δ(comparator): Δδ [95% interval]",
                        a1_delta(), 6.0),
                       ("(d) Controls-only cores (median δ [2.5–97.5%] over splits)", a1_controls(), 5.8),
                       ("(e) Within site", a1_within(), 6.0), ("(f) Per-participant Jaccard", a1_jaccard(), 6.0)])


# ============================================================================================ A2: core-coverage modelling (S45)
A2F = {k: A2R / f"A2_{k}.csv" for k in ("beta_ame", "beta_ame_controls_only", "mediation", "mediation_reading",
                                         "expected_coverage_null", "expected_coverage_reading", "within_site")}
A2RUN = A2R / "RUN_RECORD.json"
POOLED = "pooled 193 (defined on the 671; circular for observed - expected)"
CTRLONLY = "controls-only (half of the CN; 500 splits)"
MODELN = {"beta": "Beta regression", "fractional_logit": "Fractional logit"}
TERMN = {"M0 without connectivity": "M0: diagnosis, age, sex, education, vendor",
         "M1 with connectivity": "M1: M0 + edge density + log total SIFT2"}
VARIANT = {"main": "Main model", "confounders_eTIV_MTLratio_WMDice": "+ eTIV, MTL volume ratio, WM Dice",
           "mediator_mu_x_total_SIFT2": "Mediator log(μ × total SIFT2)"}
QTY = {"TE": "Total effect", "NDE": "Direct effect", "NIE_joint": "Indirect effect, joint",
       "IE_density": "Indirect, through edge density", "IE_sift2": "Indirect, through log total SIFT2",
       "TE_lin": "Linear check: total", "NDE_lin": "Linear check: direct", "NIE_lin": "Linear check: indirect, joint",
       "IE_density_lin": "Linear check: through density", "IE_sift2_lin": "Linear check: through total SIFT2"}


def a2_ame():
    p = A2F["beta_ame"]
    rows = []
    for m in ("beta", "fractional_logit"):
        for t in TERMN:
            d = {"Model": MODELN[m], "Terms": TERMN[t]}
            for ct in CT:
                r = R(p, model=m, terms=t, contrast=ct)
                d[CTN[ct]] = r.ci("ame_pp", "boot_lo_pp", "boot_hi_pp", nd=2)
            rows.append(d)
    q = A2F["expected_coverage_null"]
    d = {"Model": "Rank-based test (Cliff's δ; positive = lower in the later group)", "Terms": "age, sex, education (C2)"}
    for ct in CT:
        r = R(q, core=POOLED, quantity="observed", contrast=ct)
        d[CTN[ct]] = f"δ {r.x('delta')}; p {r.q('p')}; q {r.q('q')}"
    rows.append(d)
    return pd.DataFrame(rows)


def a2_controls():
    p = A2F["beta_ame_controls_only"]
    rows = []
    for m in ("beta", "fractional_logit"):
        for t in TERMN:
            d = {"Model": MODELN[m], "Terms": TERMN[t]}
            for ct in CT:
                r = R(p, model=m, terms=t, contrast=ct)
                d[CTN[ct]] = f"{r.ci('ame_median_pp', 'ame_lo_pp', 'ame_hi_pp', nd=2)}; p < 0.05 in {r.pc('share_p_below_05')}"
            rows.append(d)
    return pd.DataFrame(rows)


def prop_cell(variant, ct, kind="beta"):
    """the proportion mediated: reported only where the total effect's interval excludes 0; above 1 (direct effect opposite in
    sign) it is given as '> 1' with its point estimate, because its upper interval end is not reproducible across seeds"""
    p = A2F["mediation"]
    r = R(p, variant=variant, contrast=ct, quantity=f"proportion_mediated_{kind}")
    if str(r.row["reported"]) != "True":
        return "not reported (total-effect interval includes 0)"
    te = val(p, "estimate", variant=variant, contrast=ct, quantity="TE" if kind == "beta" else "TE_lin")
    nde = val(p, "estimate", variant=variant, contrast=ct, quantity="NDE" if kind == "beta" else "NDE_lin")
    if r.v("estimate") > 1 and np.sign(te) != np.sign(nde):
        return f"> 1 ({r.x('estimate', 2, sign=False)})"
    return r.ci("estimate", "boot_lo", "boot_hi", nd=2, sign=False)


def mu_label(text, variant):
    """in the model with log(μ × total SIFT2) as the second mediator, name that mediator"""
    if variant != "mediator_mu_x_total_SIFT2":
        return text
    return text.replace("log total SIFT2", "log(μ × total SIFT2)").replace("total SIFT2", "log(μ × total SIFT2)") \
        .replace("log(μ × log(μ × total SIFT2))", "log(μ × total SIFT2)")


def a2_mediation(variant, qtys=("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin")):
    p = A2F["mediation"]
    rows = []
    for qn in qtys:
        d = {"Effect (percentage points)": mu_label(QTY[qn], variant)}
        for ct in CT:
            r = R(p, variant=variant, contrast=ct, quantity=qn)
            d[ARROW[ct]] = r.ci("estimate", "boot_lo", "boot_hi", nd=2, scale=100.0)
        rows.append(d)
    for kind in ("beta", "linear"):
        d = {"Effect (percentage points)": f"Proportion mediated ({'beta' if kind == 'beta' else 'linear check'})"}
        for ct in CT:
            d[ARROW[ct]] = prop_cell(variant, ct, kind)
        rows.append(d)
    return pd.DataFrame(rows)


def a2_paths():
    p = A2F["mediation"]
    rows = []
    for v in VARIANT:
        for qn, lab, nd in [("a_density", "a: edge density (share of pairs)", 4), ("a_sift2", "a: log total SIFT2", 4),
                            ("b_density_lin", "b: density, linear (coverage share per unit)", 3),
                            ("b_sift2_lin", "b: total SIFT2, linear", 3), ("b_density_beta_logit", "b: density, beta (logit)", 3),
                            ("b_sift2_beta_logit", "b: total SIFT2, beta (logit)", 3)]:
            d = {"Model": VARIANT[v], "Path": mu_label(lab, v)}
            if qn.startswith("b_"):
                r = R(p, variant=v, contrast="CN-MCI", quantity=qn)
                for ct in CT:          # b does not depend on the contrast
                    assert abs(val(p, "estimate", variant=v, contrast=ct, quantity=qn) - r.v("estimate")) < 1e-12
                d["All contrasts (b) / per contrast (a)"] = r.ci("estimate", "boot_lo", "boot_hi", nd=nd)
                for ct in CT:
                    d[ARROW[ct]] = "(same)"
            else:
                d["All contrasts (b) / per contrast (a)"] = ""
                for ct in CT:
                    d[ARROW[ct]] = R(p, variant=v, contrast=ct, quantity=qn).ci("estimate", "boot_lo", "boot_hi", nd=nd)
            rows.append(d)
    return pd.DataFrame(rows)


def a2_null():
    p = A2F["expected_coverage_null"]
    QN = {"observed": "Observed coverage", "expected_bins": "Expected, length bins (primary)",
          "observed_minus_expected_bins": "Observed − expected, length bins",
          "expected_bins_x_decile": "Expected, bins × weight decile (alternative)",
          "observed_minus_expected_bins_x_decile": "Observed − expected, bins × decile"}
    rows = []
    for core, lab in [(CTRLONLY, "Controls-only core (500 splits)"), (POOLED, "Pooled 193-edge core (reference)")]:
        for qn in QN:
            r1, r2 = R(p, core=core, quantity=qn, contrast="CN-MCI"), R(p, core=core, quantity=qn, contrast="CN-AD")
            d = {"Core": lab, "Quantity": QN[qn],
                 "Mean CN / MCI / AD": f"{r1.x('mean_first', 4, sign=False)} / {r1.x('mean_second', 4, sign=False)} / "
                                       f"{r2.x('mean_second', 4, sign=False)}"}
            for ct in CT:
                r = R(p, core=core, quantity=qn, contrast=ct)
                if core == CTRLONLY:
                    d[CTN[ct]] = (f"{r.ci('delta', 'delta_lo', 'delta_hi')}; p < 0.05 in {r.pc('share_p_below_05')}; "
                                  f"{'supported' if str(r.row['supported']) == 'True' else 'not supported'}")
                else:
                    d[CTN[ct]] = f"δ {r.x('delta')}; q {r.q('q')}"
            rows.append(d)
    return pd.DataFrame(rows)


def a2_within():
    p = A2F["within_site"]
    rows = []
    for lev in ("cov", "cov_conn"):
        d = {"Adjusted for": LEVEL[lev]}
        for ct in CT:
            r = R(p, level=lev, contrast=ct)
            d[CTN[ct]] = f"{r.ci('est', 'lo', 'hi', nd=2)}; p {r.q('p')}"
        rows.append(d)
    return pd.DataFrame(rows)


def a2_density():
    """edge density of the primary sample, median over participants (the write-up notes: 0.85, not the plan's 'about 0.89')"""
    p = A2R / "A2_per_participant.csv"
    d = rd(p)
    assert len(d) == sum(js(A1RUN)["n_primary"].values()) and set(d.group) == set(GR)
    m = float(d.density.median())
    return reg(f"{m:.2f}", m, p, "density", None, "median over the participants of the primary sample")


def a2_prop_upper_mc():
    return found(r"so the upper end is known only to about (±0\.\d)", CHK12, what="Monte Carlo error of the proportion's upper end")


def s45():
    run = js(A2RUN)
    nP = js(A1RUN)["n_primary"]
    B = spec("A2", "settings.bootstrap_B", lambda v: f"{v:,}")
    BM = spec("A2", "settings.mediation_B", lambda v: f"{v:,}")
    NS = spec("A2", "settings.controls_only_splits", lambda v: f"{v:,}")
    sat = "median " + a2_density() + " per participant"
    pairs = quote("11,781", SPECMD["A2"], what="region pairs")
    mc = a2_prop_upper_mc()
    te = R(A2F["mediation"], variant="main", contrast="CN-AD", quantity="TE")
    nde = R(A2F["mediation"], variant="main", contrast="CN-AD", quantity="NDE")
    exp_ = R(A2F["expected_coverage_null"], core=CTRLONLY, quantity="expected_bins", contrast="CN-AD")
    obs_ = R(A2F["expected_coverage_null"], core=CTRLONLY, quantity="observed", contrast="CN-AD")
    corr = found(r"so D = O − E correlates (0\.\d+) with O", CHK12, what="correlation of observed - expected with observed")
    _cv = "confounders_eTIV_MTLratio_WMDice"
    teb_c = R(A2F["mediation"], variant=_cv, contrast="CN-MCI", quantity="TE").x("estimate", 2, scale=100.0)
    tel_c = R(A2F["mediation"], variant=_cv, contrast="CN-MCI", quantity="TE_lin").x("estimate", 2, scale=100.0)
    assert np.sign(val(A2F["mediation"], "estimate", variant=_cv, contrast="CN-MCI", quantity="TE")) != \
        np.sign(val(A2F["mediation"], "estimate", variant=_cv, contrast="CN-MCI", quantity="TE_lin"))
    legend = (
        "Post hoc analysis. Outcome: coverage of the 193-edge exception core (defined without diagnosis in the 671 participants "
        "not enrolled with subjective memory concern) in the primary sample (" + f"CN {nP['CN']}, MCI {nP['MCI']}, AD {nP['AD']}" + "). "
        "(a) Beta regression with a logit link (coverage squeezed away from 0 and 1) and fractional logit (quasi-binomial; Papke and "
        "Wooldridge 1996) as a "
        "check; average marginal effects (AME) of diagnosis, later − earlier group, in percentage points of coverage, averaged over "
        "all participants; negative = lower coverage in the later group; 95% intervals from " + B + " group-stratified participant "
        "resamples (no fit failed). Edge density (share of the " + pairs + " region pairs with streamlines) and log total SIFT2 largely "
        "index tractography output: summed SIFT2 is close to the number of assigned streamlines, density is near saturation "
        "(" + sat + "), and both enter the exception rule's bin means and SDs. Pre-specified reading (beta model): CN–AD, lower "
        "coverage in AD, accounted for by edge density and total SIFT2 in this model (M0 interval below 0, M1 interval includes 0); "
        "CN–MCI and MCI–AD, no coverage difference shown. The fractional logit and the controls-only core (b) give the same calls. "
        "The last row gives the rank-based test of the primary analysis (Cliff's δ, positive = lower coverage in the later group; "
        "q over the three contrasts) for the same core and sample: at CN–AD its q is " + getq(A2F["expected_coverage_null"], "q",
                                                                                             core=POOLED, quantity="observed", contrast="CN-AD")
        + ", so whether coverage is lower in AD depends on the model. (b) Controls-only core: defined in a random half of the "
        "controls, AMEs in the other half and all MCI and AD (" + NS + " splits; delta-method p per split; supported when p < 0.05 in "
        "more than half). (c) Cross-sectional decomposition, not a causal mediation analysis: diagnosis → edge density and log "
        "total SIFT2 (parallel) → coverage, covariates age, sex, education and vendor; g-computation from the beta model with the "
        "two mediators' residuals kept jointly; direct effect with the mediators at the earlier group; indirect effect through one "
        "mediator by moving that mediator alone (the two single-mediator effects need not add up to the joint one); linear "
        "product-of-coefficients check below; " + BM + " group-stratified resamples. In the main model, beta and linear versions give "
        "the same sign and the same interval call for the total, direct and joint indirect effects in all three contrasts; in the "
        "confounder model (d1) the CN→MCI total-effect point estimates differ in sign (" + teb_c + " against " + tel_c + "), both "
        "intervals including 0. The proportion mediated is "
        "given only where the total effect's interval excludes 0; for CN→AD it exceeds 1 because the direct effect ("
        + nde.x("estimate", 2, scale=100.0) + ") is opposite in sign to the total effect (" + te.x("estimate", 2, scale=100.0) + "), "
        "and its upper interval end changes by about " + mc + " with the random seed, so only the point estimate is given. "
        "(d) Sensitivity models: eTIV, medial temporal (MTL) volume ratio and white-matter Dice added to the mediator and outcome "
        "models (MTL volume is itself plausibly affected by diagnosis, so this is a conditional decomposition), and log(μ × total "
        "SIFT2) in place of log total SIFT2 (μ = each session's SIFT2 proportionality coefficient). (e) Paths: a = difference of "
        "the mediator between the groups (mediator units); b = change of coverage per mediator unit (linear: coverage share; beta: "
        "logit scale). (f) Expected-coverage null: for each participant and core edge, the expected exception probability if the "
        "participant's exceptions were redistributed among the edges of the same length bin (k/n of the bin; exact, no shuffling); "
        "the controls-only core (" + NS + " splits) is read, the pooled core is circular for observed − expected and shown for reference. "
        "Pre-specified reading: CN–MCI, no coverage difference supported, nothing to decompose; CN–AD and MCI–AD, the difference "
        "lies in which edges carry the exceptions, not in how many exceptions the length bins hold (the same with the alternative "
        "strata). Under the length-bin null the expected coverage is about " + exp_.x("mean_first", 3, sign=False) + " against an "
        "observed " + obs_.x("mean_first", 2, sign=False) + ", so observed − expected is almost the observed coverage (correlation "
        + const(corr, float(corr), CHK12, "independent re-analysis: correlation of observed − expected with observed") + "); the "
        "reading therefore rules out only a group difference in how many exceptions each length bin holds. (g) Within site: least "
        "squares with site fixed effects and HC3 errors (percentage points, later − earlier), not part of the reading.")
    return dict(title="Supplementary Table S45. Core coverage: beta regression and decomposition by edge density and total SIFT2.",
                legend=legend,
                parts=[("(a) Average marginal effects of diagnosis on coverage, percentage points [95% interval]", a2_ame(), 6.2),
                       ("(b) Controls-only core: median AME [2.5–97.5%] over 500 splits", a2_controls(), 6.2),
                       ("(c) Decomposition, main model (percentage points [95% interval])", a2_mediation("main"), 6.2),
                       ("(d1) Sensitivity: + eTIV, MTL volume ratio, WM Dice",
                        a2_mediation("confounders_eTIV_MTLratio_WMDice", ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2")), 6.2),
                       ("(d2) Sensitivity: mediator log(μ × total SIFT2)",
                        a2_mediation("mediator_mu_x_total_SIFT2", ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2")), 6.2),
                       ("(e) Paths [95% interval]", a2_paths(), 6.0), ("(f) Expected-coverage null", a2_null(), 5.8),
                       ("(g) Within site, percentage points [95% interval]", a2_within(), 6.2)])


# ============================================================================================ A3: streamline-length rulers (S46)
A3F = {k: A3R / f"a3_{k}.csv" for k in ("short_long", "slopes", "slopes_compare", "core", "core_overlap", "core_mni_classes",
                                         "reclass_participant_summary", "reclass_group_tests")}
A3META, A3RC = A3R / "a3_meta.json", A3R / "a3_ruler_coverage.json"
RULERS = ["MNI", "PP", "CTRL"]
CAT = {"neither": "neither", "long larger": "long larger", "short larger": "short larger"}


def a3_bound(k, which):
    v = js(A3META)["rulers"][k][which]
    return reg(f"{v:.1f}", v, A3META, f"rulers.{k}.{which}", None, "class boundary (control quartile)")


def a3_rulers():
    rc = js(A3RC)
    rows = []
    for k in RULERS:
        b = one(rd(A3F["slopes"]), ruler=k, region="Whole brain", measure="FA", contrast="CN-MCI")["bin_edges_mm"]
        if k == "CTRL":
            ndef = reg(f"{rc['defined']:,}", rc["defined"], A3RC, "defined", None, "edges with a length under the fixed ruler")
            nall = reg(f"{rc['edges_154']:,}", rc["edges_154"], A3RC, "edges_154", None, "region pairs of the 154 regions")
            ed = f"{ndef} of {nall}"
        else:
            ed = "all present edges"
        rows.append({"Ruler": RULER[k], "Short ≤ (mm)": a3_bound(k, "short_max_mm"), "Long > (mm)": a3_bound(k, "long_min_mm"),
                     "Edges with a length": ed,
                     "Length bins of the slopes (control deciles, mm)": reg(str(b), str(b), A3F["slopes"], "bin_edges_mm",
                                                                           {"ruler": k}, "bin edges")})
    return pd.DataFrame(rows)


def a3_short_long():
    p = A3F["short_long"]
    rows = []
    for e in ("all", "exception"):
        for k in RULERS:
            for ct in CT:
                r = R(p, edges=e, ruler=k, contrast=ct)
                rows.append({"Edges": "all edges" if e == "all" else "exception edges", "Ruler": RULER[k], "Contrast": CTN[ct],
                             "Cells (short > long)": f"{r.n('n_cells')} ({r.n('sr_gt_lr')})",
                             "Short / long mean |δ|": f"{r.x('sr_mean', 3, sign=False)} / {r.x('lr_mean', 3, sign=False)}",
                             "Difference [95% interval]": r.ci("estimate", "lo95", "hi95"),
                             "95% category": CAT[str(r.row["category95"])], "90% interval": r.iv("lo90", "hi90", near=True),
                             "Bound": r.x("bound", 3, sign=False, near=True),
                             "Within ±0.05": "yes" if str(r.row["tost_005"]) == "True" else "not shown"})
    return pd.DataFrame(rows)


def a3_slopes():
    p = A3F["slopes"]
    rows = []
    for reg_ in ("Whole brain", "Limbic"):
        for m in MEAS:
            for ct in CT:
                d = {"Region": reg_, "Measure": m, "Contrast": CTN[ct]}
                for k in RULERS:
                    r = R(p, ruler=k, region=reg_, measure=m, contrast=ct)
                    d[RULER[k]] = f"{r.ci('I_delta', 'I_delta_lo95', 'I_delta_hi95')}; p {r.q('I_delta_p')}; q {r.q('I_delta_q')}"
                rows.append(d)
    return pd.DataFrame(rows)


def a3_sets(k, region, which):
    """the slope cells with permutation p < 0.05 (which = 'p') or BH q < 0.05 (which = 'q'), with signs, as 'MD CN–AD (−)'"""
    d = rd(A3F["slopes"])
    d = d[(d.ruler == k) & (d.region == region)]
    col = "I_delta_p" if which == "p" else "I_delta_q"
    s = d[d[col] < 0.05]
    return {f"{r.measure} {CTN[r.contrast]} ({'+' if r.I_delta > 0 else MINUS})" for r in s.itertuples()}


def a3_overlap():
    p = A3F["core_overlap"]
    rows = []
    for a, b in [("MNI", "PP"), ("MNI", "CTRL"), ("PP", "CTRL")]:
        r = R(p, core_a=a, core_b=b)
        rows.append({"Core A": RULER[a], "Core B": RULER[b], "Edges A": r.n("size_a"), "Edges B": r.n("size_b"),
                     "Shared": r.n("shared"), "Jaccard": r.x("jaccard", 3, sign=False), "Dice": r.x("dice", 3, sign=False)})
    return pd.DataFrame(rows)


def a3_coverage():
    p, pm = A3F["core"], A3F["core_mni_classes"]
    rows = []
    for k in RULERS:
        m = R(pm, core=k)
        for ct in CT:
            r = R(p, ruler=k, contrast=ct)
            rows.append({"Ruler": RULER[k], "Contrast": CTN[ct], "Core edges": r.n("core_size"),
                         "Short / mid / long, own ruler": f"{r.n('core_sr')} / {r.n('core_mr')} / {r.n('core_lr')}",
                         "Short / mid / long, MNI classes": f"{m.n('mni_sr')} / {m.n('mni_mr')} / {m.n('mni_lr')}",
                         "δ": r.x("C2_delta"), "p": r.q("C2_p"), "q": r.q("C2_q"),
                         "Held-out controls core: median δ [2.5–97.5%]; p < 0.05": (f"{r.ci('heldout_cn_delta_median', 'heldout_cn_lo', 'heldout_cn_hi')}; "
                                                                                    f"{r.pc('heldout_share_p_below_005')}"),
                         "+ density, total weight (core defined in the primary sample): δ (p)":
                             f"{r.x('adj_density_weight_delta')} ({r.q('adj_density_weight_p')})"})
    return pd.DataFrame(rows)


def a3_p3(k, name):
    """the Phase 3 result file of a ruler's own run (MNI = the labels-at-scan run of the paper)"""
    return Path(js(A3META)["rulers"][k]["run"]) / "phase3/results" / name


def a3_pooled():
    """pooled sample (P0): coverage of each ruler's pooled-defined core, unadjusted (Phase 3 A) and adjusted for edge density and
    total weight only (Phase 3 F), from the runs' own files; cross-checked against the follow-up table of the A3/A4 re-analysis"""
    rows, out = [], {}
    for k in RULERS:
        fa, ff = a3_p3(k, "A_core_coverage_uniform_v3.csv"), a3_p3(k, "F_connectivity_adjusted_uniform_v3.csv")
        for ct in CT:
            a = R(fa, keys=["condition", "core", "contrast"], condition="P0", core="all participants", contrast=ct)
            f = R(ff, keys=["condition", "adjustment", "contrast"], condition="P0", adjustment="+ edge density + total weight", contrast=ct)
            ua, ad = f"{a.x('delta')} ({a.q('p')})", f"{f.x('delta')} ({f.q('p')})"
            lab = {"MNI": "MNI distance", "PP": "per participant", "CTRL": "fixed from controls"}[k]
            fu = txt(CHK34); fu = fu[fu.index("Follow-up: pooled-sample adjusted coverage under streamline rulers"):]
            m = re.search(r"\| " + re.escape(lab) + r" \| " + CTN[ct] + r" \| ([^|]+) \| ([^|]+) \| ([^|]+) \|", fu)
            assert m, f"follow-up row {k} {ct} not found"
            assert m.group(1).strip() == ua and m.group(2).strip() == ad == m.group(3).strip(), (k, ct, ua, ad, m.groups())
            rows.append({"Ruler": RULER[k], "Core edges (pooled sample)": a.n("core_size"), "Contrast": CTN[ct],
                         "Unadjusted: δ (p)": ua, "+ density, total weight: δ (p)": ad})
            out[(k, ct)] = (f.v("delta"), f.v("p"), f)
    return pd.DataFrame(rows), out


def a3_pooled_notes():
    """the ADNI-2 explanation of the follow-up re-analysis, read from its text"""
    m = found(r"the pooled sample is the primary sample plus (\d+) ADNI-2 participants \((\d+) of them AD\) and (\d+) ADNI-4 participants",
              CHK34, group=None, what="pooled = primary + ADNI-2 + ADNI-4")
    p_ = found(r"Without the ADNI-2 participants every adjusted contrast is non-significant under all three rulers \(p ≥ (0\.\d+)\)",
               CHK34, what="without ADNI-2")
    # the streamline-ruler cores alone (the subsets file of the follow-up re-analysis, checked against its printed table)
    sub_f = T6 / "checks/a3a4_check/out/pooled_F_subsets.csv"
    sub = rd(sub_f); sub = sub[sub.subset == "pooled without ADNI-2"]
    assert len(sub) == 9 and set(sub.ruler) == {"MNI", "PP", "CTRL"}
    assert abs(sub.p.min() - float(p_)) < 5e-4, (sub.p.min(), p_)                      # all three rulers: the text's 0.099
    psl = sub[sub.ruler.isin(["PP", "CTRL"])].p.min()
    fu = txt(CHK34); fu = fu[fu.index("Follow-up: pooled-sample adjusted coverage under streamline rulers"):]
    tab = [float(x) for x in re.findall(r"\| (?:per participant|fixed from controls) \| (?:CN–MCI|CN–AD|MCI–AD) \|(?:[^|]*\|){5} [−+]\d\.\d+ \((\d\.\d+)\) \|", fu)]
    assert len(tab) == 6 and abs(min(tab) - round(psl, 3)) < 1e-9, (tab, psl)
    psl_s = f"{int(psl * 100) / 100:.2f}"                                                  # a lower bound: rounded down
    return dict(n2=const(m.group(1), int(m.group(1)), CHK34, "ADNI-2 participants of the pooled sample"),
                n2ad=const(m.group(2), int(m.group(2)), CHK34, "of them AD"), n4=const(m.group(3), int(m.group(3)), CHK34, "ADNI-4 participants"),
                pmin=const(p_, float(p_), CHK34, "smallest adjusted p without ADNI-2, all three rulers"),
                pmin_sl=const(psl_s, float(psl), sub_f, "smallest adjusted p without ADNI-2, streamline rulers (PP, CTRL), rounded down"))


def a3_primary_core_sizes():
    """the cores defined in the primary sample, on which the adjusted coverage of part (d2) is computed (check N2)"""
    return {k: R(a3_p3(k, "A_core_coverage_uniform_v3.csv"), keys=["condition", "core", "contrast"], condition="P2",
                 core="all participants", contrast="CN-AD").n("core_size") for k in RULERS}


def a3_qlabels():
    lb = a3_bound("MNI", "long_min_mm")
    return {"mni_short_pp_over_mni_long_boundary": f"MNI-short edges with own streamline length > {lb} mm",
            "mni_short_pp_long": "MNI-short edges long by the per-participant ruler",
            "mni_short_ctrl_over_mni_long_boundary": f"MNI-short edges with control-median length > {lb} mm",
            "mni_short_ctrl_long": "MNI-short edges long by the fixed ruler",
            "mni_long_pp_short": "MNI-long edges short by the per-participant ruler",
            "mni_long_ctrl_short": "MNI-long edges short by the fixed ruler",
            "same_class_mni_pp": "Edges keeping their class, MNI vs per participant",
            "same_class_mni_ctrl": "Edges keeping their class, MNI vs fixed",
            "same_class_pp_ctrl": "Edges keeping their class, per participant vs fixed",
            "jaccard_sr_mni_pp": "Short-class Jaccard, MNI vs per participant",
            "jaccard_lr_mni_pp": "Long-class Jaccard, MNI vs per participant",
            "jaccard_sr_mni_ctrl": "Short-class Jaccard, MNI vs fixed", "jaccard_lr_mni_ctrl": "Long-class Jaccard, MNI vs fixed",
            "jaccard_sr_pp_ctrl": "Short-class Jaccard, per participant vs fixed",
            "jaccard_lr_pp_ctrl": "Long-class Jaccard, per participant vs fixed",
            "ctrl_no_length_share": "Present edges without a length under the fixed ruler",
            "mincount_mni_short_pp_long": "≥ 5 streamlines: MNI-short edges long by the per-participant ruler",
            "mincount_mni_short_pp_over_mni_long_boundary": f"≥ 5 streamlines: MNI-short edges with own length > {lb} mm"}


RR5_READ = {"PP": ["mni_short_pp_long", "mni_long_pp_short", "jaccard_sr_mni_pp", "jaccard_lr_mni_pp"], "CTRL": ["ctrl_no_length_share"]}


def a3_reclass():
    p, pt = A3F["reclass_participant_summary"], A3F["reclass_group_tests"]
    lab = a3_qlabels()
    read = {q for v in RR5_READ.values() for q in v}
    rows = []
    for qn, qlab in lab.items():
        d = {"Per-participant share (mean (SD))": qlab + (" (read)" if qn in read else "")}
        for g in ["all"] + GR:
            r = R(p, keys=["sample", "group"], sample="primary", group=g)
            d["All" if g == "all" else g] = f"{r.x(qn + '_mean', 3, sign=False)} ({r.x(qn + '_sd', 3, sign=False)})"
        for ct in CT:
            r = R(pt, quantity=qn, contrast=ct)
            d[f"δ (q) {CTN[ct]}"] = "—" if not np.isfinite(r.v("q")) else f"{r.x('delta')} ({r.q('q')})"
        rows.append(d)
    return pd.DataFrame(rows)


def a3_rr5():
    """RR5: the read quantities with BH q < 0.05, per streamline ruler: [(ruler, label, contrast, δ, q)]"""
    pt = A3F["reclass_group_tests"]
    lab = a3_qlabels()
    out = []
    for k, qs in RR5_READ.items():
        for qn in qs:
            for ct in CT:
                r = R(pt, quantity=qn, contrast=ct)
                if np.isfinite(r.v("q")) and r.v("q") < 0.05:
                    out.append((k, lab[qn], ct, r.x("delta"), r.q("q")))
    return out


def a3_rr12():
    """RR1/RR2: the 95% categories per ruler, edges and contrast"""
    d = rd(A3F["short_long"])
    return {(r.ruler, r.edges, r.contrast): r.category95 for r in d.itertuples()}


def a3_rr4():
    d = rd(A3F["core"])
    return {k: [r.contrast for r in d[(d.ruler == k) & (d.C2_q < 0.05)].itertuples()] for k in RULERS}


SHORT_RULER = {"PP": "per-participant", "CTRL": "fixed"}


def a3_exdiff_text(cat, ex_diff):
    """the exception-edge contrasts whose 95% category differs from MNI distance, grouped by contrast"""
    out = []
    for c in CT:
        ks = [k for k in ("PP", "CTRL") if c in ex_diff[k]]
        if not ks:
            continue
        cats = {cat[(k, "exception", c)] for k in ks}
        assert len(cats) == 1
        who = "both streamline rulers" if len(ks) == 2 else f"the {SHORT_RULER[ks[0]]} ruler"
        out.append(f"{CTN[c]} '{cats.pop()}' under {who}, against '{cat[('MNI', 'exception', c)]}' under MNI distance")
    return lst(out) if out else "no exception-edge contrast differs from MNI distance"


def a3_rr5_text(rr5):
    """grouped by quantity: 'label (CN–AD δ x, q y; MCI–AD ...)'"""
    by = {}
    for k, lab_, c, d_, q_ in rr5:
        by.setdefault(lab_, []).append(f"{CTN[c]} δ {d_}, q {q_}")
    low = lambda t: t[0].lower() + t[1:] if t[1:2].islower() else t
    return lst([f"{low(lab_)} ({'; '.join(v)})" for lab_, v in by.items()])


def a3_check_notes():
    """the notes of the independent re-analysis of A3/A4 that the write-up must carry (N1, N4, N5), read from its report"""
    n1 = found(r"Computed by this check on the same 32 cells \(same seed\), the MNI ruler gives CN–MCI [^;]+; CN–AD [^;]+; "
               r"MCI–AD (−0\.\d+) \[(−0\.\d+), (\+0\.\d+)\] neither", CHK34, group=None, what="N1: MNI on the same 32 cells")
    row = lambda lab: found(r"\| " + re.escape(lab) + r" \| ([^|]+)\| ([^|]+)\|", CHK34, group=None, what=f"N4 row {lab}")
    pp_ad, mni_ma = row("streamline, per participant, exception, CN–AD"), row("MNI distance, exception, MCI–AD")
    sl_md, sl_ax = row("slope streamline, per participant, Limbic, MD CN–MCI"), row("slope MNI distance, Limbic, AxD CN–MCI")
    sl_rd, sl_fa = row("slope streamline, per participant, Limbic, RD CN–AD"), row("slope streamline, fixed from controls, Limbic, FA CN–AD")
    k = lambda m, rx: re.search(rx, m.group(2)).group(1)
    up = lambda m: re.search(r"\[−0\.\d+, (−0\.\d+)\]", m.group(1)).group(1)
    pv = lambda m: re.search(r"p (0\.\d+)", m.group(1)).group(1)
    qv = lambda m: re.search(r"q (0\.\d+)", m.group(1)).group(1)
    src = CHK34
    c = lambda x, how: const(x, x, src, "independent re-analysis of A3/A4: " + how)
    out = dict(n1_d=c(n1.group(1), "N1 MNI MCI–AD on 32 cells"), n1_lo=c(n1.group(2), "N1 lower"), n1_hi=c(n1.group(3), "N1 upper"),
               pp_ad_up=c(up(pp_ad), "upper limit, PP exception CN–AD"), pp_ad_k=c(k(pp_ad, r"category (\d+) of 10"), "streams, PP exception CN–AD"),
               mni_ma_up=c(up(mni_ma), "upper limit, MNI exception MCI–AD"), mni_ma_k=c(k(mni_ma, r"category (\d+) of 10"), "streams, MNI exception MCI–AD"),
               md_p=c(pv(sl_md), "p, PP limbic MD CN–MCI"), md_k=c(str(10 - int(k(sl_md, r"p call (\d+) of 10"))), "streams with p < 0.05, PP limbic MD CN–MCI"),
               ax_p=c(pv(sl_ax), "p, MNI limbic AxD CN–MCI"), ax_k=c(k(sl_ax, r"p call (\d+) of 10"), "streams, MNI limbic AxD CN–MCI"),
               rd_p=c(pv(sl_rd), "p, PP limbic RD CN–AD"), rd_k=c(k(sl_rd, r"p call (\d+) of 10"), "streams, PP limbic RD CN–AD"),
               fa_q=c(qv(sl_fa), "q, CTRL limbic FA CN–AD"), fa_k=c(str(10 - int(k(sl_fa, r"q call (\d+) of 10"))), "streams with q < 0.05, CTRL limbic FA CN–AD"))
    a4 = found(r"the signed versions of C5 exception CN–MCI \(bound (0\.\d+)\) and C7 all-edge CN–AD \((0\.\d+)\) change their ±0\.05 verdict "
               r"in (\d+) of 10 streams", CHK34, group=None, what="N4 A4 signed rows")
    found(r"A4's ±0\.05 verdicts on \|δ\| and Table 3's rows are stable in all streams", CHK34, group=0, what="N4 A4 |δ| rows")
    out.update(a4_c5=c(a4.group(1), "signed bound C5 exception CN–MCI"), a4_c7=c(a4.group(2), "signed bound C7 all CN–AD"),
               a4_k=c(a4.group(3), "streams changing the signed verdict"))
    t = rd(A3R / "a4_tost_ctrl/a4_short_long.csv")
    n5 = R(A3R / "a4_tost_ctrl/a4_short_long.csv", keys=["condition", "edges", "source", "contrast"], condition="C2", edges="exception",
           source="Phase 1 draw", canonical="True", contrast="CN-MCI")
    assert str(n5.row["tost_005"]) == "True" and str(n5.row["signed_tost_005"]) == "False"
    out.update(n5_b=n5.x("bound", 3, sign=False, near=True), n5_sb=n5.x("signed_bound", 3, sign=False, near=True))
    cells = {(r_.ruler, r_.edges): int(r_.n_cells) for r_ in rd(A3F["short_long"]).itertuples()}
    assert cells[("PP", "exception")] == cells[("CTRL", "exception")] == 32 and cells[("MNI", "exception")] == 36
    out.update(c32=getn(A3F["short_long"], "n_cells", edges="exception", ruler="PP", contrast="CN-MCI"),
               c36=getn(A3F["short_long"], "n_cells", edges="exception", ruler="MNI", contrast="CN-MCI"))
    return out


def s46():
    rc = js(A3RC)
    meta = js(A3META)
    assert meta["reproduced_95"]["short_long"].split(" of ")[0] == meta["reproduced_95"]["short_long"].split(" of ")[1]
    assert meta["reproduced_95"]["slopes"].split(" of ")[0] == meta["reproduced_95"]["slopes"].split(" of ")[1]
    assert all(meta["qc_flags_equal_labels_at_scan_run"].values())
    npr = meta["n_primary_phase2"]
    assert npr["MNI"] == npr["PP"] == npr["CTRL"]
    nprim = reg(f"CN {npr['MNI']['CN']}, MCI {npr['MNI']['MCI']}, AD {npr['MNI']['AD']}", npr["MNI"], A3META, "n_primary_phase2")
    B3 = spec("A3", "bootstrap_B", lambda v: f"{v:,}")
    nref = reg(str(rc["n_reference_controls"]), rc["n_reference_controls"], A3RC, "n_reference_controls")
    share = reg(f"{100 * rc['share_of_present_participant_edges_without_length_primary']:.1f}%",
                rc["share_of_present_participant_edges_without_length_primary"], A3RC, "share_of_present_participant_edges_without_length_primary")
    cat = a3_rr12()
    rr1 = {k: all(cat[(k, "all", c)] == "neither" for c in CT) for k in ("PP", "CTRL")}
    assert all(cat[("MNI", "all", c)] == "neither" for c in CT) and all(rr1.values())
    ex_same = {k: [c for c in CT if cat[(k, "exception", c)] == cat[("MNI", "exception", c)]] for k in ("PP", "CTRL")}
    ex_diff = {k: [c for c in CT if c not in ex_same[k]] for k in ("PP", "CTRL")}
    rr4 = a3_rr4()
    rr5 = a3_rr5()
    cn = a3_check_notes()
    pcs = a3_primary_core_sizes()
    pooled_df, pooled = a3_pooled()
    pn = a3_pooled_notes()
    sig = [(k, c) for (k, c), v in pooled.items() if v[1] < 0.05]
    assert sig and all(k != "MNI" for k, c in sig), sig
    kmni = min(((k, c) for (k, c) in pooled if k == "MNI"), key=lambda x: pooled[x][1])
    npool = ", ".join(f"{g} " + R(A3F["reclass_participant_summary"], keys=["sample", "group"], sample="pooled", group=g).n("n") for g in GR)
    assert all(R(A3F["core"], ruler=k, contrast=c).v("adj_density_weight_p") >= 0.05 for k in RULERS for c in CT)

    def setdiff(k, region, which):
        a, b = a3_sets("MNI", region, which), a3_sets(k, region, which)
        return sorted(b - a), sorted(a - b)
    rr3 = []
    for k in ("PP", "CTRL"):
        for region in ("Whole brain", "Limbic"):
            parts = []
            for which, lab in (("p", "permutation p < 0.05"), ("q", "q < 0.05 over the 12 tests")):
                g, l_ = setdiff(k, region, which)
                if g or l_:
                    parts.append(f"{lab}: " + "; ".join(x for x in [("gained " + lst(g)) if g else "", ("lost " + lst(l_)) if l_ else ""] if x))
            rr3.append(f"{RULER[k]}, {region.lower()}: " + (", ".join(parts) if parts else "unchanged"))
    legend = (
        "Post hoc analysis. The length analyses repeated with edge length measured along the streamlines, beside the paper's MNI "
        "distance between region centres: 'per participant' = each participant's own mean streamline length of the edge; 'fixed "
        "from controls' = per edge, the median over the " + nref + " controls of the primary sample of their mean streamline "
        "length, the same for everyone, so that an edge's class does not depend on a participant's own tracking. Each ruler has "
        "its own class boundaries (short ≤ control first quartile, long > control third quartile) and its own length bins (control "
        "deciles), by the paper's rules; the fixed ruler gives no length to edges present in fewer than half of the controls "
        "(left out of every length-based quantity; " + share + " of the present participant-edges of the primary sample). Same "
        "connectomes, quality control, primary sample (" + nprim + ", adjusted for age, sex and education), bootstrap "
        "resamples (" + B3 + ") and random seeds as the paper; every 95% interval was reproduced from the saved resamples. (b) The "
        "short-minus-long difference in mean |δ| over the network-by-measure cells (Table 3's statistic for all edges; positive = "
        "larger effects on short edges), with the 90% interval, equivalence bound and test at ±0.05 of Supplementary Table S47. "
        "Pre-specified reading: the all-edge result does not depend on the ruler (all three contrasts 'neither' under both "
        "streamline rulers, as under MNI distance). Exception edges: CN–AD 'long larger' under all three rulers; "
        + a3_exdiff_text(cat, ex_diff) + ". Under both streamline rulers the exception statistic has " + cn["c32"] + " cells, not "
        + cn["c36"] + ": the limbic network drops out because almost no participant has a short-range limbic exception edge under "
        "them; on the same " + cn["c32"] + " cells the MNI distance also gives MCI–AD 'neither' (" + cn["n1_d"] + " [" + cn["n1_lo"]
        + ", " + cn["n1_hi"] + "], independent re-analysis), so this change reflects the loss of the limbic cells. For the fixed "
        "ruler's exception CN–MCI row, equivalence at ±0.05 holds on |δ| (bound " + cn["n5_b"] + ") but not on the sign-aligned "
        "statistic (bound " + cn["n5_sb"] + "). "
        "(c) Rank-based slope per doubling of length (I_δ, positive = larger effects on longer edges), permutation p and q over "
        "the 12 tests of a region. Pre-specified reading (cells with p < 0.05 and with q < 0.05, with sign, against MNI distance): "
        + "; ".join(rr3) + ". (d) Exception core (edges exceptional in more than half of the pooled sample) under each ruler and "
        "its coverage in the primary sample (δ positive = lower coverage in the later group; q over the three contrasts); the "
        "held-out-controls version (500 splits) and the version adjusted for edge density and total weight are reported, not "
        "read; the adjusted version is computed, as for Supplementary Table S32, on the core defined in the primary sample ("
        + lst([pcs[k] for k in RULERS]) + " edges under the three rulers). "
        "Pre-specified reading: coverage changed under both streamline rulers (q < 0.05 at "
        + lst(sorted({CTN[c] for k in ("PP", "CTRL") for c in rr4[k]}, key=lambda s: CT.index(s.replace("–", "-"))))
        + "; none under MNI distance); after adjustment for edge density and total weight no contrast reaches p < 0.05 under "
        "any ruler. Jaccard and Dice are reported without a threshold. Calls near the line, in ten other random streams of the "
        "independent re-analysis: the exception-edge 'long larger' calls with an upper limit of " + cn["pp_ad_up"] + " (per "
        "participant, CN–AD) and " + cn["mni_ma_up"] + " (MNI distance, MCI–AD) held in " + (("both " + cn["pp_ad_k"]) if
        cn["pp_ad_k"] == cn["mni_ma_k"] else (cn["pp_ad_k"] + " and " + cn["mni_ma_k"])) + " of 10; the per-participant limbic MD CN–MCI slope (p " + cn["md_p"] + ") fell below 0.05 in "
        + cn["md_k"] + " of 10, so its loss is a tie at the line; the MNI-distance limbic AxD CN–MCI slope (p " + cn["ax_p"]
        + ") and the per-participant limbic RD CN–AD slope (p " + cn["rd_p"] + ") kept their call in " + cn["ax_k"] + " and "
        + cn["rd_k"] + " of 10, and the fixed ruler's limbic FA CN–AD slope (q " + cn["fa_q"] + ") reached q < 0.05 in "
        + cn["fa_k"] + " of 10; all other calls held in all ten. (d3) Pooled sample (all ADNI phases; " + npool + "): "
        "coverage of each ruler's pooled-sample core, unadjusted and adjusted for edge density and total weight only (as the pooled "
        "rows of Supplementary Table S32). Under the streamline rulers coverage stays lower in AD after this adjustment ("
        + lst([f"{RULER[k].split(', ')[1]} {CTN[c]} p {pooled[(k, c)][2].q('p')}" for k, c in sig]) + "; MNI distance p ≥ "
        + pooled[kmni][2].q("p") + "). It disappeared without the " + pn["n2"] + " ADNI-2 participants (" + pn["n2ad"]
        + " of them with AD; in an independent re-analysis without them every adjusted p is at least " + pn["pmin_sl"] + " under "
        "the streamline rulers and " + pn["pmin"] + " under every ruler), whose AD "
        "group differs in protocol, so it cannot be read as a disease effect beyond connectivity; in the primary sample no adjusted "
        "contrast reaches p < 0.05 under any ruler. (e) Reclassification of each "
        "participant's present edges between rulers, primary sample, mean (SD) over participants (rows marked '≥ 5 streamlines' "
        "count only the edges with at least 5 streamlines in that participant); δ(first, second) = P(first > "
        "second) − P(first < second) of the per-participant share, adjusted as above, with q over the three contrasts (positive = "
        "higher share in the first-named group; for a Jaccard, class sets closer to the MNI classes in the first-named group). "
        "Pre-specified reading (rows marked 'read'): class membership differs between groups for " + a3_rr5_text(rr5) + ". No "
        "statement is made on which ruler is right.")
    return dict(title="Supplementary Table S46. The length analyses with edge length measured along the streamlines.", legend=legend,
                parts=[("(a) Rulers", a3_rulers(), 6.5), ("(b) Short minus long, mean |δ|", a3_short_long(), 5.8),
                       ("(c) Slopes per doubling of length, I_δ [95% interval]", a3_slopes(), 5.6),
                       ("(d1) Overlap of the exception cores", a3_overlap(), 6.5), ("(d2) Coverage of each ruler's core", a3_coverage(), 5.8),
                       ("(d3) Pooled sample: coverage of each ruler's core, adjusted for edge density and total weight only", pooled_df, 6.2),
                       ("(e) Reclassification of edges between rulers", a3_reclass(), 5.6)])


# ============================================================================================ A4: equivalence (S47)
A4F = {k: A4R / f"a4_{k}.csv" for k in ("short_long", "all_three", "schemes", "slopes")}
A4SUM = A4R / "a4_summary.json"
CONDS = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C2site"]


def a4_rows(edges):
    d = rd(A4F["short_long"])
    rows = []
    for c in CONDS:
        for ct in CT:
            sel = d[(d.condition == c) & (d.edges == edges) & (d.canonical.astype(str) == "True") & (d.contrast == ct)]
            assert len(sel) == 1, (c, edges, ct, len(sel))
            r = R(A4F["short_long"], keys=["condition", "edges", "source", "contrast"], condition=c, edges=edges, source=sel.iloc[0].source,
                  canonical="True", contrast=ct)
            rows.append({"Condition": COND4[c], "Contrast": CTN[ct], "n": f"{r.n('n_first')}/{r.n('n_second')}",
                         "Resamples": "length analysis" if "Phase 2" in str(r.row["source"]) else "group comparison",
                         "Difference [95% interval]": r.ci("estimate", "lo95", "hi95"), "90% interval": r.iv("lo90", "hi90", near=True),
                         "Bound": r.x("bound", 3, sign=False, near=True),
                         "Within ±0.05": "yes" if str(r.row["tost_005"]) == "True" else "not shown"})
    return pd.DataFrame(rows)


def a4_all_three():
    p = A4F["all_three"]
    d = rd(p)
    rows = []
    for e in ("all", "exception"):
        for c in CONDS:
            sel = d[(d.condition == c) & (d.edges == e) & (d.canonical.astype(str) == "True")]
            assert len(sel) == 1, (c, e, len(sel))
            r = R(p, keys=["condition", "edges", "source"], condition=c, edges=e, canonical="True", source=sel.iloc[0].source)
            rows.append({"Edges": "all edges" if e == "all" else "exception edges", "Condition": COND4[c],
                         "All three within ±0.05": "yes" if str(r.row["all_three_tost_005"]) == "True" else "no",
                         "Joint bound (largest, contrast)": f"{r.x('joint_bound', 3, sign=False, near=True)} ({CTN[r.row['contrast_with_largest_bound']]})",
                         "Sign-aligned: all three": "yes" if str(r.row["signed_all_three_tost_005"]) == "True" else "no",
                         "Sign-aligned joint bound": r.x("signed_joint_bound", 3, sign=False, near=True)})
    return pd.DataFrame(rows)


def a4_schemes():
    p = A4F["schemes"]
    rows = []
    for sc in ("Terciles", "Quintiles", "Fixed 70 / 140 mm"):
        for ct in CT:
            r = R(p, keys=["condition", "scheme", "contrast"], condition="C2", scheme=sc, contrast=ct)
            rows.append({"Boundaries": sc, "Contrast": CTN[ct], "Difference [95% interval]": r.ci("estimate", "lo95", "hi95"),
                         "90% interval": r.iv("lo90", "hi90", near=True), "Bound": r.x("bound", 3, sign=False, near=True),
                         "Within ±0.05": "yes" if str(r.row["tost_005"]) == "True" else "not shown"})
    return pd.DataFrame(rows)


def a4_slopes():
    p = A4F["slopes"]
    rows = []
    for reg_ in ("Whole brain", "Limbic"):
        for m in MEAS:
            for ct in CT:
                r = R(p, condition="P2", region=reg_, measure=m, contrast=ct)
                r0, rs = R(p, condition="P0", region=reg_, measure=m, contrast=ct), R(p, condition="P2site", region=reg_, measure=m, contrast=ct)
                rows.append({"Region": reg_, "Measure": m, "Contrast": CTN[ct],
                             "I_δ [95% interval]": r.ci("I_delta_estimate", "I_delta_lo95", "I_delta_hi95"),
                             "Permutation p": r.q("I_delta_p_perm"), "90% interval": r.iv("I_delta_lo90", "I_delta_hi90", near=True),
                             "Bound": r.x("I_delta_bound", 3, sign=False, near=True),
                             "Mean-based I [95% interval]; bound": f"{r.ci('I_estimate', 'I_lo95', 'I_hi95')}; {r.x('I_bound', 3, sign=False, near=True)}",
                             "Bound, pooled sample / within site": f"{r0.x('I_delta_bound', 3, sign=False, near=True)} / "
                                                                   f"{rs.x('I_delta_bound', 3, sign=False, near=True)}"})
    return pd.DataFrame(rows)


def a4_readings():
    """R1-R6 outcomes from the tables (counts and lists), each registered"""
    at = rd(A4F["all_three"])
    can = at[at.canonical.astype(str) == "True"]
    acr = can[can.condition != "C2site"]
    out = {}
    for e in ("all", "exception"):
        s = acr[acr.edges == e]
        ok = s[s.all_three_tost_005.astype(str) == "True"]
        out[e] = dict(n_ok=const(str(len(ok)), len(ok), A4F["all_three"], f"canonical across-site conditions, {e} edges, all three within ±0.05"),
                      n=const(str(len(s)), len(s), A4F["all_three"], f"canonical across-site conditions, {e} edges"),
                      not_ok=[COND4[c] for c in s[s.all_three_tost_005.astype(str) != "True"].condition])
    sl = rd(A4F["short_long"])
    rows = sl[(sl.canonical.astype(str) == "True") & (sl.condition != "C2site")]
    diff = rows[rows.tost_005.astype(str) != rows.signed_tost_005.astype(str)]
    out["signed_diff"] = [f"{COND4[r.condition]}, {r.edges} edges, {CTN[r.contrast]}" for r in diff.itertuples()]
    out["n_rows"] = const(str(len(rows)), len(rows), A4F["short_long"], "canonical across-site rows")
    out["n_signed_diff"] = const(str(len(diff)), len(diff), A4F["short_long"], "canonical across-site rows where |δ| and signed versions differ on R1")
    t3 = R(A4F["all_three"], keys=["condition", "edges", "source"], condition="C2", edges="all", canonical="True", source="Phase 2 draw")
    out["t3_bound"] = t3.x("joint_bound", 3, sign=False, near=True)
    out["t3_ct"] = CTN[t3.row["contrast_with_largest_bound"]]
    out["t3_ok"] = str(t3.row["all_three_tost_005"]) == "True"
    for e in ("all", "exception"):
        r = R(A4F["all_three"], keys=["condition", "edges", "source"], condition="C2site", edges=e, canonical="True",
              source=can[(can.condition == "C2site") & (can.edges == e)].iloc[0].source)
        out[f"site_{e}"] = (str(r.row["all_three_tost_005"]) == "True", r.x("joint_bound", 3, sign=False, near=True))
    return out


def s47():
    rd_ = a4_readings()
    cn = a3_check_notes()
    summ = js(A4SUM)
    repro = reg(summ["intervals_95_reproduced_from_draws"], summ["intervals_95_reproduced_from_draws"], A4SUM, "intervals_95_reproduced_from_draws")
    margin = spec("A4", "tost.margin", lambda v: f"±{v:.2f}")
    legend = (
        "Post hoc analysis: the margin " + margin + " was chosen after the 95% intervals were known; its justification does not "
        "depend on the data: about a third of 0.147, the conventional upper limit of a negligible |δ| (Romano et al. 2006). "
        "Short minus long = difference in mean |δ| between short- and long-range edges over the network-by-measure cells "
        "(positive = larger effects on short edges; Table 3 = C2 all edges; Supplementary Table S29 for the conditions). "
        "90% interval = 5th–95th percentile of the same 2,000 bootstrap resamples as the published 95% interval (recomputed with "
        "the original random seeds; " + repro + " stored 95% intervals reproduced from the saved resamples). Equivalence test (two one-sided "
        "tests at α = 0.05) passes when the 90% interval lies inside (−0.05, +0.05); 'not shown' never means 'not equivalent'. "
        "Bound = the larger absolute limit of the 90% interval: the row passes at any margin above it. 'All three' = an "
        "intersection–union claim over the three "
        "contrasts (each test at α = 0.05, no multiplicity correction); joint bound = the largest of the three bounds. Resamples: "
        "'length analysis' = the bootstrap resamples of the length analysis (Supplementary Table S31), used for the C0 and C2 "
        "all-edge rows (as printed in Table 3 and Supplementary Table S29) and for the within-site all-edge rows; 'group "
        "comparison' = the resamples of the condition "
        "analyses (Supplementary Table S29), used for every other row. "
        "Pre-specified reading: Table 3 (primary sample, all edges) is " + ("equivalent within ±0.05 in all three contrasts"
                                                                          if rd_["t3_ok"] else "not shown equivalent in all three contrasts")
        + " (joint bound " + rd_["t3_bound"] + ", " + rd_["t3_ct"] + "). All edges: all three within ±0.05 in " + rd_["all"]["n_ok"]
        + " of " + rd_["all"]["n"] + " conditions (not shown for " + lst(rd_["all"]["not_ok"]) + "). Exception edges: in "
        + ("none of the " if rd_["exception"]["n_ok"] == "0" else rd_["exception"]["n_ok"] + " of ") + rd_["exception"]["n"] + ". Within site (site fixed effects): all three not shown for "
        "all edges (joint bound " + rd_["site_all"][1] + ") or exception edges (" + rd_["site_exception"][1] + "). Sign-aligned "
        "check (cell = +δ for FA and −δ for MD, RD and AxD, so positive = abnormal in the later group): it differs from the |δ| "
        "version in " + rd_["n_signed_diff"] + " of " + rd_["n_rows"] + " rows (" + lst(rd_["signed_diff"]) + "); the reading "
        "does not change. The bootstraps resample covariate-adjusted values with the adjustment fitted once on the full sample, so "
        "the intervals omit the adjustment's own uncertainty (small at these sample sizes). Which rows differ depends on the random stream: in ten other streams of the independent re-analysis "
        "the sign-aligned verdicts of C5 exception edges CN–MCI (bound " + cn["a4_c5"] + ") and C7 all edges CN–AD ("
        + cn["a4_c7"] + ") changed in " + cn["a4_k"] + " of 10, while the |δ| verdicts and Table 3's rows held in all ten. Mean |δ| is biased upward and not smooth near zero (hence the sign-aligned check); the masking of "
        "opposite-signed cells inside one mean is not addressed by either version. (e) Slopes: rank-based I_δ (change in δ per "
        "doubling of length; positive = larger effects on longer edges) and the mean-based slope I (control SD per doubling); "
        "bounds only, no margin and no pass or fail; pooled sample (unadjusted) and within site as secondary columns.")
    return dict(title="Supplementary Table S47. Equivalence tests of the short-minus-long difference and equivalence bounds of the "
                      "length slopes.", legend=legend,
                parts=[("(a) All edges", a4_rows("all"), 6.0), ("(b) Exception edges", a4_rows("exception"), 6.0),
                       ("(c) All three contrasts", a4_all_three(), 6.2),
                       ("(d) Other class boundaries, primary sample (all edges)", a4_schemes(), 6.2),
                       ("(e) Slopes per doubling of length, primary sample", a4_slopes(), 5.6)])


# ============================================================================================ A5: prediction (S48)
A5F = {k: A5R / f"{k}.csv" for k in ("models", "comparisons")}
A5NOTES, A5CC = A5R / "notes.json", A5R / "combat_check.json"


def mrow(t, g, learner, pipe, model):
    return R(A5F["models"], keys=["target", "group", "learner", "pipeline", "model"], sample="primary", target=t, group=g,
             learner=learner, pipeline=pipe, model=model)


def crow(t, g, model, versus):
    return R(A5F["comparisons"], keys=["target", "group", "model", "versus"], sample="primary", target=t, group=g, model=model, versus=versus)


def p4row(t, g, model, versus):
    return R(P4CMP, keys=["target", "group", "model", "versus"], sample="primary", target=t, group=g, model=model, versus=versus)


def a5_n(t, g="all"):
    n = js(A5NOTES)["n"][f"{t}|{g}"]
    tot = sum(n.values())
    s = f"{tot} ({n['CN']} / {n['MCI']} / {n['AD']})" if g == "all" else f"{n[g]}"
    return reg(s, n, A5NOTES, f"n.{t}|{g}", None, "participants with the score")


def gain(r):
    return r.ci("diff", "diff_lo", "diff_hi")


def a5_main():
    rows = []
    for t in SCORE:
        base = mrow(t, "all", "ridge", "none", "C+Dx")
        c4, cc = crow(t, "all", "ridge|raw|C+Dx+F1-4", "ridge|none|C+Dx"), crow(t, "all", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx")
        rows.append({"Score": SCORE[t], "n (CN / MCI / AD)": a5_n(t), "C+Dx": base.x("mean", 3, sign=False),
                     "C+Dx+connectome, Table 7 pipeline / ComBat": f"{mrow(t, 'all', 'ridge', 'raw', 'C+Dx+F1-4').x('mean', 3, sign=False)} / "
                                                          f"{mrow(t, 'all', 'ridge', 'combat', 'C+Dx+F1-4').x('mean', 3, sign=False)}",
                     "Gain over diagnosis, Table 7 pipeline": gain(c4), "Gain over diagnosis, ComBat": gain(cc),
                     "Permutation p, Table 7's test / corrected": f"{p4row(t, 'all', 'C+Dx+F1-4', 'C+Dx').perm('perm_p', 500)} / {cc.perm('perm_p', 500)}"})
    return pd.DataFrame(rows)


def a5_cov():
    rows = []
    for t in SCORE:
        c4, cc = crow(t, "all", "ridge|raw|C+F1-4", "ridge|none|C"), crow(t, "all", "ridge|combat|C+F1-4", "ridge|none|C")
        rows.append({"Score": SCORE[t], "Gain over covariates, Table 7 pipeline": gain(c4), "Gain over covariates, ComBat": gain(cc),
                     "Permutation p, Table 7's test / corrected": f"{p4row(t, 'all', 'C+F1-4', 'C').perm('perm_p', 500)} / {cc.perm('perm_p', 500)}"})
    return pd.DataFrame(rows)


def a5_within():
    rows = []
    for t in SCORE:
        for g in GR:
            try:
                cc = crow(t, g, "ridge|combat|C+F1-4", "ridge|none|C")
            except SystemExit:
                continue
            c4 = crow(t, g, "ridge|raw|C+F1-4", "ridge|none|C")
            rows.append({"Score": SCORE[t], "Group": g, "n": a5_n(t, g), "Table 7 pipeline": gain(c4), "ComBat": gain(cc),
                         "Permutation p, Table 7's test / corrected": f"{p4row(t, g, 'C+F1-4', 'C').perm('perm_p', 500)} / {cc.perm('perm_p', 500)}"})
    return pd.DataFrame(rows)


def a5_vendor():
    rows = []
    for t in SCORE:
        cv, cf = crow(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx"), crow(t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V")
        rows.append({"Score": SCORE[t], "C+Dx": mrow(t, "all", "ridge", "none", "C+Dx").x("mean", 3, sign=False),
                     "C+Dx+V": mrow(t, "all", "ridge", "none", "C+Dx+V").x("mean", 3, sign=False), "Gain of V over C+Dx": gain(cv),
                     "C+Dx+V+connectome": mrow(t, "all", "ridge", "raw", "C+Dx+V+F1-4").x("mean", 3, sign=False),
                     "Gain over C+Dx+V": gain(cf), "Permutation p (corrected)": cf.perm("perm_p", 500)})
    return pd.DataFrame(rows)


def a5_best(t):
    rb, eb = mrow(t, "all", "ridge", "none", "C+Dx"), mrow(t, "all", "et", "none", "C+Dx")
    return ("ridge|none|C+Dx", "ridge C+Dx") if rb.v("mean") >= eb.v("mean") else ("et|none|C+Dx", "Extra Trees C+Dx")


def a5_et():
    rows = []
    for t in SCORE:
        key, lab = a5_best(t)
        et = mrow(t, "all", "et", "combat", "C+Dx+F1-4")
        rows.append({"Score": SCORE[t], "Ridge C+Dx": mrow(t, "all", "ridge", "none", "C+Dx").x("mean", 3, sign=False),
                     "Extra Trees C+Dx": mrow(t, "all", "et", "none", "C+Dx").x("mean", 3, sign=False),
                     "Extra Trees C+Dx+connectome [repeats 2.5–97.5%]": f"{et.x('mean', 3, sign=False)} [{et.x('lo', 3, sign=False)}, {et.x('hi', 3, sign=False)}]",
                     "Best baseline": lab, "Gain over the best baseline": gain(crow(t, "all", "et|combat|C+Dx+F1-4", key)),
                     "Gain over Extra Trees C+Dx": gain(crow(t, "all", "et|combat|C+Dx+F1-4", "et|none|C+Dx"))})
    return pd.DataFrame(rows)


def a5_seed_share(score, group, comp):
    """N1 of the independent re-analysis: the share of 200 other bootstrap seeds giving the run's verdict"""
    m = found(r"\| R3(?: \(Phase 4\))? \| " + re.escape(score) + r" \| " + group + r" \| ridge C\+F1-4 \(" + comp
              + r"\) vs ridge C \| [^|]+\| ([a-z ]+) \| (\d+)% \|", CHK51, group=None, what=f"seed share {score} {group} {comp}")
    return m.group(1).strip(), const(f"{m.group(2)}%", int(m.group(2)), CHK51, f"independent re-analysis, N1: seeds giving the run's verdict, {score} {group} {comp}")


def a5_r4_check():
    m = found(r"FAQ 0\.020 \((\d+) of 2,000; exact 95% interval (0\.\d+)–(0\.\d+)\), others (0\.\d+)–(0\.\d+)", CHK51, group=None,
              what="R4 at 2,000 permutations")
    return dict(faq=const("0.020", 0.020, CHK51, "independent re-analysis: FAQ corrected p at 2,000 permutations"),
                lo=const(m.group(2), float(m.group(2)), CHK51, "exact 95% interval, lower"),
                hi=const(m.group(3), float(m.group(3)), CHK51, "exact 95% interval, upper"),
                omax=const(m.group(5), float(m.group(5)), CHK51, "other continuous scores, largest p at 2,000"))


def a5_r3():
    """verdict changes Phase 4 -> ComBat within groups (intervals), from the comparisons"""
    out = []
    for t in SCORE:
        for g in GR:
            try:
                cc = crow(t, g, "ridge|combat|C+F1-4", "ridge|none|C")
            except SystemExit:
                continue
            c4 = crow(t, g, "ridge|raw|C+F1-4", "ridge|none|C")
            v = lambda r: "above zero" if r.v("diff_lo") > 0 else "below zero" if r.v("diff_hi") < 0 else "includes zero"
            out.append(dict(t=t, g=g, p4=v(c4), cb=v(cc), c4=c4, cc=cc))
    return out


FIRM = [("phc_exf", "MCI"), ("cdr_impaired", "MCI")]           # changes that hold under other bootstrap seeds (re-analysis N1)
TOUCH = [("cdrsb", "AD"), ("phc_mem", "CN"), ("adas13", "MCI")]  # an interval end touches zero: the verdict depends on the seed


def a5_r3_changes():
    r3 = a5_r3()
    chg = {(x["t"], x["g"]): x for x in r3 if x["p4"] != x["cb"]}
    excl = {(x["t"], x["g"]): x for x in r3 if x["cb"] != "includes zero"}
    assert set(chg) == {FIRM[0], FIRM[1], TOUCH[0], TOUCH[1]}, sorted(chg)      # the four changes of the run
    assert TOUCH[2] in excl and TOUCH[2] not in chg                                # ADAS-Cog 13 in MCI: 'below zero' near zero
    return r3, chg, excl


def s48():
    cc = js(A5CC)
    r4 = a5_r4_check()
    r3, chg, excl = a5_r3_changes()
    sh = {"ex4": a5_seed_share("Executive composite", "MCI", "raw"), "exc": a5_seed_share("Executive composite", "MCI", "ComBat"),
          "cdr4": a5_seed_share("CDR >= 0.5 (AUC)", "MCI", "raw"), "cdrc": a5_seed_share("CDR >= 0.5 (AUC)", "MCI", "ComBat"),
          "sb4": a5_seed_share("CDR sum of boxes", "AD", "raw"), "memc": a5_seed_share("Memory composite", "CN", "ComBat"),
          "adc": a5_seed_share("ADAS-Cog 13", "MCI", "ComBat")}
    faq_p = crow("faq", "all", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx").perm("perm_p", 500)
    sc = lambda t: (SCORE[t].replace("Memory composite", "the memory composite").replace("Executive composite", "the executive composite")
                    .replace(" (AUC)", ""))
    ident = reg(f"{cc['b_identity_max_abs_residual_over_sd']:.0e}".replace("-", MINUS), cc["b_identity_max_abs_residual_over_sd"], A5CC,
                "b_identity_max_abs_residual_over_sd")
    assert cc["pass_a"] and cc["pass_b"]
    vchg = [t for t in SCORE if (lambda r: r.v("diff_lo") > 0 or r.v("diff_hi") < 0)(crow(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx"))]
    unh = int(rd(A5F["models"]).max_unharmonised_features.max())
    assert unh == 0
    legend = (
        "Post hoc analysis of Table 7 (primary sample, the participants with each score; 5-fold cross-validation repeated 20 times "
        "with the folds of Table 7). Gain = mean over the repeats of the paired difference in out-of-sample R² (AUC for CDR ≥ 0.5); "
        "95% intervals from 2,000 participant resamples of the repeat-averaged out-of-fold predictions, the same resamples as the "
        "Table 7 interval of the same comparison; intervals are not adjusted for the four primary scores (CDR sum of boxes, "
        "ADAS-Cog 13, memory and executive composites). C = age, sex, education; Dx = MCI and AD indicators; V = GE and Philips "
        "indicators; connectome = the 108 features of the four families. 'Table 7 pipeline' = the models of Table 7, with "
        "unharmonised features (the same numbers); "
        "'ComBat' = vendor ComBat fitted inside every training fold (diagnosis, sex, age and education protected in every model) "
        "and applied to the held-out fold; on one fold the held-out transform matched the library's own fit to " + ident + " of a "
        "feature's SD, and no feature was left unharmonised in any training fold. Permutation p: Table 7's test (no vendor term) "
        "and the corrected Freedman–Lane test (vendor in the reduced model; shuffles within vendor × diagnosis, or within vendor "
        "inside a group; the whole impute → ComBat → scale → ridge pipeline repeated in every permutation; 500 permutations, "
        "smallest possible p 0.002); p < 0.05 is read only as 'the connectome carried information beyond the smaller model', not "
        "as better prediction. Pre-specified readings. (a) Every interval of the four primary scores includes zero, so Table 7's "
        "conclusion holds under within-fold harmonisation. Not every continuous score has a corrected p ≤ 0.010 (FAQ " + faq_p
        + " with 500 permutations; with 2,000 permutations in an independent re-analysis with separately written code, "
        + r4["faq"] + ", exact 95% interval " + r4["lo"] + "–" + r4["hi"] + ", and the other continuous scores ≤ " + r4["omax"]
        + "). (b) All four primary lower limits lie above zero: the gain over covariates alone holds. (c) Within groups, "
        "intervals that exclude zero with ComBat: " + lst([f"{sc(t)} in {g} ({x['cb']})" for (t, g), x in excl.items()])
        + "; verdicts that differ from the Table 7 pipeline: " + lst([f"{sc(t)} in {g} ({x['p4']} → {x['cb']})" for (t, g), x in chg.items()])
        + ". When the re-analysis recomputed each interval under 200 other bootstrap seeds, two changes held: "
        + sc("phc_exf") + " in MCI (Table 7 pipeline '" + sh["ex4"][0] + "' in " + sh["ex4"][1] + " of seeds, ComBat '" + sh["exc"][0] + "' in "
        + sh["exc"][1] + ") and " + sc("cdr_impaired") + " in MCI (" + sh["cdr4"][1] + " and " + sh["cdrc"][1]
        + "). For " + lst([f"{sc(t)} in {g}" for t, g in TOUCH]) + " an interval end touches zero, so the verdict depends on the "
        "seed (the run's verdict held in " + sh["sb4"][1] + " of seeds for the Table 7 pipeline interval of CDR sum of boxes in AD, "
        + sh["memc"][1] + " for the ComBat interval of the memory composite in CN and " + sh["adc"][1] + " for the ComBat interval "
        "of ADAS-Cog 13 in MCI); the gains themselves barely move between the pipelines. (d) Vendor indicators as a baseline: no "
        "primary interval of the connectome over C+Dx+V lies above zero; the vendor indicators changed prediction (interval excluding "
        "zero) only for " + lst([f"{sc(t)} ({crow(t, 'all', 'ridge|none|C+Dx+V', 'ridge|none|C+Dx').x('diff')} of R²)" for t in vchg])
        + ", from two penalised indicators. (e) Extra Trees on the same folds (500 trees, minimum "
        "leaf 5, a third of the features per split; not tuned; ComBat features); best baseline = the higher mean of ridge C+Dx and "
        "Extra Trees C+Dx; no interval of the gain over the best baseline lies above zero, so a non-linear learner on the same "
        "folds did not improve prediction beyond it. The interval resamples the out-of-fold predictions without refitting, as in "
        "Table 7, so it omits training-set variability and is likely too narrow; the mean gain can lie outside it where per-repeat "
        "predictions are unstable (executive composite in AD, ComBat).")
    return dict(title="Supplementary Table S48. Prediction with within-fold vendor harmonisation, a corrected permutation test, "
                      "a vendor-indicator baseline and Extra Trees.", legend=legend,
                parts=[("(a) Gain over diagnosis, R² (AUC for CDR ≥ 0.5)", a5_main(), 6.0),
                       ("(b) Gain over covariates alone", a5_cov(), 6.2), ("(c) Within diagnostic groups (C+connectome vs C)", a5_within(), 6.2),
                       ("(d) Vendor-indicator baseline (raw features)", a5_vendor(), 6.0),
                       ("(e) Extra Trees on the same folds", a5_et(), 6.0)])


# ============================================================================================ B1: family-wise control (S49)
B1F = {k: B1R / f"b1_{k}.csv" for k in ("families", "networks", "slopes", "slope_families")}


def b1_families():
    p = B1F["families"]
    rows = []
    for ct in CT:
        for m in MEAS:
            r = R(p, measure=m, contrast=ct)
            lose = str(r.row["paper_networks_losing_fwer"])
            rows.append({"Measure": m, "Contrast": CTN[ct], "Paper BH (3 contrasts)": r.n("paper_bh"), "BY (3 contrasts)": r.n("by_paper"),
                         "BH (9 networks)": r.n("bh_9"), "BY (9 networks)": r.n("by_9"), "FWER, step-down max-T": r.n("fwer_primary"),
                         "FWER, single-step": r.n("fwer_maxT_singlestep"), "FWER, step-down min-P": r.n("fwer_minP_stepdown"),
                         "Uncorrected p < 0.05": r.n("uncorrected"),
                         "BH-significant, not FWER": "—" if lose in ("", "nan") else ", ".join(nets(x) for x in lose.split(";"))})
    return pd.DataFrame(rows)


def b1_networks():
    p = B1F["networks"]
    rows = []
    for m in MEAS:
        for n in NET:
            d = {"Measure": m, "Network": nets(n)}
            for ct in CT:
                r = R(p, keys=["network", "measure", "contrast"], network=n, measure=m, contrast=ct)
                d[CTN[ct]] = f"{r.x('delta')}; q {r.q('q_paper_bh')}; FWER {r.perm('p_fwer_maxT_stepdown', 10000)}"
            rows.append(d)
    return pd.DataFrame(rows)


def b1_slopes():
    p = B1F["slopes"]
    rows = []
    for reg_ in ("Whole brain", "Limbic"):
        for m in MEAS:
            for ct in CT:
                r = R(p, region=reg_, measure=m, contrast=ct)
                rows.append({"Region": reg_, "Measure": m, "Contrast": CTN[ct], "I_δ": r.x("I_delta"),
                             "Length-analysis p (S30)": r.q("p_phase2"), "Paper q (BH, 12 tests)": r.q("q_paper_bh_12"), "BY q (12 tests)": r.q("q_by_12"),
                             "Permutation p (complete null)": r.perm("p_perm_fl_unadjusted", 10000),
                             "FWER p, step-down min-P": r.perm("p_fwer_minP_stepdown", 10000)})
    return pd.DataFrame(rows)


def b1_counts():
    p = B1F["families"]
    d = rd(p)
    same = d[d.fwer_primary == d.paper_bh]
    diff = d[d.fwer_primary != d.paper_bh]
    return dict(n_same=const(str(len(same)), len(same), p, "families where the FWER count equals the paper's BH count"),
                n=const(str(len(d)), len(d), p, "families"),
                diff=[(r.measure, r.contrast, R(p, measure=r.measure, contrast=r.contrast).n("fwer_primary"),
                       R(p, measure=r.measure, contrast=r.contrast).n("paper_bh"),
                       [nets(x) for x in str(r.paper_networks_losing_fwer).split(";") if x and x != "nan"]) for r in diff.itertuples()])


def b1_check():
    m = found(r"In ten independent B = 10,000 runs the count was 3 in (\d+) runs, 2 in (\d+) and 1 in (\d+)", CHK51, group=None,
              what="FA MCI-AD count over ten runs")
    v = found(r"Visual \(FWER p (0\.\d+) at B = 100,000", CHK51, what="Visual FWER p at B = 100,000")
    dm = found(r"and DMN \((0\.\d+)\) lie just below 0\.05", CHK51, what="DMN FWER p at B = 100,000")
    lim = found(r"The limbic count of 3 held in (\d+) of 10 independent B = 10,000 runs", CHK51, what="limbic slope count over runs")
    return dict(k3=const(m.group(1), int(m.group(1)), CHK51, "runs of ten giving 3 networks"),
                vis=const(v, float(v), CHK51, "Visual FWER p, B = 100,000"), dmn=const(dm, float(dm), CHK51, "DMN FWER p, B = 100,000"),
                lim=const(lim, int(lim), CHK51, "runs of ten giving the limbic count of 3"))


def s49():
    c = b1_counts()
    k = b1_check()
    sf = B1F["slope_families"]
    wb, li = R(sf, region="Whole brain"), R(sf, region="Limbic")
    lim_sig = rd(B1F["slopes"])
    lim_sig = lim_sig[(lim_sig.region == "Limbic") & (lim_sig.p_fwer_minP_stepdown < 0.05)]
    fa = R(B1F["slopes"], region="Whole brain", measure="FA", contrast="CN-AD")
    legend = (
        "Post hoc analysis. (a), (b) The paper's Benjamini–Hochberg (BH) family for a whole-brain network value is the three pairwise "
        "contrasts of one network and measure, with no correction across the nine networks. Here each measure × contrast is a "
        "family of nine networks: family-wise error rate (FWER) by Westfall–Young step-down max-T on |Brunner–Munzel statistic| "
        "(n is the same in all nine networks), with the dependence between networks kept by permuting, with one permutation "
        "shared by the networks, the residuals of a covariates-only model within the two compared groups (Freedman–Lane; the third "
        "group keeps its values and the primary adjustment is repeated); 10,000 permutations (smallest attainable p 0.0001). Also "
        "shown: single-step max-T, step-down min-P, BH and Benjamini–Yekutieli (BY, valid under any dependence; Benjamini and "
        "Yekutieli 2001) over the nine "
        "networks, BY over the paper's family, and uncorrected p. Primary sample (CN 316, MCI 176, AD 97), adjusted for age, sex "
        "and education; δ, negative = higher in the later group; q = the paper's BH q. Pre-specified reading: a count is unchanged "
        "under family-wise control across networks when the FWER count equals the paper's; this holds in " + c["n_same"] + " of "
        + c["n"] + " families; " + lst([f"{m} {CTN[ct]}: {f} of 9 networks under family-wise control (paper {p_}; "
                                        f"{lst(l_)} loses significance)" for m, ct, f, p_, l_ in c["diff"]], conj="and") + ". "
        "The FA MCI–AD count is near the line: Visual and DMN have FWER p " + k["vis"] + " and " + k["dmn"] + " with 100,000 "
        "permutations in an independent re-analysis, and ten independent runs of 10,000 gave 3 networks in " + k["k3"] + " of "
        "them. (c) Length slopes: network-level slopes do not exist, so the families are the paper's, the 12 tests of a region "
        "(four measures in three contrasts); permutation of the participants' residual rows across all three groups (the "
        "family's complete null) and Westfall–Young step-down min-P. Whole brain: " + wb.n("fwer_minP_stepdown") + " of 12 tests "
        "with FWER p < 0.05 (paper BH " + wb.n("paper_bh_12") + "); the whole-brain FA CN–AD slope (length-analysis p " + fa.q("p_phase2")
        + ", q " + fa.q("q_paper_bh_12") + ") has FWER p " + fa.perm("p_fwer_minP_stepdown", 10000) + ". Limbic: " + li.n("fwer_minP_stepdown")
        + " of 12 (paper BH " + li.n("paper_bh_12") + ", BY " + li.n("by_12") + "; " + lst([f"{r.measure} {CTN[r.contrast]}" for r in lim_sig.itertuples()])
        + "; the count of 3 held in " + k["lim"] + " of ten independent runs). A complete-null permutation over three groups "
        "controls the FWER of the family as a whole; it does not guarantee strong control for single tests, so the limbic slopes "
        "with FWER p < 0.05 are not read as individually significant under family-wise control.")
    return dict(title="Supplementary Table S49. Family-wise error control across networks and across the length-slope tests.", legend=legend,
                parts=[("(a) Networks with p (q) < 0.05 per family of nine networks", b1_families(), 6.0),
                       ("(b) Every network: δ; the paper's q; FWER p (step-down max-T)", b1_networks(), 5.8),
                       ("(c) Length-slope families (12 tests per region)", b1_slopes(), 6.0)])


# ============================================================================================ B2: tract-segment CSF control (S50)
def b2_available() -> bool:
    """B2 is used only when its results AND its independent re-analysis exist (coordinator, 19 Nov)"""
    return PATHS["RES_B2"].is_file() and PATHS["CHK_B2"].is_file()


def b2f(name):
    return PATHS["B2R"] / name


QC_COLS = ["fa_r", "md_r", "rd_r", "ad_r", "mask_dice", "fast_dice", "keep_share_mean", "no_kept_point", "csf_mean",
           "b_edge_share_of_a", "density_154"]                   # the session QC file also holds identifiers: never read them


def b2_qcdf():
    p = b2f("session_qc_b2.csv")
    if ("qc", p) not in _CACHE:
        _track(p)
        _CACHE[("qc", p)] = pd.read_csv(p, usecols=QC_COLS)
    return _CACHE[("qc", p)]


def b2_counts():
    p = b2f("r1_reproduction_counts.csv")
    rows = []
    for m in MEAS:
        d = {"Measure": m}
        for ct in CT:
            r = R(p, measure=m, contrast=ct)
            d[CTN[ct]] = f"{r.n('n_sig_a')} / {r.n('n_sig_paper')}"
        rows.append(d)
    return pd.DataFrame(rows)


def b2_seed_table():
    """the independent re-analysis's Monte Carlo table of the frozen wordings: {(reference, measure, contrast): wordings}"""
    t = txt(PATHS["CHK_B2"])
    out = {}
    for m in re.finditer(r"\| (a|a_nn) \| (FA|MD|RD|AxD) \| (CN-MCI|CN-AD|MCI-AD) \| [^|]+\| [^|]+\| [^|]+\| ([^|]+)\|", t):
        out[(m.group(1), m.group(2), m.group(3))] = m.group(4).strip()
    assert len(out) == 24, len(out)
    return out


def b2_at_line():
    """cells whose wording changes under other bootstrap seeds (more than one wording in the re-analysis's 20 other seeds)"""
    return {k for k, v in b2_seed_table().items() if ";" in v}


def b2_rho_reading(r):
    """the pre-specified R2 wording, rebuilt from the row (rho, interval, counts); a cell at the 0.80 line is said to be at it"""
    if r.row["n_sig_ref"] == 0 or not np.isfinite(r.v("rho")):
        return "no network significant under the reference: δ and counts only"
    key = (str(r.row["reference"]), str(r.row["measure"]), str(r.row["contrast"]))
    lo, hi, keep, nS = r.v("lo"), r.v("hi"), int(r.row["n_S_keep_sig_same_sign"]), int(r.row["n_sig_ref"])
    at = PATHS["CHK_B2"].is_file() and key in b2_at_line()
    if at:
        assert abs(hi - 0.80) < 0.01 or abs(lo - 0.80) < 0.01, key
        assert not (lo >= 0.80 or hi < 0.80), key                       # the frozen rule's own call is 'not settled'
        return f"not settled ({'upper' if abs(hi - 0.80) < abs(lo - 0.80) else 'lower'} bound at the 0.80 threshold)"
    if lo >= 0.80 and keep == nS:
        return "holds under white-matter-restricted sampling"
    if lo >= 0.80:
        return f"holds in size; {nS - keep} of {nS} networks fall below q < 0.05"
    if hi < 0.80:
        return "smaller under white-matter-restricted sampling: part of the effect goes with the excluded points"
    return "not settled"


def b2_rho():
    p = b2f("r2_retained_share.csv")
    rows = []
    for m in MEAS:
        for ct in CT:
            r = R(p, keys=["reference", "measure", "contrast"], reference="a", measure=m, contrast=ct)
            rn = R(p, keys=["reference", "measure", "contrast"], reference="a_nn", measure=m, contrast=ct)
            row = {"Measure": m, "Contrast": CTN[ct], "Networks q < 0.05, usual / restricted": f"{r.n('n_sig_ref')} / {r.n('n_sig_b')}"}
            ok = int(r.row["n_sig_ref"]) > 0 and np.isfinite(r.v("rho"))
            row["Retained share ρ [95% interval]"] = r.ci("rho", "lo", "hi", nd=2, sign=False) if ok else "—"
            row["Reading (pre-specified rule)"] = b2_rho_reading(r)
            row["ρ against usual sampling without interpolation [95% interval]"] = rn.ci("rho", "lo", "hi", nd=2, sign=False) if ok else "—"
            rows.append(row)
    return pd.DataFrame(rows)


def b2_networks():
    p = b2f("effects_b2.csv")
    rows = []
    for m in MEAS:
        for n in NET:
            d = {"Measure": m, "Network": nets(n)}
            for ct in CT:
                ra = R(p, keys=["variant", "feature", "contrast"], variant="a", feature=f"WB|{n}|{m}", contrast=ct)
                rb = R(p, keys=["variant", "feature", "contrast"], variant="b", feature=f"WB|{n}|{m}", contrast=ct)
                d[CTN[ct]] = (f"{ra.x('delta')}{'*' if ra.v('q') < 0.05 else ''} / {rb.x('delta')}{'*' if rb.v('q') < 0.05 else ''}")
            rows.append(d)
    return pd.DataFrame(rows)


def b2_d():
    """R3: networks with q < 0.05 for d = (b) - (a), per measure and contrast, and the sign of δ in those cells"""
    e = rd(b2f("effects_b2.csv"))
    d = e[(e.variant == "d") & (e.kind == "WB")]
    rows, sig = [], d[d.q < 0.05]
    for m in MEAS:
        r_ = {"Measure": m}
        for ct in CT:
            x = d[(d.measure == m) & (d.contrast == ct)]
            r_[CTN[ct]] = const(str(int((x.q < 0.05).sum())), int((x.q < 0.05).sum()), b2f("effects_b2.csv"),
                                f"variant d, {m} {ct}: networks with q < 0.05")
        rows.append(r_)
    return pd.DataFrame(rows), sig, len(d)


def b2_d_cells():
    return b2_d()[0]


def b2_qc():
    p = b2f("session_qc_b2.csv")
    if not p.is_file():
        return None
    q = b2_qcdf()
    rows = []
    for c, lab in [("fa_r", "FA: r with the recipe's map"), ("md_r", "MD: r with the recipe's map"), ("mask_dice", "Brain mask Dice with the recipe's mask"),
                   ("fast_dice", "Dice of FAST white matter > 0.5 with FA > 0.25"), ("keep_share_mean", "Share of streamline points kept (mean)"),
                   ("no_kept_point", "Share of streamlines without a kept point"), ("csf_mean", "Mean CSF fraction along streamlines"),
                   ("b_edge_share_of_a", "Share of edges with a restricted value"), ("density_154", "Edge density, 154 regions, one million streamlines")]:
        v = q[c].astype(float)
        rows.append({"Check (per session)": lab,
                     "Median": reg(f"{v.median():.3f}", float(v.median()), p, c, None, "median over sessions"),
                     "5th percentile": reg(f"{v.quantile(0.05):.3f}", float(v.quantile(0.05)), p, c, None, "5th percentile over sessions"),
                     "Minimum": reg(f"{v.min():.3f}", float(v.min()), p, c, None, "minimum over sessions")})
    return pd.DataFrame(rows)


def b2_sessions():
    S = js(b2f("summary_b2.json"))
    s = S.get("sessions", {})
    an = s.get("analysed_by_group", S.get("n", {}))
    src = b2f("summary_b2.json")
    return dict(n=const(str(sum(an.values())), sum(an.values()), src, "sessions analysed"),
                CN=const(str(an.get("CN", 0)), an.get("CN", 0), src, "analysed CN"),
                MCI=const(str(an.get("MCI", 0)), an.get("MCI", 0), src, "analysed MCI"),
                AD=const(str(an.get("AD", 0)), an.get("AD", 0), src, "analysed AD"),
                listed=const(str(s["n_list"]), s["n_list"], src, "sessions listed") if "n_list" in s else "",
                failed=const(str(s.get("n_failed", 0)), s.get("n_failed", 0), src, "failed after retry"),
                unfinished=const(str(s.get("n_unfinished_at_cutoff", 0)), s.get("n_unfinished_at_cutoff", 0), src, "unfinished at the cutoff"),
                r1=S["R1"])


def b2_facts():
    """the numbers the B2 legend and texts share: readings, ρ ranges, R3, keep share, density, the re-analysis's notes"""
    p = b2f("r2_retained_share.csv"); rr = rd(p)
    a_, n_ = rr[rr.reference == "a"], rr[rr.reference == "a_nn"]
    reads = {}
    for x in a_.itertuples():
        r = R(p, keys=["reference", "measure", "contrast"], reference="a", measure=x.measure, contrast=x.contrast)
        reads.setdefault(b2_rho_reading(r), []).append(f"{x.measure} {CTN[x.contrast]}")
    m_an = a_.merge(n_, on=["measure", "contrast"], suffixes=("_a", "_n"))
    n_higher = int((m_an.rho_n > m_an.rho_a).sum())
    diff = a_[a_.measure != "FA"]
    rmin, rmax = diff.loc[diff.rho.idxmin()], diff.loc[diff.rho.idxmax()]
    f = dict(reads=reads, n_cells=len(a_), n_ns=sum(len(v) for k, v in reads.items() if k.startswith("not settled")),
             n_size=sum(len(v) for k, v in reads.items() if k.startswith("holds in size")), n_higher=const(str(n_higher), n_higher, p, "cells where rho is higher with the reference without interpolation"),
             all_higher=n_higher == len(a_),
             bmin=const(str(int(diff.n_sig_b.min())), int(diff.n_sig_b.min()), p, "fewest diffusivity networks with q < 0.05 under (b)"),
             bmax=const(str(int(diff.n_sig_b.max())), int(diff.n_sig_b.max()), p, "most diffusivity networks with q < 0.05 under (b)"),
             rho_lo=R(p, keys=["reference", "measure", "contrast"], reference="a", measure=rmin.measure, contrast=rmin.contrast).x("rho", 2, sign=False),
             rho_hi=R(p, keys=["reference", "measure", "contrast"], reference="a", measure=rmax.measure, contrast=rmax.contrast).x("rho", 2, sign=False))
    at = sorted(b2_at_line())
    assert at == [("a", "RD", "CN-MCI")], at
    rd_ = R(p, keys=["reference", "measure", "contrast"], reference="a", measure="RD", contrast="CN-MCI")
    f["rd_rho"] = rd_.ci("rho", "lo", "hi", nd=2, sign=False)
    f["rd_share"] = found(r"below 0\.80, and so\s+read \"smaller\", in (\d+)% of seeds", PATHS["CHK_B2"], what="RD CN-MCI share of seeds")
    f["rd_share"] = const(f["rd_share"] + "%", int(f["rd_share"]), PATHS["CHK_B2"], "share of 200 seeds giving 'smaller' (RD CN-MCI)")
    f["fa_share"] = found(r"at or above 0\.80 in\s+(\d+\.\d)% of seeds", PATHS["CHK_B2"], what="FA MCI-AD share of seeds")
    f["fa_share"] = const(f["fa_share"] + "%", float(f["fa_share"]), PATHS["CHK_B2"], "share of 200 seeds giving 'holds' (FA MCI-AD)")
    _, sig, nd = b2_d()
    f["r3_n"] = const(str(len(sig)), len(sig), b2f("effects_b2.csv"), "variant d cells with q < 0.05")
    f["r3_of"] = const(str(nd), nd, b2f("effects_b2.csv"), "variant d cells")
    assert (sig[sig.measure != "FA"].delta > 0).all() and (sig[sig.measure == "FA"].delta < 0).all()
    assert set(sig[sig.measure == "FA"].contrast) == {"CN-MCI"}
    e = rd(b2f("effects_b2.csv")); k = e[e.variant == "keep"]
    f["keep_sig"] = {c: const(str(int((k[k.contrast == c].q < 0.05).sum())), int((k[k.contrast == c].q < 0.05).sum()),
                              b2f("effects_b2.csv"), f"keep share networks with q < 0.05, {c}") for c in CT}
    gm = js(b2f("summary_b2.json"))["group_means_raw"]["keep"]["keep"]
    f["keep_mean"] = {g: reg(f"{gm[g]:.2f}", gm[g], b2f("summary_b2.json"), f"group_means_raw.keep.keep.{g}", None, "mean network keep share") for g in GR}
    dens = b2_qcdf().density_154.astype(float).median()
    f["density"] = reg(f"{dens:.2f}", float(dens), b2f("session_qc_b2.csv"), "density_154", None, "median over sessions")
    found(r"\(b2_analysis\.py: `np\.where\(count > 0, keep_share_mean \+ 1e-12, 0\)`", PATHS["CHK_B2"], group=0, what="keep share rule (D1)")
    found(r"The uncertainty of the covariate adjustment is not propagated", PATHS["CHK_B2"], group=0, what="N6")
    return f


def s50():
    if not b2_available():
        return None
    ss = b2_sessions()
    r1 = ss["r1"]
    src = b2f("summary_b2.json")
    med = const(f"{r1['median_abs_delta_diff']:.3f}", r1["median_abs_delta_diff"], src, "R1.median_abs_delta_diff")
    rr = const(f"{r1['r_delta']:.3f}", r1["r_delta"], src, "R1.r_delta")
    mx = const(str(r1["max_count_diff"]), r1["max_count_diff"], src, "R1.max_count_diff")
    nstream = quote("1,000,000", SPECMD["B2"], what="streamlines per session")
    f = b2_facts()
    holds = f["reads"].get("holds under white-matter-restricted sampling", [])
    assert f["n_ns"] + len(holds) == f["n_cells"]
    assert "smaller under white-matter-restricted sampling: part of the effect goes with the excluded points" not in f["reads"]
    legend = (
        "Post hoc analysis. Each session of the primary sample (" + ss["n"] + "; CN " + ss["CN"] + ", MCI " + ss["MCI"] + ", AD "
        + ss["AD"] + ") was tracked again with the recipe's settings at " + nstream + " streamlines (median edge density "
        + f["density"] + "), and every streamline was summarised twice from the same tractogram: 'usual' sampling over all its "
        "points, as the recipe does (trilinear interpolation), and 'restricted' sampling over its points in voxels whose FAST "
        "white-matter fraction exceeds 0.90 (no interpolation); the usual sampling without "
        "interpolation is a secondary reference matched to the restricted sampling (last column of (b)). Edge and network values as the recipe's. "
        + (f"Sessions listed {ss['listed']}; " if ss["listed"] else "") + "failed after one retry " + ss["failed"] + "; unfinished "
        "at the fixed cutoff " + ss["unfinished"] + ". Group effects as the primary analysis (adjusted for age, sex and education; "
        "Cliff's δ, negative = higher in the later group; q over the three contrasts of a network and measure). (a) Networks with "
        "q < 0.05 out of nine, usual sampling and the paper; pre-specified reproduction rule: every cell significant in the paper "
        "keeps its sign under the usual sampling, and no count differs by more than 2 of 9; largest count difference " + mx
        + ", median |δ(usual) − δ(paper)| " + med + ", Pearson r of δ over the 108 cells " + rr + ": the usual sampling "
        + ("reproduces" if r1["reproduces"] else "does not reproduce") + " the paper's network effects. (b) Retained share "
        "ρ = Σ sign(δ usual)·δ restricted / Σ sign(δ usual)·δ usual over the networks significant under the usual sampling; 95% "
        "interval from 2,000 paired resamples within each group. Pre-specified reading: lower end ≥ 0.80 and every such network "
        "significant under the restricted sampling with the same sign, 'holds under white-matter-restricted sampling'; lower end "
        "≥ 0.80 but k of these networks not at q < 0.05 or with a changed sign, 'holds in size; k of the networks fall below "
        "q < 0.05' (" + ("no cell" if not f["n_size"] else str(f["n_size"]) + " cells") + "); upper end "
        "< 0.80, 'smaller under white-matter-restricted sampling: part of the effect goes with the excluded points'; otherwise "
        "'not settled'. Reading: 'holds' for " + lst(holds) + " (in " + f["fa_share"] + " of 200 other bootstrap seeds in an "
        "independent re-analysis); 'not settled' in the other " + str(f["n_ns"]) + " cells; 'smaller' in none. For RD CN–MCI "
        "(ρ " + f["rd_rho"] + ") the upper bound is at the threshold: " + f["rd_share"] + " of 200 other seeds give 'smaller', so "
        "neither label is firm. Under the restricted sampling the diffusivity differences remain in " + f["bmin"] + " or "
        + f["bmax"] + " of the nine networks in every contrast, with ρ from " + f["rho_lo"] + " to " + f["rho_hi"] + ". Against "
        "the usual sampling without interpolation (last column), ρ is higher in " + (("all " + f["n_higher"] + " cells") if
        f["all_higher"] else (f["n_higher"] + " of the " + str(f["n_cells"]) + " cells")) + ", so part of the shrinkage reflects "
        "the different sampling, not the excluded points. (c) δ under usual / restricted sampling per network (* q < 0.05). "
        "(d) Networks with q < 0.05 for the paired difference, restricted − usual (" + f["r3_n"] + " of " + f["r3_of"] + " cells): "
        "the restriction lowers MD, RD and AxD more in the later-stage group in every such cell, and raises FA more in MCI than in "
        "CN; this is read as a group difference in how much the restriction changes the value, so a partial contribution of partial "
        "volume with cerebrospinal fluid and grey matter to the usual means is not excluded. The share of points kept is lower in MCI and AD "
        "(network keep share, mean " + f["keep_mean"]["CN"] + " in CN, " + f["keep_mean"]["MCI"] + " in MCI, " + f["keep_mean"]["AD"]
        + " in AD; q < 0.05 in " + f["keep_sig"]["CN-MCI"] + " networks at CN–MCI and " + f["keep_sig"]["CN-AD"] + " at CN–AD), "
        "so the restricted sampling averages slightly different tract portions by group; edges whose streamlines keep no point "
        "count with share 0. The bootstrap resamples values adjusted once for the covariates, so the intervals do not carry the "
        "adjustment's own uncertainty and are slightly narrow. (e) Processing checks per session (re-derived tensor maps against "
        "the recipe's; eddy has no fixed seed in the recipe, so they match closely but not exactly).")
    parts = [("(a) Reproduction: networks with q < 0.05 out of nine, usual sampling / paper", b2_counts(), 6.5),
             ("(b) Retained share under restricted sampling", b2_rho(), 6.0),
             ("(c) δ under usual / restricted sampling per network", b2_networks(), 5.8),
             ("(d) Paired difference, restricted − usual: networks with q < 0.05", b2_d_cells(), 6.5)]
    qc = b2_qc()
    if qc is not None:
        parts.append(("(e) Processing checks", qc, 6.5))
    return dict(title="Supplementary Table S50. Tract-segment control for partial volume with cerebrospinal fluid and grey matter.", legend=legend, parts=parts)


TABLES = {44: s44, 45: s45, 46: s46, 47: s47, 48: s48, 49: s49, 50: s50}

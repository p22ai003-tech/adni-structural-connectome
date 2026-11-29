"""Iteration 5 — the edit list for the revised manuscript (_8), from Sir's untouched _4, on the labels-at-scan re-run of Phases 1-5:
superseded text struck in grey, new text in red. Iteration-5 copy of tools/iteration4/it4_ms_text.py (labels at scan = ADNI's
diagnosis at the diffusion scan, decision 'A', 9 Nov; iteration 4 used the ADNI enrolment group). Run through
tools/iteration5/run_it5_chain.sh it5_build_ms.sh <version>. Reads chain.P(7)/numbers.json (tools/phase7/p7_numbers.py, unchanged,
written in the iteration-5 folder) and the labels-at-scan phase tables (chain.P(1..5) = act10m_r2/phase1to5_dxscan/scan/phaseK,
FR = act10m_noflag_r2/phase1to5_dxscan/scan); writes chain.P(7)/ops_it5.json for tools/docx_edit.py and chain.P(7)/ms_post_it5.json
for it5_ms_post.py, only under __main__ (the iteration-5 thesis builder loads the module-level facts with runpy: every module-level
name of it4_ms_text.py is kept with the same type; new names are only added).
Changes from it4_ms_text.py (10 Nov, labels at scan):
  - paths: every phase table from the labels-at-scan folders (through run_it5_chain.sh); the connectomes, the acquisition files and
    the QC flag lists stay (label-free); the published reference (exp/docs/iit_dipanjan/phase1) stays; the Phase 6 figures and
    legends are the iteration-5 ones (*_it5.png, figure_legends_it5.json in chain.P(6));
  - the three-million-streamline chain (R4/chains/act3m) was NOT re-run on labels at scan: nothing is read from it; its module-level
    names keep their types but hold 'not available' values (NOT_RERUN lists them) and every sentence that quoted it now says that
    this check was not re-run on labels at scan;
  - samples: numbers.json counts the 14 primary (15 cohort) participants without a usable diagnosis at the scan in primary_n,
    pooled_n, age_all, female_all, female_chi2_p, score_n_range and score_lag_median; these are recomputed here on the participants
    with a diagnosis at the scan (N_FIX records each override in N); the exception core and its Table 5 frequencies stay label-free
    (the 671 participants not enrolled with subjective memory concern), recomputed from the edge cache and checked against the
    label-free core of numbers.json;
  - Methods: groups = ADNI's diagnosis at the diffusion scan (it5_set.LABEL_DEF), n per group from the data, participants without a
    usable diagnosis left out of every group comparison, SMC held out as before; nothing on the within-site (deciding) analysis,
    Phase 7b or Phase 8;
  - every sentence that held only with enrolment groups is now conditional on the numbers (Phase 4: every gain over covariates +
    diagnosis includes zero -> 'adds little beyond the same-visit diagnosis', partly circular, never 'no association'; the
    Bonferroni sentences then drop out; fragile changes near a cut-off are said to be near it, it5_set.frag_label rule).
  - checks of the new text: before the edit lists are written, every red text (ops, table rows, Table 7, figure legends) passes
    it5_set.check_text (identifiers, gendered pronouns, wording rules) and a refusal of Phase 7b / Phase 8 / within-site wording;
    IT5_MS_DRYRUN=1 (text development only, never under __main__) allows a load before the Phase 6 legends exist.
Iteration-4 history of this builder (kept for the record):
Fix round of 6 Nov (checkers' findings): one small new computation, the Bonferroni-level (98.75%) bootstrap interval of the key
prediction gain for the four primary outcomes, from the chain's saved out-of-fold predictions (10,000 resamples of participants
within diagnosis, seed 7); everything else is read from the chain's tables.
Fix round 4 (6 Nov, final read): FA in CN versus AD under every control (also where it widens), six confound controls for the exception
result (C0 is the pooled sample), the borderline pooled MCI–AD interval against its other draws, the flagged-out prediction paragraph after
the primary prediction results, the permutation test named as the Smith procedure (Winkler et al. 2014); no new computation."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))          # it5_set (iteration-5 shared bits)
import iit_chain as chain; chain.boot()
import json, os, re
import numpy as np, pandas as pd
from scipy import stats
import it5_set

# ROOT = act10m_r2 (connectomes: label-free); FR = act10m_noflag_r2/phase1to5_dxscan/scan (labels at scan, without flagged sessions,
# set by run_it5_chain.sh); R4 only for the label-free cohort flags, the under-30-direction list and the acquisition files
ROOT = Path(os.environ["IIT_ROOT"]); FR = Path(os.environ["IIT_IT4_FLAG_ROOT"]); R4 = Path("/data/derivatives/recipe_v4")
if "phase1to5_dxscan" not in str(chain.P(1)) or "phase1to5_dxscan" not in str(FR) or "iteration5_docs" not in str(chain.P(7)):
    raise SystemExit(f"it5_ms_text.py runs only through tools/iteration5/run_it5_chain.sh (P1 {chain.P(1)}, FR {FR}, P7 {chain.P(7)})")
O = chain.P(7); N = json.load(open(O / "numbers.json")); SRC = os.environ.get("IIT_SRC", "uniform_v3")
CT = ["CN-MCI", "CN-AD", "MCI-AD"]; VS = {"CN-MCI": "CN versus MCI", "CN-AD": "CN versus AD", "MCI-AD": "MCI versus AD"}
NETN = {"Visual": "visual", "Somatomotor": "somatomotor", "DorsalAttention": "dorsal attention", "Salience_VAN": "salience/ventral attention",
        "Limbic": "limbic", "Frontoparietal": "frontoparietal", "DMN": "default mode", "Subcortical": "subcortical", "Cerebellar": "cerebellar"}
WORD = {0: "no", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}


# ------------------------------------------------------------------ data
def cond(df):
    df = df.copy(); df["c"] = df.condition.astype(str).str.split().str[0]; return df


E = cond(pd.read_csv(chain.P(1) / "effects_long.csv")); S = cond(pd.read_csv(chain.P(1) / "sr_lr_summary.csv"))
EF = cond(pd.read_csv(FR / "phase1/effects_long.csv")); SF = cond(pd.read_csv(FR / "phase1/sr_lr_summary.csv"))
IT = pd.read_csv(chain.P(2) / f"tables/interaction_{SRC}.csv"); IT = IT[IT.condition == "P2"]
CU = pd.read_csv(chain.P(2) / f"tables/cutoffs_{SRC}.csv"); CU = CU[CU.condition == "P2"]
P3 = chain.P(3) / "results"; P5T = chain.P(5) / "tables"
B3 = pd.read_csv(P3 / f"B_controls_only_split_{SRC}.csv"); B3 = B3[B3.condition == "P2"].set_index("contrast")
EM = pd.read_csv(P3 / f"E_matched_null_{SRC}.csv"); EM = EM[EM.condition == "P2"].set_index("contrast")
FAJ = pd.read_csv(P3 / f"F_connectivity_adjusted_{SRC}.csv"); FAJ = FAJ[(FAJ.condition == "P2") & FAJ.adjustment.str.startswith("+ edge")].set_index("contrast")
C4 = pd.read_csv(chain.P(4) / "results/comparisons.csv"); C4F = pd.read_csv(FR / "phase4/results/comparisons.csv")
ASSOC = pd.read_csv(chain.P(4) / "results/association.csv")
NCV = pd.read_csv(P5T / "network_counts_variants.csv"); NUL = pd.read_csv(P5T / "nulls_variants.csv")
SLD = pd.read_csv(P5T / "length_slopes_dkt.csv")
QC = pd.read_csv(chain.P(1) / "qc.csv", index_col=0); COV = pd.read_csv(chain.P(1) / "covariates.csv").set_index("subject_id")
NNET = len({f.split("|")[1] for f in E[(E.c == "C2") & (E.kind == "WB")].feature})
NCELL = 4 * NNET
pr, po = N["primary"], N["pooled"]; P2c = N["counts"]["C2"]; lw = N["lr_weights"]
# ------------------------------------------------------------------ iteration 5: the samples on labels at scan
# numbers.json (tools/phase7/p7_numbers.py, unchanged) keeps in its totals the participants who have no usable diagnosis at the scan
# (group '(no diagnosis at the scan)'): primary_n 603 and pooled_n 670 count them, and age_all, female_all, the sex test (an extra
# category) and the score counts and lags include them. The groups compared are those with a diagnosis at the scan, so these entries
# are recomputed here from the same files and overridden in N (N_FIX keeps the old and the new value of each).
_G5 = ("CN", "MCI", "AD")
_QC5 = QC.reindex(COV.index)
KEEP5 = COV[(_QC5.qc_fail == 0) & COV.group.isin(_G5)]                       # pooled sample: passed QC, diagnosis at the scan
PRIM5 = KEEP5[chain.primary(KEEP5) == 1]                                     # primary sample (ADNI-3)
NODX = COV[(_QC5.qc_fail == 0) & (COV.group == "(no diagnosis at the scan)")]  # passed QC, no usable diagnosis at the scan
N_COHORT = int((_QC5.in_cohort == 1).sum())                                   # not enrolled with SMC: the label-free cohort (671)
if {g: int((KEEP5.group == g).sum()) for g in _G5} != po or {g: int((PRIM5.group == g).sum()) for g in _G5} != pr:
    raise SystemExit("numbers.json group counts differ from covariates.csv/qc.csv of the labels-at-scan Phase 1")
_LC5 = it5_set.label_counts(scan_p1=chain.P(1))
if _LC5["primary"]["scan"] != pr or _LC5["pooled"]["scan"] != po:
    raise SystemExit(f"it5_set.label_counts() {_LC5['primary']['scan']} / {_LC5['pooled']['scan']} differ from numbers.json {pr} / {po}")
N_FIX = {}


def _nfix(k, v):
    if N.get(k) != v:
        N_FIX[k] = (N.get(k), v); N[k] = v


_P4D5 = pd.read_csv(chain.P(4) / "p4_data.csv", index_col=0); _P4P5 = _P4D5[(chain.primary(_P4D5) == 1) & _P4D5.group.isin(_G5)]
_nfix("primary_n", int(len(PRIM5))); _nfix("pooled_n", int(len(KEEP5)))
_nfix("age_all", [round(float(KEEP5.age.mean()), 1), round(float(KEEP5.age.std()), 1)])
_nfix("female_all", [int(KEEP5.female.sum()), round(float(100 * KEEP5.female.mean()), 1)])
_nfix("age_kw_p", float(stats.kruskal(*[KEEP5[KEEP5.group == g].age for g in _G5]).pvalue))
_nfix("female_chi2_p", float(stats.chi2_contingency(pd.crosstab(KEEP5.group, KEEP5.female))[1]))
_nfix("score_n_range", [int(_P4P5[t].notna().sum()) for t in ("cdrsb", "adas13", "phc_mem", "phc_exf", "mmse", "faq")])
_nfix("score_lag_median", float(_P4P5.loc[_P4P5.cdrsb.notna(), "cdrsb_lag"].median()))
if sum(N["cdrsb_n_primary"].values()) != N["score_n_range"][0]:
    raise SystemExit("CDR sum of boxes: n per group of numbers.json and the recomputed primary n differ")
# the 14 without a usable diagnosis at the scan: unresolved or dementia due to another cause (counts only, from the label file)
_DXS = pd.read_csv(R4 / "cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id").reindex(NODX.index)
nodx_n = int(len(NODX)); nodx_nonad = int((_DXS.dx == "non-AD dementia").sum()); nodx_unres = int(_DXS.dx.isna().sum())
if nodx_nonad + nodx_unres != nodx_n:
    raise SystemExit("participants without a diagnosis at the scan: unresolved + non-AD dementia does not add up")
_DXP = pd.read_csv(R4 / "cohort/dx_at_scan/dx_at_scan.csv").set_index("subject_id").reindex(PRIM5.index)
brk_prim = int(_DXP.rule.astype(str).str.startswith("bracketed").sum())        # primary: diagnosis from the visits before and after
if (_DXP.dx.reindex(PRIM5.index).values != PRIM5.group.values).any():
    raise SystemExit("dx_at_scan.csv and covariates.csv disagree on a primary participant's group")


def eff(c, f, ct, df=E):
    r = df[(df.c == c) & (df.feature == f) & (df.contrast == ct)]
    return (np.nan, np.nan) if r.empty else (float(r.delta.iloc[0]), float(r.q.iloc[0]))


def srlr(c, kind, ct, df=S):
    r = df[(df.c == c) & (df.kind == kind) & (df.contrast == ct)]
    return None if r.empty else r.iloc[0]


def slope(reg, ct, m):
    return IT[(IT.region == reg) & (IT.contrast == ct) & (IT.measure == m)].iloc[0]


def cut(sch, ct):
    return CU[(CU.scheme == sch) & (CU.contrast == ct)].iloc[0]


def comp(t, a, b, g="all", df=C4, sample="primary"):
    x = df[(df["sample"] == sample) & (df.target == t) & (df.model == a) & (df.versus == b) & (df.group == g)]
    return x.iloc[0] if len(x) else None


# ------------------------------------------------------------------ formatting
def mi(x): return f"{x:.3f}".replace("-", "−")
def sg(x): return f"{x:+.3f}".replace("-", "−")
def d2(x): return f"{x:.2f}".replace("-", "−")
def sg2(x): return f"{x:+.2f}".replace("-", "−")


def sgb(x):
    """a confidence-interval bound: three decimals, or four (five) when three would print 0.000 (decision of 6 Nov)"""
    for d in (3, 4, 5):
        s = f"{x:+.{d}f}"
        if s.strip("+-").strip("0.") or d == 5:
            return s.replace("-", "−")


def qf(q):
    if not np.isfinite(q): return "n/a"
    if q < 0.001:
        m, e = f"{q:.1e}".split("e"); return f"{m}×10" + str(int(e)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{q:.4f}" if f"{q:.3f}" == "0.050" else f"{q:.3f}"      # 0.050 would hide the side of 0.05


def pf(p): return "p < 0.001" if p < 0.001 else (f"p = {p:.4f}" if f"{p:.3f}" == "0.050" else f"p = {p:.3f}")
def de(f, ct, c="C2", df=E): d, q = eff(c, f, ct, df); return f"δ = {mi(d)}, q = {qf(q)}"
def sig(q): return np.isfinite(q) and q < 0.05
def excl(lo, hi): return lo > 0 or hi < 0
def ci(r): return f"{sg(r['diff'])} (95% CI {sgb(r.ci_lo)} to {sgb(r.ci_hi)})"
def cil(v, lo, hi): return f"{sg(v)} (95% CI {sgb(lo)} to {sgb(hi)})"
def cin(r): return f"{sg(r['diff'])}, 95% CI {sgb(r.ci_lo)} to {sgb(r.ci_hi)}"
def ci2(v, lo, hi): return f"{sg(v)}, 95% CI {sgb(lo)} to {sgb(hi)}"
def cap1(t): return t[:1].upper() + t[1:]
def pge(p, d=3):
    """a lower bound printed for 'p ≥': rounded down, never up (0.1987 -> 0.198)"""
    return f"{np.floor(float(p) * 10 ** d) / 10 ** d:.{d}f}"
def pct(share): v = 100 * float(share); return f"{v:.1f}" if 99.5 <= v < 100 or 0 < v < 0.5 else f"{v:.0f}"      # iteration 5
# iteration 5: near a cut-off (the independent checker's rule, it5_set.fragile): a deciding p or q in 0.04-0.06, or an interval
# bound within 0.005 of zero; such results are reported as near the cut-off, not as findings
near_p = lambda p: bool(np.isfinite(p) and 0.04 <= p <= 0.06)
near_ci = lambda lo, hi: bool(min(abs(lo), abs(hi)) <= 0.005)
NEAR = " (near the cut-off)"
NEAR_IN = ", near the cut-off"            # the same mark inside parentheses


def count_word(n, noun):
    w = WORD.get(n, str(n)) if n < 10 else str(n)
    return f"{w} {noun}{'' if n == 1 else 's'}"


def dk_split(txt):
    m = re.match(r"\s*([+−-][\d.]+) \((\d+)%\)", str(txt))
    return f"median δ {m.group(1)}, significant in {m.group(2)}% of splits" if m else str(txt)


def lst(items, sep=", "):
    items = [i for i in items if i]
    return "" if not items else items[0] if len(items) == 1 else sep.join(items[:-1]) + (" and " if sep == ", " else "; and ") + items[-1]


def nets_word(k): return WORD.get(k, str(k))


def node_name(x):
    """AAL3 'Precentral_L' -> 'left precentral'."""
    side = {"L": "left", "R": "right"}.get(x.rsplit("_", 1)[-1], "")
    base = x.rsplit("_", 1)[0] if side else x
    base = re.sub(r"_\d$", "", base).replace("_", " ").lower()
    base = {"frontal sup": "superior frontal", "frontal mid": "middle frontal", "frontal inf oper": "inferior frontal (opercular)",
            "temporal sup": "superior temporal", "temporal mid": "middle temporal", "temporal inf": "inferior temporal",
            "occipital mid": "middle occipital", "occipital sup": "superior occipital", "occipital inf": "inferior occipital",
            "supp motor area": "supplementary motor area", "parahippocampal": "parahippocampal"}.get(base, base)
    return f"{side} {base}".strip()


def pair_name(p):
    a, b = [node_name(x.strip()) for x in p.split("–")]
    sa, ra = a.split(" ", 1); sb, rb = b.split(" ", 1)
    return f"{sa} {ra}–{rb}" if sa == sb else f"{a}–{b}"


def bh(p):
    """Benjamini–Hochberg q values"""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def n_of(c, ct=None, df=E, f="WB|Limbic|AxD"):
    """'CN 320, MCI 221, AD 62' for a condition, or 'CN 114, AD 57' for one contrast, from the n columns of an effect table"""
    rows = df[(df.c == c) & (df.feature == f)]
    if ct:
        r = rows[rows.contrast == ct]; a, b = ct.split("-")
        return f"{a} {int(r.n_first.iloc[0])}, {b} {int(r.n_second.iloc[0])}" if len(r) else ""
    g = {}
    for k in CT:
        r = rows[rows.contrast == k]
        if len(r):
            a, b = k.split("-"); g.setdefault(a, int(r.n_first.iloc[0])); g.setdefault(b, int(r.n_second.iloc[0]))
    return ", ".join(f"{k} {g[k]}" for k in ("CN", "MCI", "AD") if k in g)


def n_sr(r):
    a, b = r.contrast.split("-"); return f"{a} {int(r.n_first)}, {b} {int(r.n_second)}"


def later_earlier(ct):
    a, b = ct.split("-"); return b, a


def lst_or(items):
    items = [i for i in items if i]
    return "" if not items else items[0] if len(items) == 1 else ", ".join(items[:-1]) + " or " + items[-1]


# ------------------------------------------------------------------ extra numbers for this iteration
smc = int(QC.qc_reason.fillna("").str.startswith("R0").sum())
r_rules = QC[(QC.qc_fail == 1) & ~QC.qc_reason.fillna("").str.startswith("R0")]
flags = pd.read_csv(R4 / "cohort/flags.csv"); flags = flags[flags.armtag == "C"]
u30 = [u for u in open(R4 / "chains/inputs/under30_dw_volumes.txt").read().split() if u]
fl_wm = set(flags.unit[flags.flag_wm_dice_under_065 == True]); fl_any = fl_wm | set(u30)
fl_cohort = {u for u in fl_any if u[:10] in COV.index and COV.loc[u[:10], "group"] in ("CN", "MCI", "AD")}
PRIM = COV[(chain.primary(COV) == 1) & (QC.qc_fail.reindex(COV.index) == 0) & COV.group.isin(["CN", "MCI", "AD"])]
amy_n = int(PRIM.amyloid_pos.notna().sum()); amy_ad = int(((PRIM.group == "AD") & (PRIM.amyloid_pos == 1)).sum())
conn = ROOT / "connectomes/matrices"
lens, cap_share, cap_any = {}, [], 0
iu = np.triu_indices(154, 1)
for sid in PRIM.index:
    f = next(iter(conn.glob(f"SC_AAL166_{sid}_I*_len_mean.csv")), None)
    if f is None: continue
    M = np.loadtxt(f, delimiter=",")[:154, :154][iu]; v = M[M > 0]
    if v.size:
        lens[sid] = float(np.median(v)); cap_share.append((v >= 245).mean()); cap_any += int((v >= 245).any())
lens = pd.Series(lens); LG = {g: float(lens.reindex(PRIM.index[PRIM.group == g]).median()) for g in ("CN", "MCI", "AD")}
CAP = float(np.mean(cap_share)) if cap_share else np.nan
# streamline count: the first 3 million streamlines of the same tractograms (ACT 3M root). Iteration 5: the three-million-streamline
# chain was NOT re-run on labels at scan, so nothing is read from it; the names keep their iteration-4 types and hold 'not available'
# values (empty tables and lists, NaN, 0), listed in NOT_RERUN; every sentence that quoted them says that the check was not re-run.
A3 = R4 / "chains/act3m"                     # not read (the path is kept for the record)
E3M = E.iloc[0:0].copy()                     # empty: no labels-at-scan effects at three million streamlines
k10 = pd.read_csv(P3 / f"core_edges_{SRC}.csv"); k3 = k10.iloc[0:0].copy()
# the exception core is label-free (the 671 participants not enrolled with subjective memory concern, as Phase 1's cohort-wide core
# and numbers.json): the labels-at-scan Phase 3 file gives the same 193 edges, but its frequencies are over the 656 with a diagnosis
# at the scan, so Table 5's frequencies are recomputed over the 671 from the edge cache (the rule of tools/phase7/p7_numbers.py);
# they equal iteration 4's (checked below, which shows that they do not depend on the labels)
_E5 = dict(np.load(chain.P(2) / f"edges_{SRC}.npz", allow_pickle=True)); _L5, _W5 = _E5["len"].astype(float), _E5["fd"].astype(float)
_coh5 = (QC.reindex(_E5["sid"]).in_cohort == 1).values


def _exceptions5(k_sd=3.0):
    X = np.zeros(_L5.shape, bool)
    for p in range(_L5.shape[0]):
        l, w = _L5[p], _W5[p]; v = np.isfinite(l) & (l > 0) & np.isfinite(w) & (w > 0); nv = int(v.sum())
        if nv < 120: continue
        nb = int(np.clip(nv // 120, 3, 30)); ed = np.unique(np.nanquantile(l[v], np.linspace(0, 1, nb + 1)))
        ids = np.full(_L5.shape[1], -1); ids[v] = np.searchsorted(ed[1:-1], l[v], side="right")
        for b in np.unique(ids[v]):
            m = v & (ids == b); vv = w[m]
            if vv.size >= 20: X[p, m] = w[m] > vv.mean() + k_sd * vv.std(ddof=1)
    return X


_fr5 = _exceptions5()[_coh5].mean(0)
_ix5 = {(int(a) + 1, int(b) + 1): t for t, (a, b) in enumerate(zip(_E5["i"], _E5["j"]))}     # core_edges i, j are 1-based matrix indices
if int((_fr5 > 0.5).sum()) != len(k10) or int(N["core_n"]) != len(k10) or any((int(a), int(b)) not in _ix5 or not _fr5[_ix5[(int(a), int(b))]] > 0.5
                                                                                for a, b in zip(k10.i, k10.j)):
    raise SystemExit("the label-free core (671) and the labels-at-scan Phase 3 core differ in their edges")
k10 = k10.assign(frequency_656=k10.frequency, frequency=[float(_fr5[_ix5[(int(a), int(b))]]) for a, b in zip(k10.i, k10.j)])
_k10_it4 = pd.read_csv(it5_set.it4(3) / f"results/core_edges_{SRC}.csv")          # iteration 4 (671, enrolment): label-free check only
if not np.allclose(_k10_it4.set_index(["i", "j"]).frequency.reindex(list(zip(k10.i, k10.j))).values, k10.frequency.values, atol=1e-12):
    raise SystemExit("core frequencies over the 671 differ from iteration 4's: they are not label-free")
CORE_FREQ_N = int(_coh5.sum())
key = lambda d: set(zip(d.i.astype(int), d.j.astype(int))); ka, kb = key(k10), key(k3)
DICE3 = float("nan")                         # not re-run on labels at scan
KEYF = ["WB|Limbic|AxD", "WB|Limbic|MD", "WB|Subcortical|AxD", "TR|Limbic|LR-MD", "TR|Limbic|SR-AxD", "EX|Limbic|LRexc-MD", "EX|DMN|SRexc-RD"]
d3m = []                                     # not re-run on labels at scan
same3m = np.int64(0)                         # not re-run on labels at scan (iteration-4 type kept)
n2f = {g: int(EF[(EF.c == "C2") & (EF.feature == "WB|Limbic|AxD") & (EF.contrast == ("CN-MCI" if g != "AD" else "CN-AD"))][("n_first" if g == "CN" else "n_second")].iloc[0]) for g in ("CN", "MCI", "AD")}

# ------------------------------------------------------------------ findings used in several places (all conditional)
dif = {m: P2c[m] for m in ("AxD", "MD", "RD", "FA")}
all_diff_early = all(dif[m][0] == NNET and dif[m][1] == NNET for m in ("AxD", "MD", "RD"))
fa_ad = dif["FA"][1]; fa_mci = dif["FA"][0]
TR2 = {ct: srlr("C2", "TR", ct) for ct in CT}; EX2 = {ct: srlr("C2", "EX", ct) for ct in CT}
tr_equal = all(not excl(TR2[ct].ci_lo, TR2[ct].ci_hi) for ct in CT)
ex_long = [ct for ct in CT if excl(EX2[ct].ci_lo, EX2[ct].ci_hi) and EX2[ct]["diff"] < 0]
ex_short = [ct for ct in CT if excl(EX2[ct].ci_lo, EX2[ct].ci_hi) and EX2[ct]["diff"] > 0]
wb_slope_ex = [(ct, m) for ct in CT for m in ("MD", "RD", "AxD", "FA") if excl(slope("Whole brain", ct, m).I_delta_lo, slope("Whole brain", ct, m).I_delta_hi)]
wb_lmm = [(ct, m) for ct in CT for m in ("MD", "RD", "AxD", "FA") if slope("Whole brain", ct, m).lmm_p < 0.05]
lb_slope_ex = [(ct, m) for ct in CT for m in ("MD", "RD", "AxD", "FA") if excl(slope("Limbic", ct, m).I_delta_lo, slope("Limbic", ct, m).I_delta_hi)]
long_lead_early = any(slope("Whole brain", "CN-MCI", m).I_delta_lo > 0 for m in ("MD", "RD", "AxD", "FA")) or TR2["CN-MCI"].ci_hi < 0
cov2 = {ct: eff("C2", "COV|core|coverage", ct) for ct in CT}
cov_sig = [ct for ct in CT if sig(cov2[ct][1])]
cov_adj_gone = all(FAJ.loc[ct, "p"] >= 0.05 for ct in cov_sig) if cov_sig else True
core_special = {ct: EM.loc[ct, "p_abs_greater"] < 0.05 for ct in CT}
cm = N["coverage_mean_primary"]; co = N["ctrl_only"]; dice = N["dice"]
p4 = N["p4"]; TN = {"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "memory", "phc_exf": "executive function", "mmse": "MMSE", "faq": "FAQ"}
gain_pos = [t for t in TN if p4[t]["gain"][1] > 0]
mci_pos = [t for t in TN if np.isfinite(p4[t]["mci"][1]) and p4[t]["mci"][1] > 0]
la5 = eff("C5", "WB|Limbic|AxD", "CN-AD"); la5m = eff("C5", "WB|Limbic|AxD", "CN-MCI")
dkt_fa = NCV[NCV.Variant.str.contains("DKT")]
top_ad = E[(E.c == "C2") & (E.kind == "WB") & (E.measure == "AxD") & (E.contrast == "CN-AD")].sort_values("delta").head(3).network.tolist()
top_ad_txt = lst(f"{NETN[n]} {mi(eff('C2', f'WB|{n}|AxD', 'CN-AD')[0])}" for n in top_ad)


def lead_info(ct, c="C2", df=E):
    """networks among the two largest effects for at least two of AxD, MD and RD; the order of networks per measure; the range per measure"""
    top, rng, cnt = {}, {}, {}
    for m in ("AxD", "MD", "RD"):
        x = df[(df.c == c) & (df.kind == "WB") & (df.measure == m) & (df.contrast == ct)].sort_values("delta")
        top[m] = x.network.tolist(); rng[m] = (float(x.delta.min()), float(x.delta.max()))
        for n in top[m][:2]: cnt[n] = cnt.get(n, 0) + 1
    lead = [n for n, k in sorted(cnt.items(), key=lambda kv: (-kv[1], sum(top[m].index(kv[0]) for m in top))) if k >= 2]
    return lead, top, rng


LEAD_MCI, TOP_MCI, RNG_MCI = lead_info("CN-MCI")
lead_txt = lst(NETN[n] for n in LEAD_MCI)
lead_meas = [m for m in ("AxD", "MD", "RD") if LEAD_MCI and all(n in TOP_MCI[m][:2] for n in LEAD_MCI)]
flat_meas = [m for m in ("AxD", "MD", "RD") if m not in lead_meas]
lead_sent = ((f"The largest effects in CN versus MCI were in the {lead_txt} networks for {lst(lead_meas)} ("
              + "; ".join(f"{m}: " + ", ".join(f"{NETN[n]} {mi(eff('C2', f'WB|{n}|{m}', 'CN-MCI')[0])}" for n in TOP_MCI[m][:2]) for m in lead_meas) + ")"
              + "".join(f"; {m} effects were similar across networks (δ {mi(RNG_MCI[m][0])} to {mi(RNG_MCI[m][1])}), largest in the "
                        f"{NETN[TOP_MCI[m][0]]} network ({de(f'WB|{TOP_MCI[m][0]}|{m}', 'CN-MCI')})" for m in flat_meas) + ".")
             if LEAD_MCI else "Effects in CN versus MCI were similar across networks.")
# widespread early diffusivity: AxD and MD separate CN from MCI in every network, by condition
F1C = pd.read_csv(chain.P(1) / "tables/f1_network_counts.csv").set_index("condition")
F1F = pd.read_csv(FR / "phase1/tables/f1_network_counts.csv").set_index("condition")
fap = int(F1C.loc["Published", "FA CN-AD"])
COND_TXT = {"C1": "in ADNI-3 participants without adjustment", "C3": "after vendor harmonisation", "C8": "on a single scanner vendor",
            "C4": "in propensity-matched samples", "C6": "on consistently reconstructed edges",
            "C5": "after adjustment for medial temporal atrophy and white-matter hyperintensities"}
COND_SHORT = {"C1": "restriction to one acquisition protocol", "C3": "scanner harmonisation", "C8": "restriction to one scanner vendor",
              "C4": "matching", "C6": "restriction to consistently reconstructed edges", "C5": "atrophy and lesion adjustment"}
wide = lambda c, df=F1C: c in df.index and all(int(df.loc[c, f"{m} CN-MCI"]) == NNET for m in ("AxD", "MD"))
held_c = [c for c in COND_TXT if wide(c)]; failed_c = [c for c in COND_TXT if not wide(c)]
_dk = NCV[NCV.Variant.str.contains("DKT")]
_dkn = int(re.search(r"\((\d+) networks\)", str(_dk.iloc[0]["Variant"])).group(1)) if len(_dk) else None
dkt_wide = bool(len(_dk)) and all(int(str(_dk.iloc[0][m]).split("/")[0]) == _dkn for m in ("AxD", "MD"))
flag_wide = wide("C2", F1F)
# the exception-edge length result and its robustness
ex4, ex8 = srlr("C4", "EX", "CN-AD"), srlr("C8", "EX", "CN-AD")
ex_fail = [lab for lab, r in (("after propensity matching", ex4), ("on Siemens scanners alone", ex8)) if r is not None and not r.ci_hi < 0]
# slopes: the permutation test is the test named in the Methods
wb_perm = [(ct, m) for ct in CT for m in ("MD", "RD", "AxD", "FA") if slope("Whole brain", ct, m).I_delta_p < 0.05]
wb_minp = min(float(slope("Whole brain", ct, m).I_delta_p) for ct in CT for m in ("MD", "RD", "AxD", "FA"))
lb_perm = [(ct, m) for ct in CT for m in ("MD", "RD", "AxD", "FA") if slope("Limbic", ct, m).I_delta_p < 0.05]
# the core: edges that are exceptions in every participant; the n the core was defined in
k10f = k10.frequency.astype(float)
n_core_all = int((k10f >= 0.9999).sum())
P3N = json.load(open(P3 / f"summary_{SRC}.json"))["n_P0"]
# iteration 5: Phase 3's pooled condition (P0) is now the participants with a diagnosis at the scan (n_p0); the exception core of the
# manuscript (numbers.json, Phase 1) is label-free and defined in the 671 participants not enrolled with SMC (n_core_def)
n_p0 = sum(P3N.values()); n_core_def = N_COHORT
if n_p0 != int(N["pooled_n"]):
    raise SystemExit(f"Phase 3 pooled n {n_p0} differs from the pooled sample with a diagnosis at the scan {N['pooled_n']}")
# acquired voxel of the ADNI-2 sessions analysed (from each session's acq.json)
_vox = []
for sid in COV.index[(COV.phase.astype(str) == "ADNI-2") & (QC.qc_fail.reindex(COV.index) == 0).values]:
    f = next(iter(conn.glob(f"SC_AAL166_{sid}_I*_len_mean.csv")), None)
    if f is None: continue
    a_ = R4 / f"cohort/work/_shared/{f.name[len('SC_AAL166_'):-len('_len_mean.csv')]}/acq.json"
    if a_.is_file(): _vox.append(" × ".join(f"{v:.1f}" for v in json.load(open(a_)).get("vox", [])))
vox2 = pd.Series(_vox).mode().iloc[0] if _vox else None
# the 13 key effects of the confound-control tables, for the streamline-count and flagged-out checks
K13 = [("WB|Limbic|AxD", "CN-MCI"), ("WB|Salience_VAN|AxD", "CN-MCI"), ("WB|Limbic|AxD", "CN-AD"), ("WB|DMN|FA", "MCI-AD"),
       ("TR|Limbic|LR-MD", "CN-MCI"), ("TR|Limbic|SR-AxD", "CN-AD"), ("TR|Limbic|SR-AxD", "MCI-AD"), ("EX|Limbic|LRexc-MD", "CN-MCI"),
       ("EX|DMN|SRexc-RD", "CN-AD"), ("EX|Frontoparietal|SRexc-AxD", "MCI-AD"), ("COV|core|coverage", "CN-MCI"), ("COV|core|coverage", "CN-AD"),
       ("COV|core|coverage", "MCI-AD")]
LBL = lambda f, ct: (f"core coverage in {VS[ct]}" if f.startswith("COV") else
                     f"{NETN.get(f.split('|')[1], f.split('|')[1])} {f.split('|')[2]} in {VS[ct]}")
d13 = []                                     # three million streamlines: not re-run on labels at scan
same13 = np.int64(0)                         # not re-run on labels at scan (iteration-4 type kept)
chg3m = []                                   # not re-run on labels at scan
chgfl = [(f, ct) for f, ct in K13 if sig(eff("C2", f, ct)[1]) != sig(eff("C2", f, ct, EF)[1])]
sig_word = lambda df, f, ct: "became significant" if sig(eff("C2", f, ct, df)[1]) else "lost significance"

# ------------------------------------------------------------------ fix round (6 Nov): further facts, every one read from the chain's tables
U = Path("/home/ec2-user/exp/docs/iit_dipanjan")          # the earlier analysis (mixed-route connectomes, pooled n = 530), read only
G3 = ("CN", "MCI", "AD")
PRIMN, POOLN, FLAGN, N3MN = n_of("C2"), n_of("C0"), n_of("C2", df=EF), n_of("C2", df=E3M)
CL = {"C0": "in the pooled sample", "C1": "within ADNI-3 without adjustment", "C3": "after vendor harmonisation",
      "C4": "after propensity matching", "C5": "after adjustment for medial temporal volume and white-matter hyperintensities",
      "C6": "on consistently reconstructed edges", "C7": "in amyloid-defined groups", "C8": "on Siemens scanners alone",
      "FL": "without the flagged sessions", "3M": "with three million streamlines", "DKT": "with the DKT parcellation"}
CLN = {"C0": "the pooled sample", "C1": "omission of covariate adjustment", "C3": "vendor harmonisation", "C4": "propensity matching",
       "C5": "adjustment for medial temporal volume and white-matter hyperintensities", "C7": "amyloid-defined grouping",
       "C8": "restriction to Siemens scanners"}
# the confound controls that test exception and coverage results; C6 recomputes only whole-brain and short/long values, so its
# exception and coverage rows equal the primary analysis and it is not a separate test for them
EXC_CTRL = ("C0", "C1", "C3", "C4", "C5", "C7", "C8")
S3M = S.iloc[0:0].copy(); SDK = cond(pd.read_csv(chain.P(5) / "dkt/phase1/sr_lr_summary.csv"))
SCNT = cond(pd.read_csv(chain.P(5) / "aal3_count/phase1/sr_lr_summary.csv"))       # streamline-count weights (Phase 5; fix round 4)
CL["CNT"] = "with streamline-count weights"
ex_ad = {c: srlr(c, "EX", "CN-AD") for c in EXC_CTRL}
ex_ad.update({"FL": srlr("C2", "EX", "CN-AD", SF), "3M": srlr("C2", "EX", "CN-AD", S3M), "DKT": srlr("C2", "EX", "CN-AD", SDK),
              "CNT": srlr("C2", "EX", "CN-AD", SCNT)})
ex_zero = [c for c in EXC_CTRL if ex_ad[c] is not None and not excl(ex_ad[c].ci_lo, ex_ad[c].ci_hi)]
ex_held = [c for c in ex_ad if ex_ad[c] is not None and excl(ex_ad[c].ci_lo, ex_ad[c].ci_hi) and ex_ad[c]["diff"] < 0]
_exh_c, _exh_o = [c for c in ex_held if c in EXC_CTRL], [c for c in ex_held if c not in EXC_CTRL]     # in S29, and not in it
# last check (6 Nov): Phase 1 marks a short-minus-long verdict undecided when the interval limit nearest zero lies within two Monte
# Carlo standard errors of zero at the engine's 2,000 resamples (another random stream could move it); the manuscript says so too
from scipy.stats import norm as _norm
_Z975 = float(_norm.ppf(0.975))
_mcse = lambda r: float(np.sqrt(0.025 * 0.975 / 2000) / _norm.pdf(_Z975) * (r.ci_hi - r.ci_lo) / (2 * _Z975))
ex_mc_undecided = [c for c in ex_held if min(abs(ex_ad[c].ci_lo), abs(ex_ad[c].ci_hi)) < 2 * _mcse(ex_ad[c])]
MC_NOTE = " (only just: its upper limit lies within two Monte Carlo errors of zero at 2,000 bootstrap resamples)"
ex_nctrl = sum(ex_ad[c] is not None for c in EXC_CTRL)
ex_fail_ms = [f"{CL[c]} ({cin(ex_ad[c])}; {n_sr(ex_ad[c])})" for c in ex_zero]
ex_fail_short = [f"{CL[c]} ({sg(ex_ad[c]['diff'])}, {sgb(ex_ad[c].ci_lo)} to {sgb(ex_ad[c].ci_hi)})" for c in ex_zero]
# fix round 4: the confound controls are six (C1, C3, C4, C5, C7, C8): C0 is the pooled sample, not a control, and C6 is not a separate
# test for exception results; the counts of the abstract and the discussion use these six and name the controls the result fails under
EXC_CTRL6 = ("C1", "C3", "C4", "C5", "C7", "C8")
CLB = {"C1": "within ADNI-3 without adjustment", "C3": "after vendor harmonisation", "C4": "after propensity matching",
       "C5": "after atrophy and lesion adjustment", "C7": "in amyloid-defined groups", "C8": "on Siemens scanners alone"}
ex_zero6 = [c for c in EXC_CTRL6 if ex_ad[c] is not None and not excl(ex_ad[c].ci_lo, ex_ad[c].ci_hi)]
ex_nctrl6 = sum(ex_ad[c] is not None for c in EXC_CTRL6)
ex_ctrl_txt = (lst_or(CLB[c] for c in ex_zero6) + f" ({WORD.get(len(ex_zero6), len(ex_zero6))} of the "
               f"{WORD.get(ex_nctrl6, ex_nctrl6)} confound controls)") if ex_zero6 else ""
# the analyses outside Supplementary Table S29: where they include zero, and the tables that hold the three-million and count-weight rows
_exz_o = [c for c in ("FL", "3M", "DKT", "CNT") if ex_ad.get(c) is not None and not excl(ex_ad[c].ci_lo, ex_ad[c].ci_hi)]
_exs_o = [c for c in ("FL", "3M", "DKT", "CNT") if ex_ad.get(c) is not None and excl(ex_ad[c].ci_lo, ex_ad[c].ci_hi) and ex_ad[c]["diff"] > 0]
# Supplementary Table S39(b) holds the exception-edge rows without the flagged sessions and with three million streamlines, S37(d) those with
# the DKT parcellation and with streamline-count weights (it4_supp.py)
EX_TAB = {"FL": "Supplementary Table S39", "3M": "Supplementary Table S39", "DKT": "Supplementary Table S37", "CNT": "Supplementary Table S37"}
_exo = lambda c, tab="": (f"{CL[c]} ({cin(ex_ad[c])}; {n_sr(ex_ad[c])}{tab})"
                          + (" — only just: its upper limit lies within two Monte Carlo errors of zero at 2,000 bootstrap resamples"
                             if c in ex_mc_undecided else ""))


def exo_list(cs):
    """the analyses with their values; consecutive analyses from the same supplementary table cite it once, after the last of them"""
    out, run = [], 0
    for i, c in enumerate(cs):
        tab, nxt = EX_TAB.get(c), (EX_TAB.get(cs[i + 1]) if i + 1 < len(cs) else None)
        run = run + 1 if i and EX_TAB.get(cs[i - 1]) == tab and tab else 1
        out.append(_exo(c) if tab and tab == nxt else
                   _exo(c, (f"; {'both' if run == 2 else 'all'} in {tab}" if run > 1 else f"; {tab}") if tab else ""))
    return lst(out)
ex_fail_short_ms = ex_fail_short + [f"{CL[c]} ({sg(ex_ad[c]['diff'])}, {sgb(ex_ad[c].ci_lo)} to {sgb(ex_ad[c].ci_hi)})" for c in _exz_o if c == "CNT"]
# the same statistic in CN versus MCI: a long-range lead appears only under some analyses
ex_mci = {c: srlr(c, "EX", "CN-MCI") for c in EXC_CTRL}
ex_mci.update({"FL": srlr("C2", "EX", "CN-MCI", SF), "3M": srlr("C2", "EX", "CN-MCI", S3M), "DKT": srlr("C2", "EX", "CN-MCI", SDK),
               "CNT": srlr("C2", "EX", "CN-MCI", SCNT)})
ex_mci_lead = [c for c in ex_mci if ex_mci[c] is not None and ex_mci[c].ci_hi < 0]
CLS = {"C0": "pooled sample", "C1": "ADNI-3 without adjustment", "C3": "vendor harmonisation", "C4": "propensity matching",
       "C5": "atrophy and lesion adjustment", "C7": "amyloid-defined groups", "C8": "Siemens scanners", "FL": "without flagged sessions",
       "3M": "three million streamlines", "DKT": "DKT parcellation", "CNT": "streamline-count weights"}
# core coverage, CN versus AD, under the same controls
cov_ad = {c: eff(c, "COV|core|coverage", "CN-AD") for c in EXC_CTRL}
cov_zero = [c for c in EXC_CTRL if np.isfinite(cov_ad[c][1]) and not sig(cov_ad[c][1])]
# FA in CN versus AD, and diffusivity in MCI versus AD, across the controls (whole-brain measures: C6 is a real recomputation here)
FA_CTRL = ("C1", "C3", "C4", "C5", "C6", "C7", "C8")
fa_by = {c: int(F1C.loc[c, "FA CN-AD"]) for c in FA_CTRL if c in F1C.index}
fa_by["FL"] = int(F1F.loc["C2", "FA CN-AD"]) if "C2" in F1F.index else fa_ad
fa_lower = {c: k for c, k in fa_by.items() if k < fa_ad}
MA = ("AxD", "MD", "RD")
ma_prim = tuple(int(dif[m][2]) for m in MA)
ma_by = {c: tuple(int(F1C.loc[c, f"{m} MCI-AD"]) for m in MA) for c in FA_CTRL if c in F1C.index}
ma_by["FL"] = tuple(int(F1F.loc["C2", f"{m} MCI-AD"]) for m in MA) if "C2" in F1F.index else ma_prim
ma_weak = dict(sorted(((c, v) for c, v in ma_by.items() if sum(v) <= 2 * sum(ma_prim) / 3), key=lambda kv: sum(kv[1])))
ma_rest = [c for c in ma_by if c not in ma_weak]
ma_fmt = lambda v: "none" if not any(v) else f"{v[0]}, {v[1]} and {v[2]}"
_ma_ctrl = [c for c in ma_rest if c != "FL"]      # iteration 5: the confound controls only (the flagged-out run is not one)
# iteration 5: CN-MCI core coverage under the confound controls (pooled core), where it reaches q < 0.05 and the primary does not
cov_mci_ctrl = [c for c in EXC_CTRL6 if not sig(eff("C2", "COV|core|coverage", "CN-MCI")[1]) and sig(eff(c, "COV|core|coverage", "CN-MCI")[1])]
cov_mci_ctrl_txt = lst(f"{CLB[c]} ({de('COV|core|coverage', 'CN-MCI', c)}; {n_of(c, 'CN-MCI', f='COV|core|coverage')})" for c in cov_mci_ctrl)
# fix round 4: FA in CN versus AD under every control, wider as well as narrower than in the primary analysis, with n per condition, against
# the diffusivity measures in the same analyses; FA in MCI versus AD where a control widens it; the flagged-out repeat of that control
fa_higher = {c: k for c, k in fa_by.items() if k > fa_ad}
famci_by = {c: int(F1C.loc[c, "FA MCI-AD"]) for c in FA_CTRL if c in F1C.index}
fa_mciad = int(dif["FA"][2])
dif_ad_by = {c: [int(F1C.loc[c, f"{m} CN-AD"]) for m in MA] for c in ("C0", "C2") + FA_CTRL if c in F1C.index}     # every condition of S28
dif_ad_by["FL"] = [int(F1F.loc["C2", f"{m} CN-AD"]) for m in MA] if "C2" in F1F.index else [int(dif[m][1]) for m in MA]
dif_ad_min = min(min(v) for v in dif_ad_by.values())
dif_ad_spread = max(max(v) for v in list(dif_ad_by.values()) + [[int(dif[m][1]) for m in MA]]) - dif_ad_min
fa_ad_spread = max(list(fa_by.values()) + [fa_ad]) - min(list(fa_by.values()) + [fa_ad])
_nad = lambda c, ct="CN-AD": n_of("C2", ct, df=EF) if c == "FL" else n_of(c, ct)
_nsame = lambda c: _nad(c) == n_of("C2", "CN-AD")         # the primary sample's participants: n is the one given for the primary analysis
dmn5 = eff("C5", "WB|DMN|FA", "MCI-AD"); dmn5f = eff("C5", "WB|DMN|FA", "MCI-AD", EF)
fa5_wider = fa_by.get("C5", fa_ad) > fa_ad or (sig(dmn5[1]) and not sig(eff("C2", "WB|DMN|FA", "MCI-AD")[1]))
# CN versus MCI breadth (AxD and MD in all networks) in the pooled sample and in amyloid groups as well
COND_TXT7 = {"C0": "in the pooled sample", **COND_TXT, "C7": "in amyloid-defined groups"}
held_c7 = [c for c in COND_TXT7 if wide(c)]; failed_c7 = [c for c in COND_TXT7 if c in F1C.index and not wide(c)]
fail_short = {c: [(m, int(F1C.loc[c, f"{m} CN-MCI"])) for m in ("AxD", "MD") if int(F1C.loc[c, f"{m} CN-MCI"]) < NNET] for c in failed_c7}
# lead networks in CN versus MCI and their margin over the next network
def lead_gap(m):
    x = TOP_MCI[m]; d = [abs(eff("C2", f"WB|{n}|{m}", "CN-MCI")[0]) for n in x[:3]]
    return x[2], d[1] - d[2]
lead_gaps = {m: lead_gap(m) for m in lead_meas}
lead_small = bool(lead_gaps) and max(g for _, g in lead_gaps.values()) < 0.02
lead_sent_ms = ((f"The largest effects in CN versus MCI were in the {lead_txt} networks for {lst(lead_meas)} ("
                 + "; ".join(f"{m}: " + ", ".join(f"{NETN[n]} {mi(eff('C2', f'WB|{n}|{m}', 'CN-MCI')[0])}" for n in TOP_MCI[m][:2]) for m in lead_meas)
                 + ")" + (", but only by a small margin: the next network was within "
                          + lst(f"{g:.3f} for {m} ({NETN[n3_]})" for m, (n3_, g) in lead_gaps.items())
                          + ", and differences between networks were not tested" if lead_small else
                          ", ahead of the next network by " + lst(f"{g:.3f} for {m}" for m, (_, g) in lead_gaps.items()))
                 + "".join(f"; {m} effects were similar across networks (δ {mi(RNG_MCI[m][0])} to {mi(RNG_MCI[m][1])}), largest in the "
                           f"{NETN[TOP_MCI[m][0]]} network ({de(f'WB|{TOP_MCI[m][0]}|{m}', 'CN-MCI')})" for m in flat_meas) + ".")
                if LEAD_MCI else "Effects in CN versus MCI were similar across networks.")
# Benjamini–Hochberg across the 12 slope tests of a region (permutation p) and the 12 whole-brain mixed-model tests
MEAS4 = ("MD", "RD", "AxD", "FA")
lb_q = dict(zip([(ct, m) for ct in CT for m in MEAS4], bh([float(slope("Limbic", ct, m).I_delta_p) for ct in CT for m in MEAS4])))
wb_lmm_q = dict(zip([(ct, m) for ct in CT for m in MEAS4], bh([float(slope("Whole brain", ct, m).lmm_p) for ct in CT for m in MEAS4])))
lmm_neg = all(slope("Whole brain", ct, m).lmm_coef < 0 for ct, m in wb_lmm)
lmm_by_ct = {ct: [m for c_, m in wb_lmm if c_ == ct] for ct in CT if any(c_ == ct for c_, _ in wb_lmm)}
lmm_items = (f"{lst(next(iter(lmm_by_ct.values())))} in {lst(VS[ct] for ct in lmm_by_ct)}"
             if lmm_by_ct and len({tuple(v) for v in lmm_by_ct.values()}) == 1 else lst(f"{lst(v)} in {VS[ct]}" for ct, v in lmm_by_ct.items()))
lmm_q_ok = [(ct, m) for ct, m in wb_lmm if wb_lmm_q[(ct, m)] < 0.05]
lmm_q_by_ct = {ct: [m for c_, m in lmm_q_ok if c_ == ct] for ct in CT if any(c_ == ct for c_, _ in lmm_q_ok)}
lmm_q_txt = (lst(f"{lst(v)} in {VS[ct]}" for ct, v in lmm_q_by_ct.items())
             + f" (q {'= ' + qf(max(wb_lmm_q[k] for k in lmm_q_ok)) if len({round(wb_lmm_q[k], 3) for k in lmm_q_ok}) == 1 else '≤ ' + qf(max(wb_lmm_q[k] for k in lmm_q_ok))})") if lmm_q_ok else ""
# iteration 5: each uncorrected mixed-model interaction with its p (and whether it is near the cut-off)
lmm_items = lst(f"{m} in {VS[ct]} ({pf(slope('Whole brain', ct, m).lmm_p)}{NEAR_IN if near_p(slope('Whole brain', ct, m).lmm_p) else ''})"
                for ct, m in wb_lmm) if len(wb_lmm) <= 2 else lmm_items
lmm_txt_ms = ((f"In the mixed model, a reference analysis, diagnosis × length interactions had uncorrected p < 0.05 for {lmm_items}"
               + (", all with larger effects on shorter connections" if lmm_neg else "")
               + (f"; those for {lmm_q_txt} survived correction across the 12 whole-brain tests" if lmm_q_ok else
                  "; none survived correction across the 12 whole-brain tests") + ".")
              if wb_lmm else "The mixed model, a reference analysis, showed no diagnosis × length interaction.")
lb_items_ms = [f"{m} in {VS[ct]} ({sg(slope('Limbic', ct, m).I_delta)} per doubling, {pf(slope('Limbic', ct, m).I_delta_p)}"
               f"{NEAR_IN if near_p(slope('Limbic', ct, m).I_delta_p) else ''})" for ct, m in lb_perm]
lb_q_ok = [k for k in lb_perm if lb_q[k] < 0.05]
lb_q_txt = (f"none survived Benjamini–Hochberg correction across the 12 limbic slope tests, smallest q = {qf(min(lb_q.values()))}" if not lb_q_ok else
            f"{lst(f'{m} in {VS[ct]}' for ct, m in lb_q_ok)} survived Benjamini–Hochberg correction across the 12 limbic slope tests")
wb_items_ms = [f"{m} in {VS[ct]} ({sg(slope('Whole brain', ct, m).I_delta)} per doubling, "
               + ("a larger effect on shorter connections)" if slope('Whole brain', ct, m).I_delta < 0 else "a larger effect on longer connections)")
               for ct, m in wb_slope_ex]
# iteration 5: Benjamini–Hochberg over the 12 whole-brain permutation tests (the primary test); 'depended little on length' (abstract,
# headings, discussion) needs every short-minus-long interval to include zero and no whole-brain slope to survive this correction
wb_perm_q = dict(zip([(ct, m) for ct in CT for m in MEAS4], bh([float(slope("Whole brain", ct, m).I_delta_p) for ct in CT for m in MEAS4])))
wb_perm_qok = [k for k in wb_perm if wb_perm_q[k] < 0.05]
wb_perm_rest = [k for k in wb_perm_q if k not in wb_perm]
wb_rest_minp = min(float(slope("Whole brain", ct, m).I_delta_p) for ct, m in wb_perm_rest) if wb_perm_rest else np.nan
_wbdir = lambda ct, m: ("larger on longer connections" if slope("Whole brain", ct, m).I_delta > 0 else "larger on shorter connections")
wb_perm_txt = lst(f"{m} in {VS[ct]} ({sg(slope('Whole brain', ct, m).I_delta)} per doubling, 95% CI {sgb(slope('Whole brain', ct, m).I_delta_lo)} to "
                  f"{sgb(slope('Whole brain', ct, m).I_delta_hi)}, {pf(slope('Whole brain', ct, m).I_delta_p)}, an effect {_wbdir(ct, m)})"
                  for ct, m in wb_perm)
wb_perm_q_txt = (("which did not survive Benjamini–Hochberg correction across the 12 whole-brain slope tests (q "
                  + ("= " + qf(min(wb_perm_q[k] for k in wb_perm)) if len(wb_perm) == 1 else "≥ " + qf(min(wb_perm_q[k] for k in wb_perm))) + ")")
                 if wb_perm and not wb_perm_qok else
                 ("of which " + lst(f"{m} in {VS[ct]}" for ct, m in wb_perm_qok) + " survived Benjamini–Hochberg correction across the 12 "
                  "whole-brain slope tests") if wb_perm_qok else "")
_wb_ex_other = [k for k in wb_slope_ex if k not in wb_perm]
slope_txt_ms = ((f"no whole-brain slope differed from zero by permutation, the primary test (p ≥ {wb_minp:.3f})"
                 + (f"; the bootstrap interval excluded zero only for {lst(wb_items_ms)}" if wb_slope_ex else ""))
                if not wb_perm else
                f"{'the whole-brain slope' if len(wb_perm) == 1 else 'whole-brain slopes'} differed from zero by permutation, the primary test, only "
                f"for {wb_perm_txt}, {wb_perm_q_txt}"
                + (f"; every other whole-brain slope had p ≥ {pge(wb_rest_minp)}" if wb_perm_rest else "")
                + (f", although the bootstrap interval excluded zero for {lst(wb_items_ms[wb_slope_ex.index(k)] for k in _wb_ex_other)}"
                   if _wb_ex_other else ""))
# DKT parcellation: its length ruler, slopes, core and controls-only coverage
DKTH = json.load(open(chain.P(5) / "dkt/phase1/thresholds.json"))
DKI = pd.read_csv(chain.P(5) / f"dkt/phase2/results/interaction_{SRC}_dkt_P2.csv"); DKI = DKI[DKI.region == "Whole brain"]
dk_row = lambda ct, m: DKI[(DKI.contrast == ct) & (DKI.measure == m)].iloc[0]
dkt_mdrd_neg = all(dk_row(ct, m).I_delta < 0 for ct in CT for m in ("MD", "RD"))
dkt_perm = [(ct, m) for ct in CT for m in MEAS4 if dk_row(ct, m).I_delta_p < 0.05]
DKA = pd.read_csv(chain.P(5) / f"dkt/phase3/results/A_core_coverage_{SRC}_dkt.csv")
DKB = pd.read_csv(chain.P(5) / f"dkt/phase3/results/B_controls_only_split_{SRC}_dkt.csv"); DKB = DKB[DKB.condition == "P2"].set_index("contrast")
dkt_core_pooled = int(DKA[(DKA.condition == "P0") & (DKA.core == "all participants")].core_size.iloc[0])
dkt_core_half = int(round(float(DKB.core_size_median.iloc[0])))
dkt_lower = [ct for ct in ("CN-AD", "MCI-AD", "CN-MCI") if DKB.loc[ct, "delta_median"] > 0 and DKB.loc[ct, "share_p_below_05"] >= 0.5]
dkt_notlower = [ct for ct in ("CN-AD", "MCI-AD", "CN-MCI") if ct not in dkt_lower]
# thresholds of the exception rule (cores recomputed in the primary sample) and streamline-count weights
D3 = pd.read_csv(P3 / f"D_thresholds_{SRC}.csv"); D3 = D3[(D3.condition == "P2") & (D3.core_defined_in == "all participants")]
thr = {float(sd): D3[(D3.sd == sd) & (D3.contrast == "CN-MCI")].iloc[0] for sd in sorted(D3.sd.unique())}
thr_sig = [sd for sd in thr if sd != 3.0 and thr[sd].p < 0.05]
ECNT = cond(pd.read_csv(chain.P(5) / "aal3_count/phase1/effects_long.csv"))
cnt_cov = eff("C2", "COV|core|coverage", "CN-MCI", ECNT)
# the primary-sample core (recomputed in the 603), the adjustments for overall connectivity and the matched-edge null
A3C = pd.read_csv(P3 / f"A_core_coverage_{SRC}.csv")
core_p2 = A3C[(A3C.condition == "P2") & (A3C.core == "all participants")].set_index("contrast"); core_p2_n = int(core_p2.core_size.iloc[0])
FAJ0 = pd.read_csv(P3 / f"F_connectivity_adjusted_{SRC}.csv"); FAJ0 = FAJ0[(FAJ0.condition == "P0") & FAJ0.adjustment.str.startswith("+ edge")].set_index("contrast")
cov_adj_gone0 = all(FAJ0.loc[ct, "p"] >= 0.05 for ct in CT)
cov_adj_gone2 = all(FAJ.loc[ct, "p"] >= 0.05 for ct in CT if core_p2.loc[ct, "p"] < 0.05)
CSH = pd.read_csv(P3 / f"C_split_half_{SRC}.csv").set_index(["condition", "sample"])
DIST3 = np.load(P3 / f"distributions_{SRC}.npz")
p_less = {ct: float((DIST3[f"E__P2__{ct}"] <= float(DIST3[f"Eobs__P2__{ct}"][0])).mean()) for ct in CT}
n_null = len(DIST3["E__P2__CN-MCI"])
core_smaller = [ct for ct in CT if p_less[ct] < 0.05]
core_larger = [ct for ct in CT if EM.loc[ct, "p_abs_greater"] < 0.05]
# per-network exception burden and strength (pooled, unadjusted): directions of the significant cells
BUR = pd.read_csv(chain.aroot() / "19_network_analysis/functional/network_exception_range_stats.csv")
PRE = {"CN-MCI": "cn_mci", "CN-AD": "cn_ad", "MCI-AD": "mci_ad"}
bur_dir = {ct: (int(((BUR[f"{p_}_bm_q"] < 0.05) & (BUR[f"{p_}_cliffs_delta"] < 0)).sum()), int(((BUR[f"{p_}_bm_q"] < 0.05) & (BUR[f"{p_}_cliffs_delta"] > 0)).sum()))
           for ct, p_ in PRE.items()}                     # (higher, lower) in the later group
_srb = BUR[BUR.measure == "SRexc-Burden"]
sr_bur_low = sum(int(((_srb[f"{p_}_bm_q"] < 0.05) & (_srb[f"{p_}_cliffs_delta"] > 0)).sum()) for p_ in PRE.values())
sr_bur_high = sum(int(((_srb[f"{p_}_bm_q"] < 0.05) & (_srb[f"{p_}_cliffs_delta"] < 0)).sum()) for p_ in PRE.values())
bur_n = f"CN {int(BUR.n_CN.max())}, MCI {int(BUR.n_MCI.max())}, AD {int(BUR.n_AD.max())}"
# the earlier analysis (mixed-route connectomes, pooled n = 530): its short-minus-long values and its leading effects
SPUB = pd.read_csv(U / "phase1/sr_lr_summary.csv"); SPUB = SPUB[SPUB.condition.astype(str).str.startswith("C0 ")]
pubsr = lambda kind, ct: SPUB[(SPUB.kind == kind) & (SPUB.contrast == ct)].iloc[0]
KEP = pd.read_csv(chain.P(1) / "tables/key_effects.csv"); KEP = KEP[KEP.condition == "Published"].set_index("effect")
dmn_pub = float(KEP.loc["DMN FA, MCI–AD", "delta"]); fp_pub = (float(KEP.loc["Frontoparietal SRexc-AxD, MCI–AD", "delta"]), float(KEP.loc["Frontoparietal SRexc-AxD, MCI–AD", "q"]))
fa_c0, fa_c1 = int(F1C.loc["C0", "FA CN-AD"]), int(F1C.loc["C1", "FA CN-AD"])
dmn0, dmn1, dmn2 = eff("C0", "WB|DMN|FA", "MCI-AD"), eff("C1", "WB|DMN|FA", "MCI-AD"), eff("C2", "WB|DMN|FA", "MCI-AD")
# fix round 4: the discussion's FA comparison of samples, and what atrophy and lesion adjustment (C5) does to FA within ADNI-3
_fa_samp = fa_c0 > fa_ad and sig(dmn0[1]) and not sig(dmn2[1]) and fa_c1 <= fa_ad and not sig(dmn1[1])
_c5w, _c5d = fa_by.get("C5", fa_ad) > fa_ad, sig(dmn5[1]) and not sig(dmn2[1])
fa5_disc = (("After atrophy and lesion adjustment, however, "
             + lst(([f"FA separated CN from AD in {nets_word(fa_by['C5'])} networks"] if _c5w else [])
                   + ([f"DMN FA separated MCI from AD ({de('WB|DMN|FA', 'MCI-AD', 'C5')}; {n_of('C5', 'MCI-AD', f='WB|DMN|FA')})"
                       + (f", which did not hold without the flagged sessions ({de('WB|DMN|FA', 'MCI-AD', 'C5', EF)}; "
                          f"{n_of('C5', 'MCI-AD', df=EF, f='WB|DMN|FA')})"
                          if np.isfinite(dmn5f[1]) and not sig(dmn5f[1]) else ", also without the flagged sessions" if sig(dmn5f[1]) else "")]
                      if _c5d else []))
             + ". ") if _c5w or _c5d else "")
pub_lead = pubsr("TR", "CN-MCI"); pub_short = [ct for ct in ("CN-AD", "MCI-AD") if pubsr("TR", ct).ci_lo > 0]
c0_short = [ct for ct in ("CN-AD", "MCI-AD") if srlr("C0", "TR", ct).ci_lo > 0]
# prediction: unrounded gains, single families, the flagged-out repeat and a Bonferroni-level check
PRIMARY_T = ("cdrsb", "adas13", "phc_mem", "phc_exf")
G4 = {t: comp(t, "C+Dx+F1-4", "C+Dx") for t in TN}; G4M = {t: comp(t, "C+F1-4", "C", g="MCI") for t in TN}
gain_pos_u = [t for t in TN if G4[t] is not None and G4[t].diff_lo > 0]
mci_pos_u = [t for t in TN if G4M[t] is not None and G4M[t].diff_lo > 0]
G4F = {t: comp(t, "C+Dx+F1-4", "C+Dx", df=C4F) for t in TN}; G4MF = {t: comp(t, "C+F1-4", "C", g="MCI", df=C4F) for t in TN}
gain_new_f = [t for t in TN if G4F[t] is not None and G4F[t].diff_lo > 0 and t not in gain_pos_u]
gain_lost_f = [t for t in gain_pos_u if G4F[t] is not None and not G4F[t].diff_lo > 0]
mci_new_f = [t for t in TN if G4MF[t] is not None and G4MF[t].diff_lo > 0 and t not in mci_pos_u]
B3F = pd.read_csv(FR / f"phase3/results/B_controls_only_split_{SRC}.csv"); B3F = B3F[B3F.condition == "P2"].set_index("contrast")
b3_flip = [ct for ct in CT if (B3.loc[ct, "share_p_below_05"] >= 0.5) != (B3F.loc[ct, "share_p_below_05"] >= 0.5)]
FAMN = {"C+Dx+F2": "short- and long-range measures", "C+Dx+F1": "whole-brain measures", "C+Dx+F4": "exception architecture",
        "C+Dx+F3": "exception-edge measures"}
fam_alone = {m: [t for t in TN if (r := comp(t, m, "C+Dx")) is not None and r.diff_lo > 0] for m in FAMN}
_g = lambda t, m="C+Dx+F1-4", b="C+Dx", g="all", df=C4: (lambda r: ci2(r["diff"], r.diff_lo, r.diff_hi))(comp(t, m, b, g, df))
OOF = np.load(chain.P(4) / "results/oof_predictions.npz", allow_pickle=True)
P4D = pd.read_csv(chain.P(4) / "p4_data.csv", index_col=0)
BONF_LEVEL = 1 - 0.05 / len(PRIMARY_T)                    # Bonferroni for the four primary outcomes: 98.75% intervals


def _r2(y, p): return 1 - ((y - p) ** 2).sum(-1) / ((y - y.mean(-1, keepdims=True)) ** 2).sum(-1)


BONF = {}
for t in PRIMARY_T:
    k_ = f"primary|{t}|all|"
    if k_ + "y" not in OOF.files: continue
    y_ = OOF[k_ + "y"].astype(float); pa_, pb_ = OOF[k_ + "C+Dx+F1-4"], OOF[k_ + "C+Dx"]
    gg_ = P4D.loc[OOF[k_ + "ids"], "group"].values; rng_ = np.random.default_rng(7); grp_ = [np.flatnonzero(gg_ == s) for s in np.unique(gg_)]
    I_ = np.stack([np.concatenate([rng_.choice(x, len(x)) for x in grp_]) for _ in range(10000)])
    dd_ = _r2(y_[I_], pa_[I_]) - _r2(y_[I_], pb_[I_])
    BONF[t] = tuple(float(x) for x in np.percentile(dd_, [50 * (1 - BONF_LEVEL), 100 - 50 * (1 - BONF_LEVEL)]))
bonf_zero = [t for t in gain_pos_u if t in BONF and not BONF[t][0] > 0]
bonf_held = [t for t in gain_pos_u if t in BONF and BONF[t][0] > 0]
# scores: lags and n per group (primary sample)
# iteration 5: scores.csv's n also counts the participants without a diagnosis at the scan (they are in p4_data.csv for the label-free
# reference set, but in no model), so n is taken as CN + MCI + AD, the n of the models (checked against comparisons.csv by nsc)
_scn5 = lambda d: d.assign(n_incl_nodx=d.n, n=d.CN + d.MCI + d.AD)
SCO = _scn5(pd.read_csv(chain.P(4) / "tables/scores.csv")); SCO = SCO[SCO.Sample == "ADNI-3"]
SCN = {"cdrsb": "CDR-SB", "adas13": "ADAS-Cog 13", "phc_mem": "Memory (PHC)", "phc_exf": "Executive (PHC)", "mmse": "MMSE", "faq": "FAQ"}
sc_n = {t: SCO[SCO.Score == SCN[t]].iloc[0] for t in TN}
_lagf = lambda v: (f"{v:.1f}".rstrip("0").rstrip(".") if float(v) % 1 else str(int(v)))      # 8.5 stays 8.5, 7.0 prints 7
# medians from the participant-level lags (the chain's table rounds 8.5 half-to-even to 8): primary sample, scores within 180 days
_P4L = P4D[(P4D.phase == "ADNI-3") & P4D.group.isin(["CN", "MCI", "AD"])]     # iteration 5: participants with a diagnosis at the scan
_lags = [float(_P4L.loc[_P4L[t].notna(), t + "_lag"].median()) for t in TN]
lag_lo, lag_hi = _lagf(min(_lags)), _lagf(max(_lags))
# ------------------------------------------------------------------ fix round 2 (6 Nov): prediction without the flagged sessions and in the
# pooled sample, the streamline-count core, the DKT region-to-network rule and the figure legends; all read from the chain's tables
SC_ALL = _scn5(pd.read_csv(chain.P(4) / "tables/scores.csv")); SC_FL = _scn5(pd.read_csv(FR / "phase4/tables/scores.csv"))


def nsc(t, sample="ADNI-3", df=SC_ALL, n=None):
    """'CN 309, MCI 204, AD 56': n per group of one score's prediction sample (scores.csv), checked against the comparison's n"""
    r = df[(df.Score == SCN[t]) & (df.Sample == sample)].iloc[0]
    if n is not None and int(r.n) != int(n):
        raise SystemExit(f"n of {SCN[t]} ({sample}) in scores.csv is {int(r.n)}; the comparison's n is {int(n)}")
    return f"CN {int(r.CN)}, MCI {int(r.MCI)}, AD {int(r.AD)}"


def scores_word(ts):
    """'none', one or two score names, or 'three of the six scores'"""
    return "none" if not ts else lst(TN[t] for t in ts) if len(ts) <= 2 else f"{nets_word(len(ts))} of the {nets_word(len(TN))} scores"


_cn = lambda r, t, sample="ADNI-3", df=SC_ALL: f"{ci2(r['diff'], r.diff_lo, r.diff_hi)}; {nsc(t, sample, df, r.n)}"
_cnp = lambda r, t, sample="ADNI-3", df=SC_ALL: f"{sg(r['diff'])} (95% CI {sgb(r.diff_lo)} to {sgb(r.diff_hi)}; {nsc(t, sample, df, r.n)})"
_posx = lambda t, a, b, df=C4, s="primary": (r := comp(t, a, b, df=df, sample=s)) is not None and r.diff_lo > 0
fam_alone_f = {m: [t for t in TN if _posx(t, m, "C+Dx", C4F)] for m in FAMN}           # each family alone over diagnosis, flagged out
fam_chg_f = [m for m in FAMN if set(fam_alone_f[m]) != set(fam_alone[m])]
nest_p = [t for t in TN if _posx(t, "C+F1-3", "C+F1-2") or _posx(t, "C+F1-4", "C+F1-3")]                  # nested, without diagnosis
nest_f = [t for t in TN if _posx(t, "C+F1-3", "C+F1-2", C4F) or _posx(t, "C+F1-4", "C+F1-3", C4F)]
nestdx_p = [t for t in TN if _posx(t, "C+Dx+F1-3", "C+Dx+F1-2") or _posx(t, "C+Dx+F1-4", "C+Dx+F1-3")]  # nested, with diagnosis
nestdx_f = [t for t in TN if _posx(t, "C+Dx+F1-3", "C+Dx+F1-2", C4F) or _posx(t, "C+Dx+F1-4", "C+Dx+F1-3", C4F)]
G4P = {t: comp(t, "C+Dx+F1-4", "C+Dx", sample="pooled") for t in TN}                        # the key comparison, pooled sample
pool_pos = [t for t in TN if G4P[t] is not None and G4P[t].diff_lo > 0]
pool_lost = [t for t in gain_pos_u if t not in pool_pos]
# the streamline-count core (Phase 5): its size and the participants it was defined in
CNT_TH = json.load(open(chain.P(5) / "aal3_count/phase1/thresholds.json"))
cnt_core_n, cnt_core_def = int(CNT_TH["core_edges"]), int(CNT_TH["n_cohort"])
cnt_n = n_of("C2", "CN-MCI", df=ECNT, f="COV|core|coverage")                                 # n of its primary-sample coverage contrast
# iteration 5: thresholds.json holds the label-free core (all participants not enrolled with SMC), numbers.json's count_core the core of
# Phase 3's pooled condition, which on labels at scan is defined in the participants with a diagnosis at the scan: the two may differ
# (iteration 4: one sample, one number); each is reported with the sample it was defined in
cnt_core_p0 = int(N["count_core"])
if cnt_core_def != N_COHORT:
    raise SystemExit(f"streamline-count core defined in {cnt_core_def} participants, not the {N_COHORT} of the label-free cohort")
# DKT regions: the network with the largest share of the region's voxels in the AAL3 network map, or that of the same AAL3 structure
DKM = pd.read_csv(chain.dkt_map())
_dko = DKM[DKM.rule != "same structure in AAL3"]; _dks = DKM[DKM.name.str.startswith(("Left-", "Right-"))]
dkt_under_half, dkt_same, dkt_nsub = int((_dko.share.astype(float) < 0.5).sum()), int((_dks.rule == "same structure in AAL3").sum()), len(_dks)
if int((DKM.rule == "same structure in AAL3").sum()) != dkt_same:
    raise SystemExit("a DKT region outside the subcortical structures takes the network of an AAL3 structure; the methods text does not say so")
# figure captions: the Phase 6 legends (it4_p6.py writes them before the manuscript is built); a missing file or figure stops the build
# iteration 5: the Phase 6 figures redrawn on labels at scan (*_it5.png) and their legends (figure_legends_it5.json, same schema as
# iteration 4's), in the iteration-5 Phase 6 folder chain.P(6)
FIG_PNGS = ["fig_ms1_design_it5.png", "fig_ms2_heatmap_it5.png", "fig_ms3_brain_it5.png", "fig_ms4_length_it5.png",
            "fig_ms5_srlr_it5.png", "fig_ms6_prediction_it5.png"]
_FLJ = chain.P(6) / "figure_legends_it5.json"
DRYRUN = os.environ.get("IT5_MS_DRYRUN", "") == "1" and __name__ != "__main__"     # text development only: never writes the edit lists
if DRYRUN and not _FLJ.is_file():
    FIGLEG = {p: {"title": f"Figure {k}. [legend not yet drawn]", "legend": "[dry run]"} for k, p in enumerate(FIG_PNGS, 1)}
elif not _FLJ.is_file():
    raise SystemExit(f"FIGURE LEGENDS MISSING: {_FLJ} (written by the iteration-5 Phase 6 builder, which must run before the manuscript)")
else:
    FIGLEG = json.load(open(_FLJ))
_fl_bad = [p for k, p in enumerate(FIG_PNGS, 1) if not (chain.P(6) / p).is_file() or not isinstance(FIGLEG.get(p), dict)
           or not str(FIGLEG[p].get("title", "")).startswith(f"Figure {k}.") or not str(FIGLEG[p].get("legend", "")).strip()]
if _fl_bad and not DRYRUN:
    raise SystemExit(f"FIGURE LEGENDS: figure, numbered title or legend missing for {_fl_bad} ({_FLJ})")
FIGNEW = {p: f"{FIGLEG[p]['title'].strip()} {FIGLEG[p]['legend'].strip()}" for p in FIG_PNGS}
# cohort table: education and the primary sample's demographics; microstructure coverage of the sessions analysed
QCk = QC.reindex(COV.index)
KEEP = COV[(QCk.qc_fail == 0) & COV.group.isin(list(G3))]
msd = lambda x: f"{x.mean():.1f} ({x.std():.1f})"
fem = lambda d: f"{int(d.female.sum())} ({100 * d.female.mean():.1f})"
kw = lambda d, col: float(stats.kruskal(*[d[d.group == g][col].dropna() for g in G3]).pvalue)
chi = lambda d: float(stats.chi2_contingency(pd.crosstab(d.group, d.female))[1])
T1 = {"edu": [msd(KEEP[KEEP.group == g].education) for g in G3] + [msd(KEEP.education)],
      "age_p": [msd(PRIM[PRIM.group == g].age) for g in G3] + [msd(PRIM.age)],
      "fem_p": [fem(PRIM[PRIM.group == g]) for g in G3] + [fem(PRIM)],
      "edu_p": [msd(PRIM[PRIM.group == g].education) for g in G3] + [msd(PRIM.education)]}
T1P = {"edu": kw(KEEP, "education"), "age_p": kw(PRIM, "age"), "sex_p": chi(PRIM), "edu_p": kw(PRIM, "education")}
mdc = QC.loc[QC.qc_fail == 0, "md_coverage"].astype(float); mdc_full = int((mdc >= 1 - 1e-9).sum()); mdc_min = float(mdc.min())
amy = COV[COV.amyloid_pos.notna() & COV.centiloid.notna()]
amy_neg_max, amy_pos_min = float(amy[amy.amyloid_pos == 0].centiloid.max()), float(amy[amy.amyloid_pos == 1].centiloid.min())
# class boundaries at ten and three million streamlines (CN quartiles of the distances of edges present in CN)
_qk = lambda d: next(v for k, v in d.items() if k.startswith("Quartiles"))
q10 = _qk(json.load(open(chain.P(2) / f"tables/notes_{SRC}.json"))["P2"]["schemes"])
q3m = [float("nan"), float("nan")]           # three million streamlines: not re-run on labels at scan
# Table 5: the core edges, most frequent first (frequency over the participants the core was defined in); ties in index order
MPN = pd.read_csv(chain.aroot() / "19_network_analysis/network_mapping_used.csv").set_index("matrix_idx")
_th = pd.read_csv(chain.aroot() / "17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
NICE5 = {"DorsalAttention": "Dorsal attention", "Salience_VAN": "Salience/VAN", "Salience/VAN": "Salience/VAN"}
_k10s = k10.assign(freq=k10f).sort_values(["freq", "i", "j"], ascending=[False, True, True])
T5 = [[f"{MPN.loc[int(r.i), 'atlas_label']} – {MPN.loc[int(r.j), 'atlas_label']}", f"{NICE5.get(r.net_i, r.net_i)}–{NICE5.get(r.net_j, r.net_j)}",
       "SR" if r.median_length_mm <= float(_th.short_max_mm) else ("LR" if r.median_length_mm > float(_th.long_min_mm) else "MR"),
       f"{r.median_length_mm:.1f}", f"{100 * r.freq:.1f}"] for r in _k10s.itertuples()]
n_t5 = n_core_all if 10 < n_core_all <= 20 else 10
T5 = T5[:n_t5]
# exception cells: n of the participants with limbic long-range exceptions (Table 4 note)
EXN = n_of("C2", f="EX|Limbic|LRexc-RD")
# all edges: the short-minus-long interval in every analysis of Figure 5 and the other controls
TR_CTRL = ("C0", "C1", "C3", "C4", "C5", "C6", "C7", "C8")
tr_all_zero = all(srlr(c, "TR", ct) is None or not excl(srlr(c, "TR", ct).ci_lo, srlr(c, "TR", ct).ci_hi) for c in TR_CTRL for ct in CT)
tr_dkt_zero = all(srlr("C2", "TR", ct, SDK) is None or not excl(srlr("C2", "TR", ct, SDK).ci_lo, srlr("C2", "TR", ct, SDK).ci_hi) for ct in CT)
FX = CU[CU.scheme.str.startswith("Fixed")]
fx_short = [r for r in FX.itertuples() if r.lo > 0]
# intervals over all edges that include zero by less than 0.002 (the pooled sample; Figure 5's legend shows how a bootstrap draw moves them)
tr_near = {}
for c in TR_CTRL:
    for ct in CT:
        r = srlr(c, "TR", ct)
        if r is not None and not excl(r.ci_lo, r.ci_hi) and min(abs(r.ci_lo), abs(r.ci_hi)) < 0.002:
            tr_near.setdefault(c, []).append(ct)
tr_near_txt = "".join(f" {cap1(CL[c])}, the {lst(VS[ct] for ct in cts)} interval{'s' if len(cts) > 1 else ''} only just included zero ("
                      + "; ".join(cin(srlr(c, "TR", ct)) for ct in cts) + ")." for c, cts in tr_near.items())
# fix round 4: a near-zero interval is checked against the other bootstrap draws of the same statistic on the same participants (the quartile
# row of Supplementary Table S31, Phase 2's pooled sample; the quality-controlled pooled condition C0q of Fig. 5's legend, when the contrast's
# participants are the same), the tercile boundaries and the flagged-out repeat; where one of them excludes zero the contrast is called
# borderline, with the direction of its difference
CU0 = pd.read_csv(chain.P(2) / f"tables/cutoffs_{SRC}.csv"); CU0 = CU0[CU0.condition == "P0"]
N2P0 = json.load(open(chain.P(2) / f"tables/notes_{SRC}.json"))["P0"]["n"]
_cu0 = lambda sch, ct: (lambda x: x.iloc[0] if len(x) else None)(CU0[CU0.scheme.str.startswith(sch) & (CU0.contrast == ct)])
_ng = lambda r: (int(r.n_first), int(r.n_second))


def tr_alt(c, ct):
    """[(kind, text, excludes zero)]: the other draws ('draw': same participants, same difference) and checks of an all-edge interval"""
    r0, out = srlr(c, "TR", ct), []
    a, b = ct.split("-")
    same_d = lambda d: f"{d:.3f}" == f"{r0['diff']:.3f}"
    if c == "C0":
        q = _cu0("Quartiles", ct)
        if q is not None and (int(N2P0[a]), int(N2P0[b])) == _ng(r0):
            out.append(("draw" if same_d(q["diff"]) else "check", f"{sgb(q.lo)} to {sgb(q.hi)} in Supplementary Table S31" if same_d(q["diff"]) else
                        f"in Supplementary Table S31 ({ci2(q['diff'], q.lo, q.hi)})", excl(q.lo, q.hi)))
        rq = srlr("C0q", "TR", ct)
        if rq is not None and _ng(rq) == _ng(r0) and same_d(rq["diff"]):
            out.append(("draw", f"{sgb(rq.ci_lo)} to {sgb(rq.ci_hi)} in the draw without the session excluded at quality control, Fig. 5 legend",
                        excl(rq.ci_lo, rq.ci_hi)))
        t = _cu0("Terciles", ct)
        if t is not None:
            out.append(("check", f"with terciles ({ci2(t['diff'], t.lo, t.hi)}; Supplementary Table S31)", excl(t.lo, t.hi)))
    rf = srlr(c, "TR", ct, SF)
    if rf is not None:
        out.append(("check", f"without the flagged sessions ({ci2(rf['diff'], rf.ci_lo, rf.ci_hi)}; {n_sr(rf)})", excl(rf.ci_lo, rf.ci_hi)))
    return out


tr_border, tr_near_txt_ms = [], ""
b, draws, checks = "", [], []     # iteration 5: loop names of iteration 4 kept at module level even when the loop body does not run
for c, cts in tr_near.items():
    only = []
    for ct in cts:
        r0, ex_ = srlr(c, "TR", ct), [x for x in tr_alt(c, ct) if x[2]]
        if not ex_:
            only.append(ct); continue
        tr_border.append((c, ct)); a, b = ct.split("-")
        draws, checks = [x[1] for x in ex_ if x[0] == "draw"], [x[1] for x in ex_ if x[0] == "check"]
        tr_near_txt_ms += (f" {'The pooled ' if c == 'C0' else cap1(CL[c]) + ', the '}{VS[ct]} interval was borderline ({cin(r0)}), with slightly "
                           f"larger effects on {'long' if r0['diff'] < 0 else 'short'}-range edges: it excluded zero "
                           + lst(([f"in {count_word(len(draws), 'other bootstrap draw')} on the same {a} and {b} participants ("
                                   + "; ".join(draws) + ")"] if draws else []) + checks) + ".")
    if only:
        tr_near_txt_ms += (f" {'The pooled ' if c == 'C0' else cap1(CL[c]) + ', the '}{lst(VS[ct] for ct in only)} interval{'s' if len(only) > 1 else ''} "
                           f"only just included zero (" + "; ".join(cin(srlr(c, "TR", ct)) for ct in only) + ").")

# ------------------------------------------------------------------ iteration 5: facts for the sentences that held only with enrolment groups
N_DX = int(N["pooled_n"])                        # pooled sample: passed quality control and a diagnosis at the scan (656)
# long-range exceptions: the contrasts whose interval excludes zero firmly, and those only just or not across bootstrap seeds
SEEDFRAG_EX = [ct for ct in CT if (1, "primary (C2)", f"F3 SR−LR, exceptions, {ct.replace('-', '–')}") in it5_set.SEED_FRAGILE]
ex_long_firm = [ct for ct in ex_long if ct not in SEEDFRAG_EX and not near_ci(EX2[ct].ci_lo, EX2[ct].ci_hi)]
ex_long_frag = [ct for ct in ex_long if ct not in ex_long_firm]
ex_frag_txt = ("; ".join(f"for {VS[ct]} the interval only just excluded zero ({cin(EX2[ct])}: its upper limit lies within 0.005 of zero"
                         + (", and with other bootstrap seeds it fell on either side of zero" if ct in SEEDFRAG_EX else "") + ")" for ct in ex_long_frag))
len_little = tr_equal and not long_lead_early and not wb_perm_qok        # (iteration 5: see wb_perm_q above)
# core coverage: the evidence for lower coverage in AD (any of the three analyses) and the controls under which the pooled-core contrast
# reaches q < 0.05 when it does not in the primary analysis
cov_ctrl_sig = [c for c in EXC_CTRL if c != "C0" and np.isfinite(cov_ad[c][1]) and sig(cov_ad[c][1])] if "CN-AD" not in cov_sig else []
cov_ad_lower = ("CN-AD" in cov_sig or B3.loc["CN-AD", "share_p_below_05"] >= 0.5 or core_p2.loc["CN-AD", "p"] < 0.05)
cov_follow = cov_ad_lower and cov_adj_gone2 and cov_adj_gone0 and all(FAJ.loc[ct, "p"] >= 0.05 for ct in CT)
# prediction: the gain over covariates alone (the connectome's own information), the permutation test over diagnosis, the range of
# the key gains, and the within-MCI comparisons whose interval lies below zero
GCV = {t: comp(t, "C+F1-4", "C") for t in TN}
conn_cov_pos = [t for t in TN if GCV[t] is not None and GCV[t].diff_lo > 0]
perm_dx = [t for t in TN if G4[t] is not None and np.isfinite(G4[t].perm_p) and G4[t].perm_p < 0.05]
g4_rng = (min(float(G4[t]["diff"]) for t in PRIMARY_T), max(float(G4[t]["diff"]) for t in PRIMARY_T))
g4_rng6 = (min(float(G4[t]["diff"]) for t in TN), max(float(G4[t]["diff"]) for t in TN))
mci_below = [t for t in TN if G4M[t] is not None and G4M[t].diff_hi < 0]
mci_above = mci_pos_u
gain_pool_none = not pool_pos and not gain_pos_u and not any(G4F[t] is not None and G4F[t].diff_lo > 0 for t in TN)
# DMN FA in MCI versus AD without the flagged sessions (the primary result may not hold there)
dmn2f = eff("C2", "WB|DMN|FA", "MCI-AD", EF)

# ------------------------------------------------------------------ ops
ops = []
strike = lambda f: ops.append({"op": "strike_para", "find": f})
si = lambda f, new: ops.append({"op": "strike_insert", "find": f, "new": [["blue", new]]})
todo = lambda f, new: ops.append({"op": "insert_after", "find": f, "new": [["todo", new]]})


def chain_(after, texts):
    prev, exact = after, False
    for t in texts:
        ops.append({"op": "new_para_after", "find": prev, "exact": exact, "new": [["blue", t]]})
        prev, exact = t.strip(), True


def row(first, cells, second=None):
    o = {"op": "table_row_strike", "first_cell": first, "cells": cells}
    if second: o["second_cell"] = second
    ops.append(o)


# ======================================================== front matter
si("Length-dependent disruption of the structural connectome across the Alzheimer's disease spectrum",
   "Connection length, white-matter diffusivity and a shared exception core across the Alzheimer's disease spectrum")
si("Tract length and connectome disruption in Alzheimer's disease", "Connection length and diffusivity in Alzheimer's disease")
si("9 figures and 7 tables in the main text", "6 figures and 7 tables in the main text")
# the abstract and main-text word counts are recounted from the finished text by it4_ms_post.py

# ======================================================== abstract
len_sent = ("Short- and long-range connections were affected alike, with no crossover between them" if tr_equal and not long_lead_early else
            "Short- and long-range effects differed by contrast")
ex_sent = (f"; among exception edges, long-range exceptions were more affected in {lst(VS[c] for c in ex_long)}" if ex_long else "")
cov_sent = (f"A core of {N['core_n']} exception edges recurred across participants; its lower coverage in AD "
            + ("reflected lower overall connectivity." if cov_adj_gone else "did not depend on overall connectivity.")) if "CN-AD" in cov_sig else \
           f"A core of {N['core_n']} exception edges recurred across participants without a difference in coverage between groups."
cog_sent = (f"Connectome measures added modestly to diagnosis for {lst(TN[t] for t in gain_pos)}." if gain_pos else
            "Connectome measures did not add to diagnosis in explaining cognitive scores.")
# the revised sentences of the abstract (fix round): qualifiers computed from the controls
# iteration 5: 'depended little' needs every short-minus-long interval to include zero and no whole-brain slope to survive correction
# across the 12 permutation tests (one uncorrected p < 0.05 is reported in the Results with its q)
len_sent_ms = ("Effects depended little on connection length, with no crossover between short- and long-range connections"
               if len_little else "Effects differed between short- and long-range connections")
# fix round 4: six confound controls (C0, the pooled sample, is not one); the abstract has no room to name them (200 words), the discussion does
# iteration 5: only the contrasts whose interval excludes zero firmly (not near the cut-off, stable across seeds) are named here
ex_sent_ms = ((f"; long-range exceptions were more affected in {lst(VS[c] for c in ex_long_firm)}"
               + (f", though not under {WORD.get(len(ex_zero6), len(ex_zero6))} of {WORD.get(ex_nctrl6, ex_nctrl6)} confound controls" if ex_zero6 else
                  " in the primary analysis and under every confound control"))
              if ex_long_firm else "")
# iteration 5: with labels at scan the pooled-core coverage contrast CN-AD may miss q < 0.05 while the controls-only and primary-sample cores
# still show lower coverage in AD; the sentence then says only what every analysis agrees on (it follows overall connectivity)
cov_sent_ms = ((f"A core of {N['core_n']} exception edges recurred across participants; its lower coverage in AD "
                + ("went with lower overall connectivity." if cov_adj_gone and cov_adj_gone2 and cov_adj_gone0 else "did not depend on overall connectivity."))
               if "CN-AD" in cov_sig else
               f"A core of {N['core_n']} exception edges recurred across participants; its coverage differences followed overall "
               f"connectivity." if cov_follow else
               f"A core of {N['core_n']} exception edges recurred across participants; its coverage was lower in AD in some analyses." if cov_ad_lower else
               f"A core of {N['core_n']} exception edges recurred across participants without a difference in coverage between groups.")
# the 95% interval is the prespecified criterion; the Bonferroni-level interval is a stated sensitivity analysis of it
# iteration 5: the diagnosis at the scan is made at the same visit from the same testing, so a gain over it that includes zero means
# that the connectome adds little beyond it (partly circular), not that it carries no information
cog_sent_ms = ((f"Connectome measures added small gains to diagnosis for {lst(TN[t] for t in gain_pos_u)}"
                + (", which did not survive Bonferroni correction." if bonf_zero and not bonf_held else
                   f"; only the gain for {lst(TN[t] for t in bonf_held)} survived Bonferroni correction." if bonf_zero else "."))
               if gain_pos_u else
               # (the abstract has 200 words: the reason for 'partly circular' is given in the Methods and the Discussion)
               "Connectome measures added little to the same-visit diagnosis in explaining cognitive scores, a partly circular comparison.")
lim_sent_ms = (f"{d2(abs(eff('C2', 'WB|Limbic|MD', 'CN-MCI')[0]))} in MCI, {d2(abs(eff('C2', 'WB|Limbic|MD', 'CN-AD')[0]))} in AD")
# the network lead (MD and RD, by a few thousandths of δ) is reported in the Results with its margin, not in the abstract
ABS = (f"Alzheimer's disease (AD) disrupts white-matter connectivity, but whether this depends on connection length, and how it relates "
       f"to cognition, is unclear. We reconstructed connectomes of {N['n_sessions']} ADNI participants with one prespecified recipe "
       f"(distortion correction, anatomically constrained tractography); {N['primary_n']} ADNI-3 participants with a diagnosis at the "
       f"scan (cognitively normal [CN] {pr['CN']}, mild cognitive impairment [MCI] {pr['MCI']}, AD {pr['AD']}) formed the "
       f"primary sample. "
       f"Diffusion measures were compared across {nets_word(NNET)} functional networks for all, short- and long-range connections and "
       f"exceptions to the exponential distance rule (EDR), adjusted for age, sex and education, with sensitivity analyses for scanner, "
       f"atrophy and white-matter lesions. "
       + ("Diffusivity was higher in MCI and AD than in CN in every network" if all_diff_early else "Diffusivity was higher in MCI and AD than in CN in most networks")
       + f" (limbic mean diffusivity, |Cliff's δ| = {lim_sent_ms})"
       + (f", and fractional anisotropy was lower in AD in {nets_word(fa_ad)} networks in the primary analysis. " if fa_ad else ". ")
       + f"{len_sent_ms}{ex_sent_ms}. {cov_sent_ms} {cog_sent_ms}")
ABS_WORDS = len(ABS.split())
strike("Alzheimer's disease (AD) disrupts white-matter connectivity, but it is unclear whether this disruption depends on connection length")
chain_("Alzheimer's disease (AD) disrupts white-matter connectivity, but it is unclear whether this disruption depends on connection length", [ABS])
si("exponential distance rule; structural connectome; tract length", "exponential distance rule; structural connectome; connection length")

# ======================================================== introduction, last paragraph
strike("We therefore analysed structural connectomes from 530 ADNI participants at three levels")
chain_("We therefore analysed structural connectomes from 530 ADNI participants at three levels", [
    f"We therefore reconstructed structural connectomes from the raw diffusion images of {N['n_sessions']} ADNI participants with one "
    f"recipe and anatomically constrained tractography, and analysed the {N_DX} who passed quality control and had an ADNI diagnosis of "
    f"CN, MCI or AD at the diffusion scan (primary sample: the {N['primary_n']} of them scanned under the ADNI-3 protocol) at three levels (all edges, "
    f"short- and long-range edges, and short- and long-range EDR exceptions) across {nets_word(NNET)} functional networks. We asked whether "
    "diffusion abnormalities depend on connection length, treated both as classes and as a continuous variable, on network or on diffusion "
    "measure across CN, MCI and AD, and whether they survive control for acquisition protocol, demographic differences, scanner, atrophy and "
    "white-matter lesions; whether exception edges form a shared core whose coverage changes across the spectrum when the core is defined "
    "without the participants being compared; and whether connectome measures explain continuous measures of cognitive severity beyond "
    "the diagnosis at the scan. The design is cross-sectional, so comparisons describe differences between clinical groups and not change within individuals."])

# ======================================================== methods: participants
a2 = N["adni2"]; n4 = {g: po[g] - pr[g] - a2[g] for g in ("CN", "MCI", "AD")}
T1["adni4"] = [str(n4[g]) for g in G3] + [str(sum(n4.values()))]
excl_grp = lst(f"{int((COV.loc[r_rules.index, 'group'] == g).sum())} {g}" for g in G3 if (COV.loc[r_rules.index, "group"] == g).sum()) if len(r_rules) else ""
_eg = sorted({str(COV.loc[r, "group"]) for r in r_rules.index if r in COV.index})
# iteration 5: a session excluded at quality control may have no diagnosis at its scan (it is then in no group)
_eg_nodx = bool(_eg) and all(g not in G3 for g in _eg)
excl_txt = ((count_word(len(r_rules), f"{_eg[0]} session") if len(_eg) == 1 and not _eg_nodx else
             f"{count_word(len(r_rules), 'session')} (no diagnosis at {'its' if len(r_rules) == 1 else 'their'} scan)" if _eg_nodx else
             f"{count_word(len(r_rules), 'session')} ({excl_grp})")
            if len(r_rules) else "no session")
# the participants with a diagnosis at the scan, by protocol (ADNI-4 split as in the Methods, M16)
_n4txt = f"{n4['CN']} CN, {n4['MCI']} MCI, {n4['AD']} AD"
si("We analysed 530 participants: 251 CN, 201 with MCI (including 15 enrolled with subjective memory concern, analysed with the MCI group) and 78 with AD (Table 1).",
   f"Diffusion MRI of {N['n_sessions']} participants (one session each) was reconstructed (Fig. 1). Diagnostic group was ADNI's diagnosis "
   f"at the visit nearest the diffusion scan (ADNIMERGE2 diagnostic summary: the nearest visit within 180 days, otherwise the diagnosis "
   f"shared by the last visit before and the first visit after the scan), not the ADNI enrolment group, which is fixed at entry "
   f"[revision note: the previous version used the enrolment group]; dementia attributed to a cause other than AD was not grouped. The "
   f"{smc} participants enrolled with subjective memory concern were not included in any group. "
   + (f"Of the other {N_COHORT}, quality control (below) excluded {excl_txt} and {nodx_n} had no usable diagnosis at the scan ("
      f"{nodx_unres} unresolved, {nodx_nonad} with dementia due to another cause), leaving {N_DX} participants with a diagnosis of CN, MCI "
      f"or AD at the scan ({POOLN}; Table 1), the pooled sample. Participants without a diagnosis at the scan were left out of every group "
      f"comparison and kept only in definitions that do not use diagnosis: the exception core used all {N_COHORT}, and every group "
      f"comparison used participants with a diagnosis at the scan." if len(r_rules) else
      f"Of the other {N_COHORT}, all passed quality control and {nodx_n} had no usable diagnosis at the scan, leaving {N_DX} participants "
      f"with a diagnosis of CN, MCI or AD at the scan ({POOLN}; Table 1), the pooled sample."))
si("Diffusion data were acquired under the ADNI-2 (n = 37; 3 CN, 1 MCI, 33 AD) (Beckett et al. 2015), ADNI-3 (n = 480) (Weiner et al. 2017) and ADNI-4 (n = 13) (Weiner et al. 2023) protocols; because ADNI-2 scans are concentrated in the AD group, protocol was examined in sensitivity analyses (below).",
   f"Of the {N_DX} participants with a diagnosis at the scan, {sum(a2.values())} were scanned under the ADNI-2 protocol "
   f"({a2['CN']} CN, {a2['MCI']} MCI, {a2['AD']} AD) (Beckett et al. 2015), {N['primary_n']} under ADNI-3 (Weiner et al. 2017) and "
   f"{sum(n4.values())} under ADNI-4 ({_n4txt}) (Weiner et al. 2023). Because ADNI-2 scans are concentrated in the AD group, the "
   f"{N['primary_n']} ADNI-3 participants with a diagnosis at the scan ({PRIMN}) formed the primary sample (the {sum(n4.values())} ADNI-4 "
   f"participants were also left out, so that one acquisition protocol was analysed), and the pooled sample was a sensitivity analysis.")
si("MMSE (Folstein et al. 1975) and global CDR (Morris 1993) scores nearest in time to the diffusion scan were available for 202 participants (median interval 1,208 days).",
   f"Cognitive scores — CDR sum of boxes (Morris 1993), the Alzheimer's Disease Assessment Scale–Cognitive subscale, 13 items (ADAS-Cog 13; "
   f"Mohs et al. 1997), MMSE (Folstein et al. 1975), the Functional Activities Questionnaire (FAQ; Pfeffer et al. 1982) and the "
   f"Alzheimer's Disease Sequencing Project (ADSP) Phenotype Harmonization Consortium memory and executive-function composites — were "
   f"taken from ADNIMERGE2 at the visit nearest the diffusion scan within 180 days; CDR sum of boxes was available for "
   f"{sum(N['cdrsb_n_primary'].values())} of the {N['primary_n']} primary participants (median interval {_lagf(N['score_lag_median'])} days). "
   # fix round 4: one source per sentence (the gapped list read as three sources of education)
   f"Years of education were taken from ADNIMERGE2. FLAIR white-matter hyperintensity volume (UC Davis) and amyloid PET status (UC "
   f"Berkeley; positive above the tracer-specific SUVR cut-off; in these data, negative scans had at most {amy_neg_max:.0f} and positive "
   f"scans at least {amy_pos_min:.0f} centiloids) were taken from the visit nearest the scan within 180 days, and medial temporal volume "
   f"was measured on the same-visit T1-weighted image (below).")

# ======================================================== methods: connectome construction + QC
strike("Connectomes were generated with the BATMAN pipeline")
# the excluded session(s) also enter two definitions (as Supplementary Table S25 says): the length-class boundaries, which are the
# quartiles over the CN of all grouped participants, and the consistently reconstructed edges (C6), defined in all grouped ADNI-3 participants
_CE = json.load(open(chain.P(1) / "consistent_edges.json"))
_kept_prim = int((chain.primary(COV).reindex(r_rules.index) == 1).sum()) if len(r_rules) else 0
# iteration 5: the excluded session has no diagnosis at its scan, so it is in no group and not among the CN that set the length-class
# boundaries; it stays in the label-free definitions: the exception core (the 671 not enrolled with SMC) and the consistently
# reconstructed edges (all ADNI-3 sessions of that cohort, whatever their diagnosis)
_coh_a3 = int(((QC.reindex(COV.index).in_cohort == 1) & (chain.primary(COV) == 1)).sum())
_also = [x for x, ok in (("the exception core", len(r_rules) > 0 and bool((QC.loc[r_rules.index, "in_cohort"] == 1).all()) and n_core_def == N_COHORT),
                         ("the length-class boundaries", len(r_rules) > 0 and "CN" in _eg and str(_th.get("source_group", "")).startswith("CN")
                          and int(_th.get("n_subjects", -1)) == N_COHORT),
                         ("the consistently reconstructed edges", _kept_prim > 0 and int(_CE.get("n_primary", -1)) == _coh_a3))
         if ok]
qc_also = f" and in the definitions of {lst(_also)}" if _also else ""
fl_txt = (f"{len(fl_cohort)} of them in a diagnostic group")
mdc_txt = (f"diffusion values (all of them in {mdc_full} of the {len(mdc)} sessions that passed quality control, and "
           f"{100 * mdc_min:.1f}% in the remaining one)" if len(mdc) - mdc_full == 1 else
           "diffusion values" if mdc_full == len(mdc) else
           f"diffusion values (all of them in {mdc_full} of the {len(mdc)} sessions that passed quality control, and at least {100 * mdc_min:.1f}% in the others)")
chain_("Connectomes were generated with the BATMAN pipeline", [
    "Diffusion data were acquired at 3 T on Siemens, Philips and GE scanners and were predominantly single-shell (b = 1000 s/mm²); "
    "ADNI-3 and -4 scans mostly had 2-mm isotropic voxels and 30–48 diffusion-weighted directions, and ADNI-2 scans mostly had 41 "
    + (f"directions, acquired at {vox2} mm and reconstructed by the scanner on a finer in-plane grid (Supplementary Table S23). "
       if vox2 else "directions (Supplementary Table S23). ")
    + "For multi-shell scans only the b = 1000 s/mm² shell was used.",
    "Every session was processed from the raw images with one recipe that was fixed, and its code signed, before the analysis, and no "
    "diagnostic information was read during processing; the recipe used MRtrix3 (Tournier et al. 2019), FSL and ANTs. Images were "
    "converted with dcm2niix (Li et al. 2016) so that the acquisition "
    "parameters described the reconstructed voxels; GE scans that the scanner had interpolated in-plane were returned to their acquired "
    "matrix. Preprocessing comprised denoising (Veraart et al. 2016), Gibbs-ringing removal (Kellner et al. 2016), susceptibility-"
    "distortion correction with a synthetic undistorted b = 0 image generated from the same-visit T1-weighted image (Synb0-DisCo; "
    "Schilling et al. 2019) and topup (Andersson et al. 2003), correction for eddy currents and head motion with outlier replacement "
    "(FSL eddy; Andersson and Sotiropoulos 2016; Andersson et al. 2016) and N4 bias-field correction (Tustison et al. 2010). A white-"
    "matter response function was estimated with the dhollander algorithm (Dhollander et al. 2016) and fibre orientation distributions "
    "(maximum harmonic order 8) by single-tissue constrained spherical deconvolution of the b = 1000 s/mm² data (Tournier et al. 2007); "
    "diffusion tensors were fitted to the same data.",
    "A T1-weighted image from the same visit as the diffusion scan was segmented with FastSurfer (Henschel et al. 2020) and aligned to "
    "the diffusion data by rigid or boundary-based registration (Greve and Fischl 2009), whichever matched white matter better. It "
    "provided the five-tissue-type image for anatomically constrained tractography and carried the AAL3 atlas (Tzourio-Mazoyer et al. "
    "2002; Rolls et al. 2020) from MNI space to diffusion space through nonlinear registration (ANTs SyN; Avants et al. 2008). Ten million "
    "streamlines were generated per session with anatomically constrained probabilistic tractography (iFOD2, Tournier et al. 2010; "
    "anatomically constrained tractography with backtracking and cropping at the grey–white matter interface, Smith et al. 2012), using "
    "dynamic seeding, an FOD amplitude threshold of 0.06, a 45° maximum angle and lengths of 10–250 mm, and were weighted with SIFT2 "
    "(Smith et al. 2015).",
    f"The 12 brainstem nuclei of AAL3 could not be delineated reliably at this resolution and were excluded, leaving 154 regions as "
    f"nodes; streamline end points were assigned to regions within 2 mm. Edge weight was the SIFT2-weighted streamline count, and edge "
    f"FA, MD, RD and AxD (Basser et al. 1994; Pierpaoli and Basser 1996; Song et al. 2002) the means of the tensor maps sampled along "
    f"the assigned streamlines, so that weight and microstructure came from the same streamlines and connected edges carried "
    f"{mdc_txt}. Regions were assigned to {nets_word(NNET)} networks by mapping AAL3 regions to the seven cortical networks of Yeo "
    f"and colleagues (Yeo et al. 2011), with subcortical and cerebellar systems added: Visual, Somatomotor, Dorsal Attention, "
    f"Salience/Ventral Attention, Limbic, Frontoparietal, Default Mode (DMN), Subcortical and Cerebellar. Each diffusion measure was "
    f"summarised for each network as the mean over all edges with at least one end in the network, so that edges between two networks "
    f"contributed to both.",
    f"Quality control. No density threshold was applied. "
    + (f"{cap1(excl_txt)} {'were' if len(r_rules) != 1 else 'was'} excluded because {'their' if len(r_rules) != 1 else 'its'} median "
       f"whole-brain MD exceeded the upper far-out fence of the cohort (Q3 + 3 × IQR, computed without diagnostic labels); "
       + (f"{'they were' if len(r_rules) != 1 else 'it was'} kept only in the definitions of {lst(_also)} (Supplementary Table S25). "
          if _eg_nodx and _also else
          f"{'they were' if len(r_rules) != 1 else 'it was'} kept only in the analyses of all {n_core_def} participants with a diagnosis "
          f"(above){qc_also} (Supplementary Table S25). ") if len(r_rules) else "")
    + f"Sessions whose white matter on the T1-weighted image overlapped poorly with FA > 0.25 (Dice below 0.65, a sign of failed "
      f"distortion correction) or that had fewer than 30 diffusion directions were flagged ({len(fl_any)} sessions, {fl_txt}; "
      f"Supplementary Table S41), and every analysis was repeated without them."])

# ======================================================== connection-length classes, exceptions, core
n_cn_coh = int(((QC.reindex(COV.index).in_cohort == 1) & (COV.group == "CN")).sum())    # CN at the scan among the 671
if str(_th.get("source_group", "")) != "CN" or int(_th.get("n_subjects", -1)) != N_COHORT:
    raise SystemExit("length-class boundaries: the tree's thresholds file is not the CN quartiles over the label-free cohort")
ops.append({"op": "strike_insert", "find": "Tract-length classes", "exact": True, "new": [["blue", "Connection-length classes"]]})
strike("Every positive edge in the control group was pooled, and the first and third quartiles of the resulting length distribution defined the class boundaries")
chain_("Every positive edge in the control group was pooled, and the first and third quartiles of the resulting length distribution defined the class boundaries", [
    f"The length of an edge was the distance between the centres of its two regions in MNI space, which is the same for every "
    f"participant, so that an edge's class could not depend on how that participant's connections were tracked. Every edge present in "
    f"a participant with a CN diagnosis at the scan ({n_cn_coh} of the {N_COHORT}) was pooled, and the first and third quartiles of the "
    f"resulting distance distribution defined the class "
    f"boundaries: short-range (SR) edges were {N['SR']} mm or shorter, long-range (LR) edges longer than {N['LR']} mm, and the remainder "
    f"were mid-range (median {N['len_q'][1]} mm). The boundaries therefore depend on which edges are reconstructed in controls ("
    f"{q10[0]:.1f} and {q10[1]:.1f} mm with ten million streamlines) [not re-run for these groups: the comparison with the first three "
    f"million streamlines]. "
    f"Because the boundaries were fixed from controls alone, every participant was referenced to the same healthy "
    f"distribution. This follows the approach of approximating the first and third quartiles of a reference length distribution (Meijer "
    f"et al. 2020; Chakraborty et al. 2025), with the control group as the reference; straight-line distances are shorter than tract "
    f"lengths, so the boundaries are not comparable with the 70 and 140 mm used for tract length in CamCAN (Chakraborty et al. 2025). "
    f"Because class boundaries are arbitrary, length dependence was also tested with length as a continuous variable and with terciles "
    f"and quintiles (below)."])
si("(edges binned by length into 30 equal-count bins of at least 120 edges each, or 13 bins in one sparse connectome)",
   "(edges binned by distance into at most 30 equal-count bins of at least 120 edges each)")
si("For each of the ten networks, SR and LR exception subsets were analysed",
   f"For each of the {nets_word(NNET)} networks, SR and LR exception subsets were analysed")
si("Edges that were exceptions in more than half of all 530 participants defined the consensus core.",
   f"Edges that were exceptions in more than half of the {n_core_def} participants not enrolled with subjective memory concern (including "
   f"the session excluded at quality control; the definition does not use diagnosis) defined the consensus core." if len(r_rules) else
   f"Edges that were exceptions in more than half of the {n_core_def} participants not enrolled with subjective memory concern (the "
   f"definition does not use diagnosis) defined the consensus core.")
ops.append({"op": "insert_after", "find": "The core was defined from the pooled cohort without reference to diagnosis.",
            "new": [["blue", " Coverage was compared between groups with Cliff's δ and Brunner–Munzel tests after the same covariate "
                              "adjustment as the other measures (below). Because the core definition uses the participants whose groups are "
                              "then compared, coverage was also tested with a core defined in a random half of the control participants and "
                              "compared between the remaining controls and the MCI and AD participants (500 random splits). Stability was "
                              "assessed by the Dice overlap of cores defined in random halves of the pooled and of the primary sample. In the "
                              "primary sample, threshold dependence (exceptions at 2.5 and 3.5 standard deviations), specificity (group "
                              "differences in core-edge strength against 1,000 sets of non-core edges matched on median strength and length) "
                              "and dependence on overall connectivity (coverage adjusted for edge density and total connection strength) "
                              "were assessed with the core recomputed from the primary participants; the last adjustment was also made for "
                              "the pooled core in the pooled sample."]]})

# ======================================================== statistical analysis
si("for tract-length and exception measures, the ten networks of each measure within a contrast; for individual core edges, the 51 edges",
   f"for length-class and exception measures, the {nets_word(NNET)} networks of each measure within a contrast; for core coverage, its "
   f"three pairwise contrasts")
si("To compare short- and long-range edges, mean |δ| across the forty network-by-measure cells (FA, MD, RD and AxD in ten networks) was computed for each range class and the two were compared across cells with a paired Wilcoxon signed-rank test.",
   f"Group comparisons in the primary sample were adjusted for age, sex and years of education by fitting each measure on diagnosis "
   f"and the covariates and removing the covariate component before computing δ and the tests. To compare short- and long-range edges, "
   f"mean |δ| across the {NCELL} network-by-measure cells was computed for each range class, and the difference was given a 95% interval "
   f"from 2,000 bootstrap resamples of participants within groups, which respects the dependence between cells. Length dependence was "
   f"also tested with edge length as a continuous variable: edges were grouped into ten bins at the deciles of control edge length, δ "
   f"was estimated in each bin, and its slope on log2 edge length (the change in effect per doubling of length, with δ signed so that "
   f"positive values indicate abnormality, so that a negative slope means a smaller effect on longer connections) was tested by "
   f"permutation of diagnosis labels (2,000 permutations), the primary test, with 95% bootstrap intervals; a linear mixed model of "
   f"standardised bin values with a diagnosis × log2 length interaction and participant-level random intercepts and slopes was fitted "
   f"as a reference analysis. Slope and interaction p values are uncorrected; where stated, Benjamini–Hochberg q is given across the 12 "
   f"tests of a region (four measures in three contrasts).")
si("The ordered trend in core coverage was assessed with Spearman's ρ. Expression of each core edge in CN and AD was compared with Welch's t-test on the binary exception indicator.", "")

# ======================================================== sensitivity -> confound control and robustness
strike("To address the imbalance of acquisition protocols across diagnostic groups, the principal contrasts were repeated")
CTRL8 = [c for c in ("C0", "C1", "C3", "C4", "C5", "C6", "C7", "C8") if c in F1C.index]     # the conditions besides the primary analysis
if len(CTRL8) != 8 or "C2" not in F1C.index:
    raise SystemExit(f"confound-control conditions in f1_network_counts.csv: {sorted(F1C.index)}; the methods text names C0-C8")
_dk_ctx = int(DKM.name.str.startswith(("lh-", "rh-")).sum())
chain_("To address the imbalance of acquisition protocols across diagnostic groups, the principal contrasts were repeated", [
    f"Confound control. Besides the primary analysis (C2), the principal contrasts were repeated under {WORD[len(CTRL8)]} conditions "
    "(Supplementary Table S26): in the pooled sample without adjustment (C0) and, within ADNI-3, without adjustment (C1); after "
    "harmonising scanner vendor with ComBat (C3; Johnson et al. 2007; Fortin et al. 2017), with diagnosis, age, sex and education "
    "protected, and separately on Siemens scanners alone (C8); in propensity-matched samples (C4; age, sex, education and vendor, "
    "separately for each contrast); after additional adjustment for medial temporal volume (hippocampus, amygdala, entorhinal and "
    "parahippocampal cortex, as a proportion of the FastSurfer brain-mask volume, from the same-visit T1-weighted image) and white-matter "
    "hyperintensity volume (C5); on network measures recomputed from the edges reconstructed in at least 90% of participants (C6; "
    "whole-brain and short- and long-range measures; exception and coverage measures do not change with this restriction, so it is not a "
    "separate test for them); and in amyloid-defined groups (C7; amyloid-negative CN, amyloid-positive MCI and AD). "
    # fix round 4: the count of confound controls that the abstract and the discussion use
    f"Exception and coverage results were therefore tested under {WORD[len(EXC_CTRL6)]} confound controls ({lst(EXC_CTRL6)}); C0 "
    f"describes the pooled sample and is not a control.",
    f"Robustness. Group comparisons, the length analyses and the exception null models were repeated with a second parcellation, the "
    f"Desikan–Killiany–Tourville (DKT) atlas from FastSurfer ({_dk_ctx} cortical and {dkt_nsub} subcortical regions; Klein and Tourville "
    f"2012), applied to the same streamlines. Each DKT region took the network with the largest share of its voxels in the AAL3 network "
    f"map (less than half of them for {dkt_under_half} regions)"
    + (f", except {dkt_same} of the {dkt_nsub} subcortical structures, which took the network of the same AAL3 structure" if dkt_same else "")
    + " (Supplementary Table S38). Group comparisons and the exception null models were also repeated with raw streamline counts and "
      "with mean edge FA in place of SIFT2 weights in the exception rule. Every analysis was repeated without the flagged sessions."])
# iteration 5: the check with the first three million streamlines of each tractogram (R4/chains/act3m) was not re-run on labels at
# scan; the Methods no longer describe it as part of this analysis and the Results say in one sentence that it was not repeated

# ======================================================== cognitive prediction
strike("The CDR was divided into three levels (0, 0.5, ≥1), with CDR 0 versus ≥0.5 as the primary binary split.")
strike("Extra Trees (Geurts et al. 2006), gradient boosting (Friedman 2001; Ke et al. 2017) and logistic regression were fitted")
chain_("Extra Trees (Geurts et al. 2006), gradient boosting (Friedman 2001; Ke et al. 2017) and logistic regression were fitted", [
    f"Four prespecified connectome feature families were used (Supplementary Table S1): whole-brain network FA and a composite "
    f"diffusivity score (DIFF, the "
    f"mean of robust-z-scored MD, RD and AxD) for the {nets_word(NNET)} networks with global RD (F1); the same network measures within "
    f"short- and long-range edges (F2); within short- and long-range exception edges (F3); and exception architecture with core coverage "
    f"(F4). Nested ridge regression models added the families in turn to age, sex and education, and to these covariates plus diagnosis "
    f"at the scan; "
    f"the key comparison was diagnosis plus connectome against diagnosis, with the covariates in both models, and each family was also "
    f"added alone to diagnosis. The same comparison was made within each diagnostic group, and the models were repeated in the pooled "
    f"sample. Primary outcomes were CDR sum of boxes, "
    f"ADAS-Cog 13 and the memory and executive composites; MMSE and FAQ were secondary. Because ADNI's diagnosis at a visit draws on "
    f"that visit's CDR and memory testing, the comparison with diagnosis is partly circular.",
    "Models were evaluated out of sample (Stone 1974) by five-fold cross-validation stratified by diagnosis, repeated 20 times with "
    "identical folds for all models, so that comparisons were paired; the ridge penalty was chosen within each training set, and "
    "imputation and scaling were fitted on training folds only (Pedregosa et al. 2011). The gain in out-of-sample R² between two models "
    # fix round 4: the test permutes the connectome features' residuals on the smaller model's predictors, not the score's residuals, so it
    # is the Smith procedure of Winkler et al. 2014 and not the Freedman–Lane test (tools/phase4/p4_engine.py)
    "was given a 95% interval from 2,000 bootstrap resamples of participants; whether the connectome carried information beyond the "
    "smaller model was also tested by permuting the residuals of the connectome features on the smaller model's predictors and adding "
    "them back to the fitted values (within diagnostic groups when diagnosis was in the model; 500 permutations; the Smith procedure of "
    "Winkler et al. 2014); "
    "because uninformative features lower out-of-sample R², this test is lenient and only shows that the connectome carried information, "
    "so the 95% bootstrap interval of the gain was the prespecified criterion for better prediction. These intervals were not adjusted "
    # iteration 5: the Bonferroni-level check qualifies only gains whose 95% interval excludes zero; with none (labels at scan) it is
    # left out of the Methods as of the Results (BONF is still computed for the record)
    + (f"for the four primary outcomes; as a sensitivity analysis, {100 * BONF_LEVEL:.2f}% intervals of the key comparison (Bonferroni for "
       "four outcomes) were also computed from 10,000 bootstrap resamples of participants within diagnostic groups on the same paired "
       "predictions. " if gain_pos_u else "for the four primary outcomes. ")
    + 
    "Within each diagnostic group, partial Spearman correlations between each score and seven prespecified connectome measures were "
    "adjusted for age, sex and education and corrected by the Benjamini–Hochberg procedure."])

# ======================================================== results: lengths and exceptions as a class
folds = [lw[g][2] for g in ("CN", "MCI", "AD")]
si("Tract-length classes and exception edges", "Connection-length classes and exception edges")
strike("The first and third quartiles of control edge length were 78.7 mm and 171.0 mm")
chain_("The first and third quartiles of control edge length were 78.7 mm and 171.0 mm", [
    f"The first and third quartiles of the distance between connected regions in controls were {N['len_q'][0]} mm and "
    f"{N['len_q'][2]} mm (median {N['len_q'][1]} mm; Supplementary Fig. S1). The median streamline length of each participant's "
    f"connected edges was {LG['CN']:.0f} mm in CN, {LG['MCI']:.0f} mm in MCI and {LG['AD']:.0f} mm in AD (group medians, primary sample, "
    f"{PRIMN}). As their definition implies, long-range exception edges were much stronger than ordinary long-range edges: median SIFT2 "
    f"weights (median across participants of each participant's median) of {lw['CN'][0]} in CN, {lw['MCI'][0]} in MCI and "
    f"{lw['AD'][0]} in AD, against {lw['CN'][1]}, {lw['MCI'][1]} and {lw['AD'][1]} for ordinary long-range edges, a "
    f"{min(folds):.0f}- to {max(folds):.0f}-fold difference in every group (Supplementary Fig. S2)."])

# ======================================================== results: diffusivity
_dif_head = "Diffusivity is abnormal in every network" if all_diff_early else "Diffusivity is abnormal in most networks"
si("Diffusivity is abnormal first and anisotropy later",
   _dif_head + ("; anisotropy is lower at the AD stage" if fa_ad >= max(3, fa_mci + 2) else "; anisotropy barely differs"))
ldr = N["leaders"]
strike("Across the ten networks, MD, AxD and RD separated groups (q < 0.05) in all ten networks in every contrast")
early = (f"AxD, MD and RD separated CN from MCI and CN from AD in all {NNET} networks" if all_diff_early else
         f"AxD, MD and RD separated CN from MCI in {dif['AxD'][0]}, {dif['MD'][0]} and {dif['RD'][0]} of {NNET} networks and CN from AD in "
         f"{dif['AxD'][1]}, {dif['MD'][1]} and {dif['RD'][1]}")
nf = [n2f[g] for g in ("CN", "MCI", "AD")]
EFc = {m: int(((EF.c == "C2") & (EF.kind == "WB") & (EF.measure == m) & (EF.contrast == "MCI-AD") & (EF.q < 0.05)).sum()) for m in ("AxD", "MD", "RD")}
_nw = lambda k: f"{k} {'network' if k == 1 else 'networks'}"
fa_lower_txt = lst([f"in {_nw(k)} " + lst(CL[c] for c in fa_lower if fa_lower[c] == k) for k in sorted(set(fa_lower.values()), reverse=True)], sep="; ")
# fix round 4: every control, most networks first, each with its own n where it differs from the primary sample's (finding: the list
# left out the controls that widen FA, and the flagged-out n read as the matched n)
_fa_it = lambda c: CL[c] + ("" if _nsame(c) else f" ({_nad(c)})")
fa_all_txt = lst([f"in {_nw(k)} " + lst(_fa_it(c) for c in fa_by if fa_by[c] == k) + (", as in the primary analysis" if k == fa_ad else "")
                  for k in sorted(set(fa_by.values()), reverse=True)], sep="; ")
fa_lead = (f"The FA difference in AD depended more on the control than the diffusivity differences, which separated CN from AD in at least "
           f"{dif_ad_min} of the {NNET} networks in every condition and without the flagged sessions" if fa_ad_spread > dif_ad_spread else
           "The number of networks in which FA separated CN from AD varied with the control")


def _fa_up(c):
    """a control under which FA separates more networks than in the primary analysis: MCI versus AD, and its flagged-out repeat"""
    s = f" {cap1(CLB.get(c, CL[c]))}"
    if famci_by.get(c, 0) > fa_mciad:
        s += (f", FA also separated MCI from AD in {_nw(famci_by[c])} ({_nad(c, 'MCI-AD')}), against {fa_mciad} in the primary analysis"
              + (f"; without the flagged sessions, this analysis gave {_nw(int(F1F.loc[c, 'FA CN-AD']))} at CN versus AD and "
                 f"{int(F1F.loc[c, 'FA MCI-AD'])} at MCI versus AD ({n_of(c, df=EF)})" if c in F1F.index else ""))
    elif c in F1F.index:
        s += f" without the flagged sessions, FA separated CN from AD in {_nw(int(F1F.loc[c, 'FA CN-AD']))} ({n_of(c, 'CN-AD', df=EF)})"
    return s + "."


fa_up_txt = "".join(_fa_up(c) for c in fa_higher)
# iteration 5: the largest point estimates in CN versus MCI per diffusivity measure, with the margin to the next network and the range of
# effects; no claim that networks differ (differences between networks were not tested in this analysis)
_first5 = {m: TOP_MCI[m][0] for m in ("AxD", "MD", "RD")}
_d5 = lambda n, m: eff("C2", f"WB|{n}|{m}", "CN-MCI")[0]
_gap5 = {m: abs(_d5(TOP_MCI[m][0], m)) - abs(_d5(TOP_MCI[m][1], m)) for m in _first5}
lead5_small = max(_gap5.values()) < 0.02
_pairs5 = "; ".join(f"{m}: {NETN[TOP_MCI[m][0]]} {mi(_d5(TOP_MCI[m][0], m))}, {NETN[TOP_MCI[m][1]]} {mi(_d5(TOP_MCI[m][1], m))}" for m in ("AxD", "MD", "RD"))
_rng5 = lst(f"{mi(RNG_MCI[m][0])} to {mi(RNG_MCI[m][1])} for {m}" for m in ("AxD", "MD", "RD"))
lead5_net = _first5["AxD"] if len(set(_first5.values())) == 1 else None
lead_sent5 = ((f"In CN versus MCI the largest point estimates were in the {NETN[lead5_net]} network for AxD, MD and RD"
               if lead5_net else
               "In CN versus MCI the largest point estimates were in " + lst(f"the {NETN[n]} network for {lst(m for m in _first5 if _first5[m] == n)}"
                                                                           for n in dict.fromkeys(_first5.values())))
              + (", by a small margin" if lead5_small else "") + f" ({_pairs5}); differences between networks were not tested in this analysis, and effects "
              f"ranged from δ {_rng5}.")
# CN versus AD: limbic MD and RD 'close behind' the third-largest AxD effect only when they are within 0.05 of it
_ad3 = abs(eff("C2", f"WB|{top_ad[-1]}|AxD", "CN-AD")[0])
_lim_close = all(abs(eff("C2", f"WB|Limbic|{m}", "CN-AD")[0]) >= _ad3 - 0.05 for m in ("MD", "RD"))
_fa_ad_low = all(sig(eff("C2", f"WB|{n}|FA", "CN-AD")[1]) and eff("C2", f"WB|{n}|FA", "CN-AD")[0] > 0 for n in ("Limbic", "DMN"))
_mciad_smaller = abs(eff("C2", "WB|Limbic|AxD", "MCI-AD")[0]) < abs(eff("C2", "WB|Limbic|AxD", "CN-AD")[0])
chain_("Across the ten networks, MD, AxD and RD separated groups (q < 0.05) in all ten networks in every contrast", [
    f"In the primary analysis ({PRIMN}), {early}, whereas FA separated CN from MCI in {_nw(fa_mci)} and CN from AD in {fa_ad} "
    f"(Table 2, Fig. 2)."
    + (f" {fa_lead} (Supplementary Tables S28 and S40). FA separated CN from AD {fa_all_txt}.{fa_up_txt}" if fa_lower or fa_higher else "")
    + f" Between MCI and AD, AxD differed in {_nw(dif['AxD'][2])}, MD in {dif['MD'][2]} and RD in {dif['RD'][2]}"
    + ((", and in fewer under some controls (" + ("Supplementary Tables S28 and S40" if "FL" in ma_weak else "Supplementary Table S28") + "): "
        + lst([f"{ma_fmt(v)} {CL[c]}" for c, v in ma_weak.items()], sep="; ")
        + (f", against {min(min(ma_by[c]) for c in _ma_ctrl)} to {max(max(ma_by[c]) for c in _ma_ctrl)} per measure under the other controls"
           + (f" ({ma_fmt(ma_by['C5'])} {CL['C5']})" if "C5" in _ma_ctrl else "") if _ma_ctrl else ""))
       if ma_weak else "")
    + (f"; without the flagged sessions they differed in {ma_fmt(ma_by['FL'])} (Supplementary Table S40)" if "FL" in ma_by and "FL" not in ma_weak else "")
    + ". "
    + f"{lead_sent5} In CN versus AD, the largest AxD point estimates (higher in AD) were in the {lst(NETN[n] for n in top_ad)} networks "
      f"({top_ad_txt}; Fig. 3, bottom), "
    + (f"with limbic MD ({mi(eff('C2', 'WB|Limbic|MD', 'CN-AD')[0])}) and RD ({mi(eff('C2', 'WB|Limbic|RD', 'CN-AD')[0])}) close behind, "
       if _lim_close else f"with limbic MD ({mi(eff('C2', 'WB|Limbic|MD', 'CN-AD')[0])}) and RD ({mi(eff('C2', 'WB|Limbic|RD', 'CN-AD')[0])}) somewhat smaller, ")
    + (f"and FA was lower in AD (limbic FA {de('WB|Limbic|FA', 'CN-AD')}; DMN FA {de('WB|DMN|FA', 'CN-AD')}). " if _fa_ad_low else
       f"and FA differed less (limbic FA {de('WB|Limbic|FA', 'CN-AD')}; DMN FA {de('WB|DMN|FA', 'CN-AD')}). ")
    + f"In MCI versus AD the effects were {'smaller' if _mciad_smaller else 'of similar size'} (limbic AxD {de('WB|Limbic|AxD', 'MCI-AD')}), "
      f"and DMN FA, the leading MCI–AD effect in the earlier analysis (mixed-route connectomes, pooled n = 530; ADNI enrolment groups), "
    + (f"did not differ ({de('WB|DMN|FA', 'MCI-AD')})"
       + (f" except after atrophy and lesion adjustment ({de('WB|DMN|FA', 'MCI-AD', 'C5')}; {n_of('C5', 'MCI-AD', f='WB|DMN|FA')})"
          + ((", which " + ("held" if sig(dmn5f[1]) else "did not hold") + f" without the flagged sessions ({de('WB|DMN|FA', 'MCI-AD', 'C5', EF)}; "
              f"{n_of('C5', 'MCI-AD', df=EF, f='WB|DMN|FA')})") if np.isfinite(dmn5f[1]) else "") if sig(dmn5[1]) else "") + "."
       if not sig(eff('C2', 'WB|DMN|FA', 'MCI-AD')[1]) else
       # iteration 5: DMN FA now separates MCI from AD in the primary analysis; whether it holds without the flagged sessions, and
       # after atrophy and lesion adjustment, is said with the numbers
       f"also differed ({de('WB|DMN|FA', 'MCI-AD')}{NEAR_IN if near_p(eff('C2', 'WB|DMN|FA', 'MCI-AD')[1]) else ''}"
       + (f"; after atrophy and lesion adjustment {de('WB|DMN|FA', 'MCI-AD', 'C5')}, {n_of('C5', 'MCI-AD', f='WB|DMN|FA')}" if sig(dmn5[1]) else "")
       + ")"
       + ((f", but not without the flagged sessions ({de('WB|DMN|FA', 'MCI-AD', df=EF)}; {n_of('C2', 'MCI-AD', df=EF, f='WB|DMN|FA')})"
           if not sig(dmn2f[1]) else f", also without the flagged sessions ({de('WB|DMN|FA', 'MCI-AD', df=EF)}; "
                                     f"{n_of('C2', 'MCI-AD', df=EF, f='WB|DMN|FA')})") if np.isfinite(dmn2f[1]) else "")
       + ".")])

# ======================================================== results: length
si("The leading signal moves from long-range to short-range edges",
   ("Effects depend little on connection length" if len_little else "Effects on short and long connections")
   + ("; long-range exceptions more affected in AD in the primary analysis" if "CN-AD" in ex_long_firm else ""))
strike("Averaged over the forty network-by-measure cells, effects were larger on long-range than short-range edges in CN versus MCI")
S0 = {ct: srlr("C0", "TR", ct) for ct in CT}
pooled_short = [ct for ct in CT if S0[ct].ci_lo > 0]
wb_items = [f"{m} in {VS[ct]} ({sg(slope('Whole brain', ct, m).I_delta)} per doubling)" for ct, m in wb_slope_ex]
wbp_items = [f"{m} in {VS[ct]} ({sg(slope('Whole brain', ct, m).I_delta)} per doubling, {pf(slope('Whole brain', ct, m).I_delta_p)})" for ct, m in wb_perm]
slope_txt = ((f"no whole-brain slope differed from zero by permutation (p ≥ {wb_minp:.3f})"
              + (f"; the bootstrap interval excluded zero only for {lst(wb_items)}" if wb_slope_ex else ""))
             if not wb_perm else f"whole-brain slopes differed from zero for {lst(wbp_items)}")
lb_items = [f"{m} in {VS[ct]} ({sg(slope('Limbic', ct, m).I_delta)} per doubling, {pf(slope('Limbic', ct, m).I_delta_p)})" for ct, m in lb_perm]
lb_neg = all(slope("Limbic", ct, m).I_delta < 0 for ct, m in lb_perm)
lmm_txt = (f"the mixed model gave diagnosis × length interactions for {lst(f'{m} ({VS[ct]})' for ct, m in wb_lmm)}" if wb_lmm else
           "the mixed model showed no diagnosis × length interaction")
neg_only = all(slope("Whole brain", ct, m).lmm_coef < 0 for ct, m in wb_lmm)
schemes_ok = all(not excl(cut(s, ct).lo, cut(s, ct).hi) for s in ("Terciles", "Quintiles") for ct in CT) == tr_equal
pub_ex = pubsr("EX", "CN-AD")
_ex_smaller = all(float(EX2["CN-AD"][k]) < float(TR2["CN-AD"][k]) for k in ("sr_mean", "lr_mean"))     # iteration 5: checked
chain_("Averaged over the forty network-by-measure cells, effects were larger on long-range than short-range edges in CN versus MCI", [
    f"Averaged over the {NCELL} network-by-measure cells, the difference between short- and long-range effects in the primary sample "
    f"was {ci(TR2['CN-MCI'])} for CN versus MCI, {ci(TR2['CN-AD'])} for CN versus AD and {ci(TR2['MCI-AD'])} for MCI versus AD "
    f"(short minus long; Table 3)"
    + ("; every interval included zero." if tr_equal else ".")
    + (f" In the pooled sample, which adds the ADNI-2 participants, short-range effects were larger for {lst(VS[c] for c in pooled_short)} "
       f"({lst(cin(S0[c]) for c in pooled_short)})." if pooled_short else "")
    + ((f" Among exception edges the pattern differed: long-range exception effects were larger than short-range ones for "
        f"{lst(VS[c] for c in ex_long_firm)} ({lst(cin(EX2[c]) for c in ex_long_firm)})"
        + (f", the opposite of the short-range predominance found in the earlier analysis ({cin(pub_ex)})" if pub_ex.ci_lo > 0 else "")
        + ("; these exception effects were smaller than the effects over all edges" if _ex_smaller else "")
        + (f", and the interval included zero {lst(ex_fail_ms)}" if ex_zero else "")
        + (f"; it excluded zero {lst(CL[c] + (MC_NOTE if c in ex_mc_undecided else '') for c in _exh_c)}" if _exh_c else "")
        + " (Supplementary Table S29)."
        # Supplementary Table S29 holds the confound-control conditions only: the other analyses are given with their values, and with
        # the tables that hold the three-million (S39) and streamline-count (S37) rows (fix round 4)
        + ((f" It also excluded zero " if _exh_c else " It excluded zero ") + exo_list(_exh_o) if _exh_o else "")
        + ((", but not " if _exh_o else " It included zero ") + exo_list(_exz_o) if _exz_o else "")
        + ((", and " if _exh_o or _exz_o else " It ") + "showed larger short-range exception effects " + exo_list(_exs_o) if _exs_o else "")
        + ("." if _exh_o or _exz_o or _exs_o else "")
        # iteration 5: a contrast whose interval only just excludes zero, or not across bootstrap seeds, is reported as such, not as a finding
        + (f" {cap1(ex_frag_txt)}." if ex_long_frag else ""))
       if "CN-AD" in ex_long_firm else
       (f" Among exception edges, long-range exception effects were larger than short-range ones for {lst(VS[c] for c in ex_long_firm)} "
        f"({lst(cin(EX2[c]) for c in ex_long_firm)}; Supplementary Table S29)." if ex_long_firm else "")
       + (f" Among exception edges, {ex_frag_txt} (Supplementary Table S29)." if ex_long_frag and "CN-AD" not in ex_long_firm else ""))
    + f" Treating length as continuous (Fig. 4; Supplementary Table S30, Supplementary Fig. S4), {slope_txt_ms}. {lmm_txt_ms}"
    + ((f" Within limbic connections, slopes differed from zero for {lst(lb_items_ms)}"
        + (", all with larger effects on shorter connections" if lb_neg else "") + f" (uncorrected; {lb_q_txt}).") if lb_items_ms else "")
    + (" No whole-brain analysis showed larger early effects on long connections." if not long_lead_early else "")
    + (" In the primary sample, tercile and quintile boundaries gave the same conclusions (Supplementary Table S31)." if schemes_ok else
       " In the primary sample, tercile and quintile boundaries changed the conclusions in part (Supplementary Table S31).")
    + ((f" Fixed 70- and 140-mm boundaries, which on straight-line distance leave few long-range edges ({int(FX.n_cells.min())} of "
        f"{NCELL} cells estimable), gave larger short-range effects (" + "; ".join(f"{VS[r.contrast]} {ci2(r.diff, r.lo, r.hi)}" for r in fx_short) + "), "
        f"but those boundaries were set for tract length and are not comparable with distance classes (Methods).") if fx_short else "")
    + (f" In the pooled sample ({POOLN}), under every confound control and with the DKT parcellation, every short-minus-long interval "
       f"over all edges also included zero{' in this bootstrap draw' if tr_border else ''} (Fig. 5; Supplementary Table S29)"
       + "." + tr_near_txt_ms if tr_all_zero and tr_dkt_zero else
       " The short-minus-long difference across the pooled sample, the confound controls and the DKT parcellation is shown in Fig. 5 "
       "(Supplementary Table S29).")])

# ======================================================== results: exception edges
si("Exception edges expose stage-specific network involvement", "Exception edges")
strike("Restricting analysis to exception edges preserved the long-to-short-range shift but changed which networks led (Table 4).")
strike("Limbic and frontoparietal exceptions differed in timing (Fig. 5).")
exl = {ct: ldr[f"EX|{ct}"][0] for ct in CT}
ex_name = lambda x: f"{NETN.get(x[0], x[0])} {'long' if x[1].startswith('LR') else 'short'}-range exception {x[1].split('-')[1]}"
def _hl(f, ct):
    """'higher in MCI than in CN' (diffusivity, δ < 0) or 'lower …', when q < 0.05; otherwise 'not different between …'"""
    d, q = eff("C2", f, ct); a_, b_ = ct.split("-")
    return (f"{'higher' if d < 0 else 'lower'} in {b_} than in {a_}" if sig(q) else f"not different between {a_} and {b_}")
fp = eff("C2", "EX|Frontoparietal|SRexc-AxD", "MCI-AD"); fp0 = eff("C0", "EX|Frontoparietal|SRexc-AxD", "MCI-AD")
# the other measures of the same exception class in the pooled sample (the AxD effect is the earlier analysis's lead; MD, RD, FA may differ)
fp0_other = [(m_, *eff("C0", f"EX|Frontoparietal|SRexc-{m_}", "MCI-AD")) for m_ in ("MD", "RD", "FA")]
fp0_sig = [(m_, d_, q_) for m_, d_, q_ in fp0_other if sig(q_)]
fp0_other_txt = ((f"; in the pooled sample {lst(m_ for m_, _, _ in fp0_sig)} of the same edges did differ, δ = "
                  + lst(mi(d_) for _, d_, _ in fp0_sig) + f", q ≤ {qf(max(q_ for _, _, q_ in fp0_sig))}") if fp0_sig else "")
chain_("Limbic and frontoparietal exceptions differed in timing (Fig. 5).", [
    f"Among exception edges (Table 4), the largest effect in CN versus MCI was in {ex_name(exl['CN-MCI'])} (δ = {mi(exl['CN-MCI'][2])}, "
    + (f"q = {qf(exl['CN-MCI'][3])}); in CN versus AD and MCI versus AD it was in {ex_name(exl['CN-AD'])} (δ = {mi(exl['CN-AD'][2])} and "
       f"{mi(exl['MCI-AD'][2])}). " if exl["CN-AD"][:2] == exl["MCI-AD"][:2] else
       # iteration 5: the CN-AD and MCI-AD leaders now differ
       f"q = {qf(exl['CN-MCI'][3])}), in CN versus AD in {ex_name(exl['CN-AD'])} (δ = {mi(exl['CN-AD'][2])}, q = {qf(exl['CN-AD'][3])}) and "
       f"in MCI versus AD in {ex_name(exl['MCI-AD'])} (δ = {mi(exl['MCI-AD'][2])}, q = {qf(exl['MCI-AD'][3])}). ")
    + cap1(lst([f"limbic long-range exception MD was {_hl('EX|Limbic|LRexc-MD', 'CN-MCI')} ({de('EX|Limbic|LRexc-MD', 'CN-MCI')})",
                f"DMN short-range exception RD was {_hl('EX|DMN|SRexc-RD', 'CN-AD')} ({de('EX|DMN|SRexc-RD', 'CN-AD')})"]))
    + ". The frontoparietal short-range exception "
    f"effect in MCI versus AD was "
    + ("not present in the primary sample" if not sig(fp[1]) else "present in the primary sample")
    + f" ({de('EX|Frontoparietal|SRexc-AxD', 'MCI-AD')}; pooled sample, {n_of('C0', 'MCI-AD', f='EX|Frontoparietal|SRexc-AxD')}: "
      f"{de('EX|Frontoparietal|SRexc-AxD', 'MCI-AD', 'C0')}{fp0_other_txt})"
    + (", so a limbic-early, frontoparietal-late dissociation was not supported." if not sig(fp[1]) else ".")])

# ======================================================== results: core
top = N["core_top10"]; cc = N["core_classes"]; bc = N["burden_cells"]
strike("In total, 4,853 distinct edges were an exception in at least one participant")
d0w, d0c = float(CSH.loc[("P0", "whole sample"), "dice_median"]), float(CSH.loc[("P0", "CN only"), "dice_median"])
d2w, d2c = float(CSH.loc[("P2", "whole sample"), "dice_median"]), float(CSH.loc[("P2", "CN only"), "dice_median"])
chain_("In total, 4,853 distinct edges were an exception in at least one participant", [
    f"In total, {N['exc_distinct']:,} distinct edges were an exception in at least one participant, and {100 * N['exc_rare_share']:.0f}% "
    f"occurred in fewer than 5% of participants. In all, {N['core_n']} edges were exceptions in more than half of the {n_core_def} "
    f"participants not enrolled with subjective memory concern (Table 5, Fig. 3, top). "
    + (f"Of these, {count_word(n_core_all, 'edge')} {'were exceptions' if n_core_all != 1 else 'was an exception'} in every participant, among them "
       f"{lst(pair_name(r[0]) for r in T5[:3])}" + (f" (all {n_core_all} in Table 5)" if n_t5 == n_core_all else "") + "; " if n_core_all >= 3 else
       f"The most consistent were {lst(pair_name(r[0]) for r in T5[:3])}; ")
    + f"{N['core_same_net']} of the {N['core_n']} joined two regions of the same network and {N['core_homologues']} joined left–right "
    f"homologues; {cc['MR']} were mid-range, {cc['SR']} short-range and {cc['LR']} long-range. The core was stable: the median Dice "
    f"overlap of cores defined in random halves was {d0w:.2f} in the pooled sample (within CN {d0c:.2f}) and {d2w:.2f} in the primary "
    f"sample (within CN {d2c:.2f}; Supplementary Table S33). Per-network exception burden and strength differed between groups in "
    f"{bc[0]} of {bc[1]} cells (network × short or long range × burden or strength × contrast; {bc[2]} in CN versus MCI) in the pooled "
    f"sample without covariate adjustment ({bur_n}; Supplementary Table S42), in which {a2['AD']} of the {po['AD']} participants with AD were scanned under the "
    f"ADNI-2 protocol; this analysis was not repeated in the primary sample."])
cov_txt = lst(f"{VS[ct]} δ = {mi(cov2[ct][0])}, q = {qf(cov2[ct][1])}" for ct in CT)
faj_txt = lst(f"{VS[ct]} δ = {mi(FAJ.loc[ct, 'delta'])}, {pf(FAJ.loc[ct, 'p'])}" for ct in CT)
strike("Coverage of the core declined across the spectrum: 0.672 in CN, 0.634 in MCI and 0.545 in AD (Table 6).")
ctrl = lambda ct: f"median δ {mi(co[ct][0])}, significant in {pct(co[ct][1])}% of splits"
ctrl_u = lambda ct: f"median δ {mi(B3.loc[ct, 'delta_median'])}, significant in {pct(B3.loc[ct, 'share_p_below_05'])}% of splits"
_le = lambda ct: f"in {later_earlier(ct)[0]} than in {later_earlier(ct)[1]}"
core_p2_txt = "; ".join(f"{VS[ct]} δ = {mi(core_p2.loc[ct, 'delta'])}, {pf(core_p2.loc[ct, 'p'])}" for ct in CT)
faj2_txt = "; ".join(f"δ = {mi(FAJ.loc[ct, 'delta'])}, {pf(FAJ.loc[ct, 'p'])}" for ct in CT)
faj0_txt = f"δ = {lst(mi(FAJ0.loc[ct, 'delta']) for ct in CT)}; p ≥ {pge(min(FAJ0.loc[ct, 'p'] for ct in CT))}"
thr_txt = "; ".join(f"{sd:g} SD, {int(thr[sd].core_size)} edges, δ = {mi(thr[sd].delta)}, {pf(thr[sd].p)}" for sd in thr)
_em = lambda ct: f"{EM.loc[ct, 'core_mean_abs_delta']:.3f} against {EM.loc[ct, 'null_abs_mean']:.3f}"
em_similar = [ct for ct in CT if ct not in core_smaller and ct not in core_larger]
chain_("Coverage of the core declined across the spectrum: 0.672 in CN, 0.634 in MCI and 0.545 in AD (Table 6).", [
    f"Mean coverage of the core in the primary sample was {cm['CN']:.3f} in CN, {cm['MCI']:.3f} in MCI and {cm['AD']:.3f} in AD (Table 6; "
    f"{cov_txt})" + (f", so it was lower {lst(_le(c) for c in cov_sig)}." if cov_sig else
                     ", so no contrast had q < 0.05" + (", CN versus AD lying near the cut-off." if near_p(cov2["CN-AD"][1]) else "."))
    # iteration 5: where the primary CN-AD contrast misses q < 0.05, the controls under which it reaches it, and those under which it does not
    + ((" The CN–AD difference had q < 0.05 "
        + lst((["in the pooled sample (q = " + qf(cov_ad["C0"][1]) + f"; {n_of('C0', 'CN-AD', f='COV|core|coverage')})"]
               if sig(cov_ad["C0"][1]) else [])
              + [f"{CLB[c]} (q = {qf(cov_ad[c][1])}{NEAR_IN if near_p(cov_ad[c][1]) else ''}"
                 + ("" if n_of(c, 'CN-AD', f='COV|core|coverage') == n_of('C2', 'CN-AD', f='COV|core|coverage')
                    else f"; {n_of(c, 'CN-AD', f='COV|core|coverage')}") + ")" for c in cov_ctrl_sig])
        + (", but not " + lst_or(f"{CLB.get(c, CL[c])} (q = {qf(cov_ad[c][1])}; {n_of(c, 'CN-AD', f='COV|core|coverage')})" for c in cov_zero)
           if cov_zero else "") + ".")
       if not cov_sig and (cov_ctrl_sig or sig(cov_ad["C0"][1])) else "")
    + ((f" The coverage difference between CN and AD did not survive "
        + lst_or(f"{CLN[c]} (q = {qf(cov_ad[c][1])}; {n_of(c, 'CN-AD', f='COV|core|coverage')})" for c in cov_zero) + ".")
       if "CN-AD" in cov_sig and cov_zero else "")
    + " With a core defined in a random half of the controls and tested in the others, coverage was lower "
    + lst([f"{_le(ct)} ({ctrl_u(ct)})" for ct in ("CN-AD", "MCI-AD", "CN-MCI") if B3.loc[ct, "share_p_below_05"] >= 0.5])
    + "".join(f"; lower coverage {_le(ct)} was significant in only {pct(B3.loc[ct, 'share_p_below_05'])}% of splits "
              f"(median δ {mi(B3.loc[ct, 'delta_median'])})" for ct in ("CN-AD", "MCI-AD", "CN-MCI") if B3.loc[ct, "share_p_below_05"] < 0.5)
    + " (Supplementary Table S32, Supplementary Fig. S5). "
    + ((f"With cores recomputed in the primary sample, coverage was lower in MCI than in CN with exceptions defined at "
        f"{lst(f'{sd:g}' for sd in thr_sig)} SD ({thr_txt}; Supplementary Tables S32 and S33)"
        + (f", and with streamline-count weights (the {cnt_core_n}-edge core defined in all {cnt_core_def} participants not enrolled with "
           f"subjective memory concern; "
           f"primary sample, {cnt_n}: δ = {mi(cnt_cov[0])}, q = {qf(cnt_cov[1])}; Supplementary Table S37)" if sig(cnt_cov[1]) else "")
        # the controls' coverage comes from the label-free core (Phase 1), not from a core recomputed in the primary sample: say so
        + (f", and, with the {N['core_n']}-edge core defined in all {n_core_def} participants, {cov_mci_ctrl_txt}" if cov_mci_ctrl else "")
        + ", so the CN–MCI coverage difference depends on " + lst(["the exception threshold"] + (["the edge weight"] if sig(cnt_cov[1]) else [])
                                                               + [CLN[c] for c in cov_mci_ctrl]) + ". ")
       if thr_sig and 3.0 in thr and not thr[3.0].p < 0.05 else
       (f"With streamline-count weights (the {cnt_core_n}-edge core defined in all {cnt_core_def} participants not enrolled with subjective "
        f"memory concern), coverage "
        f"was lower in MCI than in CN in the primary sample ({cnt_n}: δ = {mi(cnt_cov[0])}, q = {qf(cnt_cov[1])}; Supplementary "
        f"Table S37). " if sig(cnt_cov[1]) and not sig(cov2['CN-MCI'][1]) else ""))
    + (f"For the core recomputed in the primary sample ({core_p2_n} edges; adjusted for age, sex and education only: {core_p2_txt}), "
       f"further adjustment for edge density and total connection strength removed the differences ({faj2_txt})"
       + (f", as it did for the {N['core_n']}-edge core in the pooled sample ({POOLN}; {faj0_txt})" if cov_adj_gone0 else "")
       + ", so lower coverage went with lower overall connectivity (Supplementary Table S32). " if cov_adj_gone2 else
       f"For the core recomputed in the primary sample ({core_p2_n} edges), adjustment for edge density and total connection strength "
       f"left {lst(VS[ct] for ct in CT if FAJ.loc[ct, 'p'] < 0.05)} in place. ")
    + ((f"Edges of the primary-sample core showed smaller group differences in strength than non-core edges matched on strength and "
        f"length (" + "; ".join(f"{VS[ct]} mean |δ| {_em(ct)}" for ct in core_smaller) + "; "
        + (f"none of the {n_null:,} matched sets had a smaller mean |δ|, p < 0.001" if all(p_less[ct] == 0 for ct in core_smaller) else
           lst(pf(p_less[ct]) for ct in core_smaller) + " for smaller differences")
        + ")" + ((", and similar differences " + lst(f"in {VS[ct]}" for ct in em_similar) + " (" + "; ".join(_em(ct) for ct in em_similar) + ")")
                 if em_similar else "")
        + " (Supplementary Table S34).") if core_smaller and not core_larger else
       ("Core edges did not show larger group differences in strength than non-core edges matched on strength and length (Supplementary "
        "Table S34)." if not core_larger else
        f"Core edges showed larger group differences in strength than matched non-core edges for {lst(VS[c] for c in core_larger)} "
        "(Supplementary Table S34)."))])

# ======================================================== results: robustness
si("Sensitivity to acquisition protocol", "Robustness to protocol, demographic, scanner, atrophy and parcellation effects")
strike("Of the 78 participants with AD, 33 were scanned under the ADNI-2 protocol")
PL = ("C1", "C3", "C4", "C5", "C6", "C8")
rng = [N["eff"][c]["limbic_axd"]["CN-MCI"][0] for c in PL]
md_all = all(N["counts"].get(c, {}).get("MD", [0])[0] == NNET for c in ("C5", "C8")) if all(c in N["counts"] for c in ("C5", "C8")) else False
a7 = eff("C7", "WB|Limbic|AxD", "CN-MCI"); a2_ = eff("C2", "WB|Limbic|AxD", "CN-MCI")
dk = N["dkt"]; dkt_fa_ad = None; dkt_nn = None
if len(dkt_fa):
    v = str(dkt_fa.iloc[0]["FA"]).split("/"); dkt_fa_ad = int(v[1].strip()) if len(v) == 3 else None
    mm = re.search(r"\((\d+) networks\)", str(dkt_fa.iloc[0]["Variant"])); dkt_nn = int(mm.group(1)) if mm else None
sld = SLD[(SLD.Region == "Whole brain") & SLD.Measure.isin(["MD", "RD"])]
def _ci(txt):
    m = re.match(r"\s*([+−-][\d.]+) \[([+−-][\d.]+), ([+−-][\d.]+)\]", str(txt))
    return tuple(float(x.replace("−", "-")) for x in m.groups()) if m else (np.nan, np.nan, np.nan)
dkt_sl = {(r.Contrast, r.Measure): _ci(r.DKT) for r in sld.itertuples()}
_ds = {}
for (c, m), v in dkt_sl.items():
    if v[2] < 0: _ds.setdefault(c.replace("–", " versus "), []).append(m)
dkt_short = [f"{lst(ms)} in {c}" for c, ms in _ds.items()]
fa_core = NUL[NUL.Variant.str.contains("FA")]
fa_core_n = float(fa_core["Core edges (pooled)"].iloc[0]) if len(fa_core) and "Core edges (pooled)" in fa_core else np.nan
fl_change = [f for f in KEYF for ct in ("CN-MCI", "CN-AD") if sig(eff("C2", f, ct)[1]) != sig(eff("C2", f, ct, EF)[1])]
mciad_weaker = sum(EFc[m] for m in ("AxD", "MD", "RD")) < sum(dif[m][2] for m in ("AxD", "MD", "RD"))
k13_sig = [(f, ct) for f, ct in K13 if sig(eff("C2", f, ct)[1])]
k13_kept = [k for k in k13_sig if sig(eff("C2", k[0], k[1], EF)[1])]
k13_ns = [k for k in K13 if k not in k13_sig]
dkt_perm_by = {}
for ct, m in dkt_perm: dkt_perm_by.setdefault(ct, []).append(m)
dkt_perm_txt = lst(f"{lst(ms)} in {VS[ct]}" for ct, ms in dkt_perm_by.items())
# iteration 5: the DKT slopes whose permutation p lies near the cut-off are named (labels at scan: RD in MCI versus AD, p 0.045)
dkt_perm_near = [(ct, m) for ct, m in dkt_perm if near_p(float(dk_row(ct, m).I_delta_p))]
dkt_perm_txt5 = dkt_perm_txt + ((f" ({lst(f'{m} in {VS[ct]}' for ct, m in dkt_perm_near)} near the cut-off, "
                                  + lst(pf(float(dk_row(ct, m).I_delta_p)) for ct, m in dkt_perm_near) + ")") if dkt_perm_near else "")
_dkb = lambda ct: f"{mi(DKB.loc[ct, 'delta_median'])}, {pct(DKB.loc[ct, 'share_p_below_05'])}% of splits"
_qc3 = QC.iloc[0:0].copy()                   # three million streamlines: not re-run on labels at scan (nothing read)
r3m_none = False
_b3s = lambda ct: f"{pct(B3.loc[ct, 'share_p_below_05'])}%"
# the three-million sample: the primary participants plus the session the MD fence excluded at ten million (checked, not assumed)
_ncnt = lambda s: {k: int(v) for k, v in (x.split() for x in s.split(", "))} if s else {}      # "" (not re-run) -> {}
_n3c, _npc = _ncnt(N3MN), _ncnt(PRIMN)
_plus1 = (len(r_rules) == 1 and r3m_none and len(_eg) == 1 and _n3c.get(_eg[0], 0) == _npc.get(_eg[0], 0) + 1
          and all(_n3c.get(g) == _npc.get(g) for g in _npc if g != _eg[0]))
# prediction without the flagged sessions and in the pooled sample: one paragraph after the robustness paragraph (fix round 2)
mci_lost_f = [t for t in mci_pos_u if G4MF[t] is not None and not G4MF[t].diff_lo > 0]
_pf = ([f"the gain over diagnosis also excluded zero for " + lst(f"{TN[t]} ({_cn(G4F[t], t, df=SC_FL)})" for t in gain_new_f)] if gain_new_f else []) \
    + ([f"the gain over diagnosis no longer excluded zero for " + lst(f"{TN[t]} ({_cn(G4F[t], t, df=SC_FL)})" for t in gain_lost_f)] if gain_lost_f else []) \
    + ([f"within MCI, the gain was distinguishable from zero for "
        + lst(f"{TN[t]} ({ci2(G4MF[t]['diff'], G4MF[t].diff_lo, G4MF[t].diff_hi)}; MCI n = {int(G4MF[t].n)})" for t in mci_new_f)] if mci_new_f else []) \
    + ([f"within MCI, the gain was no longer distinguishable from zero for " + lst(TN[t] for t in mci_lost_f)] if mci_lost_f else [])
_f4 = "C+Dx+F4"
_f4_lost = [t for t in fam_alone[_f4] if t not in fam_alone_f[_f4]]
_nt0 = [t for t in list(PRIMARY_T) + [t for t in TN if t not in PRIMARY_T] if t in nest_f and t not in nest_p]
_nr0 = None
if _nt0:
    _nr0 = comp(_nt0[0], "C+F1-3", "C+F1-2", df=C4F)
    if not _nr0.diff_lo > 0: _nr0 = comp(_nt0[0], "C+F1-4", "C+F1-3", df=C4F)
_pw = lambda prim, nf: nets_word(len(prim)) if len(prim) > 2 and len(nf) > 2 else scores_word(prim)     # the flagged-in count, in brackets
# fix round 4: the paragraph now closes 'Connectome measures and cognitive severity', after the primary results it refers to, and opens
# with the key gains that still exclude zero without the flagged sessions, then those that appear or disappear
gain_kept_f = [t for t in gain_pos_u if G4F[t] is not None and G4F[t].diff_lo > 0]
_gl = lambda ts: lst(f"{TN[t]} ({_cn(G4F[t], t, df=SC_FL)})" for t in ts)
_pf_g = (([f"the gain{'s' if len(gain_kept_f) > 1 else ''} over diagnosis for {_gl(gain_kept_f)} still excluded zero"
           + (f", and the gain for {_gl(gain_new_f)} also excluded zero" if gain_new_f else "")] if gain_kept_f else
          [f"the gain over diagnosis excluded zero for {_gl(gain_new_f)}"] if gain_new_f else [])
         + ([f"the gain over diagnosis no longer excluded zero for {_gl(gain_lost_f)}"] if gain_lost_f else []))
_pf_m = ([f"within MCI, the gain was then distinguishable from zero for "
          + lst(f"{TN[t]} ({ci2(G4MF[t]['diff'], G4MF[t].diff_lo, G4MF[t].diff_hi)}; MCI n = {int(G4MF[t].n)})" for t in mci_new_f)] if mci_new_f else []) \
    + ([f"within MCI, the gain was then no longer distinguishable from zero for " + lst(TN[t] for t in mci_lost_f)] if mci_lost_f else [])
PRED_SENS = (
    ("Without the flagged sessions, " + "; ".join(_pf_g) + ". " if _pf_g else
     # iteration 5: say what the same conclusion is when no gain over diagnosis excludes zero in either analysis
     "Without the flagged sessions, no gain over diagnosis excluded zero either. " if not gain_pos_u and not any(
         G4F[t] is not None and G4F[t].diff_lo > 0 for t in TN) else
     "Without the flagged sessions, the gains over diagnosis led to the same conclusions. ")
    + "".join(cap1(x) + ". " for x in _pf_m)
    + (("Added alone to diagnosis without the flagged sessions, "
        + lst(f"{FAMN[m]}{' improved' if k == 0 else ''} {scores_word(fam_alone_f[m])} ({_pw(fam_alone[m], fam_alone_f[m])} with them)"
              for k, m in enumerate(fam_chg_f)) + ". ") if fam_chg_f else "")
    + ((f"Exception architecture alone then gave " + lst(f"{TN[t]} {_cnp(comp(t, _f4, 'C+Dx', df=C4F), t, df=SC_FL)}"
                                                          for t in _f4_lost) + ". ") if _f4 in fam_chg_f and _f4_lost else "")
    + ((f"Without diagnosis in the model, exception and architecture features added to whole-brain and short- and long-range features "
        f"for {scores_word(nest_f)} without the flagged sessions ({_pw(nest_p, nest_f)} with them)"
        + (f", for example {TN[_nt0[0]]} {_cnp(_nr0, _nt0[0], df=SC_FL)}" if _nr0 is not None else "")
        + ("; with diagnosis they added for none, with or without them. " if not nestdx_f and not nestdx_p else
           f"; with diagnosis they added for {scores_word(nestdx_f)} ({_pw(nestdx_p, nestdx_f)} with them). ")) if set(nest_f) != set(nest_p) else "")
    + ("In the pooled sample, "
       + (("the gain over diagnosis excluded zero for " + lst(f"{TN[t]} ({_cn(G4P[t], t, 'pooled')})" for t in pool_pos)
           + (", but not for " + lst(f"{TN[t]} ({_cn(G4P[t], t, 'pooled')})" for t in pool_lost) if pool_lost else "") + ".")
          if pool_pos else
          "no gain over diagnosis excluded zero" + (" (" + "; ".join(f"{TN[t]} {_cn(G4P[t], t, 'pooled')}" for t in gain_pos_u) + ")" if gain_pos_u else "")
          + ".")))
chain_("Of the 78 participants with AD, 33 were scanned under the ADNI-2 protocol", [
    f"Of the {po['AD']} participants with AD at the scan, {a2['AD']} were scanned under the ADNI-2 protocol, against {a2['CN']} CN and "
    f"{a2['MCI']} MCI participant{'s' if a2['MCI'] != 1 else ''}, which is why ADNI-3 formed the primary sample. Limbic AxD in CN versus MCI ranged from "
    f"{mi(max(rng))} to {mi(min(rng))} across omission of covariate adjustment, vendor harmonisation, matching, consistent edges, atrophy "
    f"and lesion adjustment and Siemens-only data"
    + (f", with MD separating CN from MCI in all {nets_word(NNET)} networks after atrophy and lesion adjustment and on Siemens scanners" if md_all else "")
    + f". AD-stage limbic AxD {'remained significant' if sig(la5[1]) else 'was no longer significant'} after adjustment for medial temporal "
      f"volume and white-matter hyperintensities (CN versus AD {de('WB|Limbic|AxD', 'CN-AD', 'C5')}; {n_of('C5', 'CN-AD')}). Between "
      f"amyloid-negative CN and amyloid-positive MCI ({n_of('C7', 'CN-MCI')}), limbic AxD was {de('WB|Limbic|AxD', 'CN-MCI', 'C7')} (all CN "
      f"against all MCI {mi(a2_[0])}; Supplementary Tables S25–S28, Supplementary Fig. S3). "
    + f"With the DKT parcellation built from the same streamlines (its edge length is each participant's mean streamline length, because "
      f"the DKT regions came from each participant's FastSurfer segmentation and no MNI-space DKT centres were used; its short and long "
      f"boundaries, {DKTH['short_max_mm']:.1f} and {DKTH['long_min_mm']:.1f} mm, are therefore not comparable with those of AAL3), " + lst([
        f"limbic AxD differed as with AAL3 (CN versus MCI δ = {dk['limbic_axd_cnmci']}; CN versus AD {dk['limbic_axd_cnad']})",
        f"FA separated CN from AD in {nets_word(dkt_fa_ad)} of {nets_word(dkt_nn)} networks" if dkt_fa_ad is not None and dkt_nn else "",
        (f"whole-brain MD and RD slopes on length were negative in every contrast (larger effects on shorter connections)"
         + (f", with uncorrected permutation p < 0.05 for {dkt_perm_txt5}" if dkt_perm else "")) if dkt_mdrd_neg else
        (f"whole-brain slopes on length had permutation p < 0.05 for {dkt_perm_txt5}" if dkt_perm else "")])
    + f". With a DKT core defined in half of the controls (median {dkt_core_half} edges; {dkt_core_pooled} in the pooled sample), "
    + (f"coverage was lower " + lst(f"{_le(ct)} (median δ {mi(DKB.loc[ct, 'delta_median'])}, p < 0.05 in "
                                    f"{pct(DKB.loc[ct, 'share_p_below_05'])}% of splits)" for ct in dkt_lower) if dkt_lower else "coverage did not differ")
    + (("; " + lst(f"for {later_earlier(ct)[0]} against {later_earlier(ct)[1]} the median δ was "
                   f"{mi(DKB.loc[ct, 'delta_median'])} ({pct(DKB.loc[ct, 'share_p_below_05'])}% of splits)" for ct in dkt_notlower))
       if dkt_lower and dkt_notlower else "")
    # iteration 5: Phase 3's pooled core is now defined in the participants with a diagnosis at the scan; the label-free core (all not
    # enrolled with SMC) is the one whose coverage the Results report, so both sizes are given when they differ
    + (f". With streamline counts instead of SIFT2 weights the core had {N['count_core']} edges" if cnt_core_p0 == cnt_core_n else
       f". With streamline counts instead of SIFT2 weights the core had {cnt_core_p0} edges in the pooled sample ({cnt_core_n} when defined in "
       f"all {cnt_core_def} participants not enrolled with subjective memory concern)")
    + (f"; with FA as the edge weight only {count_word(int(fa_core_n), 'edge')} {'was' if fa_core_n == 1 else 'were'} shared by more than half of participants" if np.isfinite(fa_core_n) and fa_core_n < 5 else "")
    + f" (Supplementary Tables S37 and S38, Supplementary Figs. S7 and S8). Edges whose mean streamline length was within 5 mm of the "
      f"250-mm tracking limit made up {100 * CAP:.2f}% of connected edges (primary sample)"
    + (", too few to affect the results" if CAP < 0.005 else "")
    + "; connections longer than 250 mm were not tracked, so this check cannot detect them. "
    # iteration 5: the three-million-streamline chain was not re-run on labels at scan; its check is not reported with these groups
    + "[Not re-run for these groups: the check with the first three million streamlines of each tractogram.] "
    + f"Without the flagged sessions ({FLAGN}), "
    + (f"all {len(k13_sig)} key effects with q < 0.05 kept it" if len(k13_kept) == len(k13_sig) else
       f"{len(k13_kept)} of the {len(k13_sig)} key effects with q < 0.05 kept it; "
       + lst(f"{LBL(f, ct)} did not ({de(f, ct, df=EF)})" for f, ct in k13_sig if (f, ct) not in k13_kept))
    # iteration 5 (M52): a key effect kept only near the cut-off is named as such
    + "".join(f"; {LBL(f, ct)} kept it only just ({de(f, ct, df=EF)})" for f, ct in k13_kept if near_p(eff("C2", f, ct, EF)[1]))
    + (("; " + (f"the {len(k13_ns)} key effects that were not significant stayed so" if not any(sig(eff('C2', f, ct, EF)[1]) for f, ct in k13_ns) else
               f"of the {len(k13_ns)} key effects that were not significant, "
               + lst(f"{LBL(f, ct)} became significant ({de(f, ct, df=EF)})" for f, ct in k13_ns if sig(eff('C2', f, ct, EF)[1]))))
       if k13_ns else "")
    + (", and fewer networks separated MCI from AD (above; Supplementary Tables S39–S41)." if mciad_weaker else " (Supplementary Tables S39–S41).")
    + ((" With a core defined in half of the controls, lower coverage without the flagged sessions was significant "
        + lst(f"{_le(ct)} in {pct(B3F.loc[ct, 'share_p_below_05'])}% of splits (median δ {mi(B3F.loc[ct, 'delta_median'])})" for ct in b3_flip)
        + ", against " + lst(_b3s(ct) for ct in b3_flip) + " with them.") if b3_flip else "")])
# (fix round 4: the prediction paragraph without the flagged sessions, PRED_SENS, follows the primary prediction results below)

# ======================================================== results: cognition
si("Prediction of MMSE bands and CDR levels", "Connectome measures and cognitive severity")
strike("The 202 participants with cognitive scores comprised 84 CN, 94 MCI and 24 AD")
strike("The extremes-clear, boundary-fuzzy pattern was also produced by the diagnosis label alone")
strike("SHAP attribution was diffuse (Fig. 8).")
g4 = lambda t: f"{sg(p4[t]['gain'][0])}, 95% CI {sg(p4[t]['gain'][1])} to {sg(p4[t]['gain'][2])}"
m4 = lambda t: f"{sg(p4[t]['mci'][0])}, 95% CI {sg(p4[t]['mci'][1])} to {sg(p4[t]['mci'][2])}"
g4u = lambda t: ci2(G4[t]["diff"], G4[t].diff_lo, G4[t].diff_hi)
m4u = lambda t: ci2(G4M[t]["diff"], G4M[t].diff_lo, G4M[t].diff_hi)
sig_assoc = ASSOC[(ASSOC["sample"] == "primary") & (ASSOC.q < 0.05)]
M4 = pd.read_csv(chain.P(4) / "results/models.csv"); M4 = M4[(M4["sample"] == "primary") & (M4.group == "all")]
mv = lambda t, m: float(M4[(M4.target == t) & (M4.model == m)]["mean"].iloc[0])
exc_gain = {t: mv(t, "C+F1-4") - mv(t, "C+F1-2") for t in TN}
exc_gain_dx = {t: mv(t, "C+Dx+F1-4") - mv(t, "C+Dx+F1-2") for t in TN}
_pos = lambda t, a, b: (r := comp(t, a, b)) is not None and r.diff_lo > 0
exc_alone = [t for t in TN if _pos(t, "C+F1-3", "C+F1-2") or _pos(t, "C+F1-4", "C+F1-3")]
exc_dx = [t for t in TN if _pos(t, "C+Dx+F1-3", "C+Dx+F1-2") or _pos(t, "C+Dx+F1-4", "C+Dx+F1-3")]
# iteration 5: nested gains whose interval excludes zero only just (a bound within 0.005 of zero)
exc_alone_near = [t for t in exc_alone if all(near_ci(r.diff_lo, r.diff_hi) for a_, b_ in (("C+F1-3", "C+F1-2"), ("C+F1-4", "C+F1-3"))
                                              if (r := comp(t, a_, b_)) is not None and r.diff_lo > 0)]
def _nestv(t):
    """the nested comparison (exceptions after F1-2, or architecture after F1-3; no diagnosis) whose interval excluded zero"""
    r = next(r for a_, b_ in (("C+F1-3", "C+F1-2"), ("C+F1-4", "C+F1-3")) if (r := comp(t, a_, b_)) is not None and r.diff_lo > 0)
    return ci2(r["diff"], r.diff_lo, r.diff_hi)


# iteration 5 (M53): the n and the median lags of the four primary scores, participants with a diagnosis at the scan
_sn4 = N["score_n_range"][:4]
lag4_lo, lag4_hi = _lagf(min(_lags[:4])), _lagf(max(_lags[:4]))
exc_txt = ("Exception and architecture features added nothing once whole-brain and tract-length features were in the model"
           if not exc_alone and not exc_dx else
           f"Exception and architecture features added to whole-brain and tract-length features only for {lst(TN[t] for t in exc_alone)} without "
           f"diagnosis in the model" + (", and for none once diagnosis was included" if not exc_dx else f", and for {lst(TN[t] for t in exc_dx)} with diagnosis"))
exc_txt_ms = ("In the nested sequence, exception and architecture features added little once whole-brain and short- and long-range "
              "features were in the model" if not exc_alone and not exc_dx else
              f"In the nested sequence, exception and architecture features added to whole-brain and short- and long-range features only for "
              f"{lst(TN[t] + ' (' + _nestv(t) + (NEAR_IN if t in exc_alone_near else '') + ')' for t in exc_alone)} without diagnosis in the model"
              + (", and for none once diagnosis was included" if not exc_dx else f", and for {lst(TN[t] for t in exc_dx)} with diagnosis"))
fam_items = [f"{FAMN[m]} improved {lst(f'{TN[t]} ({_g(t, m)})' for t in ts)}" for m, ts in fam_alone.items() if ts]
fam_none = [FAMN[m] for m, ts in fam_alone.items() if not ts]
fam_sent = (("Added alone to diagnosis, " + lst(fam_items + ([f"{lst(fam_none)} improved none"] if fam_none else []), sep="; ")
             + " (Supplementary Table S36).") if fam_items else
            # iteration 5 (M55): every single-family interval over the same-visit diagnosis includes zero
            "Added alone to the diagnosis made at the same visit, each feature family added little (every interval included zero; a partly "
            "circular comparison, as for the whole connectome; Supplementary Table S36).")
dirs = []
for g in ("CN", "MCI", "AD"):
    x = sig_assoc[sig_assoc.group == g]
    if len(x): dirs.append(f"{g} {len(x)}")
_dif = sig_assoc[~sig_assoc.feature.str.contains("coverage", case=False)]
_worse = np.where(_dif.target.isin(["cdrsb", "adas13", "faq"]), _dif.rho > 0, _dif.rho < 0)
worse_with_diff = float(np.mean(_worse)) if len(_dif) else np.nan
_gr = [G4[t]["diff"] for t in PRIMARY_T]
_bi = lambda t: f"{TN[t]} {sgb(BONF[t][0])} to {sgb(BONF[t][1])}"
_both = lambda k, two, many: two if k == 2 else many
bonf_txt = ((f"; with Bonferroni adjustment for the four primary outcomes, "
             + (f"the {100 * BONF_LEVEL:.2f}% intervals of {_both(len(bonf_zero), 'both', 'all')} included zero: " + "; ".join(_bi(t) for t in bonf_zero)
                if not bonf_held else
                (f"the {100 * BONF_LEVEL:.2f}% interval included zero for " + "; ".join(_bi(t) for t in bonf_zero) + " and excluded it for " if bonf_zero else
                 f"the {100 * BONF_LEVEL:.2f}% intervals still excluded zero: ") + "; ".join(_bi(t) for t in bonf_held)))
            if gain_pos_u and BONF else "")
# the Bonferroni-level check as its own sentence after the 95% result and its table (fix round 2: Supplementary Table S36 has no 98.75% intervals)
_bl = lambda k: f"the {100 * BONF_LEVEL:.2f}% interval" if k == 1 else f"the {100 * BONF_LEVEL:.2f}% intervals of {_both(k, 'both', 'all')}"
_bt = lambda t: f"{TN[t]} {sgb(BONF[t][0])} to {sgb(BONF[t][1])}"
bonf_sent = ((" In a sensitivity analysis with Bonferroni adjustment for the four primary outcomes, "
              + (f"{_bl(len(bonf_zero))} included zero (" + "; ".join(_bt(t) for t in bonf_zero) + ")." if not bonf_held else
                 f"{_bl(len(bonf_held))} still excluded zero (" + "; ".join(_bt(t) for t in bonf_held) + ")." if not bonf_zero else
                 f"the {100 * BONF_LEVEL:.2f}% interval included zero for " + lst(f"{TN[t]} ({sgb(BONF[t][0])} to {sgb(BONF[t][1])})" for t in bonf_zero)
                 + " and excluded it for " + lst(f"{TN[t]} ({sgb(BONF[t][0])} to {sgb(BONF[t][1])})" for t in bonf_held) + "."))
             if gain_pos_u and BONF else "")
bonf_short = ("" if not (gain_pos_u and BONF) else
              " (95% intervals not adjusted for the four primary outcomes; "
              + (f"{_both(len(gain_pos_u), 'neither', 'none')} survived Bonferroni adjustment)" if not bonf_held else
                 f"{_both(len(gain_pos_u), 'both', 'all')} survived Bonferroni adjustment)" if not bonf_zero else
                 f"only {lst(TN[t] for t in bonf_held)} survived Bonferroni adjustment)"))
# iteration 5: the composites under the named fix (precision-flagged, non-screening row nearest the scan within 180 days; it5_set.PHCFIX =
# scan/phase4_phcfix), reported beside the main result; how many executive values fail the precision flag under the main rule
C4X = pd.read_csv(it5_set.PHCFIX / "results/comparisons.csv"); SC_X = _scn5(pd.read_csv(it5_set.PHCFIX / "tables/scores.csv"))
_PHCR = json.load(open(chain.P(4) / "phc_rule.json"))
phc_fail = int(_PHCR["phc_exf"]["it4_rule_failing_precision_flag_primary_labelled"])
GX = {t: comp(t, "C+Dx+F1-4", "C+Dx", df=C4X) for t in ("phc_exf", "phc_mem")}
_gx_zero = [t for t in GX if GX[t] is not None and not excl(GX[t].diff_lo, GX[t].diff_hi)]
phc_sent = ((f"For the executive composite, {phc_fail} of the {int(G4['phc_exf'].n)} values from the row nearest the scan failed the "
             f"composite's precision flag; with the precision-flagged, non-screening row nearest the scan within 180 days instead "
             f"(Supplementary Table S36), the gain over diagnosis was "
             + lst(f"{sg(GX[t]['diff'])} for {TN[t]} (95% CI {sgb(GX[t].diff_lo)} to {sgb(GX[t].diff_hi)}; {nsc(t, df=SC_X, n=GX[t].n)})"
                   for t in GX)
             + (", every interval again including zero. " if len(_gx_zero) == len(GX) and not gain_pos_u else
                f", with the interval excluding zero for {lst(TN[t] for t in GX if t not in _gx_zero)}. " if len(_gx_zero) < len(GX) else ". "))
            if phc_fail and all(GX[t] is not None for t in GX) else "")
chain_("SHAP attribution was diffuse (Fig. 8).", [
    # iteration 5 (M53): the range over the four primary scores, MMSE and FAQ given separately; participants with a diagnosis at the scan
    f"Scores within 180 days of the scan were available for {min(_sn4)} to {max(_sn4)} of the {N['primary_n']} primary participants for "
    f"the four primary scores (median interval {lag4_lo}{'–' + str(lag4_hi) if lag4_hi != lag4_lo else ''} days), and for "
    f"{N['score_n_range'][4]} (MMSE) and {N['score_n_range'][5]} (FAQ) (median {_lagf(_lags[4])} and {_lagf(_lags[5])} days; n per group "
    f"in Table 7). "
    f"Covariates alone explained little (out-of-sample R² {p4['cdrsb']['C']:.2f} for CDR sum of boxes and {p4['adas13']['C']:.2f} for "
    f"ADAS-Cog 13); the connectome raised this to {p4['cdrsb']['Conn']:.2f} and {p4['adas13']['Conn']:.2f}, against {p4['cdrsb']['Dx']:.2f} "
    f"and {p4['adas13']['Dx']:.2f} for diagnosis (Table 7, Fig. 6; Supplementary Table S35). {exc_txt_ms}. {fam_sent}",
    f"Added to diagnosis (covariates in both models), the connectome changed the out-of-sample R² by {sg(min(_gr))} to {sg(max(_gr))} "
    f"for the four primary outcomes (ADAS-Cog 13 {g4u('adas13')}; CDR sum of boxes {g4u('cdrsb')}; memory {g4u('phc_mem')}; "
    f"executive function {g4u('phc_exf')}); "
    + (f"the interval excluded zero for {lst(TN[t] for t in gain_pos_u)} (95% intervals, not adjusted for the four primary outcomes; "
       f"Supplementary Table S36).{bonf_sent} " if gain_pos_u else
       # iteration 5: every key gain includes zero; that is 'adds little beyond the same-visit diagnosis' (partly circular), and the
       # permutation test and the gain over covariates alone show that it is not the absence of information
       "every interval included zero (Supplementary Table S36), so the connectome added little beyond the diagnosis made at the same "
       "visit. Because that diagnosis draws on the same visit's cognitive testing, this comparison is partly circular, and an interval "
       "that includes zero does not mean that the connectome carries no information"
       + (f": the permutation test of information beyond diagnosis gave p ≤ {max(float(G4[t].perm_p) for t in perm_dx):.3f} for "
          + ("every score" if len(perm_dx) == len(TN) else lst(TN[t] for t in perm_dx)) if perm_dx else "")
       + (f", and over age, sex and education alone the connectome raised R² by {sg(min(float(GCV[t]['diff']) for t in conn_cov_pos))} to "
          f"{sg(max(float(GCV[t]['diff']) for t in conn_cov_pos))}, with every interval above zero (Supplementary Table S36)" if len(conn_cov_pos) == len(TN) else
          (f", and over age, sex and education alone the connectome's gain excluded zero for {lst(TN[t] for t in conn_cov_pos)}"
           if conn_cov_pos else ""))
       + ". ")
    + phc_sent
    + (f"Within MCI, the connectome predicted {lst(f'{TN[t]} ({m4u(t)}; MCI n = {int(G4M[t].n)})' for t in mci_pos_u)} beyond age, sex and "
       f"education (Supplementary Table S36b). " if mci_pos_u else
       f"In the primary analysis, no gain within MCI was above zero (CDR sum of boxes {m4u('cdrsb')}, MCI n = "
       f"{int(G4M['cdrsb'].n)}; ADAS-Cog 13 {m4u('adas13')}, n = {int(G4M['adas13'].n)}"
       + ((f"; for {lst(TN[t] for t in mci_below)} the interval lay below zero, so the connectome model predicted worse than covariates alone"
           + "".join(f" ({TN[t]} {m4u(t)}, n = {int(G4M[t].n)}{NEAR_IN if near_ci(G4M[t].diff_lo, G4M[t].diff_hi) else ''})"
                     for t in mci_below if t not in ("cdrsb", "adas13"))) if mci_below else "")
       + "; Supplementary Table S36b). ")
    + f"Of the within-diagnosis partial correlations, {N['p4_assoc'][0]} of {N['p4_assoc'][1]} survived correction ("
    + (f"{', '.join(dirs)}" + (f", none within {lst_or(g for g in ('CN', 'MCI', 'AD') if not any(d.startswith(g + ' ') for d in dirs))}"
                               if len(dirs) < 3 else "") + "; " if dirs else "") + "Supplementary Fig. S6)"
    + ("; in every significant correlation with diffusivity, higher diffusivity went with worse scores." if worse_with_diff == 1 else
       f"; in {100 * worse_with_diff:.0f}% of the significant correlations with diffusivity, higher diffusivity went with worse scores."
       if np.isfinite(worse_with_diff) else ".")]
    + ([PRED_SENS] if PRED_SENS else []))     # fix round 4: after the primary results it refers to (it stood before them)

# ======================================================== discussion
strike("In this cross-sectional ADNI sample, length-dependent analysis revealed structure that whole-brain measures do not.")
chain_("In this cross-sectional ADNI sample, length-dependent analysis revealed structure that whole-brain measures do not.", [
    f"In connectomes reconstructed with one recipe and anatomically constrained tractography from a protocol-controlled ADNI sample, "
    + ("diffusivity was higher in MCI and in AD than in CN in every functional network" if all_diff_early else
       "diffusivity was higher in MCI and in AD than in CN in most functional networks")
    # iteration 5: the CN-MCI point ranking only, with its margin (differences between networks were not tested)
    + (f", with the largest point estimates in CN versus MCI{', by a small margin,' if lead5_small else ''} in {NETN[lead5_net]} connections, "
       if lead5_net else ", ")
    + (f"and FA was lower in AD in {nets_word(fa_ad)} of {nets_word(NNET)} networks in the primary analysis, consistent with ADNI "
       f"tract-based studies in which diffusivity changes were the more widespread (Nir et al. 2013; Zavaliangos-Petropulu et al. 2019). " if fa_ad else
       "while FA barely differed, consistent with ADNI tract-based studies (Nir et al. 2013; Zavaliangos-Petropulu et al. 2019). ")
    + ("Over all connections, these effects depended little on connection length" if len_little else "Effects differed between short and long connections")
    + ((f"; among exception edges, long-range exceptions were the more affected in {lst(VS[c] for c in ex_long_firm)} in the primary analysis"
        + (f", a result that did not hold {ex_ctrl_txt}. " if ex_zero6 else ". "))
       if ex_long_firm else ". ")
    + f"Exception edges contained a stable, anatomically coherent core"
    + (f" whose lower coverage in AD went with lower overall connectivity. " if cov_sig and cov_adj_gone and cov_adj_gone2 else
       " whose coverage was lower in AD. " if cov_sig else
       " whose coverage differences went with overall connectivity. " if cov_follow else ". ")
    + (f"Added to diagnosis, connectome measures gave small gains in explaining {lst(TN[t] for t in gain_pos_u)} in the primary analysis"
       + (", which did not survive correction for the four primary outcomes." if bonf_zero and not bonf_held else ".") if gain_pos_u else
       "Beyond the diagnosis made at the same visit, connectome measures added little to the explanation of cognitive scores, a partly "
       "circular comparison.")])
ops.append({"op": "strike_insert", "find": "Length-dependent disruption", "exact": True, "new": [["blue", "Diffusivity and connection length"]]})
strike("The long-range lead in the earliest contrast is the most robust finding.")
_fails = {}
for c, ms in fail_short.items():
    _fails.setdefault(tuple(ms), []).append(c)
fail_txt = lst(f"{lst(m for m, _ in ms)} did not separate CN from MCI in every network {lst_or(COND_TXT7[c] for c in cs)} "
               f"({lst(f'{k} of {NNET}' for _, k in ms)} networks{' in each' if len(cs) > 1 else ''})" for ms, cs in _fails.items())
lost_items = ((["the short-range predominance (earlier analysis: " + lst(f"{VS[ct]} {sg(pubsr('TR', ct)['diff'])}" for ct in pub_short)
                + "; pooled sample now " + lst(f"{sg(srlr('C0', 'TR', ct)['diff'])}" for ct in pub_short) + ")"] if pub_short and not c0_short else [])
              + ([f"the frontoparietal short-range exception AxD effect (pooled sample δ = {mi(fp0[0])}, q = {qf(fp0[1])}"
                  + (f"; {lst(m_ for m_, _, _ in fp0_sig)} of these edges did differ there" if fp0_sig else "") + ")"] if not sig(fp0[1]) else []))
len_sources = ([f"the mixed model ({lst(VS[ct] for ct in lmm_by_ct)}; uncorrected)"] if wb_lmm and lmm_neg else []) \
    + (["the limbic slopes (uncorrected)"] if lb_perm and lb_neg else []) + (["the DKT parcellation"] if dkt_perm and dkt_mdrd_neg else [])
# iteration 5: the limbic slopes now partly survive correction across their 12 tests
len_sources5 = ([f"the mixed model ({lst(VS[ct] for ct in lmm_by_ct)}; uncorrected)"] if wb_lmm and lmm_neg else []) \
    + ([("the limbic slopes (" + (f"{len(lb_q_ok)} of {len(lb_perm)} surviving correction across the 12 limbic tests)" if lb_q_ok else "uncorrected)"))]
       if lb_perm and lb_neg else []) + (["the DKT parcellation"] if dkt_perm and dkt_mdrd_neg else [])
_fa_samp5 = fa_c0 > fa_ad and fa_c1 <= fa_ad and not _fa_samp
from_mci = (wb_lmm and lmm_neg and "CN-MCI" in lmm_by_ct) or any(ct == "CN-MCI" for ct, _ in lb_perm) or any(ct == "CN-MCI" for ct, _ in dkt_perm)
chain_("The long-range lead in the earliest contrast is the most robust finding.", [
    f"The most consistent finding is an early, widespread increase in diffusivity: AxD and MD separated CN from MCI in all "
    f"{nets_word(NNET)} networks in the primary analysis"
    + (", and also " + lst([COND_TXT7[c] for c in held_c7] + ([f"with the second parcellation (all {nets_word(_dkn)} of its networks)"] if dkt_wide else [])
                           + (["without the flagged sessions"] if flag_wide else [])) if held_c7 or dkt_wide or flag_wide else "")
    + (f"; {fail_txt}" if failed_c7 else "") + ". "
    + (f"Differences between MCI and AD were less robust: AxD, MD and RD differed in {ma_fmt(ma_prim)} networks in the primary analysis, "
       + lst(([f"in {ma_fmt(ma_weak['FL'])} {CL['FL']}"] if "FL" in ma_weak else [])
             + [f"in {ma_fmt(v)} {CL[c]}" for c, v in ma_weak.items() if c != "FL"])
       # iteration 5: after atrophy and lesion adjustment they now persist (iteration 4: none)
       + (f", whereas after atrophy and lesion adjustment they persisted in {ma_fmt(ma_by['C5'])}" if "C5" in ma_rest and min(ma_by["C5"]) > 0 else "")
       + " (Results). " if ma_weak else "")
    + (("Connection length modulated these effects little: the short-minus-long difference included zero in every contrast, and "
        + (f"no whole-brain slope on length differed from zero by permutation, the primary test (p ≥ {wb_minp:.3f}). " if not wb_perm else
           # iteration 5: one uncorrected slope (FA in CN versus AD), larger on longer connections, which does not survive correction
           f"{count_word(len(wb_perm), 'whole-brain slope')} on length had uncorrected permutation p < 0.05 ("
           + lst(f"{m} in {VS[ct]}, {pf(slope('Whole brain', ct, m).I_delta_p)}, {_wbdir(ct, m)}" for ct, m in wb_perm)
           + f"), {'which' if len(wb_perm) == 1 else 'none of which'} {'did not survive' if len(wb_perm) == 1 else 'survived'} correction "
             f"across the 12 whole-brain tests. ")
        + (f"The bootstrap interval excluded zero for {lst(wb_items[wb_slope_ex.index(k)] for k in _wb_ex_other)}" if _wb_ex_other else "")
        + ((", and " + lst(len_sources5) if _wb_ex_other else cap1(lst(len_sources5))) + " showed slightly larger MD and RD effects on shorter connections"
           + (", from the CN–MCI contrast onwards" if from_mci else "") if len_sources5 else "")
        + (". " if _wb_ex_other or len_sources5 else ""))
       if len_little else "Connection length modulated these effects only modestly. ")
    + ("The data therefore do not support the stage-specific crossover from long- to short-range vulnerability that our earlier analysis "
       "suggested by analogy with multiple sclerosis (Meijer et al. 2020) and ageing (Chakraborty et al. 2025). " if tr_equal and not long_lead_early else "")
    + ((f"Among exception edges, whose effects were smaller than those over all edges, the effects on long-range exceptions exceeded those "
        f"on short-range exceptions in {lst(VS[c] for c in ex_long_firm)} ({lst(cin(EX2[c]) for c in ex_long_firm)}). This difference rests on "
        f"sparse exception subsets"
        + (f" and did not hold {lst(ex_fail_short_ms)}" if ex_fail_short_ms else "")
        + ", so it should be confirmed in an independent cohort before it is interpreted. ") if ex_long_firm and _ex_smaller else
       (f"Among exception edges, the effects on long-range exceptions exceeded those on short-range exceptions in "
        f"{lst(VS[c] for c in ex_long_firm)} ({lst(cin(EX2[c]) for c in ex_long_firm)}); this rests on sparse exception subsets"
        + (f" and did not hold {lst(ex_fail_short_ms)}" if ex_fail_short_ms else "")
        + ", so it should be confirmed in an independent cohort before it is interpreted. ") if ex_long_firm else "")
    + "AxD and RD effects should not be read as specific markers of axonal or myelin pathology (Beaulieu 2002; Wheeler-Kingshott and "
      "Cercignani 2009).",
    f"Sample and reconstruction both mattered. The earlier analysis (mixed-route connectomes, pooled n = 530; ADNI enrolment groups) "
    f"reported FA differences "
    f"between CN and AD in {nets_word(fap)} networks (of ten in that analysis), with DMN FA as the leading MCI–AD effect (δ = "
    f"{mi(dmn_pub)}), a long-range lead in CN versus MCI"
    + (", a short-range predominance once AD was established" if pub_short else "")
    + f" and a frontoparietal exception effect late in the disease (δ = {mi(fp_pub[0])}, q = {qf(fp_pub[1])}). With the new connectomes "
      f"in the pooled, unadjusted sample ({POOLN}), which like the earlier analysis includes participants with AD scanned under ADNI-2 "
      f"({a2['AD']} of {po['AD']}), FA "
    + (f"still separated CN from AD in {'all ' if fa_c0 == NNET else ''}{fa_c0 if fa_c0 != NNET else nets_word(NNET)} networks" if fa_c0 > fa_ad else
       f"separated CN from AD in {fa_c0} networks")
    + (f" and DMN FA separated MCI from AD (δ = {mi(dmn0[0])}, q = {qf(dmn0[1])})" if sig(dmn0[1]) else f" and DMN FA did not separate MCI from AD (δ = {mi(dmn0[0])}, q = {qf(dmn0[1])})")
    + f". Within ADNI-3, in the primary analysis, FA separated CN from AD in {nets_word(fa_ad)} networks and DMN FA "
    + (f"did not separate MCI from AD ({de('WB|DMN|FA', 'MCI-AD')})" if not sig(dmn2[1]) else f"again separated MCI from AD ({de('WB|DMN|FA', 'MCI-AD')})")
    + (f", also without adjustment ({fa_c1} networks; DMN FA δ = {mi(dmn1[0])}, q = {qf(dmn1[1])})" if _fa_samp or _fa_samp5 else "")
    + ". " + fa5_disc
    # fix round 4: atrophy and lesion adjustment widens the FA differences, so the FA findings depend on it as well as on the sample
    + (("The FA findings therefore depended on the sample, which in the pooled analysis includes the ADNI-2 scans of the AD group"
        + (", and on atrophy and lesion adjustment" if fa5_wider else "") + ", rather than on the reconstruction. ") if _fa_samp else
       # iteration 5: DMN FA now separates MCI from AD within ADNI-3 too, so only the CN-AD network count depends on the sample
       ("The number of networks in which FA separated CN from AD therefore depended on the sample, which in the pooled analysis includes "
        "the ADNI-2 scans of the AD group" + (", and on atrophy and lesion adjustment" if fa5_wider else "") + ", rather than on the "
        "reconstruction. ") if _fa_samp5 else "")
    + (f"The long-range lead was not significant on the earlier connectomes either once the dependence between cells was respected "
       f"({cin(pub_lead)}). " if not excl(pub_lead.ci_lo, pub_lead.ci_hi) else "")
    + ((cap1(lst(lost_items)) + (" was" if len(lost_items) == 1 else " were") + " not reproduced with the new connectomes and the "
        "diagnosis at the scan even in the pooled sample"
        + (", whereas the CN–MCI and CN–AD diffusivity findings were reproduced in every network. " if all_diff_early else ". "))
       if lost_items else ("The CN–MCI and CN–AD diffusivity findings were reproduced in every network. " if all_diff_early else ""))
    + "Findings that depend on FA should be tested within one acquisition protocol"
    + (" and with and without adjustment for atrophy and lesions" if fa5_wider else "")
    + ", and findings that depend on connection length against more than one reconstruction."])
strike("The exception rule identified a reproducible wiring object.")
chain_("The exception rule identified a reproducible wiring object.", [
    f"The exception rule identified a reproducible wiring object. Most exceptional edges were individual, yet a core of {N['core_n']} "
    f"edges recurred across participants with "
    + ("near-perfect split-half stability" if min(d0w, d2w) >= 0.9 else "good split-half stability")
    + " and was anatomically coherent, including adjacent frontal and sensorimotor pairs (Table 5). "
    + ("Its coverage was lower in AD with a core defined in controls alone, so the difference is not an artefact of circular definition, "
       f"but it disappeared after adjustment for edge density and total connection strength (for the core recomputed in the primary sample, "
       f"{core_p2_n} edges" + (f", and for the {N['core_n']}-edge core in the pooled sample" if cov_adj_gone0 else "") + "), and core edges "
       + ("carried smaller group differences in strength than matched non-core edges. " if core_smaller and not core_larger else
          "did not carry larger group differences in strength than matched non-core edges. ")
       + "The core is therefore better read as a stable description of the strongest wiring, whose coverage goes with overall "
         "connectivity, than as a specific target of disease. " if B3.loc["CN-AD", "share_p_below_05"] >= 0.95 and cov_adj_gone2
       and not core_larger else
       "Its coverage differences are described in the Results with their qualifications. ")
    + (f"With FA as the edge weight almost no shared core emerged, so the core reflects connection strength. "
       if np.isfinite(fa_core_n) and fa_core_n < 5 else "")
    + f"A higher proportion of short-range exceptions was described in one healthy-ageing cohort without a formal test (Chakraborty et al. "
      f"2025); here per-network exception burden and strength differed between groups in {bc[0]} of {bc[1]} network × range × "
      f"burden-or-strength × contrast cells in the pooled, unadjusted sample ({bur_n}). "
    + (f"The differences ran in both directions (CN versus AD: {bur_dir['CN-AD'][0]} cells higher and {bur_dir['CN-AD'][1]} lower in AD)"
       if bur_dir["CN-AD"][0] and bur_dir["CN-AD"][1] else f"In CN versus AD, {sum(bur_dir['CN-AD'])} cells differed")
    + (f", and short-range exception burden was more often lower than higher in the later group ({sr_bur_low} of "
       f"{sr_bur_low + sr_bur_high} significant cells), so there was no shift towards short-range exceptions" if sr_bur_low > sr_bur_high else
       f", and short-range exception burden was higher in the later group in {sr_bur_high} of {sr_bur_low + sr_bur_high} significant cells")
    + "; this analysis was not repeated within ADNI-3."])
ex_mci_txt = lst(CLS[c] for c in ex_mci_lead)
si("Our structural results are compatible with an early long-range vulnerability shared with ageing and multiple sclerosis (Meijer et al. 2020; Chakraborty et al. 2025), but the later predominance of short-range effects is specific to the contrasts involving AD, and we measured neither dynamics nor coupling.",
   (("Over all connections, our structural results do not show the early long-range vulnerability described in ageing and multiple "
     "sclerosis (Meijer et al. 2020; Chakraborty et al. 2025) or a later predominance of short-range effects"
     + ("; the small length dependence we found favoured shorter connections from the earliest contrast and was not specific to AD"
        # iteration 5: the one uncorrected whole-brain slope that went the other way is named
        + (f" (the {lst(f'{m} slope in {VS[ct]}' for ct, m in wb_perm if slope('Whole brain', ct, m).I_delta > 0)}, with uncorrected p < 0.05, "
           f"was larger on longer connections and did not survive correction)"
           if any(slope('Whole brain', ct, m).I_delta > 0 for ct, m in wb_perm) and not wb_perm_qok else "")
        if len_sources and from_mci else "")
     + ((f". Among exception edges, a long-range lead in CN versus MCI appeared only in some sensitivity analyses ({ex_mci_txt})"
         if len(ex_mci_lead) > 1 else
         f". Among exception edges, a long-range lead in CN versus MCI appeared only {CL[ex_mci_lead[0]]}"
         + (f", and only just (upper limit {sgb(ex_mci[ex_mci_lead[0]].ci_hi)})" if near_ci(ex_mci[ex_mci_lead[0]].ci_lo, ex_mci[ex_mci_lead[0]].ci_hi) else ""))
        if ex_mci_lead and not EX2["CN-MCI"].ci_hi < 0 else "")
     + ". We measured neither dynamics nor coupling.")
    if not long_lead_early and not pooled_short or tr_equal else
    "We measured neither dynamics nor coupling."))
si("Median edge length was also higher in AD (131.4 mm) than in CN (123.6 mm), whereas average tract length falls with age in healthy cohorts (Petkoski et al. 2023; Chakraborty et al. 2025); because 33 of the 78 AD scans came from the ADNI-2 protocol we did not interpret this difference.",
   f"Median streamline length was {LG['AD']:.0f} mm in AD and {LG['CN']:.0f} mm in CN in the primary sample"
   + (", so the shortening of tracts reported for healthy ageing (Petkoski et al. 2023; Chakraborty et al. 2025) was not seen between "
      "the diagnostic groups." if abs(LG["AD"] - LG["CN"]) < 3 else
      f", {'shorter' if LG['AD'] < LG['CN'] else 'longer'} in AD (Petkoski et al. 2023; Chakraborty et al. 2025)."))
si("Our class boundaries (78.7 and 171.0 mm)", f"Our class boundaries ({N['SR']:.1f} and {N['LR']:.1f} mm, straight-line distances)")
strike("The cognitive analyses support restraint.")
f2_n = len(fam_alone.get("C+Dx+F2", [])); f4_t = fam_alone.get("C+Dx+F4", [])
# fix round 2: the family and nested results are those of the primary analysis; what changes without the flagged sessions and in the pooled sample
f2_nf = len(fam_alone_f.get("C+Dx+F2", [])); f4_tf = fam_alone_f.get("C+Dx+F4", [])
_pool_q = f"in the pooled sample, the gain for {lst(TN[t] for t in pool_lost)} did not exclude zero" if pool_lost else ""
cog_q_ms = ((bonf_short[:-1] + (f"; {_pool_q}" if _pool_q else "") + ")") if bonf_short else (f" ({_pool_q})" if _pool_q else ""))
_fl_fam = ([f"short- and long-range features improved {scores_word(fam_alone_f.get('C+Dx+F2', []))}"] if f2_nf != f2_n else []) \
    + ([f"exception architecture improved {scores_word(f4_tf)}"] if set(f4_tf) != set(f4_t) else [])
_nest_chg = set(nest_f) != set(nest_p)
_wd = (f" (without diagnosis they added only for {lst(TN[t] + (' (near the cut-off)' if t in exc_alone_near else '') for t in exc_alone)} in the primary analysis" if exc_alone else
       " (without diagnosis they added for none in the primary analysis" if _nest_chg else "")
_wd += ((f", but for {scores_word(nest_f)} without the flagged sessions" if _nest_chg else "") + ")") if _wd else ""
chain_("The cognitive analyses support restraint.", [
    "With scores taken close to the scan and analysed as continuous measures, "
    + (f"connectome measures added to the diagnostic label for {lst(TN[t] for t in gain_pos_u)} in the primary analysis, by a few points "
       f"of explained variance{cog_q_ms}" if gain_pos_u else
       # iteration 5 (M79): adds little beyond the same-visit diagnosis; partly circular; the gain over covariates alone shows information
       "connectome measures added little to the diagnosis made at the same visit (every interval of the gain included zero"
       + (", also without the flagged sessions and in the pooled sample)" if gain_pool_none else ")"))
    + ("" if mci_pos_u else ", and not within MCI (no within-MCI gain was above zero in the primary analysis)")
    + ("" if gain_pos_u else
       ". The comparison is partly circular: ADNI's diagnosis at a visit uses that visit's CDR and memory testing, so it absorbs most of the "
       "variance that the connectome shares with cognition"
       + ("; over age, sex and education alone, the connectome's gain excluded zero for every score" if len(conn_cov_pos) == len(TN) else ""))
    + (". The connectome alone explained less than diagnosis for every score. " if all(p4[t]["Conn"] < p4[t]["Dx"] for t in TN) else ". ")
    + ((f"In the primary analysis, short- and long-range features added alone to diagnosis improved "
        f"{nets_word(f2_n) if f2_n < 10 else f2_n} of the six scores"
        + (f", and exception architecture, which includes core coverage, improved {lst(TN[t] for t in f4_t)} "
           f"({lst(sg(comp(t, 'C+Dx+F4', 'C+Dx')['diff']) for t in f4_t)})" if f4_t else "")
        + (f"; without the flagged sessions, {lst(_fl_fam)} (Results)" if _fl_fam else "") + ". ") if f2_n or f4_t else "")
    + (("Once diagnosis and the whole-brain and short- and long-range features were in the model, exception and architecture features "
        "added little" + (", with or without the flagged sessions" if not nestdx_f else "") + _wd
        + ", so the core carries little cognitive information beyond diagnosis and the other connectome measures. ") if not exc_dx else
       f"Exception and architecture features added to diagnosis and the other connectome measures for {lst(TN[t] for t in exc_dx)}. ")
    + ("The earlier analysis, which classified MMSE bands and CDR levels in fewer participants with scores taken years from the scan, "
       "found the connectome no better than diagnosis; with continuous scores close to the scan that conclusion largely stands, "
       f"qualified by the small gains for {lst(TN[t] for t in gain_pos_u)}." if gain_pos_u else
       # iteration 5 (M81)
       "The earlier analysis, which classified MMSE bands and CDR levels in fewer participants with scores taken years from the scan, "
       "found the connectome no better than diagnosis; with continuous scores close to the scan and the diagnosis at the scan as the "
       "reference, that conclusion stands.")])
strike("Several limitations apply. The design is cross-sectional")
lim_ctrl = ([f"FA differences in AD"] if fa_lower else []) + (["MCI–AD diffusivity differences"] if ma_weak else []) \
    + (["the long-range exception effect"] if ex_long_firm and ex_zero else [])
chain_("Several limitations apply. The design is cross-sectional", [
    f"Several limitations apply. The design is cross-sectional, so stage-dependent patterns are differences between groups and not "
    f"trajectories. "
    # iteration 5 (M86): how the groups were assigned, and who was left out
    f"Diagnostic groups are ADNI's diagnosis at the visit nearest the scan. For {brk_prim} primary participants it came from the visits "
    f"before and after the scan, both more than 180 days away, and {nodx_n} participants without a usable diagnosis at the scan were left "
    f"out; the {smc} participants enrolled with subjective memory concern stayed out of every group. "
    f"Only {pr['AD']} participants had a diagnosis of AD at an ADNI-3 scan, which limits power in the AD contrasts, "
    f"and amyloid PET within 180 days was available for {amy_n} of the {N['primary_n']} primary participants, with {amy_ad} amyloid-positive "
    f"participants with AD, so Alzheimer pathology cannot be fully separated from other causes of impairment. "
    + (f"Several AD-stage results ({lst(lim_ctrl)}) were weaker under some confound controls"
       + ("; FA differences in AD were instead wider after atrophy and lesion adjustment" if fa_lower and fa5_wider else "")
       # iteration 5 (M84): the numbers of that adjustment, and the MCI-AD diffusivity differences that persist there
       + (f" (CN versus AD {fa_by['C5']} networks against {fa_ad} in the primary analysis, MCI versus AD {famci_by.get('C5', 0)} against {fa_mciad})"
          if fa_lower and fa5_wider and "C5" in fa_by else "")
       + (f", where MCI–AD diffusivity differences persisted ({ma_fmt(ma_by['C5'])} networks for AxD, MD and RD)"
          if fa_lower and fa5_wider and "C5" in ma_rest and min(ma_by["C5"]) > 0 else "") + ". " if lim_ctrl else "")
    + f"Distortion correction relied on a synthetic undistorted image, because field maps were not acquired for every scanner; "
    f"sessions in which it appeared to fail were flagged and the analyses repeated without them. Tractography has known limits for "
    f"crossing fibres and for assigning lengths; the acquisition was predominantly single-shell, and for uniformity only the b = 1000 "
    f"s/mm² shell was modelled, with single-tissue deconvolution and the diffusion tensor, whose measures are not specific to axonal or "
    f"myelin change. Class boundaries depend on control quartiles of a straight-line distance, which is why length was also analysed "
    f"continuously. "
    + (("The cognitive gains were judged by 95% intervals not adjusted for the four primary outcomes"
        + (f", and {_both(len(gain_pos_u), 'neither', 'none')} survived Bonferroni adjustment" if gain_pos_u and BONF and not bonf_held else ""))
       if gain_pos_u else
       # iteration 5 (M85)
       "The comparison of the connectome with diagnosis is partly circular, because ADNI's diagnosis at the scan visit uses that visit's "
       "cognitive testing")
    + f". The network mapping is "
    f"approximate, the brainstem could not be analysed, and the second parcellation differs in its limbic regions. Exception subsets are "
    f"sparse in some networks."])
strike("Structural disruption across the Alzheimer's spectrum depends on tract length")
COND_SHORT7 = {**COND_SHORT, "C0": "the pooled sample", "C7": "amyloid-defined groups"}
chain_("Structural disruption across the Alzheimer's spectrum depends on tract length", [
    "White-matter diffusivity is raised in MCI and AD across functional networks, on short and long connections alike"
    + (", with at most slightly larger effects on shorter connections" if len_sources5 else "")
    # iteration 5 (M87): FA lower in fewer networks than diffusivity, when that is what the counts say
    + ((", and FA is lower once AD is established, in fewer networks than diffusivity" if fa_ad < min(int(dif[m][1]) for m in MA) else
        ", and FA is lower once AD is established in the primary analysis") if fa_ad else "")
    + ((f"; among exception edges, long-range effects exceeded short-range effects between {lst(c.replace('-', ' and ') for c in ex_long_firm)} in "
        f"the primary analysis" + (f", a result that did not survive {WORD.get(len(ex_zero6), len(ex_zero6))} of {WORD.get(ex_nctrl6, ex_nctrl6)} "
                                   f"confound controls and should be confirmed in an independent cohort" if ex_zero6 else
                                   ", which should be confirmed in an independent cohort")) if ex_long_firm else "")
    + "; a stable core of exceptionally strong connections recurs across individuals"
    + (", and its lower coverage in AD goes with lower overall connectivity" if cov_sig and cov_adj_gone and cov_adj_gone2 else
       ", and its coverage differences go with overall connectivity" if cov_follow else "")
    + (f"; and connectome measures add small gains to diagnosis for {lst(TN[t] for t in gain_pos_u)}"
       + (", which did not survive correction for the four primary outcomes. " if bonf_zero and not bonf_held else
          f", of which only the gain for {lst(TN[t] for t in bonf_held)} survived correction for the four primary outcomes. " if bonf_zero else ". ")
       if gain_pos_u else
       # iteration 5 (M90)
       "; and connectome measures add little to the diagnosis made at the same visit in explaining cognition (a partly circular "
       "comparison). ")
    + ("The early diffusivity findings held under " + lst(["adjustment for demographics"] + [COND_SHORT[c] for c in held_c]
                                                          + (["a second parcellation"] if dkt_wide else [])) + ", in "
       "connectomes reconstructed with one recipe and anatomically constrained tractography. " if held_c else "")
    + "These findings provide a basis for later work linking connection "
      "length, strength and microstructure to communication between regions, for example through conduction delays and structure–function "
      "coupling estimated by combining tractography with EEG or MEG (López-Sanz et al. 2016; Babiloni et al. 2018; Zhang et al. 2021; "
      "Sorrentino et al. 2021; Sorrentino et al. 2022), none of which was measured here. Longitudinal data will be needed to establish "
      "whether these group differences represent progression within individuals."])
# back matter: AI use, data availability, acknowledgement wording
si("were used to assist with writing analysis code and with drafting and editing the manuscript text. All analyses were run, and all numbers, interpretations and references were checked, by the authors, who take full responsibility for the content.",
   "were used to write analysis code, to run analyses under the authors' direction and to draft and edit the manuscript text. All "
   "numbers, interpretations and references were checked by the authors, who take full responsibility for the content.")
ops.append({"op": "strike_insert", "find": "Analysis code is available at https://github.com/p22ai003-tech/adni-structural-connectome.",
            "new": [["blue", "Code for the processing recipe and the analyses reported here will be released at "
                              "https://github.com/p22ai003-tech/adni-structural-connectome on acceptance."],
                    ["todo", " [the repository now holds the earlier pipeline: push a tagged release of this code before submission and cite the tag]"]]})
ACK_OLD = ("Data collection and sharing for this project was funded by the Alzheimer's Disease Neuroimaging Initiative (ADNI) (National "
           "Institutes of Health Grant U01 AG024904) and DOD ADNI (Department of Defense award number W81XWH-12-2-0012).")
ACK_MID = ("ADNI is funded by the National Institute on Aging, the National Institute of Biomedical Imaging and Bioengineering, and through "
           "generous contributions from the following:")
ACK_TAIL = ("The Canadian Institutes of Health Research is providing funds to support ADNI clinical sites in Canada. Private sector "
            "contributions are facilitated by the Foundation for the National Institutes of Health (www.fnih.org). The grantee "
            "organization is the Northern California Institute for Research and Education, and the study is coordinated by the "
            "Alzheimer's Therapeutic Research Institute at the University of Southern California. ADNI data are disseminated by the "
            "Laboratory for Neuro Imaging at the University of Southern California.")
ops.append({"op": "strike_insert", "find": ACK_OLD,
            "new": [["blue", "Data collection and sharing for the Alzheimer's Disease Neuroimaging Initiative (ADNI) is funded by the National "
                              "Institute on Aging (National Institutes of Health Grant U19AG024904). The grantee organization is the Northern "
                              "California Institute for Research and Education."]]})
si(ACK_MID, "In the past, ADNI has also received funding from the National Institute of Biomedical Imaging and Bioengineering, the "
            "Canadian Institutes of Health Research, and private sector contributions through the Foundation for the National Institutes "
            "of Health (FNIH) including generous contributions from the following:")
ops.append({"op": "strike_insert", "find": ACK_TAIL, "new": [["todo", "[confirm this wording against the acknowledgement text of the current ADNI Data Use Agreement]"]]})
ops.append({"op": "strike_insert", "find": "[ADNI's published citation text is dated 2016; check whether the ADNI-3/ADNI-4 data used here require updated funding wording; add any personal acknowledgements]",
            "new": [["todo", "[add any personal acknowledgements]"]]})

# ======================================================== tables
a, f = N["age"], N["female"]
row("Participants, n", ["Participants with a diagnosis at the scan, after quality control, n", str(po["CN"]), str(po["MCI"]), str(po["AD"]), str(N["pooled_n"])])
row("ADNI-2 protocol, n", [None, str(a2["CN"]), str(a2["MCI"]), str(a2["AD"]), str(sum(a2.values()))])
row("ADNI-3 and ADNI-4 protocols, n", ["ADNI-3 protocol (primary sample), n", str(pr["CN"]), str(pr["MCI"]), str(pr["AD"]), str(N["primary_n"])])
row("With MMSE and CDR, n", ["Primary sample with CDR sum of boxes within 180 days, n"] + [str(N["cdrsb_n_primary"][g]) for g in ("CN", "MCI", "AD")]
    + [str(sum(N["cdrsb_n_primary"].values()))])
row("Age, years", [None] + [f"{a[g][0]} ({a[g][1]})" for g in ("CN", "MCI", "AD")] + [f"{N['age_all'][0]} ({N['age_all'][1]})"])
row("Female, n (%)", [None] + [f"{f[g][0]} ({f[g][1]})" for g in ("CN", "MCI", "AD")] + [f"{N['female_all'][0]} ({N['female_all'][1]})"])
_pv = lambda p: "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
si("Age did not differ between groups (Kruskal–Wallis p = 0.14), whereas the proportion of women did (χ² p = 0.023).",
   # iteration 5 (M100): groups are the diagnosis at the scan; who is not in a group, and why
   f"Values are mean (SD) or n (%). Participants with an ADNI diagnosis at the diffusion scan who passed quality control ({N['n_sessions']} "
   f"sessions reconstructed; {smc} enrolled with subjective memory concern not grouped; {excl_txt} excluded by quality control; "
   f"{nodx_n} without a usable diagnosis at the scan). Age {'differed' if N['age_kw_p'] < 0.05 else 'did not differ'} between groups (Kruskal–Wallis {pf(N['age_kw_p'])}), the proportion "
   f"of women {'differed' if N['female_chi2_p'] < 0.05 else 'did not differ'} (χ² {pf(N['female_chi2_p'])}) and years of education "
   f"{'differed' if T1P['edu'] < 0.05 else 'did not differ'} (Kruskal–Wallis {_pv(T1P['edu'])}); in the primary sample, age "
   f"({_pv(T1P['age_p'])}), sex (χ² {_pv(T1P['sex_p'])}) and education ({_pv(T1P['edu_p'])}) "
   + ("also differed between groups." if all(T1P[k] < 0.05 for k in ("age_p", "sex_p", "edu_p")) else "were compared in the same way."))
si("MCI includes 15 participants enrolled with subjective memory concern.", "")
si("In ADNI-3 alone, coverage differed for CN–MCI (p = 0.045) and CN–AD (p = 0.040) but not MCI–AD (p = 0.50); only the CN–MCI effect kept its pooled size.", "")
strike("One-vs-rest Extra Trees model. Chance AUC = 0.500")
si("Table 2. Number of functional networks (of ten) in which each measure separated diagnostic groups (q < 0.05).",
   f"Table 2. Number of functional networks (of {nets_word(NNET)}) in which each measure separated diagnostic groups (q < 0.05).")
for m in ("AxD", "MD", "RD", "FA"):
    row(m, [None] + [str(x) for x in P2c[m]])
si("Benjamini–Hochberg correction; n = 530.", f"Benjamini–Hochberg correction; primary sample (ADNI-3; {PRIMN}), adjusted for age, sex and education.")
row("Contrast", [None, None, None, None, "Short − long [95% CI]"])
for ct, lab_ in (("CN-MCI", "CN vs MCI"), ("CN-AD", "CN vs AD"), ("MCI-AD", "MCI vs AD")):
    v = TR2[ct]
    row(lab_, [None, f"{v.sr_mean:.3f}", f"{v.lr_mean:.3f}", "Neither" if v.ci_lo < 0 < v.ci_hi else ("Short-range" if v.ci_lo > 0 else "Long-range"),
               f"{sg(v['diff'])} [{sgb(v.ci_lo)}, {sgb(v.ci_hi)}]"])
si("Mean absolute Cliff's δ across forty network-by-measure cells (FA, MD, RD and AxD in ten networks) per range class;",
   f"Mean absolute Cliff's δ across the {NCELL} network-by-measure cells (FA, MD, RD and AxD in {nets_word(NNET)} networks) per range class.")
si("p compares short- and long-range values across the forty cells. Cells are not independent. Paired Wilcoxon signed-rank test.",
   f"The difference is given with its 95% interval from 2,000 subject-level bootstrap resamples, which respects the dependence "
   f"between cells (the bootstrap draw of the confound-control analysis, Supplementary Table S29; Supplementary Table S31 repeats the "
   f"statistic with a separate draw); primary sample ({PRIMN}), adjusted for age, sex and education.")
NM = {"Salience_VAN": "Salience/VAN"}
for gran, kind in (("Whole brain", "WB"), ("SR/LR tracts", "TR"), ("Exceptions", "EX")):
    for ct in ("CN-AD", "CN-MCI", "MCI-AD"):
        L_ = ldr[f"{kind}|{ct}"]; netn = " = ".join(dict.fromkeys(NM.get(x[0], x[0]) for x in L_)); meas = " = ".join(dict.fromkeys(x[1] for x in L_))
        later = ct.split("-")[1]
        row(gran, ["SR/LR edges" if kind == "TR" else None, None, netn, meas, f"Higher in {later}" if L_[0][2] < 0 else f"Lower in {later}",
                   mi(L_[0][2]), qf(L_[0][3])], second=ct.replace("-", "–"))
si("Table 4. Leading effect by connectome granularity and diagnostic contrast (n = 530).", "Table 4. Leading effect by connectome granularity and diagnostic contrast (primary sample).")
ops.append({"op": "insert_after", "find": "BH-FDR, Benjamini–Hochberg false discovery rate.",
            "new": [["blue", f" Salience/VAN, salience/ventral attention network; AxD, MD and RD, axial, mean and radial diffusivity. "
                              f"Leading effect: the largest |δ| among effects with q < 0.05; A = B: within 0.005 of the largest |δ|, δ and q "
                              f"of the first. Primary sample ({PRIMN}); exception cells "
                              f"include only participants with exceptions of that class (for example limbic long-range exceptions: {EXN})."]]})
for k, r in enumerate(T5[:10]):
    old = ["Temporal_Mid_L – Temporal_Inf_L", "Temporal_Mid_R – Temporal_Inf_R", "Temporal_Sup_R – Temporal_Mid_R", "Precentral_R – Postcentral_R",
           "Temporal_Sup_L – Temporal_Mid_L", "Precentral_L – Postcentral_L", "Frontal_Sup_2_R – Frontal_Mid_2_R", "Precentral_L – Temporal_Mid_L",
           "Precuneus_R – Temporal_Mid_L", "Frontal_Sup_2_L – Frontal_Mid_2_L"][k]
    row(old, r)
si("Table 5. The ten most consistently expressed core exception connections.",
   f"Table 5. The {n_core_all} core exception connections expressed in every participant." if n_t5 == n_core_all else
   "Table 5. The ten core exception connections expressed most often (ties in atlas order).")
_nets5 = {x for r in T5 for x in r[1].split("–")}
si("Percentage of the 530 participants in whom the connection was an EDR exception.",
   f"Percentage of the {n_core_def} participants not enrolled with subjective memory concern in whom the connection was an EDR exception "
   f"(the core is defined without diagnosis); length is "
   f"the distance between the region centres in MNI space"
   + ("; Salience/VAN, salience/ventral attention network" if "Salience/VAN" in _nets5 else "") + ".")
si("Table 6. Coverage of the 51-edge exception core by diagnostic group.", f"Table 6. Coverage of the {N['core_n']}-edge exception core by diagnostic group (primary sample).")
row("Measure", [None, None, None, None, None, None, None, "Controls-only core, median δ (CN–MCI / CN–AD / MCI–AD)"], second="CN")
row("Core coverage", [None, f"{cm['CN']:.3f}", f"{cm['MCI']:.3f}", f"{cm['AD']:.3f}", f"{mi(cov2['CN-MCI'][0])}, {qf(cov2['CN-MCI'][1])}",
                      f"{mi(cov2['CN-AD'][0])}, {qf(cov2['CN-AD'][1])}", f"{mi(cov2['MCI-AD'][0])}, {qf(cov2['MCI-AD'][1])}",
                      f"{mi(co['CN-MCI'][0])} / {mi(co['CN-AD'][0])} / {mi(co['MCI-AD'][0])}"])
si("Brunner–Munzel p values corrected by Benjamini–Hochberg across nine tests.", "q: Benjamini–Hochberg across the three contrasts.")
_half = pr["CN"] // 2
si("Coverage is the proportion of the 51 core edges expressed as exceptions in each participant (group means).",
   f"Coverage is the proportion of the {N['core_n']} core edges (core defined in all {n_core_def} participants not enrolled with subjective "
   f"memory concern) expressed "
   f"as exceptions in each participant (group means, primary sample: {PRIMN}); δ and q after adjustment for age, sex and education. The "
   f"controls-only core is defined in a random half of the CN participants ({_half}) and tested in the remaining {pr['CN'] - _half} CN "
   f"and all MCI and AD participants (median of 500 splits).")
ops.append({"op": "strike_table", "header": "Model AUC (95% interval)"})
si("Table 7. Out-of-sample classification of MMSE severity bands and CDR levels (n = 202).", "")

# ======================================================== figure captions
_r1 = count_word(len(r_rules), "session")
# the struck old captions, each followed by the Phase 6 legend of the revised figure ("<title> <legend>", figure_legends_it4.json; fix round 2)
FIG_OLD = ["Figure 1. Edge-length distributions.", "Figure 2. Long-range SIFT2 edge strength by diagnostic group and EDR-exception status.",
           "Figure 3. Number of functional networks (of ten) in which diffusivity measures", "Figure 4. Shift from long-range to short-range effects.",
           "Figure 5. Timing of limbic and frontoparietal exception effects.", "Figure 6. Stage-dependent reorganisation across three connectome granularities."]
FIGCAP = [(old, FIGNEW[png]) for old, png in zip(FIG_OLD, FIG_PNGS)]
for old, new in FIGCAP:
    strike(old); chain_(old, [new])
for old in ("Figure 7. One-vs-rest ROC curves", "Figure 8. SHAP contributions for", "Figure 9. Partial dependence of predicted class probability"):
    strike(old)
si('\\"Mini-mental state\\":', '“Mini-mental state”:')          # stray backslashes in the source's Folstein entry
si('About "axial" and "radial" diffusivities.', "About “axial” and “radial” diffusivities.")
si("Proc Int Soc Magn Reson Med. 2016:24.", "Proc Int Soc Magn Reson Med. 2016:24:3010.")

# ======================================================== what it5_ms_post.py adds after the text edits
_ri = lambda x: f"{x:.3f}"
POST = {
    "table1_rows": [   # (insert after the row whose first cell contains this text, new row cells)
        ["ADNI-3 protocol (primary sample), n", ["ADNI-4 protocol, n"] + T1["adni4"]],
        ["Female, n (%)", ["Education, years"] + T1["edu"]],
        ["Education, years", ["Age, years (primary sample)"] + T1["age_p"]],
        ["Age, years (primary sample)", ["Female, n (%) (primary sample)"] + T1["fem_p"]],
        ["Female, n (%) (primary sample)", ["Education, years (primary sample)"] + T1["edu_p"]]],
    "table5_extra": T5[10:],
    "table7": {
        "title": "Table 7. Out-of-sample prediction of cognitive scores by diagnosis, connectome and both (primary sample).",
        "header": ["Score", "n (CN / MCI / AD)", "Covariates + diagnosis, R²", "Covariates + connectome, R²",
                   "Covariates + diagnosis + connectome, R²", "Gain over diagnosis [95% CI]", "Gain within MCI [95% CI]"],
        "rows": [[{"cdrsb": "CDR sum of boxes", "adas13": "ADAS-Cog 13", "phc_mem": "Memory composite", "phc_exf": "Executive composite",
                   "mmse": "MMSE", "faq": "FAQ"}[t],
                  f"{int(sc_n[t].n)} ({int(sc_n[t].CN)} / {int(sc_n[t].MCI)} / {int(sc_n[t].AD)})",
                  _ri(mv(t, "C+Dx")), _ri(mv(t, "C+F1-4")), _ri(mv(t, "C+Dx+F1-4")),
                  f"{sg(G4[t]['diff'])} [{sgb(G4[t].diff_lo)}, {sgb(G4[t].diff_hi)}]",
                  f"{sg(G4M[t]['diff'])} [{sgb(G4M[t].diff_lo)}, {sgb(G4M[t].diff_hi)}]" if G4M[t] is not None else "n/a"] for t in TN],
        "note": ("Mean out-of-sample R² over 20 repeats of five-fold cross-validation (ridge regression; covariates age, sex and education). "
                 "Connectome: all four connectome families, the set used in the prespecified key comparison (covariates + diagnosis + "
                 "connectome against covariates + diagnosis). Gains are paired differences with 95% intervals from 2,000 bootstrap "
                 "resamples of participants, not adjusted for the four primary outcomes (CDR sum of boxes, ADAS-Cog 13 and the memory and "
                 "executive composites; MMSE and FAQ are secondary); within MCI, covariates + connectome against covariates alone, in the "
                 "MCI participants with the score (n in the second column). Scores within 180 days of the diffusion scan (ADNIMERGE2); "
                 "diagnosis is ADNI's diagnosis at the visit nearest the scan, which draws on that visit's cognitive testing.")},
    "figures": [[png, f"Figure {k}."] for k, png in enumerate(FIG_PNGS, 1)],      # the same six files whose legends are the captions
}
# ======================================================== iteration 5: what was not re-run, and the checks of the new (red) text
NOT_RERUN = {   # module-level names kept with their iteration-4 types but without values: their sources were not re-run on labels at scan
    **{k: "three-million-streamline chain (R4/chains/act3m) not re-run on labels at scan"
       for k in ("E3M", "k3", "kb", "DICE3", "d3m", "same3m", "d13", "same13", "chg3m", "N3MN", "S3M", "q3m", "_qc3", "r3m_none")},
}


def red_texts(op_list=None):
    """every new (red) text of the edit list and of the post-edit additions (table rows, Table 7, figure labels)"""
    out = []
    for o in (ops if op_list is None else op_list):
        out += [t for st, t in o.get("new", []) if st == "blue"] + [c for c in o.get("cells", []) if c]
    out += [c for _, cells in POST["table1_rows"] for c in cells] + [c for r in POST["table5_extra"] for c in r]
    out += [POST["table7"]["title"], POST["table7"]["note"]] + POST["table7"]["header"] + [c for r in POST["table7"]["rows"] for c in r]
    return out


_RED = red_texts()
_bad = it5_set.check_text(_RED, "manuscript (red text)")
_bad += [f"Phase 7b / Phase 8 / within-site wording: {t[:120]!r}" for t in _RED
         if re.search(r"within[- ]site|one truth|deciding analysis|Phase 7|Phase 8|network specificity|prognos|HC3", t, re.I)]
_bad += [f"number not available on labels at scan: {t[:120]!r}" for t in _RED if re.search(r"\bnan\b|\bNaN\b|None\b", t)]
if _bad and not DRYRUN:
    raise SystemExit("IT5 RED-TEXT GUARD: " + " | ".join(_bad[:12]) + (f" | ... {len(_bad)} in all" if len(_bad) > 12 else ""))
if __name__ == "__main__":          # the thesis builder loads these facts with runpy: it must not rewrite the ops
    json.dump(ops, open(O / "ops_it5.json", "w"), indent=1, ensure_ascii=False)
    json.dump(POST, open(O / "ms_post_it5.json", "w"), indent=1, ensure_ascii=False)
    print(len(ops), "operations written to", O / "ops_it5.json")
    if N_FIX:
        print("numbers.json entries recomputed on the participants with a diagnosis at the scan:",
              "; ".join(f"{k} {a} -> {b}" for k, (a, b) in N_FIX.items()))
else:
    print(len(ops), "operations built (not written: loaded as a module)")

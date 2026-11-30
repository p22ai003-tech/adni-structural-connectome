"""Iteration 4 against the re-run on labels = ADNI diagnosis at the diffusion scan: one comparison table per phase.

  p15_compare.py      -> /data/derivatives/recipe_v4/chains/act10m_r2/phase1to5_dxscan/COMPARISON.md
                         and comparison/phase{1..5}_comparison.csv (+ phase4_phc_rule.csv, samples.csv)

Read only: iteration 4 = <root>/phase1..phase5 (frozen); labels at scan = <root>/phase1to5_dxscan/scan/phase1..phase5 and
scan/phase4_phcfix (the named PHC fix). The answers use the chain's own verdict columns where it has them (Phase 1 verdict
matrix and short/long verdicts; Phase 5 'holds k/7') and otherwise the decision rules of iteration 4's builders
(tools/iteration4): Phase 2 a length slope is significant when its permutation p < 0.05 (it4_p2.py); Phase 3 the controls-only
test supports a difference when p < 0.05 in more than half of the 500 splits, core edges are 'more' / 'less' affected than
matched ordinary edges when the one-sided p < 0.05 either way (it4_p3.py); Phase 4 a gain is 'above zero' when the lower 95%
bound > 0 and 'below zero' when the upper bound < 0, and the Bonferroni sensitivity is it4_p4.py's (98.75% intervals, 10,000
bootstrap resamples within diagnosis, seed 7, from the stored out-of-fold predictions). No interpretation, no manuscript text.
Counts only; no identifiers.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

CHAINS = Path("/data/derivatives/recipe_v4/chains")
OUTB = CHAINS / "act10m_r2/phase1to5_dxscan" / ("off/compare_selftest" if __import__("os").environ.get("P15_SELFTEST") == "1" else "")
OUT = OUTB / "comparison"
CT = ["CN-MCI", "CN-AD", "MCI-AD"]
MINUS = "−"
PLANNED = ["C1", "C2", "C3", "C4", "C5", "C6", "C8"]
SAMPLES = [("primary", "act10m_r2", "C2", "P2", "primary"), ("pooled", "act10m_r2", "C0", "P0", "pooled"),
           ("no flagged sessions", "act10m_noflag_r2", "C2", "P2", "primary")]


def it4(root, k):
    return CHAINS / root / f"phase{k}"


SELFTEST = __import__("os").environ.get("P15_SELFTEST") == "1"     # the switch-off run in place of the scan run: no answer may change


def scan(root, k, fix=False):
    if SELFTEST:
        return CHAINS / root / "phase1to5_dxscan/off" / f"phase{k}"
    return CHAINS / root / "phase1to5_dxscan/scan" / ("phase4_phcfix" if fix else f"phase{k}")


def sg(x, d=3):
    return "" if x is None or not np.isfinite(x) else f"{x:+.{d}f}".replace("-", MINUS)


def pv(p):
    return "" if p is None or not np.isfinite(p) else (f"{p:.3f}" if p >= 0.001 else f"{p:.0e}")


def ctn(ct):
    return ct.replace("-", "–")


ROWS: dict[int, list] = {k: [] for k in range(1, 6)}


def row(phase, finding, sample, a_old, n_old, a_new, n_new, **extra):
    ROWS[phase].append(dict(phase=phase, finding=finding, sample=sample, iteration4_answer=a_old, iteration4_numbers=n_old,
                            scan_answer=a_new, scan_numbers=n_new, answer_changed="yes" if str(a_old) != str(a_new) else "no", **extra))


# ------------------------------------------------------------------------------------------------ samples
def sample_counts():
    rows = []
    for lab, root, c1, c2, c4 in SAMPLES:
        for ver, d in (("iteration 4", it4(root, 1)), ("labels at scan", scan(root, 1))):
            n = json.load(open(d / "condition_notes.json"))
            k = next(v for kk, v in n.items() if kk.startswith(c1 + " ") and kk.endswith(" n"))
            rows.append(dict(sample=lab, version=ver, condition=c1, CN=k.get("CN"), MCI=k.get("MCI"), AD=k.get("AD"),
                             total=sum(k.get(g, 0) for g in ("CN", "MCI", "AD"))))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ Phase 1
def p1_tables(d):
    vm = pd.read_csv(d / "tables/verdict_matrix.csv", index_col=0)
    kw = pd.read_csv(d / "tables/key_effects_wide.csv").set_index("Effect: δ (q)")
    f1 = pd.read_csv(d / "tables/f1_network_counts.csv").set_index("condition")
    sl = pd.read_csv(d / "tables/sr_lr_verdicts.csv")
    return vm, kw, f1, sl


def phase1():
    for lab, root, cond, _, _ in SAMPLES:
        (vo, ko, fo, so), (vn, kn, fn, sn) = p1_tables(it4(root, 1)), p1_tables(scan(root, 1))
        for r in vo.index:
            if r.startswith("F1"):
                fmt = lambda f: "; ".join(f"{m} {f.loc[cond, f'{m} CN-MCI']}/{f.loc[cond, f'{m} CN-AD']}/{f.loc[cond, f'{m} MCI-AD']}"
                                          for m in ("AxD", "MD", "RD", "FA"))
                no, nn = "networks q<0.05 (CN–MCI/CN–AD/MCI–AD): " + fmt(fo), "networks q<0.05 (CN–MCI/CN–AD/MCI–AD): " + fmt(fn)
            elif r.startswith("F3"):
                kind = "TR" if "tract" in r else "EX"; ct = r.split(", ")[-1].replace("–", "-")
                def fm(s):
                    x = s[(s.condition_short == cond) & (s.kind == kind) & (s.contrast == ct)].iloc[0]
                    return f"SR−LR {sg(x['diff'])} [{sg(x.ci_lo)}, {sg(x.ci_hi)}], SR>LR {int(x.sr_gt_lr)}/{int(x.n_cells)}"
                no, nn = fm(so), fm(sn)
            else:
                no, nn = f"δ (q) {ko.loc[r, cond]}", f"δ (q) {kn.loc[r, cond]}"
            k_o = int((vo.loc[r, PLANNED] == "holds").sum()); k_n = int((vn.loc[r, PLANNED] == "holds").sum())
            row(1, r, f"{lab} ({cond})", vo.loc[r, cond], no, vn.loc[r, cond], nn,
                holds_planned_iteration4=f"{k_o}/7", holds_planned_scan=f"{k_n}/7")


# ------------------------------------------------------------------------------------------------ Phase 2
def phase2():
    for lab, root, _, cond, _ in SAMPLES:
        io = pd.read_csv(it4(root, 2) / "tables/interaction_uniform_v3.csv"); inn = pd.read_csv(scan(root, 2) / "tables/interaction_uniform_v3.csv")
        io, inn = io[(io.source == "uniform_v3") & (io.condition == cond)], inn[(inn.source == "uniform_v3") & (inn.condition == cond)]
        def ans(x):
            if x.I_delta_p < 0.05:
                return "slope p<0.05: " + ("long edges more affected" if x.I_delta > 0 else "short edges more affected")
            return "no length dependence (p≥0.05)"
        for reg in ("Whole brain", "Limbic"):
            so = io[io.region == reg]; sn = inn[inn.region == reg]
            cnt = lambda s: f"{int((s.I_delta_p < 0.05).sum())} of {len(s)} (long more {int(((s.I_delta_p < 0.05) & (s.I_delta > 0)).sum())}, " \
                            f"short more {int(((s.I_delta_p < 0.05) & (s.I_delta < 0)).sum())}); CI excludes 0: {int(((s.I_delta_lo > 0) | (s.I_delta_hi < 0)).sum())}"
            row(2, f"{reg}: rank-based length slopes with permutation p < 0.05", f"{lab} ({cond})", cnt(so).split(";")[0], cnt(so),
                cnt(sn).split(";")[0], cnt(sn))
            for ct in CT:
                for m in ("MD", "AxD", "RD", "FA"):
                    xo = so[(so.contrast == ct) & (so.measure == m)].iloc[0]; xn = sn[(sn.contrast == ct) & (sn.measure == m)].iloc[0]
                    num = lambda x: (f"slope {sg(x.I_delta)} [{sg(x.I_delta_lo)}, {sg(x.I_delta_hi)}] p {pv(x.I_delta_p)}; "
                                     f"two-stage I {sg(x.I)} p {pv(x.p_perm)}; mixed model p {pv(x.lmm_p)}")
                    row(2, f"{reg} {m}, {ctn(ct)}", f"{lab} ({cond})", ans(xo), num(xo), ans(xn), num(xn))
        co = pd.read_csv(it4(root, 2) / "tables/cutoffs_uniform_v3.csv"); cn = pd.read_csv(scan(root, 2) / "tables/cutoffs_uniform_v3.csv")
        co, cn = co[(co.source == "uniform_v3") & (co.condition == cond)], cn[(cn.source == "uniform_v3") & (cn.condition == cond)]
        for sch in co.scheme.unique():
            for ct in CT:
                xo = co[(co.scheme == sch) & (co.contrast == ct)].iloc[0]; xn = cn[(cn.scheme == sch) & (cn.contrast == ct)].iloc[0]
                a = lambda x: "short > long (CI > 0)" if x.lo > 0 else ("long > short (CI < 0)" if x.hi < 0 else "no difference (CI includes 0)")
                num = lambda x: f"SR−LR {sg(x['diff'])} [{sg(x.lo)}, {sg(x.hi)}], SR>LR {int(x.sr_gt_lr)}/{int(x.n_cells)}, cut-offs {x.short_max_mm:.2f}/{x.long_min_mm:.2f} mm"
                row(2, f"Short − long |δ|, {sch}, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))


# ------------------------------------------------------------------------------------------------ Phase 3
def phase3():
    for lab, root, _, cond, _ in SAMPLES:
        R0, R1 = it4(root, 3) / "results", scan(root, 3) / "results"
        rd = lambda R, n: pd.read_csv(R / f"{n}_uniform_v3.csv")
        A0, A1 = rd(R0, "A_core_coverage"), rd(R1, "A_core_coverage")
        for core in ("all participants", "published (all 530)"):
            for ct in CT:
                q = lambda A: A[(A.condition == cond) & (A.core == core) & (A.contrast == ct)]
                xo, xn = q(A0), q(A1)
                if xo.empty: continue
                xo, xn = xo.iloc[0], xn.iloc[0]
                a = lambda x: ("lower coverage in the later group, p<0.05" if x.delta > 0 else "higher coverage in the later group, p<0.05") if x.p < 0.05 else "no difference (p≥0.05)"
                num = lambda x: f"δ {sg(x.delta)} p {pv(x.p)}; core {int(x.core_size)} edges"
                row(3, f"A coverage, core = {core}, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))
        B0, B1 = rd(R0, "B_controls_only_split"), rd(R1, "B_controls_only_split")
        for ct in CT:
            xo = B0[(B0.condition == cond) & (B0.contrast == ct)].iloc[0]; xn = B1[(B1.condition == cond) & (B1.contrast == ct)].iloc[0]
            a = lambda x: "supported (p<0.05 in > half of splits)" if x.share_p_below_05 > 0.5 else "not supported"
            num = lambda x: f"median δ {sg(x.delta_median)} [{sg(x.delta_lo)}, {sg(x.delta_hi)}], p<0.05 in {100 * x.share_p_below_05:.0f}% of 500 splits; core {x.core_size_median:.0f}"
            row(3, f"B controls-only core, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))
        C0, C1 = rd(R0, "C_split_half"), rd(R1, "C_split_half")
        for s in ("whole sample", "CN only"):
            xo = C0[(C0.condition == cond) & (C0["sample"] == s)].iloc[0]; xn = C1[(C1.condition == cond) & (C1["sample"] == s)].iloc[0]
            num = lambda x: f"Dice {x.dice_median:.3f} [{x.dice_lo:.3f}, {x.dice_hi:.3f}]"
            row(3, f"C split-half stability, {s}", f"{lab} ({cond})", "", num(xo), "", num(xn))   # a size, no decision rule
        D0, D1 = rd(R0, "D_thresholds"), rd(R1, "D_thresholds")
        for sd in (2.5, 3.5):
            for ct in CT:
                q = lambda D: D[(D.condition == cond) & (D.sd == sd) & (D.core_defined_in == "all participants") & (D.contrast == ct)].iloc[0]
                xo, xn = q(D0), q(D1)
                a = lambda x: "p<0.05" if x.p < 0.05 else "p≥0.05"
                num = lambda x: f"δ {sg(x.delta)} p {pv(x.p)}; core {int(x.core_size)}"
                row(3, f"D threshold {sd} SD, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))
        E0, E1 = rd(R0, "E_matched_null"), rd(R1, "E_matched_null")
        for ct in CT:
            xo = E0[(E0.condition == cond) & (E0.contrast == ct)].iloc[0]; xn = E1[(E1.condition == cond) & (E1.contrast == ct)].iloc[0]
            a = lambda x: "core MORE affected than matched" if x.p_abs_greater < 0.05 else ("core LESS affected" if 1 - x.p_abs_greater < 0.05 else "same as matched")
            num = lambda x: f"core mean |δ| {x.core_mean_abs_delta:.3f} vs matched {x.null_abs_mean:.3f}, p(≥) {x.p_abs_greater:.3f}"
            row(3, f"E core vs matched ordinary edges, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))
        F0, F1 = rd(R0, "F_connectivity_adjusted"), rd(R1, "F_connectivity_adjusted")
        for adj in ("+ edge density + total weight",):
            for ct in CT:
                q = lambda F: F[(F.condition == cond) & (F.adjustment == adj) & (F.contrast == ct)].iloc[0]
                xo, xn = q(F0), q(F1)
                a = lambda x: "p<0.05" if x.p < 0.05 else "no difference (p≥0.05)"
                num = lambda x: f"δ {sg(x.delta)} p {pv(x.p)}"
                row(3, f"F coverage {adj}, {ctn(ct)}", f"{lab} ({cond})", a(xo), num(xo), a(xn), num(xn))


# ------------------------------------------------------------------------------------------------ Phase 4
REG = ["cdrsb", "adas13", "phc_mem", "phc_exf", "mmse", "faq"]
TN = {"cdrsb": "CDR-SB", "adas13": "ADAS-Cog 13", "phc_mem": "Memory (PHC)", "phc_exf": "Executive (PHC)", "mmse": "MMSE", "faq": "FAQ",
      "cdr_impaired": "CDR ≥ 0.5 (AUC)"}
PRIM4 = ("cdrsb", "adas13", "phc_mem", "phc_exf")


def bonf(d4: Path, sample="primary"):
    """it4_p4.py's Bonferroni sensitivity (98.75%), unchanged."""
    BLEV = 1 - 0.05 / len(PRIM4)
    O = np.load(d4 / "results/oof_predictions.npz", allow_pickle=True); P = pd.read_csv(d4 / "p4_data.csv", index_col=0)
    r2b = lambda y, p_: 1 - ((y - p_) ** 2).sum(-1) / ((y - y.mean(-1, keepdims=True)) ** 2).sum(-1)
    out = {}
    for t in PRIM4:
        k = f"{sample}|{t}|all|"
        if k + "y" not in O.files: continue
        y = O[k + "y"].astype(float); pa, pb = O[k + "C+Dx+F1-4"], O[k + "C+Dx"]
        g = P.loc[O[k + "ids"], "group"].values; rng = np.random.default_rng(7); gi = [np.flatnonzero(g == v) for v in np.unique(g)]
        I = np.stack([np.concatenate([rng.choice(x, len(x)) for x in gi]) for _ in range(10000)])
        dd = r2b(y[I], pa[I]) - r2b(y[I], pb[I])
        out[t] = tuple(float(x) for x in np.percentile(dd, [50 * (1 - BLEV), 100 - 50 * (1 - BLEV)]))
    return out


def phase4():
    versions = [("iteration 4", lambda root: it4(root, 4)), ("scan", lambda root: scan(root, 4)), ("scan + PHC fix", lambda root: scan(root, 4, True))]
    for lab, root, _, _, s in SAMPLES:
        C = {v: pd.read_csv(f(root) / "results/comparisons.csv") for v, f in versions}
        M = {v: pd.read_csv(f(root) / "results/models.csv") for v, f in versions}
        Nn = {v: json.load(open(f(root) / "notes.json"))["n"][s] for v, f in versions}
        Bf = {v: bonf(f(root), s) for v, f in versions}
        def get(v, t, a, b, g="all"):
            x = C[v][(C[v]["sample"] == s) & (C[v].group == g) & (C[v].target == t) & (C[v].model == a) & (C[v].versus == b)]
            return None if x.empty else x.iloc[0]
        def ans(x):
            if x is None: return "not estimable"
            return "gain above zero" if x.diff_lo > 0 else ("gain below zero" if x.diff_hi < 0 else "interval includes zero")
        def num(x, v, t, g="all"):
            if x is None: return ""
            n = Nn[v][t]; nn = f"n {x.n}" + (f" ({n['CN']}/{n['MCI']}/{n['AD']})" if g == "all" else "")
            pp = f", perm p {pv(x.perm_p)}" if np.isfinite(x.perm_p) else ""
            return f"{sg(x['diff'])} [{sg(x.diff_lo)}, {sg(x.diff_hi)}]{pp}; {nn}"
        comps = [("connectome over covariates + diagnosis (C+Dx+F1-4 vs C+Dx)", "C+Dx+F1-4", "C+Dx", "all"),
                 ("connectome over covariates (C+F1-4 vs C)", "C+F1-4", "C", "all"),
                 ("diagnosis over covariates (C+Dx vs C)", "C+Dx", "C", "all"),
                 ("tract length alone over diagnosis (C+Dx+F2 vs C+Dx)", "C+Dx+F2", "C+Dx", "all"),
                 ("exceptions alone over diagnosis (C+Dx+F3 vs C+Dx)", "C+Dx+F3", "C+Dx", "all"),
                 ("architecture alone over diagnosis (C+Dx+F4 vs C+Dx)", "C+Dx+F4", "C+Dx", "all"),
                 ("whole brain over diagnosis (C+Dx+F1 vs C+Dx)", "C+Dx+F1", "C+Dx", "all"),
                 ("within CN (C+F1-4 vs C)", "C+F1-4", "C", "CN"), ("within MCI (C+F1-4 vs C)", "C+F1-4", "C", "MCI"),
                 ("within AD (C+F1-4 vs C)", "C+F1-4", "C", "AD")]
        for name, a, b, g in comps:
            for t in REG + ["cdr_impaired"]:
                xs = {v: get(v, t, a, b, g) for v, _ in versions}
                extra = dict(scan_phcfix_answer=ans(xs["scan + PHC fix"]), scan_phcfix_numbers=num(xs["scan + PHC fix"], "scan + PHC fix", t, g))
                if name.startswith("connectome over covariates + diagnosis") and t in PRIM4 and s == "primary":
                    for v, key in (("iteration 4", "iteration4"), ("scan", "scan"), ("scan + PHC fix", "scan_phcfix")):
                        lo, hi = Bf[v].get(t, (np.nan, np.nan))
                        extra[f"bonferroni_98.75_{key}"] = f"[{sg(lo)}, {sg(hi)}] " + ("excludes 0" if lo > 0 or hi < 0 else "includes 0")
                row(4, f"{name}: {TN[t]}", f"{lab} ({s})", ans(xs["iteration 4"]), num(xs["iteration 4"], "iteration 4", t, g),
                    ans(xs["scan"]), num(xs["scan"], "scan", t, g), **extra)
        for t in REG + ["cdr_impaired"]:
            def mr(v, m):
                x = M[v][(M[v]["sample"] == s) & (M[v].group == "all") & (M[v].target == t) & (M[v].model == m)]
                return "" if x.empty else f"{x.iloc[0]['mean']:.3f}"
            nums = {v: "; ".join(f"{m} {mr(v, m)}" for m in ("C", "C+Dx", "C+F1-4", "C+Dx+F1-4")) for v, _ in versions}
            row(4, f"out-of-sample {'AUC' if t == 'cdr_impaired' else 'R²'}: {TN[t]}", f"{lab} ({s})", "", nums["iteration 4"], "", nums["scan"],
                scan_phcfix_answer="", scan_phcfix_numbers=nums["scan + PHC fix"])


# ------------------------------------------------------------------------------------------------ Phase 5
def phase5():
    for root, lab in (("act10m_r2", "primary"), ("act10m_noflag_r2", "no flagged sessions")):
        T0, T1 = it4(root, 5) / "tables", scan(root, 5) / "tables"
        k0, k1 = pd.read_csv(T0 / "key_effects_variants.csv").set_index("Effect"), pd.read_csv(T1 / "key_effects_variants.csv").set_index("Effect")
        for e in k0.index:
            for v in k0.columns:
                if v == "Published": continue
                a = lambda s: str(s).split("; ")[-1] if "; " in str(s) else str(s)
                row(5, f"key effect {e}: {v}", lab, a(k0.loc[e, v]), k0.loc[e, v], a(k1.loc[e, v]), k1.loc[e, v])
        n0, n1 = pd.read_csv(T0 / "network_counts_variants.csv").set_index("Variant"), pd.read_csv(T1 / "network_counts_variants.csv").set_index("Variant")
        for v in n0.index:
            for m in n0.columns:
                row(5, f"networks q<0.05 (CN–MCI/CN–AD/MCI–AD), {m}: {v}", lab, n0.loc[v, m], n0.loc[v, m], n1.loc[v, m], n1.loc[v, m])
        s0, s1 = pd.read_csv(T0 / "sr_lr_variants.csv"), pd.read_csv(T1 / "sr_lr_variants.csv")
        for i in range(len(s0)):
            for ct in ("CN–MCI", "CN–AD", "MCI–AD"):
                cls = lambda s: ("short > long (CI > 0)" if s.split("[")[1].split(",")[0].strip().startswith("+") and not s.split("[")[1].split(",")[0].strip().startswith("+0.000")
                                 else "long > short (CI < 0)" if s.split(",")[1].strip(" ]").startswith(MINUS) else "CI includes 0")
                row(5, f"SR−LR {s0.Edges[i]}, {ct}: {s0.Variant[i]}", lab, cls(s0[ct][i]), s0[ct][i], cls(s1[ct][i]), s1[ct][i])
        u0, u1 = pd.read_csv(T0 / "nulls_variants.csv").set_index("Variant"), pd.read_csv(T1 / "nulls_variants.csv").set_index("Variant")
        for v in u0.index:
            for c in u0.columns:
                row(5, f"nulls {c}: {v}", lab, "", u0.loc[v, c], "", u1.loc[v, c])
        l0, l1 = pd.read_csv(T0 / "length_slopes_dkt.csv"), pd.read_csv(T1 / "length_slopes_dkt.csv")
        for i in range(len(l0)):
            for c in ("AAL3 (main)", "DKT"):
                a = lambda s: "slope p<0.05" if float(str(s).split(" p ")[-1].replace("< ", "")) < 0.05 else "p≥0.05"
                row(5, f"length slope {l0.Region[i]} {l0.Measure[i]}, {l0.Contrast[i]}: {c}", lab, a(l0[c][i]), l0[c][i], a(l1[c][i]), l1[c][i])
        # cap245: edges at the tracking limit removed (Phase 1 primary + Phase 2 slopes)
        c0, c1 = it4(root, 5) / "cap245", scan(root, 5) / "cap245"
        k0, k1 = (pd.read_csv(c / "phase1/tables/key_effects_wide.csv").set_index("Effect: δ (q)") for c in (c0, c1))
        v0, v1 = (pd.read_csv(c / "phase1/tables/verdict_matrix.csv", index_col=0) for c in (c0, c1))
        for e in k0.index:
            row(5, f"cap 245 mm: {e} (C2)", lab, v0.loc[e, "C2"] if e in v0.index else "", k0.loc[e, "C2"], v1.loc[e, "C2"] if e in v1.index else "", k1.loc[e, "C2"])
        i0, i1 = (pd.read_csv(c / "phase2/results/interaction_uniform_v3_P2.csv") for c in (c0, c1))
        cnt = lambda s: f"{int((s.I_delta_p < 0.05).sum())} of {len(s)} slopes p<0.05 (long more {int(((s.I_delta_p < 0.05) & (s.I_delta > 0)).sum())})"
        row(5, "cap 245 mm: length slopes, P2", lab, cnt(i0).split(" slopes")[0], cnt(i0), cnt(i1).split(" slopes")[0], cnt(i1))


# ------------------------------------------------------------------------------------------------ Phase 4 PHC rule record
def phc_rule():
    rows = []
    for root in ("act10m_r2", "act10m_noflag_r2"):
        for ver, d in (("iteration 4 labels, it4 rule (off run)", CHAINS / root / "phase1to5_dxscan/off/phase4"),
                       ("labels at scan, it4 rule", scan(root, 4)), ("labels at scan, PHC fix", scan(root, 4, True))):
            f = d / "phc_rule.json"
            if not f.is_file(): continue
            r = json.load(open(f))
            for comp in ("phc_mem", "phc_exf"):
                rows.append(dict(root=root, version=ver, composite=comp, **{k: v for k, v in r[comp].items() if k not in ("valid", "spec")}))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ inventory (step 1)
INVENTORY = [
 # (where, computation, how it reads the label, re-run?)
 ("tree stage 17 (connectome_analysis/analysis_edr_exceptions.py)", "short/long length thresholds", "CN Q1 / Q3 of the pooled upper-triangle edge lengths of the tree's CN", "yes: p15_tree.py (original function)"),
 ("tree 19 (hcp_analysis/build_range_restricted_networks.py)", "TR (SR/LR tract) and EX (SR/LR exception) network values", "edge classes from the CN thresholds", "yes: p15_tree.py (original script)"),
 ("tree 20 (hcp_analysis/build_exception_specificity.py a2)", "architecture SR/MR/LR columns + log ratios (Phase 4 F4)", "edge classes from the CN thresholds", "yes: label-dependent columns rebuilt, others iteration 4's"),
 ("p1_covariates.py", "covariates.csv 'group': the label every Phase 1-5 script reads", "the label itself", "yes: switched to diagnosis at the scan"),
 ("p1_features.py", "TR/EX columns (from tree 19); consistent-edge SR/LR values (C6)", "CN thresholds", "yes (WB, COV core coverage, consistent-edge set: label-free, unchanged)"),
 ("p1_audit.py", "QC rules R0-R4; value masks on TR/EX", "none (rules label-free); masks applied to the new TR/EX values; group summaries", "yes"),
 ("p1_engine.py C0-C11", "group contrasts (Cliff's δ, Brunner-Munzel, BH), covariate adjustment with group terms, ComBat protecting group, propensity matching per contrast, amyloid-defined groups, ≥5 per group rule, SR−LR bootstrap within groups", "label directly", "yes (13 conditions)"),
 ("p1_merge / p1_tables_figs / p1_number_changes", "verdicts against the published reference", "inputs above (the published reference itself stays the manuscript's analysis)", "yes"),
 ("p2_edges.py", "edge cache", "none", "yes (as part of the chain; byte-identical)"),
 ("p2_engine.py P0/P2/P10/P11", "ten length bins = deciles of CN edge length; bin values standardised to CN; group contrasts; bootstrap within groups; permutation of group labels; mixed model; short/long cut-offs (quartiles from tree 17, terciles/quintiles from CN lengths)", "label directly + CN references", "yes"),
 ("p3_engine.py P0/P2", "A coverage contrasts; B controls-only core (random half of CN); C split-half stratified by group and CN-only; D thresholds (incl. CN-only core); E matched-null group effects; F adjusted contrasts; per-group edge frequencies", "label directly + CN-defined cores", "yes"),
 ("p4_data.py", "F2/F3 (tract/exception composites), F4 range columns, 'group'", "CN thresholds (robust-z reference set = all after QC: label-free, unchanged)", "yes (+ the PHC fix as a second run)"),
 ("p4_engine.py", "diagnosis indicators, CV stratified by diagnosis, within-diagnosis models, permutation within diagnosis, bootstrap by diagnosis strata, within-diagnosis associations", "label directly", "yes"),
 ("it4_p4.py Bonferroni sensitivity", "98.75% intervals, bootstrap within diagnosis", "label directly", "yes (recomputed in p15_compare.py)"),
 ("p5_features.py (aal3_fd/count/fa, DKT, cap 245 mm)", "SR/LR thresholds of each variant", "CN Q1 / Q3 of the variant's edge lengths", "yes"),
 ("Phase 5 engines (run_phase5.sh, run_cap245.sh)", "Phase 1 engine on 4 variants (52) + cap (6); Phase 2 on DKT and cap; Phase 3 on DKT, count, FA", "as Phases 1-3", "yes"),
 ("p5_tables_figs.py", "holds k/7 tallies, variant tables", "inputs above", "yes"),
 ("DKT node->network map (p5_dkt_map.py, 25 Oct)", "network label of each DKT region (voxel overlap in 60 ADNI-3/4 CN)", "which 60 participants are averaged", "NO: a fixed input of iteration 4, made before its chain from the earlier rebuild; anatomical overlap"),
 ("notebooks nb1-nb3; document builders it4_p1..p5 (except Bonferroni); Phase 6", "documentation, figures, wording, builder-only checks", "some (e.g. flagged vs unflagged by group)", "NO: no documents in this task; Phase 6 out of scope"),
 ("p5_act.py", "ACT vs no-ACT agreement", "label directly", "NO: not run in iteration 4 (no-ACT dropped, 6 Nov)"),
]

TITLES = {1: "Phase 1 — confound control (findings F1–F5 under C0–C8)", 2: "Phase 2 — length test",
          3: "Phase 3 — exception null models", 4: "Phase 4 — incremental prediction", 5: "Phase 5 — robustness"}


def md_table(df, cols, heads):
    out = ["| " + " | ".join(heads) + " |", "|" + "|".join("---" for _ in heads) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(out)


def runtimes():
    rows = []
    for root in ("act10m_r2", "act10m_noflag_r2"):
        for mode in ("off", "scan"):
            led = CHAINS / root / "phase1to5_dxscan" / mode / "logs/ledger.tsv"
            if not led.is_file(): continue
            L = pd.read_csv(led, sep="\t"); st = pd.to_datetime(L.started_utc); en = st + pd.to_timedelta(L.seconds, unit="s")
            rows.append(dict(root=root, mode=mode, stages=len(L), failed=int((L["exit"] != 0).sum()), first_start_utc=str(st.min()),
                             last_end_utc=str(en.max()), wall_min=round((en.max() - st.min()).total_seconds() / 60, 1),
                             stage_seconds_sum_h=round(L.seconds.sum() / 3600, 2),
                             p4_engine_s=int(L.loc[L.stage == "p4engine", "seconds"].sum()), p1_engine_max_s=int(L.loc[L.stage.str.startswith("p1_engine"), "seconds"].max())))
    return pd.DataFrame(rows)


def verify_table():
    rows = []
    for root in ("act10m_r2", "act10m_noflag_r2"):
        f = CHAINS / root / "phase1to5_dxscan/off/verify/verify_summary.json"
        if f.is_file():
            for k, v in json.load(open(f)).items():
                rows.append(dict(root=root, phase=k, **v))
    V = pd.DataFrame(rows).fillna(0)
    for col in V.columns[2:]:
        V[col] = V[col].astype(int)
    return V


def show(df, cols, heads):
    return md_table(df, cols, heads) if len(df) else "(no rows)"


def write_md(S, PR):
    P = {k: pd.DataFrame(v) for k, v in ROWS.items()}
    L = []
    w = L.append
    w("# Iteration 4, Phases 1–5, re-run on labels = ADNI diagnosis at the diffusion scan")
    w("")
    w(f"Built by `tools/phase1to5_dxscan/p15_compare.py` ({pd.Timestamp.utcnow():%Y-%m-%d %H:%M} UTC) from iteration 4's frozen outputs "
      "(`<root>/phase1..phase5`) and the re-run (`<root>/phase1to5_dxscan/scan/`, Phase 4 with the PHC fix in `scan/phase4_phcfix/`). "
      "Roots: `act10m_r2` (primary = ADNI-3 C2/P2, and the pooled sample C0/P0/'pooled') and `act10m_noflag_r2` (without the flagged "
      "sessions). Design, code, seeds and settings are iteration 4's; only the label changes (decision 'A'). Whether Phases 1–5 move to "
      "within-site comparisons is not part of this re-run. No interpretation of the manuscript here.")
    w("")
    w("Full rows: `comparison/phase{1..5}_comparison.csv` (columns: finding, sample, iteration-4 answer and numbers, labels-at-scan answer "
      "and numbers, answer_changed; Phase 4 also the PHC-fix answer/numbers and the Bonferroni intervals), `comparison/samples.csv`, "
      "`comparison/phase4_phc_rule.csv`, `comparison/inventory.csv`, `comparison/runtimes.csv`, `comparison/verify.csv`.")
    w("")
    w("## 1. What reads the label (inventory) and what was re-run")
    w("")
    w(show(pd.DataFrame(INVENTORY, columns=["where", "computation", "label dependence", "re-run"]), ["where", "computation", "label dependence", "re-run"],
           ["Where", "Computation", "Label dependence", "Re-run"]))
    w("")
    w("## 2. Samples (n per group)")
    w("")
    w(show(S, ["sample", "version", "condition", "CN", "MCI", "AD", "total"], ["Sample", "Labels", "Condition", "CN", "MCI", "AD", "Total"]))
    w("")
    return L, P


def finish_md(L, P, PR, V, RT, notes):
    w = L.append
    ov = []
    for k in range(1, 6):
        d = P[k].fillna("")
        for s in d["sample"].unique():
            x = d[d["sample"] == s]; a = x[x.iteration4_answer.astype(str) != ""]
            r = dict(phase=k, sample=s, rows_with_answer=len(a), answers_changed=int((a.answer_changed == "yes").sum()))
            if k == 4:
                r["phc_fix_answer_differs_from_scan"] = int((a.scan_phcfix_answer.astype(str) != a.scan_answer.astype(str)).sum())
            ov.append(r)
    OV = pd.DataFrame(ov)
    if "phc_fix_answer_differs_from_scan" in OV:
        OV["phc_fix_answer_differs_from_scan"] = OV["phc_fix_answer_differs_from_scan"].map(lambda x: "" if pd.isna(x) else str(int(x)))
    OV.to_csv(OUT / "overview.csv", index=False)
    w("## Overview: how many answers change (iteration 4 → labels at scan)")
    w("")
    w(show(OV, list(OV.columns), ["Phase", "Sample", "Rows with an answer", "Answers changed", "PHC fix differs from unfixed (Phase 4)"][:len(OV.columns)]))
    w("")
    hl = Path(HERE_NOTES).with_name("p15_headline.md")
    if hl.is_file() and not SELFTEST:
        for line in hl.read_text().splitlines():
            w(line)
        w("")
    for k in range(1, 6):
        d = P[k]
        w(f"## {k + 4}. {TITLES[k]}")
        w("")
        for line in notes.get(k, []):
            w(line)
        w("")
        sel = notes.get(f"sel{k}")
        dd = sel(d) if sel else d
        cols = ["finding", "sample", "iteration4_answer", "iteration4_numbers", "scan_answer", "scan_numbers", "answer_changed"]
        heads = ["Finding", "Sample", "Iteration 4: answer", "Iteration 4: numbers", "Labels at scan: answer", "Labels at scan: numbers", "Changed"]
        if k == 4:
            cols = cols[:6] + ["scan_phcfix_answer", "scan_phcfix_numbers", "answer_changed"]
            heads = heads[:6] + ["Labels at scan + PHC fix: answer", "Labels at scan + PHC fix: numbers", "Changed (it4 vs scan)"]
        w(show(dd, cols, heads))
        w("")
        w(f"Answers that change (iteration 4 vs labels at scan), all rows of `phase{k}_comparison.csv`: "
          f"{int((d.answer_changed == 'yes').sum())} of {int((d.iteration4_answer.astype(str) != '').sum())} rows with an answer.")
        w("")
    (OUTB / "COMPARISON.md").write_text("\n".join(L) + "\n")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    S = sample_counts(); S.to_csv(OUT / "samples.csv", index=False)
    phase1(); phase2(); phase3(); phase4(); phase5()
    for k, rows in ROWS.items():
        pd.DataFrame(rows).to_csv(OUT / f"phase{k}_comparison.csv", index=False)
    PR = phc_rule(); PR.to_csv(OUT / "phase4_phc_rule.csv", index=False)
    V = verify_table(); V.to_csv(OUT / "verify.csv", index=False)
    RT = runtimes(); RT.to_csv(OUT / "runtimes.csv", index=False)
    pd.DataFrame(INVENTORY, columns=["where", "computation", "label dependence", "re-run"]).to_csv(OUT / "inventory.csv", index=False)
    L, P = write_md(S, PR)
    w = L.append
    for line in Path(HERE_NOTES).read_text().splitlines():
        w(line)
    w("")
    w("## 4. Reproduction check, switch OFF, and run times")
    w("")
    w("Files per status (`p15_verify.py`; per file in `<root>/phase1to5_dxscan/off/verify/verify_files.csv`). 'not produced' = notebook figures and logs, 'new' = phc_rule.json (counts of the PHC rule).")
    w("")
    if len(V):
        cols = [c for c in V.columns if c not in ("root", "phase")]
        w(show(V, ["root", "phase"] + cols, ["Root", "Phase"] + cols))
    w("")
    w("### Run times (UTC; nice 15, at most 24 processes for both roots together)")
    w("")
    if len(RT):
        w(show(RT, list(RT.columns), list(RT.columns)))
    w("")
    bon = P[4][P[4].finding.str.startswith("connectome over covariates + diagnosis") & P[4].get("bonferroni_98.75_iteration4", pd.Series(dtype=str)).notna()]
    pr = PR.copy()
    notes = {
        1: ["Answers = the chain's verdict matrix (`p1_tables_figs.py`: holds / weakened / reversed against the published estimate) in the "
            "named condition; 'holds k/7' = number of the planned controls C1–C6, C8 in which the finding holds."],
        2: ["Answer = iteration 4's rule (it4_p2.py): a rank-based length slope is significant when its permutation p < 0.05 "
            "(> 0: long edges more affected). Table: the slope counts, the quartile short/long contrasts, and every row whose answer changes."],
        3: ["Answers = iteration 4's rules (it4_p3.py). Table: all rows of the primary sample and the rows of the other samples whose answer changes."],
        4: ["Answer = iteration 4's rule (it4_p4.py): 'gain above zero' when the 95% bootstrap interval's lower bound > 0. Two re-run columns: "
            "labels at scan with iteration 4's PHC rule, and labels at scan with the named PHC fix (full-battery baseline row, screening "
            "rows excluded, precision flag applied; tools/prognosis/prog_assemble.py). The fix changes only the two PHC targets (each "
            "task seeds itself); the other targets are identical between the two re-run columns. Table: the two connectome comparisons "
            "for every score and sample, and every other row whose answer changes (iteration 4 vs scan, or scan vs scan + fix).",
            "",
            "**Bonferroni sensitivity (98.75% intervals, four primary outcomes, it4_p4.py), ADNI-3 samples, connectome over covariates + diagnosis:**",
            "",
            show(bon, ["finding", "sample", "bonferroni_98.75_iteration4", "bonferroni_98.75_scan", "bonferroni_98.75_scan_phcfix"],
                 ["Score", "Sample", "Iteration 4", "Labels at scan", "Labels at scan + PHC fix"]),
            "",
            "**What the PHC rule does (counts of participants after Phase 1 QC; `phase4_phc_rule.csv`):**",
            "",
            show(pr, list(pr.columns), list(pr.columns))],
        5: ["Answers = the chain's Phase 5 tables ('holds k/7' per variant, short/long intervals, slope p). Table: key effects for the main "
            "AAL3 and DKT variants, and every other row whose answer changes."],
        "sel1": lambda d: d,
        "sel2": lambda d: d[d.finding.str.contains("rank-based length slopes") | d.finding.str.startswith("Short − long |δ|, Quartiles") | (d.answer_changed == "yes")],
        "sel3": lambda d: d[d["sample"].str.startswith("primary") | (d.answer_changed == "yes")],
        "sel4": lambda d: d[d.finding.str.startswith(("connectome over covariates + diagnosis", "connectome over covariates (")) |
                            (d.answer_changed == "yes") | ((d.scan_phcfix_answer != d.scan_answer) & (d.scan_answer != ""))],
        "sel5": lambda d: d[(d.finding.str.startswith("key effect") & d.finding.str.contains(r"Rebuilt, AAL3 \(main\)|DKT")) | (d.answer_changed == "yes")],
    }
    finish_md(L, P, PR, V, RT, notes)
    print({k: (len(v), sum(r["answer_changed"] == "yes" for r in v)) for k, v in ROWS.items()})
    return 0


HERE_NOTES = Path(__file__).resolve().parent / "p15_method_notes.md"

if __name__ == "__main__":
    raise SystemExit(main())

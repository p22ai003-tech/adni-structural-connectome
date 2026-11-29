"""Compare the independent A2 numbers (out/a2_*) with the original A2 results CSVs. Writes out/cmp_a2.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd

R = C.ORIG / "A2/results"; O = C.OUT
rows = []


def add(section, quantity, orig, mine, kind="exact", tol=1e-9, extra=""):
    if C.REPLAY and kind in ("band", "sd"):          # same random stream: Monte Carlo checks become exact up to optimiser precision
        kind, tol = "rel", 1e-3
    try:
        o, m = float(orig), float(mine); diff = m - o
        if kind == "exact":
            ok = abs(diff) <= tol * max(1.0, abs(o))
        elif kind == "band":
            ok = tol[0] <= o <= tol[1]
        elif kind == "sd":
            ok = abs(diff) <= 3 * np.sqrt(2) * tol
        elif kind == "rel":
            ok = abs(diff) <= tol * abs(o) + 1e-8
        else:
            ok = abs(diff) <= tol
    except (TypeError, ValueError):
        o, m, diff = orig, mine, np.nan; ok = str(orig) == str(mine)
    rows.append(dict(section=section, quantity=quantity, original=o, mine=m, diff=diff, check=kind,
                     tolerance=(f"[{tol[0]:.5f}, {tol[1]:.5f}]" if kind == "band" else f"{tol:.2g}" if isinstance(tol, float) else str(tol)),
                     agree=bool(ok), note=extra))


def binom_sd(p, B):
    p = min(max(p, 1.0 / B), 1 - 1.0 / B); return float(np.sqrt(p * (1 - p) / B))


TM = {"M0 without connectivity": "M0", "M1 with connectivity": "M1"}

# ---------------- per participant
op = pd.read_csv(R / "A2_per_participant.csv").set_index("row_in_edges_npz"); mp = pd.read_csv(O / "a2_per_participant.csv").set_index("row").reindex(op.index)
add("per participant", "group labels identical", 0, int((op.group != mp.group).sum()))
for col in op.columns:
    if col != "group":
        add("per participant", f"{col} max abs diff (589)", 0, float(np.max(np.abs(op[col] - mp[col]) / np.maximum(1, np.abs(op[col])))), kind="abs", tol=1e-9)

# ---------------- AMEs
oa = pd.read_csv(R / "A2_beta_ame.csv"); ma = pd.read_csv(O / "a2_beta_ame.csv")
bt = np.load(O / "a2_ame_boot.npz"); BK = {k: i for i, k in enumerate(bt["keys"])}
for _, o in oa.iterrows():
    t = TM[o.terms]; m = ma[(ma.model == o.model) & (ma.terms == t) & (ma.contrast == o.contrast)].iloc[0]
    tag = f"{o.model}/{t}/{o.contrast}"
    add("AME", f"{tag} AME (pp)", o.ame_pp, m.ame_pp, kind="abs", tol=1e-5)
    add("AME", f"{tag} delta-method SE (pp)", o.delta_method_se_pp, m.se_pp, kind="abs", tol=0.005 * o.delta_method_se_pp, extra="tolerance 0.5% (Hessian method)")
    dist = bt["boot"][:, BK[f"{o.model}|{t}|{o.contrast}"]]
    add("AME bootstrap", f"{tag} lo", o.boot_lo_pp, m.boot_lo_pp, kind="band", tol=C.mc_band(dist, 0.025))
    add("AME bootstrap", f"{tag} hi", o.boot_hi_pp, m.boot_hi_pp, kind="band", tol=C.mc_band(dist, 0.975))
    add("AME bootstrap", f"{tag} failed fits", o.boot_failed, 2000 - m.n_boot, kind="abs", tol=0.0)
    add("AME reading", f"{tag} reading", o.reading, m.reading, kind="text")

# ---------------- controls-only AMEs
oc = pd.read_csv(R / "A2_beta_ame_controls_only.csv"); mc = pd.read_csv(O / "a2_beta_ame_controls_only.csv")
sp = np.load(O / "a2_ctrl_splits.npz")
for _, o in oc.iterrows():
    t = TM[o.terms]; m = mc[(mc.model == o.model) & (mc.terms == t) & (mc.contrast == o.contrast)].iloc[0]
    tag = f"{o.model}/{t}/{o.contrast}"; e = sp[f"{o.model}|{t}|{o.contrast}|e"]
    add("controls-only AME", f"{tag} median AME", o.ame_median_pp, m.ame_median_pp, kind="sd", tol=1.2533 * e.std() / np.sqrt(500))
    add("controls-only AME", f"{tag} 2.5%", o.ame_lo_pp, m.ame_lo_pp, kind="band", tol=C.mc_band(e, 0.025))
    add("controls-only AME", f"{tag} 97.5%", o.ame_hi_pp, m.ame_hi_pp, kind="band", tol=C.mc_band(e, 0.975))
    add("controls-only AME", f"{tag} share p<0.05", o.share_p_below_05, m.share_p_below_05, kind="sd", tol=binom_sd(m.share_p_below_05, 500))
    add("controls-only AME", f"{tag} share p<0.05 & AME<0", o.share_p_below_05_and_negative, m.share_p_below_05_and_negative, kind="sd",
        tol=binom_sd(m.share_p_below_05_and_negative, 500))
    add("controls-only AME", f"{tag} supported", str(bool(o.supported)), str(bool(m.supported)), kind="text")
    add("controls-only AME", f"{tag} core size median", o.core_size_median, m.core_size_median, kind="abs", tol=2.0)

# ---------------- mediation
om = pd.read_csv(R / "A2_mediation.csv"); mm = pd.read_csv(O / "a2_mediation.csv")
mb = np.load(O / "a2_med_boot.npz"); MK = {k: i for i, k in enumerate(mb["keys"])}
for _, o in om.iterrows():
    sel = mm[(mm.variant == o.variant) & (mm.contrast == o.contrast) & (mm.quantity == o.quantity)]
    if not len(sel):
        add("mediation", f"{o.variant}/{o.contrast}/{o.quantity}", o.estimate, np.nan, extra="quantity not computed here"); continue
    m = sel.iloc[0]; tag = f"{o.variant}/{o.contrast}/{o.quantity}"
    add("mediation", f"{tag} estimate", o.estimate, m.estimate, kind="rel", tol=1e-4, extra="optimiser precision (original: statsmodels BFGS)")
    dist = mb["boot"][:, MK[f"{o.variant}|{o.contrast}|{o.quantity}"]]
    add("mediation bootstrap", f"{tag} lo", o.boot_lo, m.boot_lo, kind="band", tol=C.mc_band(dist, 0.025))
    add("mediation bootstrap", f"{tag} hi", o.boot_hi, m.boot_hi, kind="band", tol=C.mc_band(dist, 0.975))
    add("mediation call", f"{tag} call", o.ci_call, m.call, kind="text")
orr = pd.read_csv(R / "A2_mediation_reading.csv"); mr = pd.read_csv(O / "a2_mediation_reading.csv")
for _, o in orr.iterrows():
    m = mr[(mr.variant == o.variant) & (mr.contrast == o.contrast)].iloc[0]
    for col in orr.columns[2:]:
        add("mediation reading", f"{o.variant}/{o.contrast} {col}", str(o[col]), str(m[col]), kind="text")

# ---------------- expected-coverage null
on = pd.read_csv(R / "A2_expected_coverage_null.csv"); mn = pd.read_csv(O / "a2_expected_coverage_null.csv")
ns = np.load(O / "a2_null_splits.npz")
for _, o in on.iterrows():
    core = "pooled 193" if o.core.startswith("pooled") else "controls-only"
    m = mn[(mn.core == core) & (mn.quantity == o.quantity) & (mn.contrast == o.contrast)].iloc[0]
    tag = f"{core}/{o.quantity}/{o.contrast}"
    if core == "pooled 193":
        for col in ("mean_first", "mean_second", "delta", "p", "q"):
            add("null (pooled core)", f"{tag} {col}", o[col], m[col], tol=1e-9)
    else:
        a_ = ns[f"{o.quantity}|{o.contrast}"]
        add("null (controls-only)", f"{tag} median δ", o.delta, m.delta, kind="sd", tol=1.2533 * a_[:, 0].std() / np.sqrt(500))
        add("null (controls-only)", f"{tag} δ 2.5%", o.delta_lo, m.delta_lo, kind="band", tol=C.mc_band(a_[:, 0], 0.025))
        add("null (controls-only)", f"{tag} δ 97.5%", o.delta_hi, m.delta_hi, kind="band", tol=C.mc_band(a_[:, 0], 0.975))
        add("null (controls-only)", f"{tag} share p<0.05", o.share_p_below_05, m.share_p_below_05, kind="sd", tol=binom_sd(m.share_p_below_05, 500))
        add("null (controls-only)", f"{tag} supported", str(bool(o.supported)), str(bool(m.supported)), kind="text")
        add("null (controls-only)", f"{tag} mean_first", o.mean_first, m.mean_first, kind="abs", tol=0.002)
        add("null (controls-only)", f"{tag} mean_second", o.mean_second, m.mean_second, kind="abs", tol=0.002)
oread = pd.read_csv(R / "A2_expected_coverage_reading.csv"); mread = pd.read_csv(O / "a2_expected_coverage_reading.csv")
for _, o in oread.iterrows():
    m = mread[(mread.contrast == o.contrast) & (mread.null == o.null)].iloc[0]
    add("null reading", f"{o.contrast} {o.null}", o.reading, m.reading, kind="text")

# ---------------- within site
ow = pd.read_csv(R / "A2_within_site.csv"); mw = pd.read_csv(O / "a2_within_site.csv")
for _, o in ow.iterrows():
    m = mw[(mw.level == o.level) & (mw.contrast == o.contrast)].iloc[0]
    for col in ("est", "lo", "hi", "p"):
        add("within site", f"{o.level}/{o.contrast} {col}", o[col], m[col], tol=1e-7)

df = pd.DataFrame(rows); df.to_csv(O / "cmp_a2.csv", index=False)
print(df.groupby(["section", "check"]).agree.agg(["sum", "count"]))
bad = df[~df.agree]
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(bad.to_string() if len(bad) else "no disagreements")

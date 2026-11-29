"""Markdown tables for CHECK_A1_A2.md, built from the original results CSVs, this check's out/*.csv and out/cmp_*.csv.
Prints to stdout (pasted into the report)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd

O = C.OUT; RA1 = C.ORIG / "A1/results"; RA2 = C.ORIG / "A2/results"
c1 = pd.read_csv(O / "cmp_a1.csv"); c2 = pd.read_csv(O / "cmp_a2.csv")
r1 = pd.read_csv(C.HERE / "out_replay/cmp_a1.csv"); r2 = pd.read_csv(C.HERE / "out_replay/cmp_a2.csv")   # same random stream as the original
YN = lambda b: "yes" if b else "**no**"
BAND = lambda b: "in band" if b else "outside band"
f3 = lambda v: f"{v:+.3f}"; f2 = lambda v: f"{v:+.2f}"


def agree(cmp, prefix, section=None):
    s = cmp[cmp.quantity.str.startswith(prefix)]
    if section is not None:
        s = s[s.section.isin(section if isinstance(section, (list, tuple)) else [section])]
    return bool(s.agree.all()) if len(s) else None


def summary(cmp, title):
    print(f"\n#### {title}: every compared value\n")
    print("| Section | Check | Values compared | Agree |"); print("|---|---|---|---|")
    for (sec, chk), s in cmp.groupby(["section", "check"], sort=False):
        lab = {"exact": "exact (≤1e-9, CSV precision)", "abs": "absolute tolerance", "band": "Monte Carlo band (95%)",
               "sd": "Monte Carlo SD (3√2·SD)", "text": "same text / call", "rel": "relative tolerance"}[chk]
        print(f"| {sec} | {lab} | {len(s)} | {s.agree.sum()} |")


# ================================================================ A1
print("### A1 tables\n")
oc = pd.read_csv(RA1 / "A1_cores.csv").set_index("core"); mc = pd.read_csv(O / "a1_cores.csv").set_index("core")
print("| Core | Size | Short/mid/long | Jaccard / Dice with EDR | Shared | Within-network | Median mm | Original = mine |")
print("|---|---|---|---|---|---|---|---|")
for k in oc.index:
    o, m = oc.loc[k], mc.loc[k]
    o = {c_: (int(v_) if c_ in ("size", "n_short", "n_mid", "n_long", "shared_with_EDR", "within_network") else v_) for c_, v_ in o.items()}
    m = {c_: (int(v_) if c_ in ("size", "n_short", "n_mid", "n_long", "shared_with_EDR", "within_network") else v_) for c_, v_ in m.items()}
    o, m = pd.Series(o, dtype=object), pd.Series(m, dtype=object)
    print(f"| {k} | {o['size']} / {m['size']} | {o.n_short}/{o.n_mid}/{o.n_long} / {m.n_short}/{m.n_mid}/{m.n_long} | "
          f"{o.jaccard_with_EDR:.3f}, {o.dice_with_EDR:.3f} / {m.jaccard_with_EDR:.3f}, {m.dice_with_EDR:.3f} | {o.shared_with_EDR} / {m.shared_with_EDR} | "
          f"{o.within_network} / {m.within_network} | {o.median_length_mm:.1f} / {m.median_length_mm:.1f} | {YN(agree(c1, k + '.', 'cores'))} |")

oj = pd.read_csv(RA1 / "A1_participant_jaccard.csv"); mj = pd.read_csv(O / "a1_participant_jaccard.csv")
print("\n| Comparator | Median J_i CN / MCI / AD / 671 (original) | (mine) | C2 δ CN–MCI / CN–AD / MCI–AD (original; q) | (mine; q) | Agree |")
print("|---|---|---|---|---|---|")
for k in ("a_topN_weight", "b_fixedN_weight", "c_topN_residual"):
    oo = oj[oj.comparator == k]; mm = mj[mj.comparator == k]
    med_o = " / ".join(f"{v:.3f}" for v in oo[oo.group.isin(["CN", "MCI", "AD", "all 671"])]["median"])
    med_m = " / ".join(f"{v:.3f}" for v in mm[mm.group.isin(["CN", "MCI", "AD", "all_671"])]["median"])
    d_o = " / ".join(f"{d:+.3f} ({q:.3f})" for d, q in oo[oo.group.str.startswith("C2")][["delta", "q"]].values)
    d_m = " / ".join(f"{d:+.3f} ({q:.3f})" for d, q in mm[mm.group.isin(C.CNAMES)][["delta", "q"]].values)
    print(f"| {k} | {med_o} | {med_m} | {d_o} | {d_m} | {YN(agree(c1, k, 'participant Jaccard'))} |")

o2 = pd.read_csv(RA1 / "A1_coverage_c2.csv"); m2 = pd.read_csv(O / "a1_coverage_c2.csv")
print("\n| Core | Level | Contrast | δ orig / mine | p orig / mine | q orig / mine | 95% bootstrap orig | mine (own seed) | δ, p, q agree | Own-seed interval vs MC band | Replayed stream: interval identical |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for (_, o), (_, m) in zip(o2.iterrows(), m2.iterrows()):
    assert (o.core, o.level, o.contrast) == (m.core, m.level, m.contrast)
    tag = f"{o.core}/{o.level}/{o.contrast}"
    ex = agree(c1, tag, "coverage C2"); bd = agree(c1, tag, "coverage C2 bootstrap")
    print(f"| {o.core} | {o.level} | {o.contrast} | {f3(o.delta)} / {f3(m.delta)} | {o.p:.4f} / {m.p:.4f} | {o.q:.4f} / {m.q:.4f} | "
          f"[{f3(o.boot_lo)}, {f3(o.boot_hi)}] | [{f3(m.boot_lo)}, {f3(m.boot_hi)}] | {YN(ex)} | {BAND(bd)} | {YN(agree(r1, tag, 'coverage C2 bootstrap'))} |")

od = pd.read_csv(RA1 / "A1_delta_difference.csv"); md = pd.read_csv(O / "a1_delta_difference.csv")
print("\n| Comparator | Level | Contrast | Role | Δδ orig / mine | 95% orig | 95% mine | MC SD of ends (100 reruns) | Reading orig / mine | Runs (of 100, other seeds) giving 'cannot be told apart' | Point + reading agree | Own-seed ends vs MC band | Replayed stream: identical |")
print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for (_, o), (_, m) in zip(od.iterrows(), md.iterrows()):
    assert (o.comparator, o.level, o.contrast) == (m.comparator, m.level, m.contrast)
    tag = f"{o.comparator}/{o.level}/{o.contrast}"
    s = c1[(c1.section == "delta difference") & c1.quantity.str.startswith(tag)]
    ro = "cannot be told apart" if "cannot" in o.reading else "strongest-edges core larger δ"
    rm = "cannot be told apart" if "cannot" in m.reading else "strongest-edges core larger δ"
    print(f"| {o.comparator} | {o.level} | {o.contrast} | {o.role} | {f3(o['diff'])} / {f3(m['diff'])} | [{o.boot_lo:+.4f}, {o.boot_hi:+.4f}] | "
          f"[{m.boot_lo:+.4f}, {m.boot_hi:+.4f}] | {m.lo_sd:.4f}, {m.hi_sd:.4f} | {ro} / {rm} | {round(100 * m.share_reading_cannot)} | "
          f"{YN(s[s.check.isin(['exact', 'text'])].agree.all())} | {BAND(s[s.check == 'band'].agree.all())} | "
          f"{YN(r1[(r1.section == 'delta difference') & r1.quantity.str.startswith(tag)].agree.all())} |")
summary(c1, "A1")

# ================================================================ A2
print("\n### A2 tables\n")
oa = pd.read_csv(RA2 / "A2_beta_ame.csv"); ma = pd.read_csv(O / "a2_beta_ame.csv")
TM = {"M0 without connectivity": "M0", "M1 with connectivity": "M1"}
print("| Model | Terms | Contrast | AME pp orig / mine | SE orig / mine | 95% bootstrap orig | mine (own seed) | Reading (orig = mine) | Point, SE, reading agree | Own-seed ends vs MC band | Replayed stream: identical |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for _, o in oa.iterrows():
    t = TM[o.terms]; m = ma[(ma.model == o.model) & (ma.terms == t) & (ma.contrast == o.contrast)].iloc[0]
    tag = f"{o.model}/{t}/{o.contrast}"
    s = c2[c2.quantity.str.startswith(tag) & c2.section.isin(["AME", "AME bootstrap", "AME reading"])]
    same = "same" if o.reading == m.reading else f"orig: {o.reading}; mine: {m.reading}"
    print(f"| {o.model} | {t} | {o.contrast} | {o.ame_pp:+.4f} / {m.ame_pp:+.4f} | {o.delta_method_se_pp:.4f} / {m.se_pp:.4f} | "
          f"[{f2(o.boot_lo_pp)}, {f2(o.boot_hi_pp)}] | [{f2(m.boot_lo_pp)}, {f2(m.boot_hi_pp)}] | {same} | {YN(s[s.check != 'band'].agree.all())} | "
          f"{BAND(s[s.check == 'band'].agree.all())} | {YN(r2[r2.quantity.str.startswith(tag) & r2.section.isin(['AME', 'AME bootstrap'])].agree.all())} |")

ocn = pd.read_csv(RA2 / "A2_beta_ame_controls_only.csv"); mcn = pd.read_csv(O / "a2_beta_ame_controls_only.csv")
print("\n| Model | Terms | Contrast | Median AME orig / mine | Share p<0.05 orig / mine | Supported orig / mine | Own-seed: within MC tolerance | Replayed stream: identical |")
print("|---|---|---|---|---|---|---|---|")
for _, o in ocn.iterrows():
    t = TM[o.terms]; m = mcn[(mcn.model == o.model) & (mcn.terms == t) & (mcn.contrast == o.contrast)].iloc[0]
    s = c2[(c2.section == "controls-only AME") & c2.quantity.str.startswith(f"{o.model}/{t}/{o.contrast}")]
    print(f"| {o.model} | {t} | {o.contrast} | {f2(o.ame_median_pp)} / {f2(m.ame_median_pp)} | {o.share_p_below_05:.3f} / {m.share_p_below_05:.3f} | "
          f"{o.supported} / {m.supported} | {'yes' if s.agree.all() else 'one end outside band'} | "
          f"{YN(r2[(r2.section == 'controls-only AME') & r2.quantity.str.startswith(f'{o.model}/{t}/{o.contrast}')].agree.all())} |")

om = pd.read_csv(RA2 / "A2_mediation.csv"); mm = pd.read_csv(O / "a2_mediation.csv")
SHOW = ["TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin", "proportion_mediated_beta", "proportion_mediated_linear"]
print("\n| Variant | Contrast | Quantity | Estimate orig / mine (pp; ratio for proportion) | 95% orig | 95% mine (own seed) | Call orig / mine | Estimate + call agree | Own-seed ends vs MC band | Replayed stream: identical |")
print("|---|---|---|---|---|---|---|---|---|---|")
for _, o in om[om.quantity.isin(SHOW)].iterrows():
    m = mm[(mm.variant == o.variant) & (mm.contrast == o.contrast) & (mm.quantity == o.quantity)].iloc[0]
    sc = 1 if o.quantity.startswith("proportion") else 100
    tag = f"{o.variant}/{o.contrast}/{o.quantity}"
    s = c2[c2.section.str.startswith("mediation") & c2.quantity.str.startswith(tag + " ")]
    print(f"| {o.variant} | {o.contrast} | {o.quantity} | {sc * o.estimate:+.3f} / {sc * m.estimate:+.3f} | [{sc * o.boot_lo:+.2f}, {sc * o.boot_hi:+.2f}] | "
          f"[{sc * m.boot_lo:+.2f}, {sc * m.boot_hi:+.2f}] | {o.ci_call} / {m['call']} | {YN(s[s.check != 'band'].agree.all())} | "
          f"{BAND(s[s.check == 'band'].agree.all())} | {YN(r2[r2.section.str.startswith('mediation') & r2.quantity.str.startswith(tag + ' ')].agree.all())} |")

on = pd.read_csv(RA2 / "A2_expected_coverage_null.csv"); mn = pd.read_csv(O / "a2_expected_coverage_null.csv")
print("\n| Core | Quantity | Contrast | Mean earlier / later (orig) | (mine) | δ orig / mine | q or share p<0.05: orig / mine | Supported orig / mine | Agree (pooled: exact; controls-only: own seed within MC tolerance) | Replayed stream: identical |")
print("|---|---|---|---|---|---|---|---|---|---|")
for _, o in on.iterrows():
    core = "pooled 193" if o.core.startswith("pooled") else "controls-only"
    m = mn[(mn.core == core) & (mn.quantity == o.quantity) & (mn.contrast == o.contrast)].iloc[0]
    s = c2[c2.section.str.startswith("null (") & c2.quantity.str.startswith(f"{core}/{o.quantity}/{o.contrast} ")]
    qq = f"q {o.q:.3f} / {m.q:.3f}" if core == "pooled 193" else f"{o.share_p_below_05:.3f} / {m.share_p_below_05:.3f}"
    sup = "" if core == "pooled 193" else f"{o.supported} / {m.supported}"
    print(f"| {core} | {o.quantity} | {o.contrast} | {o.mean_first:.4f} / {o.mean_second:.4f} | {m.mean_first:.4f} / {m.mean_second:.4f} | "
          f"{f3(o.delta)} / {f3(m.delta)} | {qq} | {sup} | {YN(s.agree.all()) if core == 'pooled 193' else ('yes' if s.agree.all() else 'one end outside band')} | "
          f"{YN(r2[r2.section.str.startswith('null (') & r2.quantity.str.startswith(f'{core}/{o.quantity}/{o.contrast} ')].agree.all())} |")
summary(c2, "A2")
summary(r1, "A1, replayed random stream (Monte Carlo checks become exact)")
summary(r2, "A2, replayed random stream (Monte Carlo checks become exact)")

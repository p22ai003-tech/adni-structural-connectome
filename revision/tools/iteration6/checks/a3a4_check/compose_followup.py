"""Appends (or replaces) the section 'Follow-up: pooled-sample adjusted coverage under streamline rulers' in CHECK_A3_A4.md,
from out/pooled_F.csv, out/pooled_F.json and out/pooled_F_subsets.csv. No identifiers."""
import chk_common as K
import numpy as np, pandas as pd

D = K.rcsv(K.OUT / "pooled_F.csv"); S = K.rcsv(K.OUT / "pooled_F_subsets.csv"); J = K.json.load(open(K.OUT / "pooled_F.json"))
RN = {"MNI": "MNI distance", "PP": "per participant", "CTRL": "fixed from controls"}
CTN = {"CN-MCI": "CN–MCI", "CN-AD": "CN–AD", "MCI-AD": "MCI–AD"}


def dp(d, p):
    ps = f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"
    return f"{d:+.3f} ({ps})".replace("-", "−")


def get(r, adj, c, sample="pooled", core="pooled"):
    x = D[(D.ruler == r) & (D["sample"] == sample) & (D.adjustment == adj) & (D.contrast == c) & D.core.str.startswith(core)].iloc[0]
    return x.delta, x.p


H = "## Follow-up: pooled-sample adjusted coverage under streamline rulers"
L = [H, ""]
w = L.append
w("Question: in the pooled sample, do the coverage differences under the streamline rulers stay significant after adjustment for")
w("edge density and total SIFT2 weight (Phase 3 F, condition P0)? Recomputed with this check's own exception flags and code")
w("(pooled_F.py). Pooled sample = the 656 labelled participants of the analysis cohort (CN 324, MCI 186, AD 146; all ADNI")
w("phases). Core = edges exceptional in more than half of these 656 (pooled-defined: MNI 193, per participant 175, fixed 183")
c2 = {r: J[r]["core_primary"] for r in J}
w(f"edges; the primary-defined cores are {c2['MNI']} / {c2['PP']} / {c2['CTRL']}). Covariates of Phase 3 F for P0: edge density and log total SIFT2")
w("weight only (P0 has no age, sex, education adjustment). Nothing random enters (exceptions, cores, adjustment and tests are")
w("deterministic), so there is no seed to vary; the values are exact.")
w("")
w("| Ruler | Contrast | Unadjusted δ (p) | + density + total weight: run | + density + total weight: this check | Agree | + age, sex, education as well | Pooled without ADNI-2 (n 603) | Primary sample, same adjustment (n 589) |")
w("|---|---|---|---|---|---|---|---|---|")
for r in ("MNI", "PP", "CTRL"):
    for c in K.CT:
        run = J[r]["run_P0_F"][c]
        m = get(r, "+ density + total weight (Phase 3 F, P0)", c)
        so, sm = dp(run["delta"], run["p"]), dp(*m)
        sb = S[(S.ruler == r) & (S.subset == "pooled without ADNI-2") & (S.contrast == c)].iloc[0]
        w(f"| {RN[r]} | {CTN[c]} | {dp(*get(r, 'unadjusted (C0)', c))} | {so} | {sm} | {'yes' if so == sm else 'no'} | "
          f"{dp(*get(r, '+ age, sex, education + density + total weight', c))} | {dp(sb.delta, sb.p)} | "
          f"{dp(*get(r, '+ density + total weight (no age, sex, education)', c, sample='primary'))} |")
w("")
w("δ = δ(first, second); positive = lower coverage in the later group. Unrounded agreement with the run's file: δ identical,")
w(f"p to {max(J[r]['max_rel_diff_p_vs_run'] for r in J):.0e} relative. On the primary-defined core the pooled adjusted values hardly move (fixed ruler CN–AD")
w(f"{dp(*get('CTRL', 'primary-defined core, + density + total weight', 'CN-AD', core='primary'))}, MCI–AD {dp(*get('CTRL', 'primary-defined core, + density + total weight', 'MCI-AD', core='primary'))}; per participant MCI–AD {dp(*get('PP', 'primary-defined core, + density + total weight', 'MCI-AD', core='primary'))}).")
w("")
ad = S[S.subset == "AD only: ADNI-2 vs ADNI-3"].set_index("ruler")
w("Where the pooled result comes from: the pooled sample is the primary sample plus 53 ADNI-2 participants (48 of them AD) and")
w("14 ADNI-4 participants; no participant of the pooled sample failed quality control. Without the ADNI-2 participants every")
w("adjusted contrast is non-significant under all three rulers (p ≥ 0.099). Within AD, the ADNI-2 participants have lower")
sg = lambda v: f"{v:+.2f}".replace("-", "−")
w(f"adjusted coverage than the ADNI-3 participants under the streamline rulers (δ(ADNI-2, ADNI-3) {sg(ad.loc['PP', 'delta'])}, p {ad.loc['PP', 'p']:.4f} per participant;")
w(f"{sg(ad.loc['CTRL', 'delta'])}, p {ad.loc['CTRL', 'p']:.4f} fixed), but not under MNI ({sg(ad.loc['MNI', 'delta'])}, p {ad.loc['MNI', 'p']:.2f}). Adding ADNI phase as a covariate")
cph = get("CTRL", "+ ADNI phase + density + total weight", "CN-AD"); mph = get("CTRL", "+ ADNI phase + density + total weight", "MCI-AD")
pph = get("PP", "+ ADNI phase + density + total weight", "MCI-AD")
w(f"weakens the pooled contrasts (fixed CN–AD {dp(*cph)}, MCI–AD {dp(*mph)}; per participant MCI–AD {dp(*pph)}); phase is close to")
w("collinear with AD here (ADNI-2 holds 4 CN and 1 MCI), so that adjustment is only indicative.")
w("")
w("**Answer.** (1) The writer's numbers are confirmed exactly: fixed-from-controls ruler CN–AD p 0.004, MCI–AD p 0.002;")
w("per-participant ruler MCI–AD p 0.013 (CN–AD p 0.091); MNI distance all p ≥ 0.199. They are computed on the pooled-defined core")
w("with density and total weight as the only covariates; adding age, sex and education does not change them (p 0.001–0.009).")
w("(2) Deterministic, so stable in the sense of seeds; it is not stable across samples: it rests on the 48 ADNI-2 AD participants")
w("and disappears without them and in the primary sample. (3) Reading: 'coverage differences covary with overall connectivity'")
w("holds in the primary sample under all three rulers, and in the pooled sample under MNI; under streamline length the pooled")
w("sample keeps an AD coverage deficit beyond density and total weight. That deficit comes from the ADNI-2 AD participants and")
w("cannot be separated from their phase (another acquisition protocol, possibly another disease stage; ADNI-2 is almost all AD).")
w("So it qualifies the statement for the pooled sample only, and should not be read as a disease effect beyond connectivity.")
w("")
f = K.Path("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/checks/CHECK_A3_A4.md")
txt = f.read_text()
if H in txt:
    txt = txt[:txt.index(H)].rstrip() + "\n"
f.write_text(txt.rstrip() + "\n\n" + "\n".join(L) + "\n")
print("\n".join(L))

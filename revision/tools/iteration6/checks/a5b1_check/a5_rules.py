"""Reading rules R1-R6 of SPEC_A5 section 5 from this check's own numbers, and a transcription check of RESULTS_A5.md.
Usage: python a5_rules.py <perm csv of this check> [<second perm csv>]"""
import json, re, sys
import chk_env as E
import numpy as np, pandas as pd

O = E.OUT
M = pd.read_csv(O / "a5_models.csv"); Cm = pd.read_csv(O / "a5_comparisons.csv")
PERM = [pd.read_csv(O / f) for f in sys.argv[1:]]
PRIM = ["cdrsb", "adas13", "phc_mem", "phc_exf"]; CONT = PRIM + ["mmse", "faq"]; ALLT = CONT + ["cdr_impaired"]
md = open("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/A5/RESULTS_A5.md").read()


def f(x): return f"{x:+.3f}" if round(abs(x), 3) > 0 or x == 0 else f"{x:+.4f}"
def iv(r): return f"{f(r['diff'])} [{f(r.diff_lo)}, {f(r.diff_hi)}]"
def verdict(r): return "above zero" if r.diff_lo > 0 else ("below zero" if r.diff_hi < 0 else "includes zero")
def row(t, g, a, b): return Cm[(Cm.target == t) & (Cm.group == g) & (Cm.model == a) & (Cm.versus == b)].iloc[0]


out, missing = {}, []
def note(s):
    if s not in md: missing.append(s)

r1 = {t: (iv(row(t, "all", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx")), verdict(row(t, "all", "ridge|combat|C+Dx+F1-4", "ridge|none|C+Dx"))) for t in ALLT}
out["R1"] = dict(values=r1, table7_holds=all(v[1] != "above zero" for t, v in r1.items() if t in PRIM))
r2 = {t: iv(row(t, "all", "ridge|combat|C+F1-4", "ridge|none|C")) for t in ALLT}
out["R2"] = dict(values=r2, all_four_lower_above_zero=bool(all(row(t, "all", "ridge|combat|C+F1-4", "ridge|none|C").diff_lo > 0 for t in PRIM)))
r3, changed = {}, []
for t in ALLT:
    for g in ("CN", "MCI", "AD"):
        q = Cm[(Cm.target == t) & (Cm.group == g)]
        if q.empty: continue
        rc = row(t, g, "ridge|combat|C+F1-4", "ridge|none|C"); rr = row(t, g, "ridge|raw|C+F1-4", "ridge|none|C")
        r3[f"{t} {g}"] = (iv(rr), verdict(rr), iv(rc), verdict(rc))
        if verdict(rr) != verdict(rc): changed.append(f"{t} {g}: {iv(rr)} ({verdict(rr)}) -> {iv(rc)} ({verdict(rc)})")
out["R3"] = dict(values=r3, changed=changed, excluding_zero_combat=[k for k, v in r3.items() if v[3] != "includes zero"])
r5a = {t: (iv(row(t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V")), verdict(row(t, "all", "ridge|raw|C+Dx+V+F1-4", "ridge|none|C+Dx+V"))) for t in ALLT}
r5b = {t: (iv(row(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx")), verdict(row(t, "all", "ridge|none|C+Dx+V", "ridge|none|C+Dx"))) for t in ALLT}
out["R5"] = dict(connectome_over_CDxV=r5a, vendor_over_CDx=r5b, no_primary_above_zero=all(r5a[t][1] != "above zero" for t in PRIM))
r6 = {}
for t in ALLT:
    mean = lambda k: M[(M.target == t) & (M.group == "all") & (M.learner + "|" + M.pipeline + "|" + M.model == k)]["mean"].iloc[0]
    best = "ridge|none|C+Dx" if mean("ridge|none|C+Dx") >= mean("et|none|C+Dx") else "et|none|C+Dx"
    rb = row(t, "all", "et|combat|C+Dx+F1-4", best)
    r6[t] = dict(et_full=round(mean("et|combat|C+Dx+F1-4"), 4), ridge_cdx=round(mean("ridge|none|C+Dx"), 4), et_cdx=round(mean("et|none|C+Dx"), 4),
                 best=best, gain=iv(rb), verdict=verdict(rb))
out["R6"] = dict(values=r6, none_above_zero=all(v["verdict"] != "above zero" for v in r6.values()))
for P in PERM:
    k = P[(P.model == "ridge|combat|C+Dx+F1-4") & (P.group == "all")].set_index("target")
    out.setdefault("R4", []).append(dict(perm_n=int(k.perm_n.iloc[0]), p={t: float(k.loc[t, "perm_p"]) for t in ALLT},
                                         all_six_continuous_le_0_010=bool((k.loc[CONT, "perm_p"] <= 0.010).all())))
# transcription: every interval string of R1-R6 must occur in RESULTS_A5.md
for v in r1.values(): note(v[0])
for v in r2.values(): note(v)
for v in r3.values(): note(v[0]); note(v[2])
for v in r5a.values(): note(v[0])
for v in r5b.values(): note(v[0])
for v in r6.values(): note(v["gain"])
out["results_md_strings_not_found"] = missing
json.dump(out, open(O / "a5_rules.json", "w"), indent=1)
print(json.dumps(out, indent=1))

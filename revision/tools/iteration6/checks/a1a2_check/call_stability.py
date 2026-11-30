"""Monte Carlo stability of interval calls (below / above / includes 0) that feed a reading rule, A2 (A1 has 100 reruns).
For an interval end, the call flips when a fresh run of B resamples puts the percentile on the other side of 0:
P(flip) = P(Binomial(B, p0) crosses the percentile's rank), p0 = share of this check's resamples beyond 0. Writes out/call_stability.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd
from scipy import stats

rows = []


def flip(dist, B):
    d = np.asarray(dist, float); d = d[np.isfinite(d)]
    lo, hi = np.percentile(d, [2.5, 97.5])
    call = "below 0" if hi < 0 else ("above 0" if lo > 0 else "includes 0")
    k_lo, k_hi = int(np.floor(0.025 * (B - 1))) + 1, B - int(np.floor(0.975 * (B - 1)))   # ~ number of values beyond the end
    p_pos, p_neg = (d >= 0).mean(), (d <= 0).mean()
    if call == "below 0":            # flips if >= k_hi values are >= 0
        pf = stats.binom.sf(k_hi - 1, B, p_pos)
    elif call == "above 0":
        pf = stats.binom.sf(k_lo - 1, B, p_neg)
    else:                            # flips if the upper end drops below 0 or the lower end rises above 0
        pf = stats.binom.cdf(k_hi - 1, B, p_pos) + stats.binom.cdf(k_lo - 1, B, p_neg)
    return call, lo, hi, float(min(pf, 1.0))


bt = np.load(C.OUT / "a2_ame_boot.npz")
for i, k in enumerate(bt["keys"]):
    c, lo, hi, pf = flip(bt["boot"][:, i], 2000)
    rows.append(dict(analysis="A2 AME", quantity=k, call=c, lo=lo, hi=hi, p_flip=pf))
mb = np.load(C.OUT / "a2_med_boot.npz")
for i, k in enumerate(mb["keys"]):
    if k.split("|")[2] in ("TE", "NDE", "NIE_joint", "IE_density", "IE_sift2", "TE_lin", "NDE_lin", "NIE_lin"):
        c, lo, hi, pf = flip(mb["boot"][:, i], 5000)
        rows.append(dict(analysis="A2 mediation", quantity=k, call=c, lo=lo, hi=hi, p_flip=pf))
for f, lab, cols in (("a2_ctrl_splits.npz", "A2 controls-only AME", None), ("a2_null_splits.npz", "A2 null controls-only", None)):
    z = np.load(C.OUT / f)
    for k in z.files:
        if lab.endswith("AME") and not k.endswith("|p"):
            continue
        p = z[k] if lab.endswith("AME") else z[k][:, 1]
        share = (p < 0.05).mean()
        pf = stats.binom.sf(250, 500, share) if share <= 0.5 else stats.binom.cdf(250, 500, share)   # supported = more than 250 of 500
        rows.append(dict(analysis=lab, quantity=k, call=f"share p<0.05 = {share:.3f}", lo=np.nan, hi=np.nan, p_flip=float(pf)))
df = pd.DataFrame(rows); df.to_csv(C.OUT / "call_stability.csv", index=False)
pd.set_option("display.width", 200)
print(df[df.p_flip > 0.01].sort_values("p_flip", ascending=False).to_string())

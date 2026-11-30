"""Direct check that the labels-at-scan TR features (stage 19 of the scratch tree -> features_published.csv) use the
CN-at-scan thresholds: recompute every TR feature from the edge cache with (a) the scan thresholds and (b) iteration 4's,
and compare with the scan and off features (all participants with values). Counts and max differences only.
  k9_tr_features.py <out.json>"""
import json, sys
from pathlib import Path
import numpy as np
import pandas as pd

R = Path("/data/derivatives/recipe_v4/chains/act3m"); RUN = R / "phase1to5_dxscan"
E = np.load(RUN / "scan/phase2/edges_uniform_v3.npz", allow_pickle=True)
sid = list(E["sid"]); L = E["len"].astype(float)
ni, nj = E["net_i"], E["net_j"]
MEAS = {"FA": "fa", "MD": "md", "RD": "rd", "AxD": "ad"}
VAL = {m: E[k].astype(float) for m, k in MEAS.items()}
W = E["fd"].astype(float)
nets = sorted(set(ni) | set(nj))


def tr(smax, lmin):
    out = {}
    for tag, mask in (("SR", (L <= smax)), ("LR", (L > lmin))):
        for m, v in VAL.items():
            ok = np.isfinite(v) & (v > 0) & mask & np.isfinite(W) & (W > 0)
            for n in nets:
                w = (ni == n).astype(float) + (nj == n).astype(float)
                s = (np.where(ok, v, 0) * w).sum(1); c = (ok * w).sum(1)
                out[f"TR|{n}|{tag}-{m}"] = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    return pd.DataFrame(out, index=sid)


ts = pd.read_csv(RUN / "scan/scratch_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
to = pd.read_csv(R / "analysis_tree/17_edr_exceptions/edr_exception_thresholds.csv").iloc[0]
A = tr(float(ts.short_max_mm), float(ts.long_min_mm)); Bo = tr(float(to.short_max_mm), float(to.long_min_mm))
Fs = pd.read_csv(RUN / "scan/phase1/features_published.csv", index_col=0)
Fo = pd.read_csv(RUN / "off/phase1/features_published.csv", index_col=0)
res = {}
for lab, own, F in (("scan_thr_vs_scan_features", A, Fs), ("it4_thr_vs_off_features", Bo, Fo), ("it4_thr_vs_scan_features", Bo, Fs)):
    cols = [c for c in own.columns if c in F.columns]
    d = (own[cols] - F.reindex(own.index)[cols]).abs()
    both = own[cols].notna() & F.reindex(own.index)[cols].notna()
    res[lab] = dict(features=len(cols), cells=int(both.values.sum()), max_abs=float(np.nanmax(d.values)),
                    cells_off_1e9=int((d > 1e-9).values.sum()), nan_pattern_mismatch=int((own[cols].isna() != F.reindex(own.index)[cols].isna()).values.sum()))
Path(sys.argv[1]).write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))

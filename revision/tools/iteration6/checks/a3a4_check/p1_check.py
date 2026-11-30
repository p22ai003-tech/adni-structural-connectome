"""Own Phase 1 short-minus-long statistic (TR = all edges, EX = exception edges) for one ruler and condition, with the engine's
seed (20261024, a fresh generator per condition) and B = 2,000, so the draws can be compared one by one.

Inputs: the root's phase1 covariates.csv, qc.csv, features_published.csv / features_qc.csv / features_consistent_edges_qc.csv
(the analysis tree's network values). Conditions: C0 (pooled, features_published, unadjusted), C1 (primary, unadjusted),
C2 (primary + age, sex, education), C5 (+ MTL volume ratio + log WMH), C6 (consistent-edge WB/TR values), C7 (amyloid-defined
groups), C8 (Siemens only), C2site (C2 + site fixed effects, reference = largest site). C3 (ComBat) and C4 (matching) are not
re-implemented (A4's draws for them are checked against the stored intervals only).

  python p1_check.py <MNI|PP|CTRL> <cond> [B] [seed]
"""
import sys
import chk_common as K
import numpy as np, pandas as pd

RUL, COND = sys.argv[1], sys.argv[2]
B = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 20261024
DROP_EX = K.os.environ.get("CHK_DROP_EX_NET", "")        # sensitivity: leave one network out of the exception cells
TAG = f"{RUL}_{COND}" + ("" if SEED == 20261024 and B == 2000 else f"_B{B}_s{SEED}") + (f"_noEX{DROP_EX}" if DROP_EX else "")
rng = np.random.default_rng(SEED)
S = K.RUN[RUL] / "phase1"
cov = pd.read_csv(S / "covariates.csv").set_index("subject_id")
qcd = pd.read_csv(S / "qc.csv", index_col=0).reindex(cov.index)
pub = K.rcsv(S / "features_published.csv", index_col=0)
pubq = K.rcsv(S / "features_qc.csv", index_col=0)
conq = K.rcsv(S / "features_consistent_edges_qc.csv", index_col=0)
SIGNE = {"FA": 1.0, "MD": -1.0, "RD": -1.0, "AxD": -1.0}

lab = cov.group.isin(K.LABELLED)
a34 = (cov.phase == "ADNI-3") & (qcd.qc_fail == 0)
covs = None
X = pubq
if COND == "C0":
    idx = cov.index[(qcd.in_cohort == 1) & lab]; X = pub
elif COND == "C1":
    idx = cov.index[a34 & lab]
elif COND in ("C2", "C2site"):
    idx = cov.index[a34 & lab]; covs = list(K.COVS)
elif COND == "C5":
    idx = cov.index[a34 & lab]; covs = list(K.COVS) + ["mtl_ratio", "wmh_log"]
elif COND == "C6":
    idx = cov.index[a34 & lab]; covs = list(K.COVS); X = pubq.copy(); X.update(conq)
elif COND == "C7":
    idx = cov.index[a34 & lab]; covs = list(K.COVS)
elif COND == "C8":
    idx = cov.index[a34 & lab & (cov.vendor == "Siemens")]; covs = list(K.COVS)
else:
    raise SystemExit(COND)
cv = cov.loc[idx].copy(); Xc = X.reindex(idx)
if COND == "C7":
    k_ = ((cv.group == "CN") & (cv.amyloid_pos == 0)) | (cv.group.isin(["MCI", "AD"]) & (cv.amyloid_pos == 1))
    cv, Xc = cv[k_], Xc[k_]
if COND == "C2site":
    site = pd.Series([s[:3] for s in cv.index], index=cv.index)
    big = site.value_counts().sort_index().idxmax()
    for s_ in sorted(site.unique()):
        if s_ != big:
            cv[f"site_{s_}"] = (site == s_).astype(float)
    covs = covs + [c for c in cv.columns if c.startswith("site_")]
if covs:
    ok = cv[covs].notna().all(1); cv, Xc = cv[ok], Xc[ok]
g = cv.group.values
el = [c for c in Xc.columns if min(Xc.loc[g == k, c].notna().sum() for k in ("CN", "MCI", "AD")) >= 5]
Xc = Xc[el]
Xa = K.adjust_cols(Xc.values.astype(float), g, cv[covs].values.astype(float)) if covs else Xc.values.astype(float)
cols = list(Xc.columns); pos = {c: k for k, c in enumerate(cols)}


def pairs(kind):
    pre = ("SR-", "LR-") if kind == "TR" else ("SRexc-", "LRexc-")
    nets = sorted({c.split("|")[1] for c in cols if c.startswith(kind + "|")})
    if kind == "EX" and DROP_EX:
        nets = [n for n in nets if n != DROP_EX]
    out = []
    for n in nets:
        for m in K.MEAS:
            s, l = f"{kind}|{n}|{pre[0]}{m}", f"{kind}|{n}|{pre[1]}{m}"
            if s in pos and l in pos:
                out.append((pos[s], pos[l], SIGNE[m]))
    return out


def cells(M, ia, ib, pr):
    """|delta| short and long per cell (cells where both are defined) and the signed values."""
    ds, dl, es, elg = [], [], [], []
    for cs, cl, sg in pr:
        a = K.cliff(M[ia, cs], M[ib, cs]); b = K.cliff(M[ia, cl], M[ib, cl])
        if np.isfinite(a) and np.isfinite(b):
            ds.append(abs(a)); dl.append(abs(b)); es.append(sg * a); elg.append(sg * b)
    return np.array(ds), np.array(dl), np.array(es), np.array(elg)


rows, draws = [], {}
for kind in ("TR", "EX"):
    pr = pairs(kind)
    for a, b in K.CONTRASTS:
        ia0, ib0 = np.flatnonzero(g == a), np.flatnonzero(g == b)
        s, l, es, el_ = cells(Xa, ia0, ib0, pr)
        sub = Xa[np.concatenate([ia0, ib0])]
        ia, ib = np.arange(len(ia0)), np.arange(len(ia0), len(ia0) + len(ib0))
        bs = np.empty(B); bsg = np.empty(B)
        for t in range(B):
            pa = rng.choice(ia, len(ia)); pb = rng.choice(ib, len(ib))
            M = sub[np.concatenate([pa, pb])]
            x, y, xe, ye = cells(M, np.arange(len(pa)), np.arange(len(pa), len(pa) + len(pb)), pr)
            bs[t] = x.mean() - y.mean(); bsg[t] = xe.mean() - ye.mean()
        key = f"{kind}|{a}-{b}"
        draws[key + "|diff"] = bs; draws[key + "|signed"] = bsg
        rows.append(dict(kind=kind, contrast=f"{a}-{b}", n_cells=len(s), sr_mean=s.mean(), lr_mean=l.mean(), diff=s.mean() - l.mean(),
                         ci_lo=np.percentile(bs, 2.5), ci_hi=np.percentile(bs, 97.5), lo90=np.percentile(bs, 5), hi90=np.percentile(bs, 95),
                         sr_gt_lr=int((s > l).sum()), signed_obs=es.mean() - el_.mean(), n_first=len(ia0), n_second=len(ib0)))
    print(kind, "done", flush=True)
pd.DataFrame(rows).to_csv(K.OUT / f"p1_{TAG}.csv", index=False)
np.savez_compressed(K.OUT / f"p1_{TAG}.npz", index=np.array(list(draws)), **{f"k{i}": v for i, v in enumerate(draws.values())})
print("done", TAG, dict(pd.Series(g).value_counts()), "features", len(el))

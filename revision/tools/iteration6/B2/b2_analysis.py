"""Iteration 6, B2 analysis: network values from the per-session matrices, Phase 1 C2 group effects for (a), (b), (a_nn) and the paired
differences, reading rule R1-R3 of SPEC_B2.md.

  b2_analysis.py run          real labels; refuses unless FREEZE_it6.md holds the B2 line matching SPEC_B2.md / SPEC_B2.json now.
                              Writes only under CH/iteration6/B2/.
  b2_analysis.py selftest     no new results: (1) the network-value code on the chain's own 10M matrices against the published
                              per-participant values (features_published.csv); (2) the C2 code on the published features against
                              effects_long.csv (C2, WB); (3) the whole analysis on shuffled labels with stand-in (a)/(b) values.
                              Writes to the scratch folder given as the second argument.
"""
import hashlib, json, os, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import rankdata

B2 = Path(__file__).resolve().parent; FREEZE = B2.parent / "FREEZE_it6.md"; SPEC_MD, SPEC_JS = B2 / "SPEC_B2.md", B2 / "SPEC_B2.json"
CH = Path("/data/derivatives/recipe_v4/chains/act10m_r2"); SCAN1 = CH / "phase1to5_dxscan/scan/phase1"; ROOT = Path("/data/derivatives/recipe_v4/iteration6_csf")
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
NETS = ["Visual", "Somatomotor", "DorsalAttention", "Salience_VAN", "Limbic", "Frontoparietal", "DMN", "Subcortical", "Cerebellar"]
MEAS = {"fa": "FA", "md": "MD", "rd": "RD", "ad": "AxD"}; CONTRASTS = [("CN", "MCI"), ("CN", "AD"), ("MCI", "AD")]; COVS = ["age", "female", "education"]
FREE_WATER = 3.0e-3


# ------------------------------------------------------------------ Phase 1 code (p1_engine.py / p1_audit.py / p1_features.py), verbatim logic
def cliff(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    r = rankdata(np.concatenate([a, b])); u = r[:len(a)].sum() - len(a) * (len(a) + 1) / 2
    return 2 * u / (len(a) * len(b)) - 1


def bm(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3: return np.nan
    with np.errstate(all="ignore"): p = stats.brunnermunzel(a, b, alternative="two-sided").pvalue
    return float(p) if np.isfinite(p) else np.nan


def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan); ok = np.isfinite(p)
    if ok.sum():
        pv = p[ok]; o = np.argsort(pv); n = len(pv); r = pv[o] * n / np.arange(1, n + 1); r = np.minimum.accumulate(r[::-1])[::-1]
        out = np.empty(n); out[o] = np.minimum(r, 1); q[ok] = out
    return q


def adjust(X, groups, Z):
    Zc = Z - Z.mean(); G = pd.get_dummies(groups, drop_first=True).astype(float); out = X.copy()
    for c in X.columns:
        ok = X[c].notna() & Zc.notna().all(1)
        if ok.sum() < 20: out[c] = np.nan; continue
        D = np.column_stack([np.ones(ok.sum()), G[ok].values, Zc[ok].values]); beta, *_ = np.linalg.lstsq(D, X.loc[ok, c].values, rcond=None)
        bz = beta[1 + G.shape[1]:]; out[c] = np.where(ok, X[c].values - (Zc.fillna(0).values @ bz), np.nan)
    return out


def effects(X, g, tag):
    rows = []
    for a, b in CONTRASTS:
        A, Bm = g == a, g == b
        for c in X.columns:
            xa, xb = X.loc[A, c].values.astype(float), X.loc[Bm, c].values.astype(float)
            rows.append(dict(variant=tag, feature=c, contrast=f"{a}-{b}", delta=cliff(xa, xb), p=bm(xa, xb), n_first=int(np.isfinite(xa).sum()), n_second=int(np.isfinite(xb).sum())))
    df = pd.DataFrame(rows); df[["kind", "network", "measure"]] = df.feature.str.split("|", expand=True); df["q"] = np.nan
    for f, idx in df.groupby("feature").groups.items(): df.loc[idx, "q"] = bh(df.loc[idx, "p"])      # whole-network family: the three contrasts
    return df


def tensor_bad(X, stem):
    FA, MD, AD, RD = (X.get(stem + k) for k in ("FA", "MD", "AxD", "RD"))
    return ((FA > 1) | (AD < RD) | (MD > FREE_WATER) | (AD > FREE_WATER) | (RD > FREE_WATER)).fillna(False)


def mask_values(X):
    X = X.copy(); n = 0
    for st in sorted({c[:-2] for c in X.columns if c.endswith("FA")}):
        quart = [st + k for k in ("FA", "MD", "AxD", "RD") if st + k in X]
        if len(quart) < 4: continue
        bad = tensor_bad(X, st) | (X[st + "FA"] < 0.05); n += int(X.loc[bad, quart].notna().sum().sum()); X.loc[bad, quart] = np.nan
    return X, n


def net_of():
    mp = pd.read_csv("/home/ec2-user/exp/atlas/AAL/AAL3_network_mapping.csv"); d = dict(zip(mp.matrix_idx.astype(int), mp.functional_network))
    return np.array([d.get(k + 1, None) for k in range(166)], dtype=object)


NET_OF = net_of()


def networks_wb(arr):
    """p1_features.networks, tag WB, on a 166 x 166 matrix whose rows/columns beyond 154 are zeroed (SC_N_NODES = 154)."""
    arr = np.array(arr, float); arr[154:, :] = 0; arr[:, 154:] = 0
    v = np.isfinite(arr) & (arr > 0); np.fill_diagonal(v, False)
    cnt = v.sum(1).astype(float); s = np.where(v, arr, 0.0).sum(1); node = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan); out = {}
    for net in NETS:
        sel = (NET_OF == net) & np.isfinite(node); w = cnt[sel]; out[net] = (node[sel] * w).sum() / w.sum() if w.sum() > 0 else np.nan
    return out


# ------------------------------------------------------------------ B2
def session_values(npz):
    Z = np.load(npz); row = {}
    for t in ("a", "ann", "b"):
        for k, lab in MEAS.items():
            for net, v in networks_wb(Z[f"{k}_mean_{t}"]).items(): row[(t, f"WB|{net}|{lab}")] = v
    ks = np.where(Z["count"] > 0, Z["keep_share_mean"] + 1e-12, 0)     # every assigned edge counts, share 0 included
    for net, v in networks_wb(ks).items(): row[("keep", f"WB|{net}|keep")] = v - 1e-12
    return row


def c2(X, cv):
    g = cv.group; elig = [c for c in X.columns if min(X.loc[g == k, c].notna().sum() for k in ("CN", "MCI", "AD")) >= 5]
    return adjust(X[elig], g, cv[COVS]), g


def rho_table(Xa, Xb, g, Ea, Eb, ref, B, seed):
    """R2: retained share over the networks with q_ref < 0.05, paired within-group bootstrap on the adjusted values."""
    rng = np.random.default_rng(seed); rows = []
    for lab in MEAS.values():
        for a, b in CONTRASTS:
            ct = f"{a}-{b}"; ea = Ea[(Ea.measure == lab) & (Ea.contrast == ct)].set_index("network"); eb = Eb[(Eb.measure == lab) & (Eb.contrast == ct)].set_index("network")
            S = [n for n in NETS if n in ea.index and ea.loc[n, "q"] < 0.05]; extra = [n for n in NETS if n in eb.index and eb.loc[n, "q"] < 0.05 and n not in S]
            r = dict(reference=ref, measure=lab, contrast=ct, n_sig_ref=len(S), n_sig_b=int((eb.q < 0.05).sum()), sig_ref=";".join(S), sig_b_outside_ref=";".join(extra))
            if not S:
                r.update(rho=np.nan, lo=np.nan, hi=np.nan, n_S_keep_sig_same_sign=0, reading="no network significant under the reference: deltas and counts only"); rows.append(r); continue
            s = np.sign(ea.loc[S, "delta"].values); cols = [f"WB|{n}|{lab}" for n in S]
            r["rho"] = float((s * eb.loc[S, "delta"].values).sum() / (s * ea.loc[S, "delta"].values).sum())
            keep = int(sum((eb.loc[n, "q"] < 0.05) and np.sign(eb.loc[n, "delta"]) == sn for n, sn in zip(S, s))); r["n_S_keep_sig_same_sign"] = keep
            ia, ib = np.flatnonzero((g == a).values), np.flatnonzero((g == b).values); A1, B1 = Xa[cols].values, Xb[cols].values; boot = []
            for _ in range(B):
                pa, pb = rng.choice(ia, len(ia)), rng.choice(ib, len(ib))
                da = np.array([cliff(A1[pa, k], A1[pb, k]) for k in range(len(cols))]); db = np.array([cliff(B1[pa, k], B1[pb, k]) for k in range(len(cols))])
                boot.append((s * db).sum() / (s * da).sum())
            lo, hi = np.nanpercentile(boot, [2.5, 97.5]); r.update(lo=float(lo), hi=float(hi))
            if lo >= 0.80 and keep == len(S): r["reading"] = "holds under white-matter-restricted sampling"
            elif lo >= 0.80: r["reading"] = f"holds in size; {len(S) - keep} of {len(S)} networks fall below q < 0.05"
            elif hi < 0.80: r["reading"] = f"smaller under white-matter-restricted sampling (rho = {r['rho']:.2f}): part of the effect goes with the excluded points"
            else: r["reading"] = f"not settled (rho = {r['rho']:.2f}, {lo:.2f} to {hi:.2f})"
            rows.append(r)
    return pd.DataFrame(rows)


def r1_table(Ea, paper):
    p = paper.rename(columns={"delta": "delta_paper", "q": "q_paper"})[["feature", "contrast", "delta_paper", "q_paper"]]
    m = Ea[["feature", "contrast", "measure", "network", "delta", "q"]].merge(p, on=["feature", "contrast"], how="outer", indicator=True)
    sig = m[m.q_paper < 0.05]; sign_ok = bool((np.sign(sig.delta) == np.sign(sig.delta_paper)).all()); cnt = []
    for lab in MEAS.values():
        for a, b in CONTRASTS:
            x = m[(m.measure == lab) & (m.contrast == f"{a}-{b}")]; cnt.append(dict(measure=lab, contrast=f"{a}-{b}", n_sig_a=int((x.q < 0.05).sum()), n_sig_paper=int((x.q_paper < 0.05).sum())))
    cnt = pd.DataFrame(cnt); cnt["diff"] = cnt.n_sig_a - cnt.n_sig_paper; ok = m.delta.notna() & m.delta_paper.notna()
    summ = dict(cells=int(len(m)), cells_matched=int((m._merge == "both").sum()), paper_sig_cells=int(len(sig)), sign_agrees_in_all_paper_sig=sign_ok,
                max_count_diff=int(cnt["diff"].abs().max()), median_abs_delta_diff=float((m.delta - m.delta_paper)[ok].abs().median()),
                r_delta=float(np.corrcoef(m.delta[ok], m.delta_paper[ok])[0, 1]))
    summ["reproduces"] = bool(sign_ok and summ["max_count_diff"] <= 2 and summ["cells_matched"] == 108)
    return m.drop(columns="_merge"), cnt, summ


def analyse(V, cv, paper, out, B, seed, note):
    """V: dict variant -> DataFrame (index subject_id, WB| columns); cv: covariates of the sample (index subject_id, group, COVS)."""
    out.mkdir(parents=True, exist_ok=True); res = {}; masked = {}
    for t in ("a", "ann", "b"): V[t], masked[t] = mask_values(V[t])
    V["d"] = V["b"] - V["a"]; V["d_nn"] = V["b"] - V["ann"]
    adj, E = {}, {}
    for t in ("a", "b", "ann", "d", "d_nn", "keep"):
        if t not in V: continue
        adj[t], g = c2(V[t].reindex(cv.index), cv); E[t] = effects(adj[t], g, t)
    eff = pd.concat(E.values(), ignore_index=True); eff.to_csv(out / "effects_b2.csv", index=False)
    m, cnt, s1 = r1_table(E["a"], paper); m.to_csv(out / "r1_reproduction_cells.csv", index=False); cnt.to_csv(out / "r1_reproduction_counts.csv", index=False)
    rho = pd.concat([rho_table(adj["a"], adj["b"], g, E["a"], E["b"], "a", B, seed), rho_table(adj["ann"], adj["b"], g, E["ann"], E["b"], "a_nn", B, seed)], ignore_index=True)
    rho.to_csv(out / "r2_retained_share.csv", index=False)
    r3 = E["d"][E["d"].q < 0.05][["feature", "contrast", "delta", "p", "q"]]
    vals = pd.concat({t: V[t] for t in V}, axis=1); vals.to_csv(out / "network_values_wide.csv")
    desc = {t: {lab: {grp: float(np.nanmean(V[t].reindex(cv.index)[cv.group == grp][[f"WB|{n}|{lab}" for n in NETS]].values)) for grp in ("CN", "MCI", "AD")}
                for lab in (list(MEAS.values()) if t != "keep" else ["keep"])} for t in V if t in ("a", "b", "ann", "keep")}
    res = dict(note=note, n=dict(cv.group.value_counts()), masked_values=masked, R1=s1, R2=rho[rho.reference == "a"][["measure", "contrast", "n_sig_ref", "n_sig_b", "rho", "lo", "hi", "reading"]].to_dict("records"),
               R3_cells_q_lt_005=r3.to_dict("records"), group_means_raw=desc, bootstrap=dict(B=B, seed=seed))
    json.dump(res, open(out / "summary_b2.json", "w"), indent=1, default=lambda x: x if not isinstance(x, (np.integer, np.floating)) else x.item())
    return res, eff, rho


def covariates():
    cov = pd.read_csv(SCAN1 / "covariates.csv"); qc = pd.read_csv(SCAN1 / "qc.csv")[["subject_id", "qc_fail"]]; d = cov.merge(qc, on="subject_id")
    d = d[(d.phase == "ADNI-3") & (d.qc_fail == 0) & d[COVS].notna().all(1) & d.group.isin(["CN", "MCI", "AD"])].copy()
    d["unit"] = d.subject_id + "_I" + d.image_id.astype(str); return d.set_index("subject_id")


def paper_c2():
    e = pd.read_csv(SCAN1 / "effects_long.csv"); return e[e.condition.str.startswith("C2") & (e.kind == "WB")].copy()


def gate():
    line = [l.split() for l in FREEZE.read_text().splitlines() if l.startswith("B2 ")] if FREEZE.exists() else []
    if not line or line[-1][-2:] != [sha(SPEC_MD), sha(SPEC_JS)]: sys.exit("refused: SPEC_B2 files are not the frozen ones (FREEZE_it6.md)")
    spec = json.load(open(SPEC_JS))
    for k in ("covariates", "qc", "paper_effects", "network_mapping"):
        if sha(spec["inputs"][k]) != spec["inputs"][k + "_sha256"]: sys.exit(f"refused: input {k} differs from the frozen sha256")
    return spec


mode = sys.argv[1] if len(sys.argv) > 1 else ""
if __name__ != "__main__": mode = "import"
if mode == "selftest":
    S = Path(sys.argv[2]); S.mkdir(parents=True, exist_ok=True); cv = covariates(); rep = {}
    # (1) network values from the chain's 10M matrices (nodes beyond 154 zeroed, as matrices_view) against the published values
    pub = pd.read_csv(SCAN1 / "features_published.csv", index_col=0); MV = CH / "connectomes/matrices_view"; diffs = []
    for sid in cv.index[:40]:
        u = cv.loc[sid, "unit"]
        for k, lab in MEAS.items():
            f = MV / f"SC_AAL166_{u}_{k}_mean.csv"
            if not f.exists(): f = CH / "connectomes/matrices" / f.name
            for net, v in networks_wb(np.loadtxt(f, delimiter=",")).items(): diffs.append(abs(v - pub.loc[sid, f"WB|{net}|{lab}"]))
    rep["network_values_vs_published"] = dict(n_values=len(diffs), max_abs_diff=float(np.nanmax(diffs)))
    # (2) the C2 code on the published features (features_qc.csv, WB) against effects_long.csv
    fq = pd.read_csv(SCAN1 / "features_qc.csv", index_col=0); wb = [c for c in fq.columns if c.startswith("WB|") and c.split("|")[1] in NETS]
    X, g = c2(fq.reindex(cv.index)[wb], cv); E = effects(X, g, "pub"); P = paper_c2().merge(E, on=["feature", "contrast"], suffixes=("_paper", ""))
    rep["c2_vs_effects_long"] = dict(cells=int(len(P)), max_abs_delta_diff=float((P.delta - P.delta_paper).abs().max()), max_abs_q_diff=float((P.q - P.q_paper).abs().max()))
    # (3) rehearsal on shuffled labels: stand-in (a) = published values, (b) = (a) x (1 + noise); no real-label result is produced
    rng = np.random.default_rng(7); cvs = cv.copy(); cvs["group"] = rng.permutation(cvs.group.values)
    Va = fq.reindex(cv.index)[wb]; ad = (cvs.group == "AD").values[:, None].astype(float); sd = Va.std().values[None, :]
    Va = Va + 0.8 * sd * ad                                  # a known artificial shift in the shuffled "AD" group; (b) keeps half of it
    V = {"a": Va, "ann": Va * (1 + rng.normal(0, 0.005, Va.shape)), "b": Va - 0.4 * sd * ad + rng.normal(0, 0.05, Va.shape) * sd}
    V["keep"] = pd.DataFrame(rng.uniform(0.3, 0.6, (len(cv), 9)), index=cv.index, columns=[f"WB|{n}|keep" for n in NETS])
    res, eff, rho = analyse(V, cvs, paper_c2(), S / "rehearsal_shuffled", B=200, seed=20261118, note="rehearsal on shuffled labels with stand-in values")
    rep["rehearsal"] = dict(R1=res["R1"], n_rho_rows=int(len(rho)), readings=rho.reading.value_counts().to_dict())
    json.dump(rep, open(S / "selftest_b2.json", "w"), indent=1, default=str); print(json.dumps(rep, indent=1, default=str)); sys.exit(0)

if mode == "import": pass
elif mode != "run": sys.exit(__doc__)
else:
  spec = gate()  ; t0 = time.time(); OUT = CH / "iteration6/B2"; OUT.mkdir(parents=True, exist_ok=True)
  units = [l.split(",")[0] for l in Path(spec["sessions"]["list_file"]).read_text().splitlines()[1:] if l.strip()]
  cv = covariates(); cv = cv[cv.unit.isin(units)]
  if len(cv) != spec["sessions"]["n"]: sys.exit(f"sample is {len(cv)}, the spec says {spec['sessions']['n']}")
  rows, sq, failed, unfinished = {}, [], [], []
  for sid, u in cv.unit.items():
      q = json.load(open(ROOT / "qc" / f"{u}.json")) if (ROOT / "qc" / f"{u}.json").exists() else {}
      if q.get("status") != "ok" or not (ROOT / "work" / u / "matrices_b2.npz").exists():
          (failed if q.get("status") == "failed" and q.get("attempt", 0) >= 2 else unfinished).append(sid); continue
      rows[sid] = session_values(ROOT / "work" / u / "matrices_b2.npz"); st = q["stages"]; tv = st["s3_model"]["tensor_vs_recipe"]
      sq.append(dict(subject_id=sid, vendor=q["vendor"], threads=q["threads"], code=q["code_sha256"][:12], fa_r=tv["fa"]["r"], md_r=tv["md"]["r"], rd_r=tv["rd"]["r"], ad_r=tv["ad"]["r"],
                     fa_median_abs_diff=tv["fa"]["median_abs_diff"], fa_identical_share=tv["fa"]["identical_share"], md_median_rel_diff=tv["md"]["median_rel_diff"],
                     mask_dice=st["s3_model"]["mask_dice_vs_recipe"], fast_dice=st["s4f_tissue"]["dice_wm05_vs_fa025"], wm09_ml=st["s4f_tissue"]["wm09_ml"],
                     keep_share_mean=st["s6c_sample"]["keep_share_mean"], no_kept_point=st["s6c_sample"]["streamlines_no_kept_point"], csf_mean=st["s6c_sample"]["csf_mean"],
                     acceptance=st["s6a_tckgen"]["acceptance"], mu=st["s6b_sift2"]["mu"], density_154=q["density_154"], b_edge_share_of_a=q["b_edge_share_of_a_154"],
                     eddy_sec=st["s2e_eddy"]["sec"] if "s2e_eddy" in st else np.nan, total_sec=sum(v.get("sec", 0) for v in st.values())))
  W = pd.DataFrame(rows).T; W.index.name = "subject_id"
  V = {t: W[[c for c in W.columns if c[0] == t]].droplevel(0, axis=1) for t in ("a", "ann", "b", "keep")}
  sample = cv.drop(index=failed + unfinished)
  res, eff, rho = analyse(V, sample, paper_c2(), OUT, B=spec["reading_rule"]["R2"]["bootstrap"]["B"], seed=spec["reading_rule"]["R2"]["bootstrap"]["seed"],
                          note="real labels (diagnosis at the scan), primary sample; post hoc")
  sq = pd.DataFrame(sq); sq.to_csv(OUT / "session_qc_b2.csv", index=False)
  res["sessions"] = dict(n_list=len(cv), n_ok=len(rows), n_failed=len(failed), failed_by_group=cv.loc[failed].group.value_counts().to_dict(),
                         n_unfinished_at_cutoff=len(unfinished), unfinished_by_group=cv.loc[unfinished].group.value_counts().to_dict(), analysed_by_group=sample.group.value_counts().to_dict())
  res["session_qc_median"] = sq.drop(columns=["subject_id", "vendor", "code"]).median(numeric_only=True).to_dict()
  res["session_qc_min"] = sq[["fa_r", "md_r", "rd_r", "ad_r", "mask_dice", "fast_dice"]].min().to_dict()
  res["code"] = dict(analysis_sha256=sha(__file__), session_code=sq.code.value_counts().to_dict(), spec_md=sha(SPEC_MD), spec_json=sha(SPEC_JS)); res["seconds"] = round(time.time() - t0)
  json.dump(res, open(OUT / "summary_b2.json", "w"), indent=1, default=lambda x: x.item() if isinstance(x, (np.integer, np.floating)) else str(x))
  print(json.dumps(dict(R1=res["R1"], sessions=res["sessions"]), indent=1, default=str)); print(rho.to_string())

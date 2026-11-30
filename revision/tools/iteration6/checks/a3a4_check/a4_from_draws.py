"""A4 from the saved bootstrap draws: 95% interval reproduction (against the paper's labels-at-scan result files), 90%
intervals, equivalence bounds, TOST at +-0.05, the all-three (intersection-union) sets, the secondary Phase 1 C0 / C2 all-edge
rows, the sign-aligned check, the within-site column, other cut-offs and the slopes. Then a field-by-field comparison with
A4's tables (a4_short_long.csv, a4_all_three.csv, a4_schemes.csv, a4_slopes.csv). Own code (chk_common), SPEC_A4 only.

  python a4_from_draws.py [draws_root] [tag]      default: A4's recompute_run (MNI); for A3's roots the root's scan folder
"""
import sys
import hashlib
import chk_common as K
import numpy as np, pandas as pd

ROOTDIR = K.Path(sys.argv[1]) if len(sys.argv) > 1 else K.A4R
TAG = sys.argv[2] if len(sys.argv) > 2 else "MNI_A4"
PAPER = K.RUN["MNI"]                        # the paper's labels-at-scan run: the stored 95% intervals
P1D = ROOTDIR / "phase1"; P2D = ROOTDIR / "phase2/results"


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def load_draws(f):
    d = np.load(f)
    return {k: d[f"k{i}"] for i, k in enumerate(d["index"])}


def stored_phase1(cond):
    """Stored result file: the paper's run for C0-C8 (MNI), the run folder itself for the new site condition / A3 roots."""
    if TAG == "MNI_A4":
        f = PAPER / f"phase1/runs/sr_lr_summary_{cond}.csv" if cond != "C2site" else P1D / f"sr_lr_summary_{cond}.csv"
    else:
        f = P1D / "runs" / f"sr_lr_summary_{cond}.csv"
    return K.rcsv(f)


def stored_phase2(cond, what):
    if TAG == "MNI_A4":
        f = (PAPER / f"phase2/results/{what}_uniform_v3_{cond}.csv") if cond != "P2site" else (P2D / f"{what}_uniform_v3_{cond}.csv")
    else:
        f = P2D / f"{what}_uniform_v3_{cond}.csv"
    return K.rcsv(f)


rows, slopes = [], []
P1CONDS = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"] + (["C2site"] if TAG == "MNI_A4" else [])
P2CONDS = ["P0", "P2"] + (["P2site"] if TAG == "MNI_A4" else [])
# ---------------- Phase 1 draws
for cond in P1CONDS:
    f = (P1D / f"draws_{cond}.npz")
    if not f.is_file():
        continue
    D = load_draws(f); st = stored_phase1(cond)
    for _, r in st.iterrows():
        key = f"{r.condition}|{r.kind}|{r.contrast}"
        d = D[key + "|diff"]; s = D[key + "|signed"]; so = float(D[key + "|signed_obs"][0])
        t = K.tost_row(d); ts = K.tost_row(s)
        edges = "all" if r.kind == "TR" else "exception"
        canonical = (edges == "exception") or cond in ("C1", "C3", "C4", "C5", "C6", "C7", "C8")
        rows.append(dict(condition=cond, edges=edges, source="Phase 1 draw", canonical=canonical, contrast=r.contrast,
                         n_cells=int(r.n_cells), estimate=r["diff"], lo95_stored=r.ci_lo, hi95_stored=r.ci_hi,
                         repro95=bool(t["lo95"] == r.ci_lo and t["hi95"] == r.ci_hi), n_draws=len(d), **t,
                         signed_estimate=so, signed_lo90=ts["lo90"], signed_hi90=ts["hi90"], signed_bound=ts["bound"],
                         signed_tost=ts["tost"], signed_lo95=ts["lo95"], signed_hi95=ts["hi95"]))
# ---------------- Phase 2 draws
for cond in P2CONDS:
    f = P2D / f"draws_uniform_v3_{cond}.npz"
    if not f.is_file():
        continue
    D = load_draws(f); cut = stored_phase2(cond, "cutoffs"); it = stored_phase2(cond, "interaction")
    for _, r in cut.iterrows():
        key = f"C|{r.scheme}|{r.contrast}"
        d = D[key + "|diff"]; s = D[key + "|signed"]; so = float(D[key + "|signed_obs"][0])
        t = K.tost_row(d); ts = K.tost_row(s)
        rows.append(dict(condition={"P0": "C0", "P2": "C2", "P2site": "C2site"}[cond], edges="all", source="Phase 2 draw",
                         canonical=r.scheme.startswith("Quartiles"), scheme=r.scheme, contrast=r.contrast, n_cells=int(r.n_cells),
                         estimate=r["diff"], lo95_stored=r.lo, hi95_stored=r.hi,
                         repro95=bool(t["lo95"] == r.lo and t["hi95"] == r.hi), n_draws=len(d), **t,
                         signed_estimate=so, signed_lo90=ts["lo90"], signed_hi90=ts["hi90"], signed_bound=ts["bound"],
                         signed_tost=ts["tost"], signed_lo95=ts["lo95"], signed_hi95=ts["hi95"]))
    for _, r in it.iterrows():
        key = f"B|{r.region}|{r.measure}|{r.contrast}"
        di, dI = D[key + "|I_delta"], D[key + "|I"]
        ti, tI = K.tost_row(di, nan_aware=True), K.tost_row(dI)
        slopes.append(dict(condition=cond, region=r.region, measure=r.measure, contrast=r.contrast, I_delta=r.I_delta,
                           I_delta_p=r.I_delta_p, I_delta_lo95_stored=r.I_delta_lo, I_delta_hi95_stored=r.I_delta_hi,
                           I_delta_repro95=bool(ti["lo95"] == r.I_delta_lo and ti["hi95"] == r.I_delta_hi),
                           I_delta_lo90=ti["lo90"], I_delta_hi90=ti["hi90"], I_delta_bound=ti["bound"],
                           I_delta_nfinite=int(np.isfinite(di).sum()),
                           I=r.I, I_lo95_stored=r.lo, I_hi95_stored=r.hi, I_repro95=bool(tI["lo95"] == r.lo and tI["hi95"] == r.hi),
                           I_lo90=tI["lo90"], I_hi90=tI["hi90"], I_bound=tI["bound"], lmm_coef=r.lmm_coef, lmm_p=r.lmm_p))
R = pd.DataFrame(rows); S = pd.DataFrame(slopes)
R.to_csv(K.OUT / f"a4_rows_{TAG}.csv", index=False); S.to_csv(K.OUT / f"a4_slopes_{TAG}.csv", index=False)

# ---------------- reading rules
can = R[R.canonical & (R.source.eq("Phase 2 draw") | ~R.condition.isin(["C0", "C2"]) | R.edges.eq("exception"))]
can = can[~((can.source == "Phase 1 draw") & can.condition.isin(["C0", "C2", "C2site"]) & (can.edges == "all"))]
can = can[can.scheme.fillna("Quartiles").str.startswith("Quartiles")] if "scheme" in can else can
sets = []
for (cond, edges), gdf in can.groupby(["condition", "edges"]):
    if len(gdf) != 3:
        continue
    i = gdf.bound.idxmax()
    sets.append(dict(condition=cond, edges=edges, source=gdf.source.iloc[0], all_three=bool(gdf.tost.all()), joint_bound=gdf.bound.max(),
                     largest=gdf.loc[i, "contrast"], signed_all_three=bool(gdf.signed_tost.all()), signed_joint_bound=gdf.signed_bound.max()))
SETS = pd.DataFrame(sets)
SETS.to_csv(K.OUT / f"a4_sets_{TAG}.csv", index=False)
across = can[can.condition != "C2site"]
sec = R[(R.source == "Phase 1 draw") & R.condition.isin(["C0", "C2"]) & (R.edges == "all")]
r3 = []
for _, r in sec.iterrows():
    c = R[(R.source == "Phase 2 draw") & (R.condition == r.condition) & (R.contrast == r.contrast) & R.canonical].iloc[0]
    r3.append(bool(c.tost == r.tost))
summary = dict(tag=TAG, rows=len(R), slope_rows=len(S),
               repro95_rows=f"{int(R.repro95.sum())} of {len(R)}",
               repro95_slopes=f"{int(S.I_delta_repro95.sum() + S.I_repro95.sum())} of {2 * len(S)}",
               canonical_rows=len(can), canonical_pass=int(can.tost.sum()),
               canonical_across_site=len(across), canonical_across_site_pass=int(across.tost.sum()),
               sets=f"{int(SETS.all_three.sum())} of {len(SETS)}",
               R3_agree=f"{sum(r3)} of {len(r3)}",
               R5_differ=[f"{r.condition} {r.edges} {r.contrast}" for _, r in across.iterrows() if r.tost != r.signed_tost])
if TAG == "MNI_A4":
    # result files of the recomputation equal the paper's (the reproduction check), by own sha256
    same = []
    for f in sorted((A4 := K.A4R).glob("phase*/**/*.csv")):
        rel = f.relative_to(A4)
        if rel.parts[0] == "phase1" and f.name.startswith(("sr_lr_summary_", "effects_long_")) and "site" not in f.name:
            o = PAPER / "phase1/runs" / f.name
        elif rel.parts[0] == "phase2" and "site" not in f.name:
            o = PAPER / "phase2/results" / f.name
        else:
            continue
        same.append((str(rel), o.is_file() and sha(f) == sha(o)))
    summary["recompute_files_identical_to_paper_run"] = f"{sum(s for _, s in same)} of {len(same)}"
    summary["inputs_identical"] = {k: sha(K.A4R / k) == sha(PAPER / k) for k in
                                   ["phase1/covariates.csv", "phase1/qc.csv", "phase1/features_published.csv", "phase1/features_qc.csv",
                                    "phase1/features_consistent_edges_qc.csv", "phase2/edges_uniform_v3.npz"]}
K.dump(summary, f"a4_summary_{TAG}.json")
print(summary)

# ---------------- comparison with A4's own tables (A4's run; A3's a4_tost_pp / a4_tost_ctrl for the streamline roots)
TDIR = {"MNI_A4": K.A4T, "PP": K.A3T / "a4_tost_pp", "CTRL": K.A3T / "a4_tost_ctrl"}.get(TAG)
if TDIR is not None:
    A = K.rcsv(TDIR / "a4_short_long.csv"); Asch = K.rcsv(TDIR / "a4_schemes.csv")
    A = pd.concat([A, Asch], ignore_index=True)
    A["scheme"] = A.scheme.fillna("")
    mine = R.copy(); mine["scheme"] = mine.scheme.fillna("") if "scheme" in mine else ""
    mine.loc[(mine.source == "Phase 2 draw") & mine.scheme.str.startswith("Quartiles"), "scheme"] = ""
    A.loc[A.scheme.str.startswith("Quartiles"), "scheme"] = ""
    m = mine.merge(A, on=["condition", "edges", "source", "contrast", "scheme"], suffixes=("", "_A4"), how="outer", indicator=True)
    cmp = dict(rows_matched=int((m._merge == "both").sum()), only_mine=int((m._merge == "left_only").sum()),
               only_A4=int((m._merge == "right_only").sum()))
    b = m[m._merge == "both"]
    for mine_c, a_c in [("estimate", "estimate_A4"), ("lo95", "lo95_from_draws"), ("hi95", "hi95_from_draws"), ("lo90", "lo90_A4"),
                        ("hi90", "hi90_A4"), ("bound", "bound_A4"), ("signed_lo90", "signed_lo90_A4"), ("signed_hi90", "signed_hi90_A4"),
                        ("signed_bound", "signed_bound_A4"), ("signed_estimate", "signed_estimate_A4")]:
        cmp[f"max_abs_diff_{mine_c}"] = float(np.nanmax(np.abs(b[mine_c].values - b[a_c].values)))
    cmp["tost_disagree"] = int((b.tost != b.tost_005).sum()); cmp["signed_tost_disagree"] = int((b.signed_tost != b.signed_tost_005).sum())
    cmp["canonical_flag_disagree"] = int((b.canonical != b.canonical_A4).sum())
    cmp["category_disagree"] = int((b.category != b.category95).sum())
    A3s = K.rcsv(TDIR / "a4_all_three.csv")
    ms = SETS.merge(A3s[A3s.canonical], on=["condition", "edges", "source"], how="outer", indicator=True)
    cmp["sets_matched"] = int((ms._merge == "both").sum()); cmp["sets_only_one_side"] = int((ms._merge != "both").sum())
    bb = ms[ms._merge == "both"]
    cmp["sets_all_three_disagree"] = int((bb.all_three != bb.all_three_tost_005).sum())
    cmp["sets_joint_bound_max_diff"] = float(np.abs(bb.joint_bound_x - bb.joint_bound_y).max())
    cmp["sets_signed_joint_bound_max_diff"] = float(np.abs(bb.signed_joint_bound_x - bb.signed_joint_bound_y).max())
    cmp["sets_largest_disagree"] = int((bb.largest != bb.contrast_with_largest_bound).sum())
    cmp["sets_signed_all_three_disagree"] = int((bb.signed_all_three != bb.signed_all_three_tost_005).sum())
    As = K.rcsv(TDIR / "a4_slopes.csv")
    msl = S.merge(As, on=["condition", "region", "measure", "contrast"], suffixes=("", "_A4"))
    cmp["slopes_matched"] = len(msl)
    for mine_c, a_c in [("I_delta_lo90", "I_delta_lo90_A4"), ("I_delta_hi90", "I_delta_hi90_A4"), ("I_delta_bound", "I_delta_bound_A4"),
                        ("I_lo90", "I_lo90_A4"), ("I_hi90", "I_hi90_A4"), ("I_bound", "I_bound_A4"), ("I_delta", "I_delta_estimate"),
                        ("I", "I_estimate"), ("I_delta_p", "I_delta_p_perm")]:
        cmp[f"slopes_max_abs_diff_{mine_c}"] = float(np.nanmax(np.abs(msl[mine_c].values - msl[a_c].values)))
    K.dump(cmp, f"a4_compare_with_tables_{TAG}.json")
    print(cmp)

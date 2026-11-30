"""Compare the independent A1 numbers (out/a1_*) with the original A1 results CSVs. Writes out/cmp_a1.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C
import numpy as np, pandas as pd

R = C.ORIG / "A1/results"; O = C.OUT
rows = []
EXACT = 1e-9


def add(section, quantity, orig, mine, kind="exact", tol=EXACT, extra=""):
    if C.REPLAY and kind in ("band", "sd"):          # same random stream: Monte Carlo checks become exact
        kind, tol = "rel", 1e-9
    try:
        o, m = float(orig), float(mine)
        diff = m - o
        if kind == "exact":
            ok = abs(diff) <= tol
        elif kind == "band":                     # tol = (lo, hi) band from my distribution
            ok = tol[0] <= o <= tol[1]
        elif kind == "sd":                       # tol = MC SD of one run's estimate; two independent runs
            ok = abs(diff) <= 3 * np.sqrt(2) * tol
        elif kind == "rel":
            ok = abs(diff) <= tol * max(1.0, abs(o))
        else:
            ok = abs(diff) <= tol
    except (TypeError, ValueError):
        o, m, diff = orig, mine, np.nan
        ok = str(orig) == str(mine)
    rows.append(dict(section=section, quantity=quantity, original=o, mine=m, diff=diff, check=kind,
                     tolerance=(f"[{tol[0]:.4f}, {tol[1]:.4f}]" if kind == "band" else f"{tol:.2g}" if isinstance(tol, float) else str(tol)),
                     agree=bool(ok), note=extra))


# ---------------- cores
oc = pd.read_csv(R / "A1_cores.csv").set_index("core"); mc = pd.read_csv(O / "a1_cores.csv").set_index("core")
for k in oc.index:
    for col in oc.columns:
        add("cores", f"{k}.{col}", oc.loc[k, col], mc.loc[k, col], tol=1e-6)
oe = pd.read_csv(R / "A1_core_edges.csv"); me = pd.read_csv(O / "a1_core_edges.csv")
D = C.load(); key = {(int(i) + 1, int(j) + 1): e for e, (i, j) in enumerate(zip(D["ei"], D["ej"]))}
oe["edge"] = [key[(int(i), int(j))] for i, j in zip(oe.i, oe.j)]
oe = oe.set_index("edge"); me = me.set_index("edge")
add("core edges", "edge list (union of the four cores)", len(oe), len(me), extra=f"same set: {set(oe.index) == set(me.index)}")
for k in ("EDR", "a_topN_weight", "b_fixedN_weight", "c_topN_residual"):
    same = (oe[f"in_core_{k}"].astype(bool) == me.reindex(oe.index)[f"in_core_{k}"].astype(bool)).all()
    add("core edges", f"in_core_{k} edge by edge", 0, 0 if same else 1)
    add("core edges", f"freq671_{k} max abs diff", 0, float(np.abs(oe[f"freq671_{k}"] - me.reindex(oe.index)[f"freq671_{k}"]).max()), tol=1e-9)

# ---------------- per participant
op = pd.read_csv(R / "A1_per_participant.csv").set_index("row_in_edges_npz"); mp = pd.read_csv(O / "a1_per_participant.csv").set_index("row")
add("per participant", "rows (primary sample) identical", 0, 0 if (op.index.sort_values() == mp.index.sort_values()).all() else 1)
mp = mp.reindex(op.index)
add("per participant", "group labels identical", 0, int((op.group != mp.group).sum()))
for col in op.columns:
    if col == "group":
        continue
    add("per participant", f"{col} max rel diff (589)", 0, float(np.max(np.abs(op[col] - mp[col]) / np.maximum(1, np.abs(op[col])))), tol=1e-9)

# ---------------- participant Jaccard
oj = pd.read_csv(R / "A1_participant_jaccard.csv"); mj = pd.read_csv(O / "a1_participant_jaccard.csv")
mj["group"] = mj["group"].replace({"all_671": "all 671", **{c: f"C2 {c}" for c in C.CNAMES}})
oj = oj.set_index(["comparator", "group"]); mj = mj.set_index(["comparator", "group"])
for ix in oj.index:
    for col in ("n", "median", "q1", "q3", "mean", "delta", "p", "q"):
        if pd.notna(oj.loc[ix, col]):
            add("participant Jaccard", f"{ix[0]} {ix[1]} {col}", oj.loc[ix, col], mj.loc[ix, col], tol=1e-9)

# ---------------- coverage C2 + bootstrap intervals
oc2 = pd.read_csv(R / "A1_coverage_c2.csv").set_index(["core", "level", "contrast"]); mc2 = pd.read_csv(O / "a1_coverage_c2.csv").set_index(["core", "level", "contrast"])
bt = np.load(O / "a1_boot.npz"); BK = {k: i for i, k in enumerate(bt["keys"])}; BOOT = bt["boot"]
reps = pd.read_csv(O / "a1_mc_reps.csv")
for ix in oc2.index:
    for col in ("n_first", "n_second", "mean_coverage_first", "mean_coverage_second", "delta", "p", "q"):
        add("coverage C2", f"{'/'.join(ix)} {col}", oc2.loc[ix, col], mc2.loc[ix, col], tol=1e-9)
    dist = BOOT[:, BK["|".join(ix)]]
    rr = reps[(reps.comparator == "delta:" + ix[0]) & (reps.level == ix[1]) & (reps.contrast == ix[2])]
    for col, pcen in (("boot_lo", 0.025), ("boot_hi", 0.975)):
        add("coverage C2 bootstrap", f"{'/'.join(ix)} {col}", oc2.loc[ix, col], mc2.loc[ix, col], kind="band", tol=C.mc_band(dist, pcen),
            extra=f"MC SD over {len(rr)} reps {rr[col].std():.4f}; z={(mc2.loc[ix, col] - oc2.loc[ix, col]) / (np.sqrt(2) * rr[col].std()):+.2f}")

# ---------------- delta difference (decision)
od = pd.read_csv(R / "A1_delta_difference.csv").set_index(["comparator", "level", "contrast"]); md = pd.read_csv(O / "a1_delta_difference.csv").set_index(["comparator", "level", "contrast"])
for ix in od.index:
    tag = f"{'/'.join(ix)} ({od.loc[ix, 'role']})"
    for col in ("delta_EDR", "delta_comparator", "diff"):
        add("delta difference", f"{tag} {col}", od.loc[ix, col], md.loc[ix, col], tol=1e-9)
    add("delta difference", f"{tag} boot_lo", od.loc[ix, "boot_lo"], md.loc[ix, "boot_lo"], kind="band", tol=(md.loc[ix, "band_lo_lo"], md.loc[ix, "band_lo_hi"]),
        extra=f"MC SD {md.loc[ix, 'lo_sd']:.4f}")
    add("delta difference", f"{tag} boot_hi", od.loc[ix, "boot_hi"], md.loc[ix, "boot_hi"], kind="band", tol=(md.loc[ix, "band_hi_lo"], md.loc[ix, "band_hi_hi"]),
        extra=f"MC SD {md.loc[ix, 'hi_sd']:.4f}")
    add("delta difference", f"{tag} share > 0", od.loc[ix, "boot_share_diff_gt0"], md.loc[ix, "share_gt0"], kind="sd",
        tol=float(np.sqrt(max(md.loc[ix, 'share_gt0'], 1e-3) * (1 - md.loc[ix, 'share_gt0']) / 2000)))
    o_read = "cannot be told apart" if "cannot" in od.loc[ix, "reading"] else ("strongest-edges core has the larger delta" if "comparator" in od.loc[ix, "reading"] else "EDR core has the larger delta")
    add("delta difference", f"{tag} reading", o_read, md.loc[ix, "reading"], kind="text",
        extra="" if C.REPLAY else f"share of {len(reps[reps.rep >= 0].rep.unique())} other-seed runs whose interval includes 0: {md.loc[ix, 'share_reading_cannot']:.2f}")

# ---------------- controls-only
oco = pd.read_csv(R / "A1_controls_only.csv"); mco = pd.read_csv(O / "a1_controls_only.csv")
sp = np.load(O / "a1_splits.npz"); SK = {k: i for i, k in enumerate(sp["keys"])}; SV = sp["vals"]
for _, o in oco.iterrows():
    if o.core.startswith("EDR minus "):
        comp = o.core.replace("EDR minus ", "")
        m = mco[(mco.core == comp) & (mco.level == o.level) & (mco.contrast == o.contrast)].iloc[0]
        dd = SV[:, SK[f"EDR|{o.level}|{o.contrast}|d"]] - SV[:, SK[f"{comp}|{o.level}|{o.contrast}|d"]]
        se_med = 1.2533 * dd.std() / np.sqrt(500)
        add("controls-only", f"Δδ EDR−{comp}/{o.level}/{o.contrast} median", o.delta_median, m.diff_median, kind="sd", tol=se_med)
        add("controls-only", f"Δδ EDR−{comp}/{o.level}/{o.contrast} 2.5%", o.delta_lo, m.diff_lo, kind="band", tol=C.mc_band(dd, 0.025))
        add("controls-only", f"Δδ EDR−{comp}/{o.level}/{o.contrast} 97.5%", o.delta_hi, m.diff_hi, kind="band", tol=C.mc_band(dd, 0.975))
        add("controls-only", f"Δδ EDR−{comp}/{o.level}/{o.contrast} share>0", o.share_diff_gt0, m.share_diff_gt0, kind="sd",
            tol=float(np.sqrt(max(m.share_diff_gt0, 2e-3) * (1 - min(m.share_diff_gt0, 0.998)) / 500)))
        continue
    m = mco[(mco.core == o.core) & (mco.level == o.level) & (mco.contrast == o.contrast)].iloc[0]
    d_ = SV[:, SK[f"{o.core}|{o.level}|{o.contrast}|d"]]; p_ = SV[:, SK[f"{o.core}|{o.level}|{o.contrast}|p"]]
    tag = f"{o.core}/{o.level}/{o.contrast}"
    add("controls-only", f"{tag} median δ", o.delta_median, m.delta_median, kind="sd", tol=1.2533 * d_.std() / np.sqrt(500))
    add("controls-only", f"{tag} δ 2.5%", o.delta_lo, m.delta_lo, kind="band", tol=C.mc_band(d_, 0.025))
    add("controls-only", f"{tag} δ 97.5%", o.delta_hi, m.delta_hi, kind="band", tol=C.mc_band(d_, 0.975))
    sh = m.share_p_below_05
    add("controls-only", f"{tag} share p<0.05", o.share_p_below_05, sh, kind="sd", tol=float(np.sqrt(max(sh, 2e-3) * (1 - min(sh, 0.998)) / 500)))
    add("controls-only", f"{tag} supported", str(bool(o.supported)), str(bool(m.supported)), kind="text")
    add("controls-only", f"{tag} core size median", o.core_size_median, m.core_size_median, kind="abs", tol=2.0)
    add("controls-only", f"{tag} Jaccard full-sample median", o.jaccard_with_full_sample_core_median, m.jac_full_median, kind="abs", tol=0.01)
    add("controls-only", f"{tag} Jaccard split EDR median", o.jaccard_with_EDR_split_core_median, m.jac_edr_median, kind="abs", tol=0.01)

# ---------------- within site
ow = pd.read_csv(R / "A1_within_site.csv").set_index(["quantity", "level", "contrast"]); mw = pd.read_csv(O / "a1_within_site.csv").set_index(["quantity", "level", "contrast"])
for ix in ow.index:
    for col in ("est", "lo", "hi", "p"):
        add("within site", f"{'/'.join(ix)} {col}", ow.loc[ix, col], mw.loc[ix, col], tol=1e-7)

df = pd.DataFrame(rows); df.to_csv(O / "cmp_a1.csv", index=False)
print(df.groupby(["section", "check"]).agree.agg(["sum", "count"]))
bad = df[~df.agree]
print(bad.to_string() if len(bad) else "no disagreements")

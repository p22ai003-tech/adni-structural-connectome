"""A4: TOST equivalence of the short - long difference and the equivalence bounds of the length slopes, from stored draws.

  a4_tost.py <run folder> <out folder> [--label NAME]
    <run folder>  holds phase1/ (sr_lr_summary_<C>.csv, here or in runs/; draws_<C>.npz) and phase2/results/
                  (cutoffs_ / interaction_uniform_v3_<P>.csv, draws_uniform_v3_<P>.npz), as written by the iteration-6 engine
                  copies with IIT6_DRAWS=1: A4's recomputation (<act10m_r2>/iteration6/A4/recompute_run, real labels, frozen
                  spec only) or an A3 root's labels-at-scan run (rehearsal roots: shuffled labels, for developing this code).
    <out folder>  new folder; tables a4_short_long.csv, a4_all_three.csv, a4_schemes.csv, a4_slopes.csv, a4_summary.json

Rows (SPEC_A4): all-edge rows C0 and C2 from Phase 2's draw (P0, P2 quartiles: Table 3 and the S29 rows printed from it), the
other all-edge rows C1, C3-C8 and every exception-edge row C0-C8 from Phase 1's draw (Supplementary Table S29); Phase 1's own
draws of C0 / C2 all edges are listed as secondary; P2site / C2site (site fixed effects) as the within-site extra column; the
other cut-off schemes of P2; slopes (rank-based I_delta, the primary slope test, and the mean-based I) of P2, P0 and P2site.
Nothing is printed beyond counts; the numbers are in the tables.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tost_lib as TL  # noqa: E402

CONTRASTS = ("CN-MCI", "CN-AD", "MCI-AD")
P1_CONDS = ["C0", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C2site"]
P2_CONDS = ["P0", "P2", "P2site"]
CANON_P2 = {"C0": "P0", "C2": "P2", "C2site": "P2site"}     # all-edge rows printed from Phase 2's draw
QUART = "Quartiles (published)"


def p1_file(run: Path, stem: str, c: str) -> Path | None:
    for d in (run / "phase1", run / "phase1/runs"):
        f = d / f"{stem}_{c}.csv"
        if f.is_file():
            return f
    return None


def short_long(run: Path):
    rows = []
    # Phase 1's draw: every condition, TR and EX
    for c in P1_CONDS:
        f = p1_file(run, "sr_lr_summary", c)
        dr = run / "phase1" / f"draws_{c}.npz"
        if f is None or not dr.is_file():
            continue
        S = pd.read_csv(f, float_precision="round_trip"); D = TL.load_draws(dr)
        for r in S.itertuples():
            k = f"{r.condition}|{r.kind}|{r.contrast}"
            base = TL.row(D[k + "|diff"], r.diff, r.ci_lo, r.ci_hi)
            sg = TL.row(D[k + "|signed"], float(D[k + "|signed_obs"][0]), np.nan, np.nan)
            canonical = not (r.kind == "TR" and c in CANON_P2)
            rows.append(dict(condition=c, condition_label=r.condition, edges="all" if r.kind == "TR" else "exception",
                             source="Phase 1 draw", canonical=canonical, contrast=r.contrast, n_first=r.n_first, n_second=r.n_second,
                             n_cells=r.n_cells, sr_mean=r.sr_mean, lr_mean=r.lr_mean, sr_gt_lr=r.sr_gt_lr, **base,
                             category95=TL.category(r.ci_lo, r.ci_hi),
                             **{f"signed_{kk}": v for kk, v in sg.items() if kk not in ("lo95", "hi95", "reproduced_95")}))
    # Phase 2's draw: the quartile rows of P0 / P2 / P2site (Table 3 and the S29 rows printed from it), and the other schemes
    schemes = []
    for c1, c2 in CANON_P2.items():
        f = run / "phase2/results" / f"cutoffs_uniform_v3_{c2}.csv"; dr = run / "phase2/results" / f"draws_uniform_v3_{c2}.npz"
        if not (f.is_file() and dr.is_file()):
            continue
        Q = pd.read_csv(f, float_precision="round_trip"); D = TL.load_draws(dr)
        notes = json.loads((run / "phase2/results" / f"notes_uniform_v3_{c2}.json").read_text())["n"]
        for r in Q.itertuples():
            k = f"C|{r.scheme}|{r.contrast}"
            base = TL.row(D[k + "|diff"], r.diff, r.lo, r.hi)
            sg = TL.row(D[k + "|signed"], float(D[k + "|signed_obs"][0]), np.nan, np.nan)
            a, b = r.contrast.split("-")
            rec = dict(condition=c1, condition_label=f"{c2} ({r.scheme})", edges="all", source="Phase 2 draw", canonical=True,
                       contrast=r.contrast, n_first=notes.get(a), n_second=notes.get(b), n_cells=r.n_cells, sr_mean=r.sr_mean,
                       lr_mean=r.lr_mean, sr_gt_lr=r.sr_gt_lr, short_max_mm=r.short_max_mm, long_min_mm=r.long_min_mm, **base,
                       category95=TL.category(r.lo, r.hi),
                       **{f"signed_{kk}": v for kk, v in sg.items() if kk not in ("lo95", "hi95", "reproduced_95")})
            (rows if r.scheme == QUART else schemes).append(rec | dict(scheme=r.scheme))
    return pd.DataFrame(rows), pd.DataFrame(schemes)


def all_three(df: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (c, e, s), g in df.groupby(["condition", "edges", "source"], sort=False):
        if set(g.contrast) != set(CONTRASTS):
            continue
        out.append(dict(condition=c, edges=e, source=s, canonical=bool(g.canonical.all()),
                        all_three_tost_005=bool(g.tost_005.all()), joint_bound=float(g.bound.max()),
                        contrast_with_largest_bound=g.loc[g.bound.idxmax(), "contrast"],
                        signed_all_three_tost_005=bool(g.signed_tost_005.all()), signed_joint_bound=float(g.signed_bound.max())))
    return pd.DataFrame(out)


def slopes(run: Path) -> pd.DataFrame:
    rows = []
    for c in P2_CONDS:
        f = run / "phase2/results" / f"interaction_uniform_v3_{c}.csv"; dr = run / "phase2/results" / f"draws_uniform_v3_{c}.npz"
        if not (f.is_file() and dr.is_file()):
            continue
        I = pd.read_csv(f, float_precision="round_trip"); D = TL.load_draws(dr)
        for r in I.itertuples():
            k = f"B|{r.region}|{r.measure}|{r.contrast}"
            d1 = TL.row(D[k + "|I_delta"], r.I_delta, r.I_delta_lo, r.I_delta_hi, nan_aware=True)
            d2 = TL.row(D[k + "|I"], r.I, r.lo, r.hi)
            rows.append(dict(condition=c, region=r.region, measure=r.measure, contrast=r.contrast, n_first=r.n_first, n_second=r.n_second,
                             I_delta_p_perm=r.I_delta_p, I_p_perm=r.p_perm, lmm_coef=r.lmm_coef, lmm_p=r.lmm_p,
                             **{f"I_delta_{k_}": v for k_, v in d1.items() if k_ != "tost_005"},
                             **{f"I_{k_}": v for k_, v in d2.items() if k_ != "tost_005"}))
    return pd.DataFrame(rows)


def main() -> int:
    args = sys.argv[1:]
    if len(args) < 2:
        raise SystemExit(__doc__)
    run, out = Path(args[0]), Path(args[1])
    label = args[args.index("--label") + 1] if "--label" in args else run.name
    if out.exists():
        raise SystemExit(f"{out} exists (new folders only)")
    out.mkdir(parents=True)
    sl, sch = short_long(run)
    a3 = all_three(sl)
    sp = slopes(run)
    sl.to_csv(out / "a4_short_long.csv", index=False); a3.to_csv(out / "a4_all_three.csv", index=False)
    sch.to_csv(out / "a4_schemes.csv", index=False); sp.to_csv(out / "a4_slopes.csv", index=False)
    rep = pd.concat([sl.reproduced_95, sch.reproduced_95 if len(sch) else pd.Series(dtype=bool),
                     sp.I_delta_reproduced_95 if len(sp) else pd.Series(dtype=bool), sp.I_reproduced_95 if len(sp) else pd.Series(dtype=bool)])
    summ = dict(label=label, run=str(run), rows_short_long=len(sl), rows_schemes=len(sch), rows_slopes=len(sp),
                intervals_95_reproduced_from_draws=f"{int(rep.sum())} of {len(rep)}",
                canonical_rows=int(sl.canonical.sum()), canonical_rows_passing_005=int(sl[sl.canonical].tost_005.sum()),
                sets_all_three_passing_005=f"{int(a3[a3.canonical].all_three_tost_005.sum())} of {int(a3.canonical.sum())} canonical sets")
    (out / "a4_summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps(dict(rows=len(sl), schemes=len(sch), slopes=len(sp), reproduced=summ["intervals_95_reproduced_from_draws"])))
    return 0 if bool(rep.all()) else 1


if __name__ == "__main__":
    sys.exit(main())

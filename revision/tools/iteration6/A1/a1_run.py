"""A1 - strongest-edges backbone comparator for the 193-edge EDR exception core (iteration 6; post hoc). Spec: SPEC_A1.md/.json.

Usage:
  python -I a1_run.py shuffled<seed>   development on shuffled labels (outputs CH/iteration6/A1/dev_shuffled<seed>/)
  python -I a1_run.py real             the one run on the real labels: refuses unless the freeze gate passes and no
                                       earlier real run exists (outputs CH/iteration6/A1/results/)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w1_common as C

MODE = sys.argv[1] if len(sys.argv) > 1 else ""
SPEC_MD, SPEC_JSON = HERE / "SPEC_A1.md", HERE / "SPEC_A1.json"
SPEC = json.loads(SPEC_JSON.read_text())
if MODE == "real":
    gate = C.check_gate("A1", SPEC_MD, SPEC_JSON)
    OUT = C.out_dir("A1", "real")
    if (OUT / "RUN_RECORD.json").exists():
        raise SystemExit(f"REFUSED: a real run already exists ({OUT / 'RUN_RECORD.json'}); the spec allows one run")
elif MODE.startswith("shuffled"):
    gate = None
    OUT = C.out_dir("A1", MODE)
else:
    raise SystemExit(__doc__)
S = SPEC["settings"]
B, R, WORKERS = S["bootstrap_B"], S["controls_only_splits"], S["workers"]
T0 = time.time()

# ------------------------------------------------------------------------------------------------ sets and cores
D = C.load()
g_all = C.groups(D, MODE)
d671 = np.flatnonzero(D.D671)
X = C.exceptions(D.L, D.W, S["k_sd"], S["min_bin_edges"], S["max_bins"])
N = X.sum(1)
N_FIXED = int(np.median(N[d671]))
resid = np.log(np.where(D.valid, D.W, np.nan)) - (D.edr_intercept[:, None] + D.edr_slope[:, None] * D.L)
SETS = {"EDR": X,
        "a_topN_weight": C.topn(np.where(D.valid, D.W, -np.inf), D.valid, N, d671),
        "b_fixedN_weight": C.topn(np.where(D.valid, D.W, -np.inf), D.valid, np.full(len(N), N_FIXED), d671),
        "c_topN_residual": C.topn(np.where(D.valid, resid, -np.inf), D.valid, N, d671)}
NAMES = list(SETS)
COMP = NAMES[1:]
CORES = {k: C.core_of(v, d671) for k, v in SETS.items()}
ref = pd.read_csv(C.INPUTS["core_reference"])
key = {(int(a), int(b)): e for e, (a, b) in enumerate(zip(D.i + 1, D.j + 1))}
refm = np.zeros(D.NE, bool); refm[[key[(int(a), int(b))] for a, b in zip(ref.i, ref.j)]] = True
if not np.array_equal(CORES["EDR"], refm):
    raise SystemExit("REFUSED: the EDR core is not the 193-edge reference core")


def jac(a, b):
    return (a & b).sum() / max((a | b).sum(), 1)


def dice(a, b):
    return 2 * (a & b).sum() / max(a.sum() + b.sum(), 1)


rows = []
net_same = D.within_network
for k in NAMES:
    c = CORES[k]
    r = dict(core=k, size=int(c.sum()), jaccard_with_EDR=jac(c, CORES["EDR"]), dice_with_EDR=dice(c, CORES["EDR"]),
             shared_with_EDR=int((c & CORES["EDR"]).sum()), within_network=int((c & net_same).sum()),
             median_length_mm=float(np.median(D.edge_len[c])))
    for cl in ("short", "mid", "long"):
        r[f"n_{cl}"] = int((D.edge_class[c] == cl).sum()); r[f"share_{cl}"] = r[f"n_{cl}"] / max(r["size"], 1)
    for k2 in COMP:
        r[f"jaccard_with_{k2}"] = jac(c, CORES[k2])
    rows.append(r)
T_CORES = pd.DataFrame(rows)
freq = {k: SETS[k][d671].mean(0) for k in NAMES}
anyc = np.zeros(D.NE, bool)
for c in CORES.values():
    anyc |= c
C.write_csv(pd.DataFrame({"i": D.i[anyc] + 1, "j": D.j[anyc] + 1, "mni_distance_mm": D.edge_len[anyc], "length_class": D.edge_class[anyc],
                          **{f"in_core_{k}": CORES[k][anyc] for k in NAMES}, **{f"freq671_{k}": freq[k][anyc] for k in NAMES}}),
            OUT / "A1_core_edges.csv")
C.write_csv(T_CORES, OUT / "A1_cores.csv")

# ------------------------------------------------------------------------------------------------ primary sample
p2 = C.primary(D, g_all)
ix = np.flatnonzero(p2); g = g_all[ix]
Z = np.column_stack([D.age, D.female, D.education])[ix]
CONN = np.column_stack([D.density, D.log_total])[ix]
ZL = {"cov": Z, "cov_conn": np.column_stack([Z, CONN])}
COV = {k: C.coverage(SETS[k], CORES[k])[ix] for k in NAMES}
JAC = {k: ((X & SETS[k]).sum(1) / np.maximum((X | SETS[k]).sum(1), 1))[ix] for k in COMP}

# per-participant agreement of the exception set with each backbone set, by group (descriptive)
rows = []
for k in COMP:
    dJ, pJ, qJ = C.c2(JAC[k], g, Z)
    for grp in C.GROUPS:
        v = JAC[k][g == grp]
        rows.append(dict(comparator=k, group=grp, n=len(v), median=np.median(v), q1=np.percentile(v, 25), q3=np.percentile(v, 75), mean=v.mean()))
    allJ = ((X & SETS[k]).sum(1) / np.maximum((X | SETS[k]).sum(1), 1))[d671]
    rows.append(dict(comparator=k, group="all 671", n=len(allJ), median=np.median(allJ), q1=np.percentile(allJ, 25), q3=np.percentile(allJ, 75), mean=allJ.mean()))
    for c_, ct in enumerate(C.CTN):
        rows.append(dict(comparator=k, group=f"C2 {ct}", n=np.nan, delta=dJ[c_], p=pJ[c_], q=qJ[c_]))
C.write_csv(pd.DataFrame(rows), OUT / "A1_participant_jaccard.csv")


# ------------------------------------------------------------------------------------------------ point estimates
def deltas(idx):
    """C2 delta of every core's coverage, both adjustment levels, for a row selection of the primary sample."""
    out = np.empty((len(NAMES), 2, 3))
    for a, k in enumerate(NAMES):
        for b, lv in enumerate(("cov", "cov_conn")):
            out[a, b] = C.c2(COV[k][idx], g[idx], ZL[lv][idx], with_p=False)
    return out


rows = []
point = {}
for k in NAMES:
    for lv in ("cov", "cov_conn"):
        d_, p_, q_ = C.c2(COV[k], g, ZL[lv])
        point[(k, lv)] = d_
        for c_, (a, b) in enumerate(C.CT):
            rows.append(dict(core=k, core_size=int(CORES[k].sum()), level=lv, contrast=f"{a}-{b}", n_first=int((g == a).sum()),
                             n_second=int((g == b).sum()), mean_coverage_first=COV[k][g == a].mean(), mean_coverage_second=COV[k][g == b].mean(),
                             delta=d_[c_], p=p_[c_], q=q_[c_]))
T_COV = pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ paired bootstrap
def boot_chunk(args):
    seed, nrep = args
    rng = np.random.default_rng(seed)
    return np.stack([deltas(C.boot_index(g, rng)) for _ in range(nrep)])


seeds = np.random.SeedSequence(S["seed_bootstrap"]).spawn(WORKERS)
per = [B // WORKERS + (1 if w < B % WORKERS else 0) for w in range(WORKERS)]
with ProcessPoolExecutor(WORKERS) as ex:
    BT = np.concatenate(list(ex.map(boot_chunk, [(int(s.generate_state(1)[0]), n) for s, n in zip(seeds, per)])))
assert BT.shape[0] == B
lo, hi = np.percentile(BT, 2.5, 0), np.percentile(BT, 97.5, 0)
T_COV["boot_lo"] = [lo[NAMES.index(r.core), ("cov", "cov_conn").index(r.level), C.CTN.index(r.contrast)] for r in T_COV.itertuples()]
T_COV["boot_hi"] = [hi[NAMES.index(r.core), ("cov", "cov_conn").index(r.level), C.CTN.index(r.contrast)] for r in T_COV.itertuples()]
C.write_csv(T_COV, OUT / "A1_coverage_c2.csv")


def reading(lo_, hi_):
    if lo_ > 0:
        return "EDR core has the larger delta: its coverage is lower in the later group by more than the comparator core's"
    if hi_ < 0:
        return "comparator core has the larger delta: its coverage is lower in the later group by more than the EDR core's"
    return "the two cores' coverage differences cannot be told apart: the interval includes 0"


rows = []
for k in COMP:
    for b_, lv in enumerate(("cov", "cov_conn")):
        for c_, ct in enumerate(C.CTN):
            dd = BT[:, 0, b_, c_] - BT[:, NAMES.index(k), b_, c_]
            est = point[("EDR", lv)][c_] - point[(k, lv)][c_]
            l_, h_ = np.percentile(dd, [2.5, 97.5])
            decision = (k == SPEC["decision"]["comparator"] and lv == SPEC["decision"]["level"])
            rows.append(dict(comparator=k, level=lv, contrast=ct, delta_EDR=point[("EDR", lv)][c_], delta_comparator=point[(k, lv)][c_],
                             diff=est, boot_lo=l_, boot_hi=h_, boot_share_diff_gt0=float((dd > 0).mean()), B=B,
                             role="decision" if decision else "secondary", reading=reading(l_, h_)))
T_DIFF = pd.DataFrame(rows)
C.write_csv(T_DIFF, OUT / "A1_delta_difference.csv")


# ------------------------------------------------------------------------------------------------ controls-only cores
def split_chunk(args):
    seed, nrep = args
    rng = np.random.default_rng(seed)
    res = []
    for _ in range(nrep):
        disc, test = C.split_cn(g, rng)
        rec, cores = {}, {}
        for k in NAMES:
            cc = C.core_of(SETS[k][ix], disc)
            cores[k] = cc
            cv = C.coverage(SETS[k][ix], cc)[test]
            for lv in ("cov", "cov_conn"):
                rec[(k, lv)] = C.c2(cv, g[test], ZL[lv][test])
            rec[(k, "size")] = int(cc.sum()); rec[(k, "jac_full")] = jac(cc, CORES[k])
        for k in NAMES:
            rec[(k, "jac_EDR_same_split")] = jac(cores[k], cores["EDR"])
        res.append(rec)
    return res


seeds = np.random.SeedSequence(S["seed_controls_only"]).spawn(WORKERS)
per = [R // WORKERS + (1 if w < R % WORKERS else 0) for w in range(WORKERS)]
with ProcessPoolExecutor(WORKERS) as ex:
    SP = [r for chunk in ex.map(split_chunk, [(int(s.generate_state(1)[0]), n) for s, n in zip(seeds, per)]) for r in chunk]
assert len(SP) == R
rows = []
for k in NAMES:
    for lv in ("cov", "cov_conn"):
        dd = np.array([r[(k, lv)][0] for r in SP]); pp = np.array([r[(k, lv)][1] for r in SP])
        for c_, ct in enumerate(C.CTN):
            rows.append(dict(core=k, level=lv, contrast=ct, delta_median=np.median(dd[:, c_]), delta_lo=np.percentile(dd[:, c_], 2.5),
                             delta_hi=np.percentile(dd[:, c_], 97.5), p_median=np.median(pp[:, c_]), share_p_below_05=float((pp[:, c_] < 0.05).mean()),
                             supported=bool((pp[:, c_] < 0.05).mean() > 0.5),
                             core_size_median=float(np.median([r[(k, "size")] for r in SP])),
                             jaccard_with_full_sample_core_median=float(np.median([r[(k, "jac_full")] for r in SP])),
                             jaccard_with_EDR_split_core_median=float(np.median([r[(k, "jac_EDR_same_split")] for r in SP])), splits=R))
        if k != "EDR":
            de = np.array([r[("EDR", lv)][0] for r in SP])
            for c_, ct in enumerate(C.CTN):
                x = de[:, c_] - dd[:, c_]
                rows.append(dict(core=f"EDR minus {k}", level=lv, contrast=ct, delta_median=np.median(x), delta_lo=np.percentile(x, 2.5),
                                 delta_hi=np.percentile(x, 97.5), share_diff_gt0=float((x > 0).mean()), splits=R))
C.write_csv(pd.DataFrame(rows), OUT / "A1_controls_only.csv")

# ------------------------------------------------------------------------------------------------ within site (extra column)
rows = []
site = D.site[ix]
for k in NAMES:
    for lv, extra in (("cov", None), ("cov_conn", CONN)):
        r = C.within_site(COV[k], g, Z, site, extra)
        for ct in C.CTN:
            rows.append(dict(quantity=f"coverage {k}", level=lv, contrast=ct, unit="percentage points (later - earlier)",
                             est=100 * r[ct]["est"], lo=100 * r[ct]["lo"], hi=100 * r[ct]["hi"], p=r[ct]["p"]))
zE = C.zscore_cn(COV["EDR"], g)
for k in COMP:
    for lv, extra in (("cov", None), ("cov_conn", CONN)):
        r = C.within_site(zE - C.zscore_cn(COV[k], g), g, Z, site, extra)
        for ct in C.CTN:
            rows.append(dict(quantity=f"SMD EDR minus SMD {k}", level=lv, contrast=ct, unit="SD of CN (later - earlier)",
                             est=r[ct]["est"], lo=r[ct]["lo"], hi=r[ct]["hi"], p=r[ct]["p"]))
C.write_csv(pd.DataFrame(rows), OUT / "A1_within_site.csv")

# ------------------------------------------------------------------------------------------------ per participant (no IDs)
pp_rows = pd.DataFrame({"row_in_edges_npz": ix, "group": g, "n_exceptions": N[ix], "density": D.density[ix], "log_total_sift2": D.log_total[ix],
                        **{f"coverage_{k}": COV[k] for k in NAMES}, **{f"jaccard_EDR_vs_{k}": JAC[k] for k in COMP}})
C.write_csv(pp_rows, OUT / "A1_per_participant.csv")

# ------------------------------------------------------------------------------------------------ record
dec = T_DIFF[T_DIFF.role == "decision"]
record = dict(analysis="A1", mode=MODE, utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), seconds=round(time.time() - T0),
              gate=gate["freeze_line"] if gate else "not checked (development on shuffled labels)",
              code_sha256=C.code_hashes(SPEC["code_files"]), input_sha256=C.input_hashes() if MODE == "real" else "not computed",
              n_primary={k: int((g == k).sum()) for k in C.GROUPS}, n_core_definition=int(len(d671)), N_fixed=N_FIXED,
              exceptions_671=dict(median=float(np.median(N[d671])), min=int(N[d671].min()), max=int(N[d671].max())),
              core_sizes={k: int(v.sum()) for k, v in CORES.items()}, B=B, R=R,
              decision={r.contrast: dict(diff=r.diff, lo=r.boot_lo, hi=r.boot_hi, reading=r.reading) for r in dec.itertuples()})
C.save_json(record, OUT / "RUN_RECORD.json")
print(json.dumps(record, indent=1, default=float))

"""Diagnosis of the one disagreement (network keep share): recompute it from the per-streamline arrays under the run's rule
(every assigned edge counts in the node means, an edge mean of exactly 0 included) and compare with the run's network
values and C2 effects; this check's main numbers keep the literal 'same recipe' (edge means > 0 only).
-> out/b2c_keep_rule.json"""
import json
import b2c_env as E, b2c_sessions as S
import numpy as np, pandas as pd
from joblib import Parallel, delayed


def one(u):
    W = E.WORK / u
    ass = np.load(W / "assignments_u8.npy").astype(np.int64); i, j = ass[:, 0], ass[:, 1]; ok = (i > 0) & (j > 0) & (i != j)
    Mz, C = S.edge_means(i[ok] - 1, j[ok] - 1, np.load(W / "keep_share_f32.npy")[ok], positive=False)
    A = np.where(C > 0, Mz + 1e-12, 0.0)                       # zero means pass the > 0 test
    return S.network_values(A) - 1e-12


if __name__ == "__main__":
    units, cv = E.sessions()
    K = np.stack(Parallel(n_jobs=E.WORKERS)(delayed(one)(u) for u in units))
    W = pd.read_csv("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2/network_values_wide.csv", header=[0, 1], index_col=0)
    run = W.reindex([u.rsplit("_I", 1)[0] for u in units])[[("keep", f"WB|{n}|keep") for n in E.NETS]].values.astype(float)
    import b2c_effects as F
    Dm = np.load(E.OUT / "b2c_sessions.npz", allow_pickle=True)
    g = Dm["group"]; Xa = F.adjust(K); rows = []
    for c, net in enumerate(E.NETS):
        for a, b in E.CONTRASTS:
            rows.append(dict(network=net, contrast=f"{a}-{b}", delta=F.cliff(Xa[g == a, c], Xa[g == b, c]), p=F.bmp(Xa[g == a, c], Xa[g == b, c])))
    R = pd.DataFrame(rows); R["q"] = np.nan
    for _, idx in R.groupby("network").groups.items(): R.loc[idx, "q"] = F.bh(R.loc[idx, "p"].values)
    ef = pd.read_csv("/data/derivatives/recipe_v4/chains/act10m_r2/iteration6/B2/effects_b2.csv"); ef = ef[ef.variant == "keep"]
    x = R.merge(ef[["network", "contrast", "delta", "q"]], on=["network", "contrast"], suffixes=("", "_run"))
    mine = Dm["keep"]
    out = dict(values_run_rule_vs_run_max_abs=float(np.nanmax(np.abs(K - run))),
               values_literal_vs_run_max_abs=float(np.nanmax(np.abs(mine - run))),
               values_literal_minus_run_rule_median=float(np.nanmedian(mine - K)),
               effects_run_rule_vs_run=dict(delta=float(np.abs(x.delta - x.delta_run).max()), q=float(np.abs(x.q - x.q_run).max())),
               q05_counts_run_rule={ct: int((d.q < .05).sum()) for ct, d in R.groupby("contrast")},
               q05_counts_literal={ct: int((d.q < .05).sum()) for ct, d in pd.read_csv(E.OUT / "b2c_effects.csv").query("variant == 'keep'").groupby("contrast")},
               group_mean_run_rule={k: round(float(np.nanmean(K[g == k])), 4) for k in ("CN", "MCI", "AD")},
               group_mean_literal={k: round(float(np.nanmean(mine[g == k])), 4) for k in ("CN", "MCI", "AD")})
    json.dump(out, open(E.OUT / "b2c_keep_rule.json", "w"), indent=1)
    print(json.dumps(out, indent=1))

"""Side claims in RESULTS_A1: S32 core recomputed in the primary sample; Phase 3 B controls-only medians (file values)."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
import chk_common as C, numpy as np, pandas as pd
D = C.load(); X, _, _ = C.exception_rule(D["L"], D["W"], D["present"])
core = X[D["core_def"]].mean(0) > 0.5; ip = np.flatnonzero(D["primary"]); g = D["cov"]["group"].values[ip]
pc = X[ip].mean(0) > 0.5
print("primary-sample core size", pc.sum(), "shared with 193:", (pc & core).sum())
Z = np.column_stack([D["cov"].iloc[ip][["age", "female", "education"]].values.astype(float), D["density"][ip], D["log_total"][ip]])
print("S32-style (primary core, cov+conn):", {k: round(v[0], 3) for k, v in C.c2_table(X[ip][:, pc].mean(1), g, Z).items()})
f = pd.read_csv(C.SCAN / "phase3/results/F_connectivity_adjusted_uniform_v3.csv"); print(f[f.condition == "P2"].round(3).to_string())
b = pd.read_csv(C.SCAN / "phase3/results/B_controls_only_split_uniform_v3.csv"); print(b[b.condition == "P2"][["contrast", "delta_median", "share_p_below_05"]].round(3).to_string())

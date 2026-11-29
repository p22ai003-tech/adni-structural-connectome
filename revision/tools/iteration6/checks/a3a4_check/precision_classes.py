"""Edges whose short/mid/long class differs between the float64 lengths the analysis tree reads (stage 17, Phase 1's TR / EX
features) and the float32 edge cache that Phase 2's cut-offs read, per ruler (an engine property, the same in the paper's run)."""
import chk_common as K
import numpy as np
from rulers_check import view_lengths
TH = K.json.load(open(K.OUT / "rulers_check.json"))
rep = {}
for r in ("MNI", "PP", "CTRL"):
    LV = view_lengths(r)
    L32 = np.load(K.RUN[r] / "phase2/edges_uniform_v3.npz", allow_pickle=True)["len"].astype(float)
    q1, q3 = TH[r]["q1"], TH[r]["q3"]
    def c(L):
        return np.where(~np.isfinite(L), 0, np.where(L <= q1, 1, np.where(L > q3, 3, 2)))
    d = c(LV) != c(L32)
    rep[r] = dict(participant_edges_differing=int(d.sum()), distinct_edges=int(d.any(0).sum()), participants=int(d.any(1).sum()),
                  share_of_present=float(d.sum() / np.isfinite(L32).sum()))
K.dump(rep, "precision_classes.json"); print(rep)

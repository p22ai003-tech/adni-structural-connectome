"""A4 helpers: percentile intervals from stored bootstrap draws, TOST at a margin, the equivalence bound.

Conventions (SPEC_A4.md):
  * percentile intervals with numpy's default (linear) method, as the engines compute their 95% intervals: np.percentile for
    the short - long statistic and the mean-based slope I, np.nanpercentile for the rank-based slope I_delta (its draws can be
    NaN when fewer than five bins are estimable, and the engine skips them);
  * TOST at margin m passes when the 90% interval lies strictly inside (-m, +m) (two one-sided tests at alpha = 0.05);
  * equivalence bound = max(|lo90|, |hi90|): the smallest symmetric margin the 90% interval fits inside (TOST passes for
    every margin above it);
  * draws files: npz with 'index' (keys) and arrays k0, k1, ... (index[n] -> k<n>), written by the iteration-6 engine copies.
"""
from __future__ import annotations

import numpy as np

MARGIN = 0.05


def load_draws(path) -> dict[str, np.ndarray]:
    z = np.load(path, allow_pickle=False)
    return {str(k): z[f"k{n}"] for n, k in enumerate(z["index"])}


def interval(draws, level: float, nan_aware: bool = False) -> tuple[float, float]:
    a = (100 - level) / 2
    f = np.nanpercentile if nan_aware else np.percentile
    lo, hi = f(np.asarray(draws, float), [a, 100 - a])
    return float(lo), float(hi)


def bound(lo90: float, hi90: float) -> float:
    return float(max(abs(lo90), abs(hi90)))


def tost(lo90: float, hi90: float, margin: float = MARGIN) -> bool:
    return bool(-margin < lo90 and hi90 < margin)


def category(lo95: float, hi95: float) -> str:
    """The 95% interval's verdict for a short - long difference: positive = short-range effects larger."""
    if lo95 > 0:
        return "short larger"
    if hi95 < 0:
        return "long larger"
    return "neither"


def row(draws, est: float, lo95_file: float, hi95_file: float, nan_aware: bool = False) -> dict:
    lo95, hi95 = interval(draws, 95, nan_aware)
    lo90, hi90 = interval(draws, 90, nan_aware)
    return dict(estimate=est, lo95=lo95_file, hi95=hi95_file, lo95_from_draws=lo95, hi95_from_draws=hi95,
                reproduced_95=bool(lo95 == lo95_file and hi95 == hi95_file), lo90=lo90, hi90=hi90,
                bound=bound(lo90, hi90), tost_005=tost(lo90, hi90), n_draws=int(np.isfinite(np.asarray(draws, float)).sum()))

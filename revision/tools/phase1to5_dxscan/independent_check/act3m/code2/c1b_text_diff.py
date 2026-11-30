"""Item 1: text-level cell diff of two CSVs that differ in bytes but parse equal (counts per column, max numeric |diff| with
round-trip float parsing). No identifiers printed.   c1b_text_diff.py <frozen.csv> <rebuilt.csv>"""
import sys
import numpy as np, pandas as pd

A = pd.read_csv(sys.argv[1], dtype=str, keep_default_na=False)
B = pd.read_csv(sys.argv[2], dtype=str, keep_default_na=False)
print("shape", A.shape, B.shape, "same columns", list(A.columns) == list(B.columns))
for c in A.columns:
    m = A[c].values != B[c].values
    if m.any():
        a, b = A[c].values[m], B[c].values[m]
        try:
            fa = np.array([float(x) if x != "" else np.nan for x in a]); fb = np.array([float(x) if x != "" else np.nan for x in b])
            num = f"max |diff| {np.nanmax(np.abs(fa - fb)):.3g}; equal as float64 {int(np.sum(fa == fb))}"
        except ValueError:
            num = "non-numeric"
        ex = [(len(x), len(y)) for x, y in zip(a[:3], b[:3])]
        print(f"column {c!r}: {int(m.sum())} cells differ as text; {num}; text lengths frozen/rebuilt (first 3) {ex}")

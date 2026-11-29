"""Spot-check of the FAST -> DWI step and of the white-matter > 0.90 restriction on a few sessions, from the saved FAST
partial-volume maps (work/<session>/fast/t1_pve_*.nii.gz), the kept T1 and T1-to-b0 transform, with this check's own grid and
block averaging (antsApplyTransforms -n Linear onto a grid that tiles each DWI voxel k x k x k, then the k^3 block mean).
Compared with the run's wmfrac / gmfrac / csffrac / wm09 and the QC values. Runs with a Python that has nibabel.
Usage: python b2c_tissue.py pos [pos ...]   (positions in the sorted session list) -> out/b2c_tissue.csv"""
import sys, json, math, subprocess, os
import numpy as np, pandas as pd, nibabel as nib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import b2c_env as E

TMP = E.OUT / "tmp_tissue"; TMP.mkdir(exist_ok=True)
env = dict(os.environ, ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="1", MRTRIX_NTHREADS="1")
units, cv = E.sessions(); rows = []
for pos in map(int, sys.argv[1:]):
    u = units[pos]; W = E.WORK / u; K = E.KEPT / "C" / u; SH = E.KEPT / "_shared" / u
    xfm = json.load(open(K / "align.json"))["xfm"]
    ref = nib.load(W / "wmfrac.nii.gz"); A = ref.affine; sh = np.array(ref.shape[:3]); zooms = ref.header.get_zooms()[:3]
    k = math.ceil(max(zooms) / 0.7 - 1e-9)
    o = -0.5 + 0.5 / k
    Ssub = np.array([[1 / k, 0, 0, o], [0, 1 / k, 0, o], [0, 0, 1 / k, o], [0, 0, 0, 1]])
    sup = nib.Nifti1Image(np.zeros(tuple(sh * k), np.float32), A @ Ssub); sup.set_qform(A @ Ssub, 1); sup.set_sform(A @ Ssub, 1)
    nib.save(sup, TMP / f"grid_{pos}.nii.gz")
    t1 = nib.load(SH / "t1brain.nii.gz").get_fdata()
    frac, meanT1 = {}, {}
    for c in range(3):
        pv = W / "fast" / f"t1_pve_{c}.nii.gz"; P = nib.load(pv).get_fdata()
        meanT1[c] = float((t1 * P).sum() / P.sum())
        outp = TMP / f"pve{c}_{pos}.nii.gz"
        subprocess.run([f"{E.ANTS}/antsApplyTransforms", "-d", "3", "-i", str(pv), "-r", str(TMP / f"grid_{pos}.nii.gz"), "-o", str(outp),
                        "-n", "Linear", "-t", xfm], check=True, env=env, capture_output=True)
        X = nib.load(outp).get_fdata()
        frac[c] = X.reshape(sh[0], k, sh[1], k, sh[2], k).mean(axis=(1, 3, 5))
    order = sorted(range(3), key=lambda c: meanT1[c])            # CSF < GM < WM by mean T1
    mine = {"csf": frac[order[0]], "gm": frac[order[1]], "wm": frac[order[2]]}
    run = {t: nib.load(W / f"{t}frac.nii.gz").get_fdata() for t in ("csf", "gm", "wm")}
    wm09 = nib.load(W / "wm09.nii.gz").get_fdata() > 0
    subprocess.run([f"{E.MR}/mrconvert", "-quiet", "-force", str(W / "fa.mif"), str(TMP / f"fa_{pos}.nii")], check=True, env=env)
    subprocess.run([f"{E.MR}/mrconvert", "-quiet", "-force", str(W / "mask.mif"), str(TMP / f"mask_{pos}.nii")], check=True, env=env)
    fa = nib.load(TMP / f"fa_{pos}.nii").get_fdata(); mk = nib.load(TMP / f"mask_{pos}.nii").get_fdata() > 0
    dice = lambda x, y: 2 * (x & y).sum() / (x.sum() + y.sum())
    q = json.load(open(E.B2 / "qc" / f"{u}.json"))["stages"]["s4f_tissue"]
    rec = dict(pos=pos, vendor=cv.vendor[pos], dwi_vox=float(max(zooms)), k=k, k_run=q["supersample"], class_order_ok=order == [0, 1, 2],
               meanT1=[round(meanT1[c], 2) for c in range(3)], meanT1_run=[round(x, 2) for x in q["class_mean_t1"]])
    for t in ("csf", "gm", "wm"):
        rec[f"{t}_max_abs_diff"] = float(np.abs(mine[t] - run[t]).max()); rec[f"{t}_r"] = float(np.corrcoef(mine[t].ravel(), run[t].ravel())[0, 1])
    rec.update(wm09_equals_run_wmfrac_gt_09=bool(np.array_equal(wm09, run["wm"] > 0.9)), wm09_dice_own=float(dice(wm09, mine["wm"] > 0.9)),
               wm09_voxels=int(wm09.sum()), wm09_voxels_run=q["wm09_voxels"],
               dice_wm05_fa025_own=float(dice(mine["wm"] > 0.5, fa > 0.25)), dice_wm05_fa025_own_in_mask=float(dice((mine["wm"] > 0.5) & mk, (fa > 0.25) & mk)),
               dice_run=q["dice_wm05_vs_fa025"], fraction_sum_median_in_mask=float(np.median((mine["wm"] + mine["gm"] + mine["csf"])[mk])),
               csf_mean_in_mask_own=float(mine["csf"][mk].mean()), csf_mean_in_mask_run=q["csf_mean_in_dwi_brain"])
    rows.append(rec); print(rec, flush=True)
    for f in TMP.glob(f"*_{pos}.nii*"): f.unlink()
R = pd.DataFrame(rows); f = E.OUT / "b2c_tissue.csv"
R.to_csv(f, mode="a", header=not f.exists(), index=False)

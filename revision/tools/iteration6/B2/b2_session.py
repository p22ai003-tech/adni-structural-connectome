"""Iteration 6, B2 (tract-segment CSF / partial-volume control): one session, recipe v4 re-tracked at 1M streamlines.

Reads the recipe-v4 cohort run's kept files (read only: cohort/work/C/<unit>, cohort/work/_shared/<unit>) and the raw DICOM; writes only under
<root>/work/<unit>, <root>/qc/<unit>.json and <root>/scratch/<unit>. No diagnosis or group is read anywhere.

  s1_inputs    raw DWI from DICOM (dcm2niix), sidecar, gradients: as rv4_subject.s1_inputs
  s2a_denoise  zero-filled scans back on their acquired lines (as rv4_subject.crop_to_acquired), dwidenoise, mrdegibbs;
               check: the noise map and acq.json equal the recipe run's kept ones (same eddy input)
  s2_eddyin    FSL-layout image, gradients, acqp, index (as rv4_subject.eddy_inputs); check: equal to the kept ones
  s2d_mask     the recipe run's kept topup outputs (topup_fieldcoef, topup_movpar) applied, eddy mask (as rv4_subject.s2d_mask)
  s2e_eddy     eddy_cpu --repol --slm=linear --data_is_shelled --topup (as rv4_subject.s2e_eddy)
  s3_model     b=1000 shell, N4, mask, dhollander, CSD lmax 8, tensor maps (as rv4_subject.s3_model);
               check: agreement of FA/MD/RD/AD with the kept maps (reported; eddy has no fixed seed in the recipe)
  s4c_5tt      5ttgen freesurfer -sgm_amyg_hipp on the kept aparc_dwi1mm.nii.gz (as rv4_subject.s4c_5tt)
  s4f_tissue   FSL FAST (T1, 3 classes) on the kept t1brain.nii.gz (the T1 behind the 5TT), PV maps to diffusion space with the kept T1-to-b0
               transform (linear) on a grid that tiles each DWI voxel k x k x k, averaged onto the DWI grid; WM mask = WM fraction > 0.90
  s6a_tckgen   iFOD2 -act -backtrack -crop_at_gmwmi, dynamic seeding, cutoff 0.06, angle 45, 10-250 mm, step 1 mm, --select streamlines,
               MRTRIX_RNG_SEED = the recipe's per-session seed
  s6b_sift2    tcksift2 -act, mu saved
  s6c_sample   per streamline (tcksample -stat_tck mean, length-weighted as in the recipe):
                 a     FA/MD/RD/AD, trilinear (the recipe's values)
                 a_nn  the same without interpolation
                 m     WM mask (WM fraction > 0.90), without interpolation = share of the streamline (points, length-weighted) kept
                 p     value x mask, without interpolation;  b = p / m = mean over the kept points (NaN when m = 0)
                 csf, wmf  CSF and WM fraction, trilinear (descriptive)
  s6d_assign   tck2connectome on the kept nodes166.nii.gz, radial search 2 mm, -symmetric -zero_diagonal; tractogram deleted afterwards
  s7_out       edge matrices as the recipe (rv4_subject.s7_qc / rv4_derive.matrices) for a, a_nn and b; QC json; temporaries deleted

Usage: b2_session.py <unit> [--threads 4] [--select 1000000] [--root /data/derivatives/recipe_v4/iteration6_csf]
"""
import argparse, glob, hashlib, json, math, os, re, resource, shutil, subprocess, sys, threading, time, traceback
from pathlib import Path
os.environ["OPENBLAS_NUM_THREADS"] = "1"; os.environ["OMP_NUM_THREADS"] = "1"   # numpy in this process only; children get --threads
import numpy as np, pandas as pd, nibabel as nib

ap = argparse.ArgumentParser(); ap.add_argument("unit"); ap.add_argument("--threads", type=int, default=4); ap.add_argument("--select", type=int, default=1_000_000)
ap.add_argument("--root", default="/data/derivatives/recipe_v4/iteration6_csf"); ap.add_argument("--keep", action="store_true")   # --keep: leave temporaries (debug only)
ap.add_argument("--dev-no-eddy", action="store_true")   # code development only: eddy replaced by a plain copy; refused outside a root named .../dev
a = ap.parse_args()
try: open("/proc/self/oom_score_adj", "w").write("900")       # children inherit: under memory pressure these die before the web services
except OSError: pass
MR = "/home/ec2-user/mrtrix3/bin"; ANTS = "/home/ec2-user/exp/.envs/ants-2.6.5/bin"; FSLDIR = "/home/ec2-user/fsl"; FB = f"{FSLDIR}/share/fsl/bin"
DCM = "/home/ec2-user/exp/.envs/dcm2niix-20260724/bin/dcm2niix"; FS_LUT = "/home/ec2-user/FastSurfer/FastSurferCNN/config/FreeSurferColorLUT.txt"
R4 = Path("/data/derivatives/recipe_v4"); LISTS = R4 / "lists"; UNIT = a.unit
REC = R4 / "cohort/work/C" / UNIT; RSH = R4 / "cohort/work/_shared" / UNIT          # the recipe run's kept files: read only
ROOT = Path(a.root); X = ROOT / "work" / UNIT; SCR = ROOT / "scratch" / UNIT; QCD = ROOT / "qc"; QCF = QCD / f"{UNIT}.json"
if a.dev_no_eddy and ROOT.name != "dev": sys.exit("--dev-no-eddy only under a root named dev")
for d in (X, SCR, QCD): d.mkdir(parents=True, exist_ok=True)
for p in (REC, RSH):
    if X.resolve() == p.resolve() or str(X.resolve()).startswith(str(p.resolve()) + "/"): sys.exit("refused: the work folder is inside the recipe run's folders")
VERSIONS = dict(s1_inputs=1, s2a_denoise=1, s2_eddyin=1, s2d_mask=1, s2e_eddy=1, s3_model=1, s4c_5tt=1, s4f_tissue=1, s6a_tckgen=1, s6b_sift2=1, s6c_sample=1,
                s6d_assign=1, s7_out=1)
row = pd.read_csv(LISTS / "t1_choice.csv", dtype=str).set_index("unit").loc[UNIT]; SUBJ = row["subj"]
T = str(a.threads); SEED = int(hashlib.md5(f"{UNIT}:1".encode()).hexdigest()[:7], 16)   # rv4_subject.py's seed with --seed 1 (the cohort run's)
CODE_SHA = hashlib.sha256(open(__file__, "rb").read()).hexdigest()
env = dict(os.environ, ANTSPATH=ANTS + "/", FSLDIR=FSLDIR, FSLOUTPUTTYPE="NIFTI_GZ", PATH=f"{ANTS}:{MR}:" + os.environ["PATH"], ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=T,
           OMP_NUM_THREADS=T, MKL_NUM_THREADS=T, MRTRIX_NTHREADS=T, MRTRIX_TMPFILE_DIR=str(SCR) + "/", TMPDIR=str(SCR), MRTRIX_RNG_SEED=str(SEED),
           ANTS_RANDOM_SEED="20261102", PYTHONWARNINGS="ignore")
LOGLOCK = threading.Lock(); QCLOCK = threading.RLock(); log = open(X / "run.log", "a")
qc = dict(unit=UNIT, select=a.select, rng_seed=SEED, threads=a.threads, vendor=row["vendor"], phase=row["phase"], stages={}, versions=VERSIONS, status="running",
          code_sha256=CODE_SHA, host_nproc=os.cpu_count(), dev_no_eddy=a.dev_no_eddy)


def say(s):
    with LOGLOCK: log.write(f"[{time.strftime('%H:%M:%S')}] {s}\n"); log.flush()


def mr(x): return f"{MR}/{x}"


def run(cmd, cwd=None, timeout=None, extra=None, stamp=False):
    """stamp=True: the program's own output lines get a time stamp (eddy: progress per iteration)."""
    cmd = list(map(str, cmd)); say("$ " + " ".join(cmd)); e = dict(env, **extra) if extra else env
    if not stamp:
        subprocess.run(cmd, check=True, env=e, stdout=log, stderr=subprocess.STDOUT, cwd=str(cwd or X), timeout=timeout); return
    p = subprocess.Popen(cmd, env=e, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, cwd=str(cwd or X), text=True, bufsize=1); t0 = time.time()
    for line in p.stdout:
        say("  | " + line.rstrip())
        if timeout and time.time() - t0 > timeout: p.kill(); raise subprocess.TimeoutExpired(cmd, timeout)
    if p.wait() != 0: raise subprocess.CalledProcessError(p.returncode, cmd)


def out(cmd): return subprocess.run(list(map(str, cmd)), check=True, env=env, capture_output=True, text=True).stdout.strip()


def rm(*paths):
    if a.keep: return
    for p in paths: Path(p).unlink(missing_ok=True)


def dir_bytes(*roots):
    s = 0
    for r in roots:
        for d, _, fs in os.walk(r):
            for f in fs:
                try: s += os.stat(os.path.join(d, f)).st_size
                except OSError: pass
    return s


def canon(path):
    im = nib.as_closest_canonical(nib.load(str(path))); return np.asanyarray(im.dataobj), im.affine


def read_vec(path, dtype=np.float32):                     # rv4_subject.read_vec
    with open(path) as fh: txt = fh.read()
    if "#" in txt: txt = re.sub(r"(?m)^#.*$", "", txt)
    return np.fromstring(txt, dtype=np.float64, sep=" ").astype(dtype)


def mif_np(path, tag):
    """Voxels of a .mif in RAS+ order (via a NIfTI in scratch)."""
    tmp = SCR / f"np_{tag}.nii"; run([mr("mrconvert"), path, tmp, "-datatype", "float32le", "-force", "-quiet"]); d, af = canon(tmp); d = np.array(d, np.float32); tmp.unlink(missing_ok=True)
    return d, af


def save_qc():
    with QCLOCK:
        tmp = QCF.with_suffix(f".tmp{threading.get_ident()}"); json.dump(qc, open(tmp, "w"), indent=1, default=float); os.replace(tmp, QCF)


def same_json(x, y):
    """Equal records; numbers equal within 1e-9 (a different float formatting must not count)."""
    if isinstance(x, dict): return isinstance(y, dict) and set(x) == set(y) and all(same_json(x[k], y[k]) for k in x)
    if isinstance(x, list): return isinstance(y, list) and len(x) == len(y) and all(same_json(u, v) for u, v in zip(x, y))
    if isinstance(x, bool) or isinstance(y, bool): return x == y
    if isinstance(x, (int, float)) and isinstance(y, (int, float)): return bool(np.isclose(x, y, rtol=1e-9, atol=1e-12))
    return x == y


def marker(name): return X / f".{name}.done.json"


def done(name, outputs=()):
    mk = marker(name)
    if not mk.is_file(): return None
    m = json.load(open(mk))
    if m.get("ver") != VERSIONS[name] or not all(Path(o).exists() for o in outputs): return None
    return m


def stage(name, fn, outputs=()):
    m = done(name, outputs)
    if m:
        with QCLOCK: qc["stages"][name] = dict(m, reused=True)
        return m
    s = time.time(); say(f"==== {name}")
    with QCLOCK: qc["running_stage"] = name
    save_qc(); info = fn() or {}
    m = dict(ver=VERSIONS[name], sec=round(time.time() - s), threads=a.threads, code=CODE_SHA[:12], rss_children_gb=round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6, 2),
             disk_gb=round(dir_bytes(X, SCR) / 1e9, 3), finished=time.strftime("%FT%TZ", time.gmtime()), **info)
    tmp = marker(name).with_suffix(".tmp"); json.dump(m, open(tmp, "w"), indent=1, default=float); os.replace(tmp, marker(name))
    with QCLOCK: qc["stages"][name] = dict(m, reused=False)
    return m


# ---------------- s1, s2a: raw data, crop, denoise (rv4_subject.s1_inputs, crop_to_acquired, s2a_denoise)
def kspace_crop(d, nx, ny):                                # rv4_subject.kspace_crop
    Nx, Ny = d.shape[:2]; ax, ay = Nx // 2 - nx // 2, Ny // 2 - ny // 2; o = np.zeros((nx, ny) + d.shape[2:], np.float32); scale = nx * ny / (Nx * Ny); xy = (slice(None), slice(None))
    for k in np.ndindex(d.shape[2:]):
        F = np.fft.fftshift(np.fft.fft2(d[xy + k])); o[xy + k] = np.abs(np.fft.ifft2(np.fft.ifftshift(F[ax:ax + nx, ay:ay + ny]))) * scale
    return o


def cropped_readout(rt, acq_lines, recon_lines): return rt * (acq_lines - 1) / (recon_lines - 1)   # rv4_subject.cropped_readout


def pe_vector(axis, affine_raw, affine_in):                # rv4_subject.pe_vector
    m = re.fullmatch(r"([ijk])(-?)", axis)
    if not m: raise RuntimeError(f"unexpected phase-encoding axis {axis}")
    v = np.zeros(3); v["ijk".index(m.group(1))] = -1.0 if m.group(2) else 1.0
    A0, A1 = np.asarray(affine_raw)[:3, :3], np.asarray(affine_in)[:3, :3]
    w = A0 @ v; w /= np.linalg.norm(w); o = np.linalg.solve(A1 / np.linalg.norm(A1, axis=0), w)
    if np.linalg.det(A1) > 0: o[0] *= -1
    r = np.rint(o).astype(int)
    if np.abs(r).sum() != 1 or np.abs(o - r).max() > 0.01: raise RuntimeError(f"phase-encoding axis does not map onto a voxel axis: {o}")
    return r.tolist()


def s1_inputs():
    iid = UNIT.split("_I")[-1]; ser = glob.glob(f"/data/Images/dti/{SUBJ}/*/*/I{iid}")
    if len(ser) != 1: raise RuntimeError(f"raw series found {len(ser)} times")
    run([DCM, "-z", "n", "-b", "y", "-f", "raw", "-o", X, ser[0]])
    J = json.load(open(X / "raw.json")); pe = J.get("PhaseEncodingDirection"); known = pe is not None; pe_src = "sidecar PhaseEncodingDirection"
    if pe is None: pe, pe_src = J.get("PhaseEncodingAxis"), "sidecar PhaseEncodingAxis (polarity not stored; + used)"
    rt = J.get("TotalReadoutTime"); rt_src = "sidecar TotalReadoutTime"
    if rt is None: rt, rt_src = J.get("EstimatedTotalReadoutTime"), "sidecar EstimatedTotalReadoutTime"
    if pe is None or rt is None: raise RuntimeError("sidecar has no phase-encoding axis or no readout time")
    im = nib.load(X / "raw.nii")
    run([mr("mrconvert"), X / "raw.nii", X / "raw.mif", "-fslgrad", X / "raw.bvec", X / "raw.bval", "-json_import", X / "raw.json", "-strides", "-1,2,3,4", "-force", "-quiet"])
    shells = [float(x) for x in out([mr("mrinfo"), X / "raw.mif", "-shell_bvalues"]).split()]; sizes = [int(x) for x in out([mr("mrinfo"), X / "raw.mif", "-shell_sizes"]).split()]
    acq = dict(model=J.get("ManufacturersModelName"), series=J.get("SeriesDescription"), pe_axis=pe, pe_polarity_known=known, pe_source=pe_src, readout=float(rt), readout_source=rt_src,
               partial_fourier=J.get("PartialFourier"), acq_matrix_pe=J.get("AcquisitionMatrixPE"), recon_matrix_pe=J.get("ReconMatrixPE"),
               zero_filled=bool(J.get("AcquisitionMatrixPE") and J.get("ReconMatrixPE") and J["ReconMatrixPE"] > J["AcquisitionMatrixPE"] * 1.1),
               dims=list(map(int, im.shape)), vox=[float(x) for x in im.header.get_zooms()[:3]], affine=im.affine.tolist(), shells=shells, shell_sizes=sizes,
               multishell=len([s for s in shells if s > 50]) > 1)
    json.dump(acq, open(X / "acq.json", "w"), indent=1)
    K = json.load(open(RSH / "raw.json")); diff = sorted(k for k in set(J) | set(K) if J.get(k) != K.get(k))
    rm(X / "raw.nii", *glob.glob(str(X / "raw_*")))
    return dict(sidecar_keys_differing_from_recipe=diff)


def crop_to_acquired():
    acq = json.load(open(X / "acq.json")); J = json.load(open(X / "raw.json")); n0 = int(J["AcquisitionMatrixPE"]); pct = float(J.get("PercentPhaseFOV") or 100); pe = "ij".index(acq["pe_axis"][0])
    n = [n0, n0]; n[pe] = 2 * round(n0 * 100 / pct / 2)
    run([mr("mrconvert"), X / "raw.mif", X / "crop_in.nii", "-strides", "-1,2,3,4", "-datatype", "float32le", "-export_grad_mrtrix", X / "crop.b", "-force", "-quiet"])
    im = nib.load(X / "crop_in.nii"); A0, A1 = np.asarray(acq["affine"])[:3, :3], im.affine[:3, :3]
    if not np.allclose(A0 / np.linalg.norm(A0, axis=0), A1 / np.linalg.norm(A1, axis=0), atol=1e-3): raise RuntimeError("raw.mif and the sidecar's image differ in axis direction")
    d = np.asanyarray(im.dataobj).astype(np.float32); z = kspace_crop(d, *n); af = im.affine.copy(); af[:3, 0] *= d.shape[0] / n[0]; af[:3, 1] *= d.shape[1] / n[1]

    def centre(v, aff):
        m = v > v.mean(); return aff[:3, :3] @ np.argwhere(m).mean(0) + aff[:3, 3], float(v[m].mean())
    (c0, m0), (c1, m1) = centre(d[..., 0], im.affine), centre(z[..., 0], af); shift = float(np.linalg.norm(c1 - c0))
    if shift > 1.0: raise RuntimeError(f"the crop moved the brain by {shift:.2f} mm")
    o = nib.Nifti1Image(z, af); o.set_qform(af, code=1); o.set_sform(af, code=1); o.header.set_xyzt_units("mm", "sec"); nib.save(o, X / "crop_out.nii"); del d, z
    rt0 = J.get("TotalReadoutTime", J.get("EstimatedTotalReadoutTime")); rt = cropped_readout(rt0, n0, int(J["ReconMatrixPE"]))
    json.dump({**J, "TotalReadoutTime": rt, "ReconMatrixPE": n[pe]}, open(X / "crop.json", "w"))
    run([mr("mrconvert"), X / "crop_out.nii", X / "raw_crop.mif", "-grad", X / "crop.b", "-json_import", X / "crop.json", "-strides", "-1,2,3,4", "-datatype", "float32le", "-force", "-quiet"])
    for f in ("crop_in.nii", "crop_out.nii", "crop.b", "crop.json"): (X / f).unlink(missing_ok=True)
    vox = [float(x) for x in o.header.get_zooms()[:3]]; info = dict(matrix_from=list(map(int, im.shape[:2])), matrix_to=n, percent_phase_fov=pct, vox_to=vox, centre_shift_mm=round(shift, 3), brain_mean_ratio=round(m1 / m0, 4), readout_from=rt0, readout_to=rt)
    acq.update(dims=list(map(int, o.shape)), vox=vox, affine=af.tolist(), readout=rt, readout_source=acq["readout_source"].split(",")[0] + ", scaled to the acquired lines", cropped=info); json.dump(acq, open(X / "acq.json", "w"), indent=1)
    return info


def s2a_denoise():
    if not (X / "raw.mif").exists(): raise RuntimeError("raw.mif missing: remove .s1_inputs.done.json")
    src = X / "raw.mif"; info = {}
    if json.load(open(X / "acq.json"))["zero_filled"]:     # the cohort run used --crop-zf
        info["crop"] = crop_to_acquired(); src = X / "raw_crop.mif"
    run([mr("dwidenoise"), src, X / "den.mif", "-noise", X / "noise.mif", "-force", "-quiet", "-nthreads", T])
    run([mr("mrdegibbs"), X / "den.mif", X / "deg.mif", "-force", "-quiet", "-nthreads", T])
    rm(X / "den.mif", X / "raw.mif", X / "raw_crop.mif")
    # same eddy input as the recipe run: its noise map and acquisition record must come back
    n1, af1 = mif_np(X / "noise.mif", "noise_new"); n0, af0 = mif_np(RSH / "noise.mif", "noise_rec")
    if n1.shape != n0.shape or not np.allclose(af1, af0, atol=1e-4): raise RuntimeError("noise map grid differs from the recipe run's")
    rel = float(np.abs(n1 - n0).max() / max(np.abs(n0).max(), 1e-12)); info["noise_map_max_rel_diff"] = rel
    if rel > 1e-4: raise RuntimeError(f"the denoised input differs from the recipe run's (noise map max relative difference {rel:.3g})")
    A1, A0 = json.load(open(X / "acq.json")), json.load(open(RSH / "acq.json"))
    bad = [k for k in A0 if k != "raw_check" and not same_json(A0[k], A1.get(k))]
    info["acq_keys_differing"] = bad
    if bad: raise RuntimeError(f"acquisition record differs from the recipe run's: {bad}")
    return info


# ---------------- s2: eddy inputs, kept topup, eddy (rv4_subject.eddy_inputs, even_pad, s2d_mask, s2e_eddy; arm C)
def even_pad(src, dst, strides):
    size = [int(x) for x in out([mr("mrinfo"), src, "-size"]).split()]; cur = src; pads = []; tmp = []
    for ax in range(3):
        if size[ax] % 2:
            last, nxt = X / f"pad{ax}_last.mif", X / f"pad{ax}_{Path(dst).name}.mif"
            run([mr("mrconvert"), cur, last, "-coord", ax, size[ax] - 1, "-force", "-quiet"]); run([mr("mrcat"), cur, last, nxt, "-axis", ax, "-force", "-quiet"])
            tmp += [last, nxt]; cur = nxt; pads.append((ax, size[ax]))
    run([mr("mrconvert"), cur, dst, "-strides", strides, "-datatype", "float32le", "-force", "-quiet"])
    for p in tmp: Path(p).unlink(missing_ok=True)
    return pads


def s2_eddyin():
    acq = json.load(open(X / "acq.json"))
    run([mr("mrconvert"), X / "deg.mif", X / "dwi_tmp.mif", "-strides", "-1,2,3,4", "-export_grad_fsl", X / "dwi_in.bvec", X / "dwi_in.bval", "-force", "-quiet"])
    pads = even_pad(X / "dwi_tmp.mif", X / "dwi_in.nii", "-1,2,3,4"); (X / "dwi_tmp.mif").unlink(missing_ok=True)
    v = pe_vector(acq["pe_axis"], acq["affine"], nib.load(X / "dwi_in.nii").affine)
    check = None
    if acq["pe_polarity_known"]:
        ex = X / "acqp_mrtrix.txt"; run([mr("mrinfo"), X / "deg.mif", "-export_pe_eddy", ex, X / "index_mrtrix.txt", "-force"]); m = np.loadtxt(ex).reshape(-1, 4)[0]
        check = bool(np.allclose(m[:3], v) and abs(m[3] - acq["readout"]) < 1e-4); (X / "acqp_mrtrix.txt").unlink(missing_ok=True); (X / "index_mrtrix.txt").unlink(missing_ok=True)
    open(X / "acqp.txt", "w").write(f"{v[0]} {v[1]} {v[2]} {acq['readout']:.7f}\n" + f"{v[0]} {v[1]} {v[2]} 0.0\n")
    n = nib.load(X / "dwi_in.nii").shape[3]; open(X / "index.txt", "w").write(" ".join(["1"] * n) + "\n")
    json.dump(dict(pads=pads, pe_vector=v, mrtrix_pe_agrees=check), open(X / "eddy_in.json", "w"))
    bad = [f for f in ("acqp.txt", "index.txt") if (X / f).read_text() != (REC / f).read_text()]
    if json.load(open(X / "eddy_in.json")) != json.load(open(REC / "eddy_in.json")): bad.append("eddy_in.json")
    if not np.array_equal(np.loadtxt(X / "dwi_in.bval"), np.loadtxt(REC / "dwi_in.bval")): bad.append("dwi_in.bval")
    if not np.allclose(np.loadtxt(X / "dwi_in.bvec"), np.loadtxt(REC / "dwi_in.bvec"), atol=1e-6): bad.append("dwi_in.bvec")
    if bad: raise RuntimeError(f"eddy inputs differ from the recipe run's: {bad}")
    return dict(pads=pads, eddy_inputs_equal_recipe=True)


def s2d_mask():
    for f in ("topup_fieldcoef.nii.gz", "topup_movpar.txt"): shutil.copyfile(REC / f, X / f)   # the recipe run's own topup (Synb0-DisCo + topup), reused
    run([f"{FB}/applytopup", f"--imain={X / 'dwi_in.nii'}", f"--datain={X / 'acqp.txt'}", "--inindex=1", f"--topup={X / 'topup'}", "--method=jac", "--interp=spline", f"--out={X / 'dwi_tu'}"])
    run([mr("mrconvert"), X / "dwi_tu.nii.gz", X / "dwi_in.mif", "-fslgrad", X / "dwi_in.bvec", X / "dwi_in.bval", "-force", "-quiet"]); (X / "dwi_tu.nii.gz").unlink(missing_ok=True)
    run(["bash", "-c", f"set -o pipefail; {MR}/dwi2mask {X / 'dwi_in.mif'} - -quiet | {MR}/maskfilter - dilate - -quiet | {MR}/mrconvert - {X / 'eddy_mask.nii'} -datatype float32le -strides -1,2,3 -force -quiet"])
    (X / "dwi_in.mif").unlink(missing_ok=True)


def s2e_eddy():
    x = X / "eddy_out"
    if a.dev_no_eddy:
        run([mr("mrconvert"), X / "dwi_in.nii", f"{x}.nii", "-force", "-quiet"]); shutil.copyfile(X / "dwi_in.bvec", f"{x}.eddy_rotated_bvecs")
    else: run([f"{FB}/eddy_cpu", f"--imain={X / 'dwi_in.nii'}", f"--mask={X / 'eddy_mask.nii'}", f"--acqp={X / 'acqp.txt'}", f"--index={X / 'index.txt'}", f"--bvecs={X / 'dwi_in.bvec'}",
         f"--bvals={X / 'dwi_in.bval'}", "--slm=linear", "--data_is_shelled", "--repol", f"--nthr={T}", f"--out={x}", "--verbose", f"--topup={X / 'topup'}"],
        timeout=20 * 3600, extra=dict(FSLOUTPUTTYPE="NIFTI"), stamp=True)
    pads = json.load(open(X / "eddy_in.json"))["pads"]; crop = []
    for ax, n in pads: crop += ["-coord", ax, f"0:{n - 1}"]
    run([mr("mrconvert"), f"{x}.nii", X / "dwi.mif", "-fslgrad", f"{x}.eddy_rotated_bvecs", X / "dwi_in.bval", *crop, "-force", "-quiet"])
    for f in (f"{x}.nii", f"{x}.eddy_outlier_free_data.nii", X / "dwi_in.nii", X / "eddy_mask.nii", X / "deg.mif"): Path(f).unlink(missing_ok=True)
    info = {}
    try:
        r1, r0 = np.loadtxt(f"{x}.eddy_movement_rms"), np.loadtxt(REC / "eddy_out.eddy_movement_rms")
        info = dict(abs_rms_mean=float(r1[:, 0].mean()), abs_rms_mean_recipe=float(r0[:, 0].mean()), rel_rms_mean=float(r1[:, 1].mean()), rel_rms_mean_recipe=float(r0[:, 1].mean()))
    except Exception as e: info = dict(rms_compare_error=str(e)[:200])
    return info


# ---------------- s3: model (rv4_subject.s3_model, without the 1 mm copies the recipe used for registration)
def s3_model():
    src = X / "dwi.mif"
    if not src.exists(): raise RuntimeError("eddy's output is gone, so s3 cannot re-run; remove .s2e_eddy.done.json to build it again")
    shells = [float(x) for x in out([mr("mrinfo"), src, "-shell_bvalues"]).split()]; dw = [s for s in shells if s > 50]; info = dict(shells_in=shells, csd_shell=None)
    k = min(dw, key=lambda s: abs(s - 1000)); info["csd_shell"] = k
    if abs(k - 1000) > 100: raise RuntimeError(f"no b=1000 shell: {shells}")
    if len(dw) > 1:
        lo = [s for s in shells if s <= 50]; spec = ",".join(str(int(round(s))) for s in lo + [k])
        run([mr("dwiextract"), src, X / "dwi_sh.mif", "-shells", spec, "-force", "-quiet"]); src = X / "dwi_sh.mif"
    run([mr("dwibiascorrect"), "ants", src, X / "dwi_unb.mif", "-scratch", SCR, "-force", "-quiet", "-nthreads", T])
    run([mr("dwi2mask"), X / "dwi_unb.mif", X / "mask.mif", "-force", "-quiet"])
    run([mr("dwi2response"), "dhollander", X / "dwi_unb.mif", X / "wm.txt", X / "gm.txt", X / "csf.txt", "-mask", X / "mask.mif", "-scratch", SCR, "-force", "-quiet", "-nthreads", T])
    rows = [l for l in open(X / "wm.txt") if l.strip() and not l.startswith("#")]; open(X / "wm_csd.txt", "w").write(rows[-1])
    run([mr("dwi2fod"), "csd", X / "dwi_unb.mif", X / "wm_csd.txt", X / "wmfod.mif", "-mask", X / "mask.mif", "-lmax", 8, "-force", "-quiet", "-nthreads", T])
    run([mr("dwi2tensor"), X / "dwi_unb.mif", X / "dt.mif", "-mask", X / "mask.mif", "-force", "-quiet", "-nthreads", T])
    run([mr("tensor2metric"), X / "dt.mif", "-fa", X / "fa.mif", "-adc", X / "md.mif", "-ad", X / "ad.mif", "-rd", X / "rd.mif", "-force", "-quiet", "-nthreads", T]); (X / "dt.mif").unlink(missing_ok=True)
    for f in ("dwi_sh.mif", "dwi_unb.mif"): rm(X / f)
    # agreement with the recipe run's kept maps (eddy selects its hyperparameter voxels at random: close, not identical)
    m1, af1 = mif_np(X / "mask.mif", "mask_new"); m0, af0 = mif_np(REC / "mask.mif", "mask_rec")
    if m1.shape != m0.shape or not np.allclose(af1, af0, atol=1e-4): raise RuntimeError("tensor grid differs from the recipe run's")
    both = (m1 > 0) & (m0 > 0); info["mask_dice_vs_recipe"] = float(2 * both.sum() / max((m1 > 0).sum() + (m0 > 0).sum(), 1))
    ag = {}
    for kk in ("fa", "md", "rd", "ad"):
        v1, _ = mif_np(X / f"{kk}.mif", kk + "_new"); v0, _ = mif_np(REC / f"{kk}.mif", kk + "_rec"); x1, x0 = v1[both].astype(np.float64), v0[both].astype(np.float64); d = np.abs(x1 - x0)
        ok = np.isfinite(x1) & np.isfinite(x0)
        ag[kk] = dict(r=float(np.corrcoef(x1[ok], x0[ok])[0, 1]), mean_new=float(x1[ok].mean()), mean_recipe=float(x0[ok].mean()), median_abs_diff=float(np.median(d[ok])),
                      p99_abs_diff=float(np.percentile(d[ok], 99)), max_abs_diff=float(d[ok].max()), median_rel_diff=float(np.median(d[ok] / np.maximum(np.abs(x0[ok]), 1e-12))),
                      identical_share=float((d[ok] == 0).mean()), n_vox=int(ok.sum()))
    info["tensor_vs_recipe"] = ag
    if ag["fa"]["r"] < 0.95 and not a.dev_no_eddy: raise RuntimeError(f"re-derived FA disagrees with the recipe run's (r = {ag['fa']['r']:.3f})")
    rm(X / "dwi.mif")                                    # only now: a failure above must not cost the eddy run
    return info


def s4c_5tt():
    run([mr("5ttgen"), "freesurfer", REC / "aparc_dwi1mm.nii.gz", X / "5tt.mif", "-lut", FS_LUT, "-sgm_amyg_hipp", "-nocrop", "-scratch", SCR, "-force", "-quiet", "-nthreads", T])
    run([mr("5ttcheck"), X / "5tt.mif"])


# ---------------- s4f: tissue fractions from FSL FAST, on the DWI grid
def s4f_tissue():
    F = X / "fast"; F.mkdir(exist_ok=True); t1 = RSH / "t1brain.nii.gz"
    if not all((F / f"t1_pve_{c}.nii.gz").exists() for c in range(3)):
        run([f"{FB}/fast", "-t", 1, "-n", 3, "-o", F / "t1", t1])
    for f in glob.glob(str(F / "t1_*")):
        if not re.search(r"t1_pve_[012]\.nii\.gz$", f): os.unlink(f)
    img, _ = canon(t1); pv = [canon(F / f"t1_pve_{c}.nii.gz")[0].astype(np.float32) for c in range(3)]
    mean_int = [float((img * p).sum() / max(p.sum(), 1e-9)) for p in pv]
    if not (mean_int[0] < mean_int[1] < mean_int[2]): raise RuntimeError(f"FAST classes are not CSF < GM < WM in T1 intensity: {mean_int}")
    run([mr("mrconvert"), REC / "fa.mif", SCR / "grid.nii", "-datatype", "float32le", "-force", "-quiet"])
    g = nib.load(SCR / "grid.nii"); A = g.affine; sh = g.shape[:3]; vox = g.header.get_zooms()[:3]; k = int(math.ceil(max(vox) / 0.7))
    c = (1 - k) / (2 * k); S = np.array([[1 / k, 0, 0, c], [0, 1 / k, 0, c], [0, 0, 1 / k, c], [0, 0, 0, 1]]); As = A @ S
    ref = nib.Nifti1Image(np.zeros(tuple(n * k for n in sh), np.uint8), As); ref.set_qform(As, code=1); ref.set_sform(As, code=1); nib.save(ref, SCR / "grid_sub.nii.gz")
    xfm = json.load(open(REC / "align.json"))["xfm"]
    if not Path(xfm).is_file() or Path(xfm).parent.resolve() != REC.resolve(): raise RuntimeError(f"T1-to-b0 transform not found in the recipe run's folder: {xfm}")
    fr = {}
    for cc, name in enumerate(("csf", "gm", "wm")):
        run([f"{ANTS}/antsApplyTransforms", "-d", 3, "-i", F / f"t1_pve_{cc}.nii.gz", "-r", SCR / "grid_sub.nii.gz", "-o", SCR / f"{name}_sub.nii.gz", "-n", "Linear", "-u", "float", "-t", xfm])
        s = nib.load(SCR / f"{name}_sub.nii.gz")
        if s.shape[:3] != tuple(n * k for n in sh) or not np.allclose(s.affine, As, atol=1e-4): raise RuntimeError("supersampled fraction is not on the supersampled grid")
        d = np.asanyarray(s.dataobj).astype(np.float32).reshape(sh[0], k, sh[1], k, sh[2], k).mean((1, 3, 5)); d = np.clip(d, 0, 1); fr[name] = d
        o = nib.Nifti1Image(d.astype(np.float32), A); o.set_qform(A, code=1); o.set_sform(A, code=1); nib.save(o, X / f"{name}frac.nii.gz"); (SCR / f"{name}_sub.nii.gz").unlink(missing_ok=True)
    wm09 = (fr["wm"] > 0.90).astype(np.float32); o = nib.Nifti1Image(wm09, A); o.set_qform(A, code=1); o.set_sform(A, code=1); nib.save(o, X / "wm09.nii.gz")
    fa = np.asanyarray(g.dataobj).astype(np.float32); bm = fa > 0
    tot = fr["csf"] + fr["gm"] + fr["wm"]
    info = dict(supersample=k, dwi_vox=[float(v) for v in vox], class_mean_t1=mean_int, wm09_voxels=int(wm09.sum()), wm09_ml=float(wm09.sum() * np.prod(vox) / 1000),
                dice_wm05_vs_fa025=float(2 * ((fr["wm"] > 0.5) & (fa > 0.25)).sum() / max((fr["wm"] > 0.5).sum() + (fa > 0.25).sum(), 1)),
                fraction_sum_median_in_dwi_brain=float(np.median(tot[bm])), csf_mean_in_dwi_brain=float(fr["csf"][bm].mean()), wm09_share_of_fa025=float(wm09[fa > 0.25].mean()))
    if info["dice_wm05_vs_fa025"] < 0.5: raise RuntimeError(f"FAST WM in diffusion space does not overlap FA > 0.25 (Dice {info['dice_wm05_vs_fa025']:.3f}): transform or grid wrong")
    for f in ("grid.nii", "grid_sub.nii.gz"): (SCR / f).unlink(missing_ok=True)
    return info


# ---------------- s6: tracking, SIFT2, sampling, assignment
def s6a_tckgen():
    cap = max(3, a.select / 1e6 * 4) * 3600; s = time.time()
    run([mr("tckgen"), X / "wmfod.mif", X / "tracks.tck", "-algorithm", "iFOD2", "-act", X / "5tt.mif", "-backtrack", "-crop_at_gmwmi", "-seed_dynamic", X / "wmfod.mif", "-select", a.select,
         "-cutoff", "0.06", "-angle", 45, "-minlength", 10, "-maxlength", 250, "-step", 1, "-nthreads", T, "-force", "-quiet"], timeout=cap)
    kv = dict((l.split(":", 1)[0].strip(), l.split(":", 1)[1].strip()) for l in out([mr("tckinfo"), X / "tracks.tck"]).splitlines() if ":" in l and "command_history" not in l)
    cnt, tot = int(kv["count"]), int(kv["total_count"])
    if cnt != a.select: raise RuntimeError(f"tckgen stopped at {cnt} of {a.select} streamlines")
    return dict(count=cnt, total_count=tot, acceptance=cnt / max(tot, 1), tck_gb=round(os.path.getsize(X / "tracks.tck") / 1e9, 3), tckgen_sec=round(time.time() - s), rng_seed=SEED)


def s6b_sift2():
    run([mr("tcksift2"), X / "tracks.tck", X / "wmfod.mif", X / "weights.txt", "-act", X / "5tt.mif", "-out_mu", X / "mu.txt", "-nthreads", T, "-force", "-quiet"])
    w = read_vec(X / "weights.txt")
    if len(w) != a.select: raise RuntimeError("SIFT2 weights have the wrong length")
    np.save(X / "weights_f32.npy", w); (X / "weights.txt").unlink(missing_ok=True)
    return dict(mu=float(open(X / "mu.txt").read().split()[-1]))


def sample(img, name, nointerp=False):
    o = SCR / f"{name}.txt"; run([mr("tcksample"), X / "tracks.tck", img, o, "-stat_tck", "mean", *(["-nointerp"] if nointerp else []), "-nthreads", T, "-force", "-quiet"])
    v = read_vec(o); o.unlink(missing_ok=True)
    if len(v) != a.select: raise RuntimeError(f"tcksample {name}: {len(v)} values for {a.select} streamlines")
    return v


def s6c_sample():
    g = nib.load(X / "wm09.nii.gz"); M = np.asanyarray(g.dataobj).astype(np.float32)
    run([mr("mrconvert"), X / "fa.mif", SCR / "grid_chk.nii", "-datatype", "float32le", "-force", "-quiet"]); g2 = nib.load(SCR / "grid_chk.nii")
    if g2.shape[:3] != M.shape or not np.allclose(g2.affine, g.affine, atol=1e-4): raise RuntimeError("the WM mask is not on this run's DWI grid")
    (SCR / "grid_chk.nii").unlink(missing_ok=True)
    m = sample(X / "wm09.nii.gz", "m", True); np.save(X / "keep_share_f32.npy", m)
    for k in ("fa", "md", "rd", "ad"):
        np.save(X / f"{k}_a_f32.npy", sample(X / f"{k}.mif", f"{k}_a"))
        np.save(X / f"{k}_ann_f32.npy", sample(X / f"{k}.mif", f"{k}_ann", True))
        run([mr("mrcalc"), X / f"{k}.mif", X / "wm09.nii.gz", "-mult", SCR / f"{k}_x_m.mif", "-force", "-quiet", "-nthreads", T])
        p = sample(SCR / f"{k}_x_m.mif", f"{k}_p", True); (SCR / f"{k}_x_m.mif").unlink(missing_ok=True)
        with np.errstate(all="ignore"): b = np.where(m > 0, p / m, np.nan).astype(np.float32)
        np.save(X / f"{k}_b_f32.npy", b)
    np.save(X / "csf_mean_f32.npy", sample(X / "csffrac.nii.gz", "csf")); np.save(X / "wmf_mean_f32.npy", sample(X / "wmfrac.nii.gz", "wmf"))
    run([mr("tckstats"), X / "tracks.tck", "-dump", SCR / "lengths.txt", "-force", "-quiet"]); L = read_vec(SCR / "lengths.txt"); (SCR / "lengths.txt").unlink(missing_ok=True)
    if len(L) != a.select: raise RuntimeError("lengths have the wrong length")
    np.save(X / "lengths_f32.npy", L)
    fa_a, fa_b = np.load(X / "fa_a_f32.npy"), np.load(X / "fa_b_f32.npy")
    return dict(keep_share_mean=float(m.mean()), keep_share_median=float(np.median(m)), streamlines_no_kept_point=float((m == 0).mean()),
                fa_a_mean=float(np.nanmean(fa_a)), fa_b_mean=float(np.nanmean(fa_b)), csf_mean=float(np.load(X / "csf_mean_f32.npy").mean()))


def s6d_assign():
    common = ["-assignment_radial_search", 2.0, "-symmetric", "-zero_diagonal", "-force", "-quiet", "-nthreads", T]
    run([mr("tck2connectome"), X / "tracks.tck", REC / "nodes166.nii.gz", SCR / "count.csv", "-out_assignments", SCR / "asg.txt", *common])
    A = read_vec(SCR / "asg.txt", np.int32).reshape(-1, 2)
    if len(A) != a.select: raise RuntimeError(f"{len(A)} assignments for {a.select} streamlines")
    C = np.loadtxt(SCR / "count.csv", delimiter=","); i, j = A[:, 0], A[:, 1]; ok = (i > 0) & (j > 0) & (i != j); S = np.zeros((166, 166)); np.add.at(S, (i[ok] - 1, j[ok] - 1), 1); S = S + S.T
    if not np.array_equal(S, C): raise RuntimeError("count matrix from the assignments differs from tck2connectome's")
    np.save(X / "assignments_u8.npy", A.astype(np.uint8)); rm(SCR / "asg.txt", SCR / "count.csv")
    return dict(assigned_both=float(ok.mean()))


# ---------------- s7: matrices (rv4_derive.matrices / rv4_subject.s7_qc), network values, QC
def edge_mean(v, i, j, N=166):
    g = np.isfinite(v) & (v > 0); S = np.zeros((N, N)); C = np.zeros((N, N)); np.add.at(S, (i[g], j[g]), v[g]); np.add.at(C, (i[g], j[g]), 1); S, C = S + S.T, C + C.T
    return np.divide(S, C, out=np.zeros_like(S), where=C > 0), C


def net_values(Mk, nets):
    """p1_features.networks (whole brain) on the first 154 nodes (SC_N_NODES = 154: rows and columns beyond at zero)."""
    arr = Mk.copy(); arr[154:, :] = 0; arr[:, 154:] = 0; v = np.isfinite(arr) & (arr > 0); np.fill_diagonal(v, False)
    cnt = v.sum(1).astype(float); s = np.where(v, arr, 0.0).sum(1); node = np.where(cnt > 0, s / np.maximum(cnt, 1), np.nan); o = {}
    for net in sorted(set(n for n in nets if isinstance(n, str))):
        sel = (nets == net) & np.isfinite(node); w = cnt[sel]; o[net] = float((node[sel] * w).sum() / w.sum()) if w.sum() > 0 else float("nan")
    return o


def s7_out():
    ass = np.load(X / "assignments_u8.npy").astype(int); Ls, w = np.load(X / "lengths_f32.npy"), np.load(X / "weights_f32.npy"); n = len(ass)
    arrs = {k: np.load(X / f"{k}_f32.npy") for k in [f"{m}_{t}" for m in ("fa", "md", "rd", "ad") for t in ("a", "ann", "b")] + ["keep_share", "csf_mean", "wmf_mean"]}
    for k, v in list(arrs.items()) + [("lengths", Ls), ("weights", w)]:
        if len(v) != n or n != a.select: raise RuntimeError(f"{k} has {len(v)} rows for {n} streamlines")
    i, j = ass[:, 0], ass[:, 1]; ok = (i > 0) & (j > 0) & (i != j); i, j = i[ok] - 1, j[ok] - 1
    nd, _ = canon(REC / "nodes166.nii.gz"); vol = np.bincount(np.asarray(nd).astype(int).ravel(), minlength=167)[1:167].astype(float)

    def esum(v):
        S = np.zeros((166, 166)); np.add.at(S, (i, j), v); return S + S.T
    cnt = esum(np.ones(ok.sum()))
    M = dict(count=cnt, fd_sum=esum(w[ok]), count_invnodevol=esum(2.0 / np.maximum(vol[i] + vol[j], 1)), len_mean=np.divide(esum(Ls[ok]), cnt, out=np.zeros_like(cnt), where=cnt > 0),
             invlen_mean=np.divide(esum(1.0 / np.maximum(Ls[ok], 1e-6)), cnt, out=np.zeros_like(cnt), where=cnt > 0))
    for m in ("fa", "md", "rd", "ad"):
        for t in ("a", "ann", "b"):
            M[f"{m}_mean_{t}"], C = edge_mean(arrs[f"{m}_{t}"][ok], i, j)
            if (m, t) == ("fa", "b"): M["n_b"] = C          # streamlines behind each edge's WM-restricted FA
    ks = arrs["keep_share"][ok]; M["keep_share_mean"] = np.divide(esum(ks), cnt, out=np.zeros_like(cnt), where=cnt > 0)      # every assigned streamline, 0 included
    M["csf_mean"] = np.divide(esum(arrs["csf_mean"][ok]), cnt, out=np.zeros_like(cnt), where=cnt > 0)
    np.savez_compressed(X / "matrices_b2.npz", **M)
    mp = pd.read_csv("/home/ec2-user/exp/atlas/AAL/AAL3_network_mapping.csv").sort_values("matrix_idx"); nets = mp.functional_network.values[:166]
    nv = {f"{m}_{t}": net_values(M[f"{m}_mean_{t}"], nets) for m in ("fa", "md", "rd", "ad") for t in ("a", "ann", "b")}
    nv["keep_share"] = net_values(np.where(cnt > 0, M["keep_share_mean"] + 1e-12, 0), nets)                   # share 0 still counts as a value here
    iu = np.triu_indices(154, 1); p154 = cnt[:154, :154] > 0
    qc.update(count=n, assigned_both=float(ok.mean()), density_154=float(p154[iu].mean()), b_edges_lost_154=int(((M["fa_mean_a"][:154, :154] > 0) & ~(M["fa_mean_b"][:154, :154] > 0))[iu].sum()),
              b_edge_share_of_a_154=float((M["fa_mean_b"][:154, :154][iu] > 0).sum() / max((M["fa_mean_a"][:154, :154][iu] > 0).sum(), 1)), network_values=nv,
              keep_share_assigned_mean=float(ks.mean()), assigned_no_kept_point=float((ks == 0).mean()))


def cleanup():
    for f in ("tracks.tck", "wmfod.mif", "5tt.mif", "dwi.mif", "dwi_in.nii", "deg.mif", "raw.mif", "eddy_out.nii", "eddy_out.eddy_outlier_free_data.nii", "eddy_mask.nii"): rm(X / f)
    if not a.keep:
        for f in SCR.iterdir():
            if f.is_file(): f.unlink()


try:
    LOCK = X / "running.pid"
    if LOCK.is_file():
        try: os.kill(int(LOCK.read_text().strip()), 0); print("busy", flush=True); sys.exit(0)
        except (ProcessLookupError, ValueError): pass
    LOCK.write_text(str(os.getpid())); t0 = time.time()
    prev = json.load(open(QCF)) if QCF.is_file() else {}; qc["attempt"] = prev.get("attempt", 0) + 1
    if prev.get("status") == "ok" and prev.get("versions") == VERSIONS: print("exists", flush=True); LOCK.unlink(missing_ok=True); sys.exit(0)
    save_qc()
    # FAST and the tissue fractions need only kept files: they run beside the preprocessing (one thread)
    tissue_err = []
    def _tissue():
        try: stage("s4f_tissue", s4f_tissue, [X / "wm09.nii.gz", X / "csffrac.nii.gz", X / "wmfrac.nii.gz"])
        except BaseException as e: tissue_err.append(e); say("s4f_tissue failed: " + traceback.format_exc()[-800:])
    th = threading.Thread(target=_tissue, daemon=True); th.start()
    have_eddy = done("s2e_eddy", [X / "dwi.mif"]) or done("s3_model", [X / "wmfod.mif", X / "fa.mif"])
    if not have_eddy:
        stage("s1_inputs", s1_inputs, [X / "raw.mif", X / "acq.json"]) if not (X / "deg.mif").exists() else None
        stage("s2a_denoise", s2a_denoise, [X / "deg.mif"])
        stage("s2_eddyin", s2_eddyin, [X / "dwi_in.nii", X / "eddy_in.json"])
        stage("s2d_mask", s2d_mask, [X / "eddy_mask.nii"])
        stage("s2e_eddy", s2e_eddy, [X / "dwi.mif"])
    stage("s3_model", s3_model, [X / "wmfod.mif", X / "fa.mif", X / "md.mif", X / "rd.mif", X / "ad.mif"])
    stage("s4c_5tt", s4c_5tt, [X / "5tt.mif"])
    have_tracks = done("s6d_assign", [X / "assignments_u8.npy"])
    if not have_tracks:
        stage("s6a_tckgen", s6a_tckgen, [X / "tracks.tck"]); stage("s6b_sift2", s6b_sift2, [X / "weights_f32.npy"])
        th.join()
        if tissue_err: raise tissue_err[0]
        stage("s6c_sample", s6c_sample, [X / "fa_b_f32.npy", X / "lengths_f32.npy", X / "keep_share_f32.npy"])
        stage("s6d_assign", s6d_assign, [X / "assignments_u8.npy"])
    else:
        qc["stages"]["s6d_assign"] = dict(have_tracks, reused=True)
        for nme in ("s6a_tckgen", "s6b_sift2", "s6c_sample"):
            mm = done(nme)
            if mm: qc["stages"][nme] = dict(mm, reused=True)
    th.join()
    if tissue_err: raise tissue_err[0]
    marker("s7_out").unlink(missing_ok=True); stage("s7_out", s7_out)
    cleanup()
    qc.pop("running_stage", None)
    qc.update(status="ok", seconds_total_this_attempt=round(time.time() - t0), work_gb_final=round(dir_bytes(X) / 1e9, 3), finished=time.strftime("%FT%TZ", time.gmtime()))
    say("done"); save_qc(); LOCK.unlink(missing_ok=True); print("ok", round(time.time() - t0), "s", flush=True)
except SystemExit:
    raise
except BaseException as exc:
    qc.update(status="failed", error=f"{type(exc).__name__}: {exc}"[:800], traceback=traceback.format_exc()[-1500:]); save_qc()
    (X / "running.pid").unlink(missing_ok=True); say(qc["traceback"]); print("FAILED", qc.get("running_stage"), str(exc)[:300], file=sys.stderr, flush=True); sys.exit(1)

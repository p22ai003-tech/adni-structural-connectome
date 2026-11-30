"""Make a runnable copy of revision/tools for this machine.

The scripts in revision/tools are byte-identical to the ones that produced the published results, so they carry the
analysis machine's paths (/home/ec2-user/exp/docs/iit_dipanjan/tools, /data/derivatives/..., the MRtrix3, FSL, ANTs,
FastSurfer and Synb0-DisCo installations). They are not edited, because several of them are pinned by sha256: the signed
imaging recipe (recipe_v4_record/SIGNED_RECIPE.json) and the frozen post hoc specifications (tools/iteration6/FREEZE_it6.md,
SPEC_*.json). This script writes a copy in which each machine path is replaced by this machine's location, taken from the
environment variables below (unset: the analysis machine's value, so on that machine the copy equals the source):

  IIT_EXP          repository root (holds sc_cohort_settings.py, hcp_analysis/, connectome_analysis/, atlas/, cohort/)
                   default: this repository
  IIT_LEGACY_DIR   working folder of the chain; the copy goes to <IIT_LEGACY_DIR>/tools  default: <IIT_EXP>/docs/iit_dipanjan
  IIT_DATA         data root: Images/{dti,mri} (ADNI DICOM), adni_downloads/, derivatives/       default: /data
  IIT_PY           Python of the analysis chain (requirements: revision/README.md); linked as <tools>/.venv
  IIT_APP_PY       Python of the pipeline environment (adds nibabel)   default: <IIT_EXP>/.venv_connectome_app/bin/python
  MRTRIX_BIN, FSLDIR, ANTSPATH, DCM2NIIX, SYNB0_DIR, FASTSURFER_HOME, FASTSURFER_ENV, FS_LICENSE   the external programs

    python revision/make_portable.py            write the copy, then list every replacement (PORTABLE.json in the copy)
    python revision/make_portable.py --check    only show the resolved locations and whether they exist

Only path strings change (in .py, .sh and .json files), plus the hash checks that must look at the released file rather
than at the copy (they would otherwise refuse, because the copy's own bytes differ): the signed-recipe check of
recipe_v4/rv4_subject.py, the code checks of the frozen post hoc analyses (iteration6/A1/w1_common.py,
iteration6/A3/it6_common.py) and the freeze gates of A1-A5, B1 and B2, whose specifications name their inputs and outputs
by absolute path. Each of these is an exact text replacement; the script stops if the expected text is not found. Other
files are copied as they are.
It also places the group-level published-reference results (revision/reference/legacy_published) under IIT_LEGACY_DIR, and
the fixed DKT region -> network map (revision/reference/fixed_inputs) under IIT_DATA, each only where it is absent.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

SRC = Path(__file__).resolve().parent / "tools"
REPO = Path(__file__).resolve().parent.parent
OLD_TOOLS = "/home/ec2-user/exp/docs/iit_dipanjan/tools"


def env(name: str, default: str) -> str:
    v = os.environ.get(name, "").strip()
    return v.rstrip("/") if v else default


def locations() -> dict:
    exp = env("IIT_EXP", str(REPO))
    legacy = env("IIT_LEGACY_DIR", f"{exp}/docs/iit_dipanjan")
    mr = env("MRTRIX_BIN", "/home/ec2-user/mrtrix3/bin")
    return {
        "IIT_EXP": exp, "IIT_LEGACY_DIR": legacy, "IIT_TOOLS": f"{legacy}/tools", "IIT_DATA": env("IIT_DATA", "/data"),
        "IIT_PY": env("IIT_PY", ""), "IIT_APP_PY": env("IIT_APP_PY", f"{exp}/.venv_connectome_app/bin/python"),
        "MRTRIX_BIN": mr, "MRTRIX_HOME": str(Path(mr).parent), "FSLDIR": env("FSLDIR", "/home/ec2-user/fsl"),
        "ANTSPATH": env("ANTSPATH", f"{exp}/.envs/ants-2.6.5/bin"),
        "DCM2NIIX": env("DCM2NIIX", f"{exp}/.envs/dcm2niix-20260724/bin/dcm2niix"),
        "SYNB0_DIR": env("SYNB0_DIR", "/home/ec2-user/synb0disco"), "FASTSURFER_HOME": env("FASTSURFER_HOME", "/home/ec2-user/FastSurfer"),
        "FASTSURFER_ENV": env("FASTSURFER_ENV", "/home/ec2-user/miniconda3/envs/fastsurfer"),
        "FS_LICENSE": env("FS_LICENSE", "/home/ec2-user/freesurfer/license.txt"),
    }


def mapping(loc: dict) -> list[tuple[str, str]]:
    """machine path -> this machine's path; longest first"""
    return [
        (OLD_TOOLS, loc["IIT_TOOLS"]),
        ("/home/ec2-user/exp/docs/iit_dipanjan", loc["IIT_LEGACY_DIR"]),
        ("/home/ec2-user/exp/.venv_connectome_app/bin/python", loc["IIT_APP_PY"]),
        ("/home/ec2-user/exp/.envs/ants-2.6.5/bin", loc["ANTSPATH"]),
        ("/home/ec2-user/exp/.envs/dcm2niix-20260724/bin/dcm2niix", loc["DCM2NIIX"]),
        ("/home/ec2-user/exp", loc["IIT_EXP"]),
        ("/home/ec2-user/mrtrix3/bin", loc["MRTRIX_BIN"]),
        ("/home/ec2-user/mrtrix3", loc["MRTRIX_HOME"]),
        ("/home/ec2-user/fsl", loc["FSLDIR"]),
        ("/home/ec2-user/synb0disco", loc["SYNB0_DIR"]),
        ("/home/ec2-user/FastSurfer", loc["FASTSURFER_HOME"]),
        ("/home/ec2-user/miniconda3/envs/fastsurfer", loc["FASTSURFER_ENV"]),
        ("/home/ec2-user/freesurfer/license.txt", loc["FS_LICENSE"]),
    ]


END = r"(?=[/\s\"'`:;,)}\]]|$)"


def compile_map(loc: dict):
    pairs = mapping(loc)
    pat = re.compile("|".join(f"(?P<g{i}>{re.escape(a)}){END}" for i, (a, _) in enumerate(pairs))
                     + r"|(?P<data>(?<![\w}.])/data(?=/(?:derivatives|Images|adni_downloads)\b))", re.M)

    def sub(text: str, counts: dict) -> str:
        def rep(m):
            if m.group("data"):
                key, new = "/data", loc["IIT_DATA"]
            else:
                i = next(k for k in range(len(pairs)) if m.group(f"g{k}"))
                key, new = pairs[i]
            counts[key] = counts.get(key, 0) + 1
            return new
        return pat.sub(rep, text)
    return sub, pat


# hash checks that must read the released file, not the copy (exact text; the script stops if a text is missing)
def hash_fixes(src: Path, dest: Path) -> dict:
    s, d = str(src), str(dest)
    js = lambda v: f'Path(str({v}).replace("{d}", "{s}"))'      # the released specification behind a copy's specification
    return {
        "recipe_v4/rv4_subject.py": [('hashlib.sha256(open(__file__, "rb").read()).hexdigest()',
                                      f'hashlib.sha256(open("{s}/recipe_v4/rv4_subject.py", "rb").read()).hexdigest()', 2)],
        "iteration6/A1/w1_common.py": [("if sha256(IT6 / rel) != h:", f'if sha256(Path("{s}/iteration6") / rel) != h:', 1)],
        "iteration6/A3/it6_common.py": [("C.sha256(C.T / f)", f'C.sha256(Path("{s}") / f)', 0),
                                        ("sha256(T / f)", f'sha256(Path("{s}") / f)', 0),
                                        ("have = (sha256(md), sha256(js))", f"have = (sha256(md), sha256({js('js')}))", 1)],
        # the frozen specifications name their inputs and outputs by absolute path; the copy's specifications carry this
        # machine's paths, so the freeze gates hash the released specification instead
        "iteration6/A1/w1_common.py#spec": [("last[3] != sha256(spec_json)", f"last[3] != sha256({js('spec_json')})", 1)],
        "iteration6/A5/a5_engine.py": [("if (sha(SPEC_MD), sha(SPEC_JS)) != (h_md, h_js):", f"if (sha(SPEC_MD), sha({js('SPEC_JS')})) != (h_md, h_js):", 1)],
        "iteration6/B1/b1_engine.py": [("if (sha(SPEC_MD), sha(SPEC_JS)) != (h_md, h_js):", f"if (sha(SPEC_MD), sha({js('SPEC_JS')})) != (h_md, h_js):", 1)],
        "iteration6/B2/b2_analysis.py": [("line[-1][-2:] != [sha(SPEC_MD), sha(SPEC_JS)]", f"line[-1][-2:] != [sha(SPEC_MD), sha({js('SPEC_JS')})]", 1)],
        "iteration6/B2/b2_driver.py": [("line[-1][-2:] != [sha(SPEC_MD), sha(SPEC_JS)]", f"line[-1][-2:] != [sha(SPEC_MD), sha({js('SPEC_JS')})]", 1)],
    }


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--replace", action="store_true", help="write over an earlier copy (one that has PORTABLE.json)")
    a = ap.parse_args()
    loc = locations()
    for k, v in loc.items():
        ok = (not v) or Path(v).exists() or k in ("IIT_TOOLS", "IIT_LEGACY_DIR")
        print(f"{k:16s} {'ok     ' if ok else 'MISSING'} {v or '(unset: link .venv yourself)'}")
    if a.check:
        return 0
    dest = Path(loc["IIT_TOOLS"])
    if Path(loc["IIT_LEGACY_DIR"]).resolve() != (Path(loc["IIT_EXP"]) / "docs/iit_dipanjan").resolve():
        print("note: the copy is outside <IIT_EXP>/docs/iit_dipanjan; the analyses run, but test_chain_guards.py expects that layout")
    if dest.resolve() == SRC.resolve():
        sys.exit("the copy would overwrite the source")
    if str(dest) == OLD_TOOLS and Path(OLD_TOOLS).exists():
        sys.exit(f"{dest} exists: this is the analysis machine, whose working copy is the source itself")
    if dest.exists() and not (a.replace and (dest / "PORTABLE.json").is_file()):
        sys.exit(f"{dest} exists: remove it, use --replace for an earlier copy, or set IIT_LEGACY_DIR to another folder")
    sub, pat = compile_map(loc)
    fixes = {}
    for k, v in hash_fixes(SRC, dest).items():
        fixes.setdefault(k.split("#")[0], []).extend(v)
    counts, files, fixed = {}, {}, []
    for p in sorted(SRC.rglob("*")):
        if p.is_dir() or "__pycache__" in p.parts:
            continue
        rel = p.relative_to(SRC).as_posix()
        q = dest / rel
        q.parent.mkdir(parents=True, exist_ok=True)
        if p.suffix in (".py", ".sh", ".json"):
            text = sub(p.read_text(), counts)
            for old, new, n in fixes.get(rel, []):
                k = text.count(old)
                if n and k != n:
                    sys.exit(f"{rel}: expected {n} x {old!r}, found {k}")
                if k:
                    text = text.replace(old, new); fixed.append((rel, old, k))
            q.write_text(text)
            shutil.copymode(p, q)
        else:
            shutil.copy2(p, q)
        files[rel] = dict(source_sha256=sha(p), copy_sha256=sha(q))
    for rel in fixes:
        if not any(f[0] == rel for f in fixed):
            sys.exit(f"{rel}: no hash check found to redirect")
    # the published-reference results the chain compares with (group level; revision/reference/legacy_published/README.md)
    ref = SRC.parent / "reference/legacy_published"
    placed = []
    for p in sorted(ref.rglob("*")):
        if p.is_file() and p.name != "README.md":
            q = Path(loc["IIT_LEGACY_DIR"]) / p.relative_to(ref)
            if not q.exists():
                q.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(p, q); placed.append(str(q))
    # the fixed DKT region -> network map, read from the data folder (revision/reference/fixed_inputs/README.md)
    p = SRC.parent / "reference/fixed_inputs/dkt76_network_mapping.csv"
    q = Path(loc["IIT_DATA"]) / "derivatives/connectomes_uniform_v3/dkt76_network_mapping.csv"
    if not q.exists():
        q.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(p, q); placed.append(str(q))
    elif sha(q) != sha(p):
        print(f"note: {q} differs from revision/reference/fixed_inputs/dkt76_network_mapping.csv; the analyses read {q}")
    if loc["IIT_PY"] and not (dest / ".venv").is_symlink():
        (dest / ".venv").symlink_to(Path(loc["IIT_PY"]).parent.parent)
    # machine paths in the source that no rule covers (comment lines aside): the copy would still look for them
    any_home = re.compile(r"/home/ec2-user/[^\s\"'`:;,)}\]]*")
    left = []
    for rel in files:
        if rel.endswith((".py", ".sh")):
            for i, ln in enumerate((SRC / rel).read_text().splitlines(), 1):
                if not ln.lstrip().startswith("#"):
                    left += [f"{rel}:{i}:{m.group(0)}" for m in any_home.finditer(ln) if not pat.match(m.group(0))]
    (dest / "PORTABLE.json").write_text(json.dumps(dict(
        made=time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime()), source=str(SRC), locations=loc, replacements=counts,
        hash_checks_redirected=[dict(file=r, text=o, times=k) for r, o, k in fixed], reference_files_placed=placed, machine_paths_not_replaced=left,
        files=files), indent=1))
    print(f"\ncopy: {dest}  ({len(files)} files)")
    for k, v in sorted(counts.items(), key=lambda x: -x[1]):
        print(f"  {v:4d} x {k}")
    print(f"  hash checks redirected to the released files: {', '.join(sorted({r for r, _, _ in fixed}))}")
    print(f"  reference files placed (where absent): {len(placed)}")
    if left:
        print(f"  {len(left)} machine paths no rule covers (comments excluded): {left[:5]} (all in PORTABLE.json)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

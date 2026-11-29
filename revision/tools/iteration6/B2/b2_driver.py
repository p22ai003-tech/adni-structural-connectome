"""Iteration 6, B2: resumable driver for b2_session.py over the frozen session list.

  b2_driver.py run      refuses unless T/iteration6/FREEZE_it6.md holds a B2 line with the sha256 of SPEC_B2.md and SPEC_B2.json as they are now,
                        and the session list matches the sha256 the spec names. Runs from snapshot copies of itself and of b2_session.py
                        (<root>/code/), so the source files can be edited without touching a running script.
  b2_driver.py status   prints the status file

Capacity is read every cycle from <root>/CAP (key=value: vcpu, threads, min_mem_gb, min_free_gb); a new job starts while the threads of the running
jobs plus its own stay within vcpu, MemAvailable >= min_mem_gb and /data has >= min_free_gb free. <root>/STOP: no new job starts.
Each session gets one retry. Status: <root>/STATUS.txt and status.json (done / failed / running / pending, throughput, ETA in IST).
Start detached:  ( setsid nohup python -I b2_driver.py run >> <root>/logs/driver.log 2>&1 < /dev/null & )
"""
import hashlib, json, os, shutil, subprocess, sys, time
from datetime import datetime, timedelta, timezone
from pathlib import Path

ROOT = Path("/data/derivatives/recipe_v4/iteration6_csf"); B2 = Path("/home/ec2-user/exp/docs/iit_dipanjan/tools/iteration6/B2")
FREEZE = B2.parent / "FREEZE_it6.md"; SPEC_MD, SPEC_JS = B2 / "SPEC_B2.md", B2 / "SPEC_B2.json"
PY = "/home/ec2-user/exp/.venv_connectome_app/bin/python"; IST = timezone(timedelta(hours=5, minutes=30))
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
mode = sys.argv[1] if len(sys.argv) > 1 else "status"


def now_ist(): return datetime.now(IST).strftime("%a %d %b %H:%M IST")


def say(s): print(f"{now_ist()} {s}", flush=True)


if mode == "status":
    print((ROOT / "STATUS.txt").read_text() if (ROOT / "STATUS.txt").exists() else "no status yet"); sys.exit(0)
if mode != "run": sys.exit(__doc__)

# ---- gate: the frozen spec
line = [l.split() for l in FREEZE.read_text().splitlines() if l.startswith("B2 ")] if FREEZE.exists() else []
if not line: sys.exit("refused: no B2 line in FREEZE_it6.md")
if line[-1][-2:] != [sha(SPEC_MD), sha(SPEC_JS)]: sys.exit("refused: SPEC_B2.md / SPEC_B2.json differ from the frozen sha256")
spec = json.load(open(SPEC_JS)); UL = Path(spec["sessions"]["list_file"])
if sha(UL) != spec["sessions"]["list_sha256"]: sys.exit("refused: the session list differs from the one the spec names")
units = [l.split(",")[0] for l in UL.read_text().splitlines()[1:] if l.strip()]
if len(units) != spec["sessions"]["n"]: sys.exit("refused: session count differs from the spec")
OF = Path(spec["sessions"]["order_file"])                 # run order fixed in advance; threads 0 = the CAP file's value
if sha(OF) != spec["sessions"]["order_sha256"]: sys.exit("refused: the order file differs from the one the spec names")
order = [l.split(",") for l in OF.read_text().splitlines()[1:] if l.strip()]
if sorted(r[1] for r in order) != sorted(units): sys.exit("refused: the order file does not hold exactly the listed sessions")
units = [r[1] for r in sorted(order, key=lambda r: int(r[0]))]; TH_UNIT = {r[1]: int(r[2]) for r in order}

# ---- snapshot of the code this driver launches (and of itself, for the record)
CODE = ROOT / "code"; CODE.mkdir(parents=True, exist_ok=True)
sess_sha = sha(B2 / "b2_session.py"); SESS = CODE / f"b2_session_{sess_sha[:12]}.py"
if not SESS.exists(): shutil.copyfile(B2 / "b2_session.py", SESS)
if sha(SESS) != sess_sha: sys.exit("snapshot mismatch")
try: open("/proc/self/oom_score_adj", "w").write("900")
except OSError: pass
lock = open(ROOT / "driver.lock", "w")
import fcntl
try: fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
except OSError: sys.exit("another driver is running")
(ROOT / "logs").mkdir(exist_ok=True)
say(f"driver start: {len(units)} sessions, session code {sess_sha[:12]}, driver code {sha(__file__)[:12]}")


def cap():
    c = dict(vcpu=160, threads=2, min_mem_gb=30, min_free_gb=60)
    try:
        for tok in (ROOT / "CAP").read_text().split():
            k, v = tok.split("="); c[k] = int(v)
    except (OSError, ValueError): pass
    return c


def qc(u):
    try: return json.load(open(ROOT / "qc" / f"{u}.json"))
    except (OSError, ValueError): return {}


def alive(u):
    p = ROOT / "work" / u / "running.pid"
    try: os.kill(int(p.read_text().strip()), 0); return True
    except (OSError, ValueError): return False


procs = {}                                                 # unit -> (Popen, threads, start time) for jobs this driver started
finished_times = []                                        # (finish epoch, wall seconds) of sessions finished ok
for u in units:
    q = qc(u)
    if q.get("status") == "ok" and q.get("finished"):
        try: finished_times.append((datetime.strptime(q["finished"], "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc).timestamp(), q.get("seconds_total_this_attempt", 0)))
        except ValueError: pass
start = time.time(); launched_here = 0

while True:
    c = cap(); st = {}; thr_used = 0
    for u in units:
        if u in procs:
            p, th, t0 = procs[u]
            if p.poll() is None: st[u] = "running"; thr_used += th; continue
            del procs[u]; q = qc(u)
            if q.get("status") == "ok": finished_times.append((time.time(), time.time() - t0)); say(f"ok: {len(finished_times)} done, wall {round((time.time() - t0) / 60)} min")
            else: say(f"job ended without ok (attempt {q.get('attempt')}, stage {q.get('running_stage')}): {str(q.get('error', ''))[:200]}")
        q = qc(u)
        if q.get("status") == "ok": st[u] = "done"
        elif alive(u): st[u] = "running"; thr_used += int(q.get("threads", c["threads"]))   # started by an earlier driver
        elif q.get("status") == "failed" and q.get("attempt", 0) >= 2: st[u] = "failed"
        else: st[u] = "pending"
    pend = [u for u in units if st[u] == "pending"]
    stop = (ROOT / "STOP").exists()
    mem = int([l for l in open("/proc/meminfo") if l.startswith("MemAvailable")][0].split()[1]) // 1048576
    free = shutil.disk_usage("/data").free // 2**30
    while pend and not stop and thr_used + c["threads"] <= c["vcpu"] and mem >= c["min_mem_gb"] and free >= c["min_free_gb"]:
        th = TH_UNIT.get(pend[0]) or c["threads"]
        if thr_used + th > c["vcpu"]: break
        u = pend.pop(0); lf = open(ROOT / "logs" / f"{u}.log", "a")
        p = subprocess.Popen([PY, "-I", str(SESS), u, "--threads", str(th), "--root", str(ROOT)], stdout=lf, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, cwd=str(ROOT))
        procs[u] = (p, th, time.time()); st[u] = "running"; thr_used += th; launched_here += 1
        mem -= 3                                           # do not start a burst on one memory reading
    n = {k: sum(v == k for v in st.values()) for k in ("done", "failed", "running", "pending")}
    rec = [w for t, w in finished_times if t > time.time() - 3 * 3600]; recent = [t for t, w in finished_times if t > time.time() - 3 * 3600]
    if len(recent) >= 3: rate = len(recent) / (min(3 * 3600, time.time() - min(recent) + 1) / 3600)       # sessions per hour, last 3 h
    elif finished_times and n["running"]: rate = n["running"] / (sum(w for _, w in finished_times) / len(finished_times) / 3600)
    else: rate = None
    left = n["pending"] + 0.5 * n["running"]
    eta = (datetime.now(IST) + timedelta(hours=left / rate)).strftime("%a %d %b %H:%M IST") if rate else "unknown (no session finished yet)"
    walls = sorted(w for _, w in finished_times if w > 0)
    txt = (f"B2 status at {now_ist()}\n done {n['done']} | failed {n['failed']} | running {n['running']} | pending {n['pending']} | of {len(units)}\n"
           f" threads in use {thr_used} of cap {c['vcpu']} (new jobs at {c['threads']} threads) | MemAvailable {mem} GB | /data free {free} GB\n"
           f" throughput {rate:.1f} sessions/h | ETA {eta}\n" if rate else
           f"B2 status at {now_ist()}\n done {n['done']} | failed {n['failed']} | running {n['running']} | pending {n['pending']} | of {len(units)}\n"
           f" threads in use {thr_used} of cap {c['vcpu']} (new jobs at {c['threads']} threads) | MemAvailable {mem} GB | /data free {free} GB\n ETA {eta}\n")
    if walls: txt += f" session wall time median {walls[len(walls) // 2] / 60:.0f} min (n {len(walls)})\n"
    if stop: txt += " STOP file present: no new jobs\n"
    fl = [u for u in units if st[u] == "failed"]
    if fl: txt += " failed after retry: " + " ".join(fl) + "\n"
    (ROOT / "STATUS.txt").write_text(txt)
    json.dump(dict(time=now_ist(), counts=n, threads_in_use=thr_used, cap=c, rate_per_h=rate, eta=eta, failed=fl, session_code=sess_sha), open(ROOT / "status.json", "w"), indent=1)
    if n["running"] == 0 and (n["pending"] == 0 or stop):
        say("finished: " + json.dumps(n)); (ROOT / "DONE").write_text(txt) if n["pending"] == 0 else None; break
    time.sleep(20)

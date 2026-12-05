#!/usr/bin/env python3
"""AFS1 driver and watchdog, FROZEN_CRITERIA.md section 9. Run as:
    caffeinate -i nice -n 17 python3 -B driver.py [--maxw 6] [--hours 10] [--only pysr,enum,structure]
At most MAXW single-threaded workers. Every 60 s: memory_pressure | tail -1, sysctl -n vm.swapusage, free disk
(df -k . free blocks x 1024 / 1e9). Starts or resumes workers only at >= 35 % free memory. Pauses (SIGTERM to every
worker) if free memory < 20 %, or swap has grown > 2 GB since the workers (re)started, or free disk < 157 GB; resumes
after >= 40 % free memory for five consecutive minutes with disk >= 157 GB. The first PySR worker is measured before
the rest start; above 2 GB resident the pool drops to 3 workers. Every pause is logged in runs/pauses.jsonl.
No network. A hit is a description of data, not a theory. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, re, signal, subprocess, sys, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); WORK = os.path.join(HERE, "work")
PY = sys.executable; ENV = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
                                 JULIA_NUM_THREADS="1", PYTHON_JULIACALL_THREADS="1", PYTHON_JULIAPKG_OFFLINE="yes", PYTHONDONTWRITEBYTECODE="1")
NCH = 150
def tasks(only):
    T = []
    if "pysr" in only:
        for tag in ("P1N0", "P1N1", "P2N0", "P2N1"):
            for s in (1, 2): T.append(("pysr", f"planted_{tag}_W3_canonical_s{s}", ["pysr_engine.py", "run", "planted", tag, "W3", "canonical", str(s)]))
    if "structure" in only:
        for m in ("P1N0", "scrambled", "real"):
            for f in ("canonical", "alt"): T.append(("structure", f"{m}_{f}", ["structure.py", m, f]))
    if "pysr" in only:
        for mode in ("scrambled", "real"):
            for wr in ("W3", "W0"):
                for f in ("canonical", "alt"):
                    for s in (1, 2, 3): T.append(("pysr", f"{mode}_-_{wr}_{f}_s{s}", ["pysr_engine.py", "run", mode, "-", wr, f, str(s)]))
    if "enum" in only:
        for f, m in (("canonical", "P1N0"), ("canonical", "P1N1"), ("canonical", "scrambled"), ("alt", "scrambled"), ("canonical", "real"), ("alt", "real")):
            for k in range(NCH): T.append(("enum", f"{f}_{m}_{k}", ["enum_engine.py", "chunk", f, m, str(k)]))
    return T
def toy_tasks():
    d = os.path.join(WORK, "smoke", "driver"); os.makedirs(d, exist_ok=True)
    return [("toy", f"toy{i}", ["-c", f"import time,signal,sys; signal.signal(signal.SIGTERM, lambda *a: sys.exit(75)); time.sleep(40); open({os.path.join(d, f'toy{i}.done')!r}, 'w').write('1')"]) for i in range(8)]
def done(t):
    kind, name, _ = t
    if kind == "toy": return os.path.exists(os.path.join(WORK, "smoke", "driver", name + ".done"))
    if kind == "pysr": return os.path.exists(os.path.join(RUNS, "pysr", name, "DONE"))
    if kind == "structure": return os.path.exists(os.path.join(RUNS, "structure", name + ".json"))
    f, m, k = name.split("_"); return os.path.exists(os.path.join(WORK, "enum", f"{f}_{m}", f"chunk_{int(k):04d}.json"))

def mem_free():
    o = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    return float(re.search(r"(\d+)%", o).group(1))
def swap_used_gb():
    o = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    return float(re.search(r"used = ([\d.]+)M", o).group(1)) / 1024.0
def disk_free_gb():
    o = subprocess.run(["df", "-k", HERE], capture_output=True, text=True).stdout.strip().splitlines()[-1].split()
    return int(o[3]) * 1024 / 1e9
def rss_gb(pid):
    o = subprocess.run(["ps", "-o", "rss=", "-p", str(pid)], capture_output=True, text=True).stdout.strip()
    return int(o) * 1024 / 1e9 if o else 0.0

def main():
    a = sys.argv[1:]; maxw = int(a[a.index("--maxw") + 1]) if "--maxw" in a else 6; hours = float(a[a.index("--hours") + 1]) if "--hours" in a else 10.0
    only = a[a.index("--only") + 1].split(",") if "--only" in a else ["pysr", "enum", "structure"]
    global RUNS
    if "--toy" in a: RUNS = os.path.join(WORK, "smoke", "driver_runs")
    os.makedirs(RUNS, exist_ok=True); LOG = open(os.path.join(RUNS, "driver.log"), "a"); PZ = os.path.join(RUNS, "pauses.jsonl")
    def say(*m): LOG.write(time.strftime("%m-%d %H:%M:%S ") + " ".join(map(str, m)) + "\n"); LOG.flush()
    SF = float(os.environ.get("AFS1_START_FREE", 35)) if "--toy" in a else 35.0; RF = float(os.environ.get("AFS1_RESUME_FREE", 40)) if "--toy" in a else 40.0
    T = [(k, n, tuple(c)) for k, n, c in (toy_tasks() if "--toy" in a else tasks(only))]; W = {}; RES = float(os.environ.get("AFS1_RESUME_SECS", 300)); tick = 0; fr = dk = sw = 0.0; fails = {}; stop = dict(x=0); t_start = time.time(); paused = None; good_since = None
    measured = False; swap0 = None; last_watch = 0; maxrss = 0.0; cpu_secs = 0.0; started_at = {}
    signal.signal(signal.SIGTERM, lambda *_: stop.__setitem__("x", 1)); signal.signal(signal.SIGINT, lambda *_: stop.__setitem__("x", 1))
    def stop_all(why):
        for t, p in W.items():
            try: os.killpg(p.pid, signal.SIGTERM)
            except OSError: pass
        t0 = time.time()
        while time.time() - t0 < 60 and any(p.poll() is None for p in W.values()): time.sleep(1)
        for t, p in W.items():
            if p.poll() is None:
                try: os.killpg(p.pid, signal.SIGKILL)
                except OSError: pass
            p.wait()
        say("stopped all workers:", why); W.clear()
    say(f"driver start: maxw {maxw}, budget {hours} h, tasks {len(T)}, done already {sum(done(t) for t in T)}")
    while True:
        now = time.time()
        if stop["x"]: stop_all("driver SIGTERM"); say("exit 75"); return 75
        if now - t_start > hours * 3600:
            stop_all("wall budget reached"); nr = [t[1] for t in T if not done(t)]
            json.dump(dict(not_run=nr, at=time.strftime("%Y-%m-%d %H:%M:%S")), open(os.path.join(RUNS, "NOT_RUN.json"), "w"), indent=1); say("budget reached; not run:", len(nr)); return 2
        for t, p in list(W.items()):
            if p.poll() is not None:
                del W[t]; cpu_secs += now - started_at.pop(t, now)
                if done(t): say("done", t[1], "rc", p.returncode)
                else: fails[t] = fails.get(t, 0) + 1; say("exit without DONE", t[1], "rc", p.returncode, "try", fails[t])
        pend = [t for t in T if not done(t) and t not in W and fails.get(t, 0) < 3]
        if not pend and not W:
            bad = [t[1] for t in T if not done(t)]; say(f"finished: {len(T) - len(bad)} of {len(T)}; failed {bad}; worker wall-seconds {cpu_secs:.0f}"); return 1 if bad else 0
        if now - last_watch >= 60:
            last_watch = now; fr = mem_free(); sw = swap_used_gb(); dk = disk_free_gb(); tick += 1
            if os.environ.get("AFS1_TEST_PAUSE") and "--toy" in a and tick == 2: dk = 150.0   # smoke test only: a fake low-disk reading
            for t, p in W.items(): maxrss = max(maxrss, rss_gb(p.pid))
            say(f"watch: free {fr:.0f}%  swap {sw:.2f} GB  disk {dk:.1f} GB  workers {len(W)}  max rss {maxrss:.2f} GB  pending {len(pend)}")
            if W and (fr < 20 or (swap0 is not None and sw - swap0 > 2.0) or dk < 157.0):
                why = f"free {fr:.0f}% swap {sw:.2f} (base {swap0}) disk {dk:.1f}"; stop_all("PAUSE " + why); paused = now; good_since = None
                open(PZ, "a").write(json.dumps(dict(start=time.strftime("%Y-%m-%d %H:%M:%S"), why=why)) + "\n")
            if paused is not None:
                if fr >= RF and dk >= 157.0: good_since = good_since or now
                else: good_since = None
                if good_since and now - good_since >= RES:
                    open(PZ, "a").write(json.dumps(dict(end=time.strftime("%Y-%m-%d %H:%M:%S"), minutes=round((now - paused) / 60, 1))) + "\n")
                    say("RESUME after", round((now - paused) / 60, 1), "min"); paused = None; swap0 = None
            if not measured:
                for t, p in W.items():
                    if t[0] == "pysr" and now - started_at.get(t, now) > 240:
                        r = rss_gb(p.pid); measured = True; say(f"first PySR worker measured: {r:.2f} GB resident")
                        if r > 2.0: maxw = min(maxw, 3); say("above 2 GB: pool reduced to", maxw)
        if paused is None and pend and len(W) < maxw and fr >= SF and dk >= 157.0:
            limit = maxw if (measured or not any(t[0] == "pysr" for t in T)) else 1
            while pend and len(W) < limit:
                t = pend.pop(0); lg = open(os.path.join(RUNS, "workers.log"), "a")
                W[t] = subprocess.Popen([PY, "-B"] + list(t[2]), cwd=HERE, env=ENV, stdout=lg, stderr=subprocess.STDOUT, start_new_session=True)
                started_at[t] = time.time(); say("start", t[1])
                if swap0 is None: swap0 = sw
        time.sleep(5)

if __name__ == "__main__": sys.exit(main())

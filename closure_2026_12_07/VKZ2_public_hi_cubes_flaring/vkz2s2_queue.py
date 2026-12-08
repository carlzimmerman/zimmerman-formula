#!/usr/bin/env python3
"""VKZ2 stage 2 queue: mock fits (M2) then real pass-2 fits, niced subprocesses, at most 4 workers and at most 2 while
an RGR1 / CAN1 / FPP2 job is running (criteria P). Skips finished fits; waits for a galaxy's pass-1 file. Disk >= 20 GB.
  python3 -I vkz2s2_queue.py --cache DIR [--only mocks|real]
"""
import os, sys, time, shutil, subprocess, argparse

HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["UGC08550", "UGC01281", "UGC08286", "UGC04278", "NGC0891"]


def ps_state():
    try:
        out = subprocess.run(["ps", "-Ao", "command"], capture_output=True, text=True).stdout
    except Exception:
        return True, 99
    lines = out.splitlines()
    others = any(any(k in l for k in ("rgr1", "RGR1", "can1", "CAN1", "fpp2", "FPP2")) for l in lines)
    mine = sum(1 for l in lines if "vkz2s2_fit.py" in l and l.split() and os.path.basename(l.split()[0]).startswith("python"))
    return others, mine


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cache", required=True); ap.add_argument("--only", default="all"); ap.add_argument("--maxcap", type=int, default=4)
    a = ap.parse_args(); C = a.cache
    tasks = [(g, ["pass1"], f"{g}_pass1.npz") for g in ORDER]
    if a.only in ("all", "mocks"):
        for g in ORDER:
            for j in range(6):
                for P in ("A", "H"):
                    tasks.append((g, ["mock", "--planted", P, "--real", str(j)], f"{g}_mock{P}{j}.npz"))
    if a.only == "wide":                                                     # stage 3 S4
        tasks = [(g, ["pass1"], f"{g}_pass1.npz") for g in ORDER]
        for g in ORDER:
            for j in range(6):
                for P in ("A", "H"):
                    tasks.append((g, ["wide", "--planted", P, "--real", str(j)], f"{g}_wide{P}{j}.npz"))
    if a.only in ("all", "real"):
        for g in ORDER:
            tasks.append((g, ["pass2"], f"{g}_pass2.npz"))
    running = []
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    while tasks or running:
        running = [(p, t) for (p, t) in running if p.poll() is None]
        others, mine = ps_state()
        cap = min(2 if others else 4, a.maxcap)
        free_gb = shutil.disk_usage(C).free / 1e9
        launched = False
        if free_gb >= 20 and mine < cap:
            for i, (g, args, out) in enumerate(tasks):
                if os.path.exists(os.path.join(C, "fits", out)):
                    tasks.pop(i); launched = True; break
                if args[0] != "pass1" and not os.path.exists(os.path.join(C, "fits", f"{g}_pass1.npz")):
                    continue
                psout = subprocess.run(["ps", "-Ao", "command"], capture_output=True, text=True).stdout
                if any(("vkz2s2_fit.py " + args[0]) in l and ("--gal " + g) in l and (args[0] != "mock" or ("--planted " + args[2] + " --real " + args[4]) in l)
                       for l in psout.splitlines() if l.split() and os.path.basename(l.split()[0]).startswith("python")):
                    continue
                log = open(os.path.join(C, "logs", out.replace(".npz", ".log")), "w")
                p = subprocess.Popen(["nice", "-n", "15", sys.executable, "-I", "-W", "ignore", os.path.join(HERE, "vkz2s2_fit.py")]
                                     + args + ["--cache", C, "--gal", g], stdout=log, stderr=subprocess.STDOUT, env=env)
                running.append((p, out)); tasks.pop(i); launched = True
                print(time.strftime("%H:%M:%S"), "start", out, "cap", cap, "running", len(running), "left", len(tasks), flush=True)
                break
        if not launched:
            time.sleep(20)
    print(time.strftime("%H:%M:%S"), "queue done", flush=True)


if __name__ == "__main__":
    main()

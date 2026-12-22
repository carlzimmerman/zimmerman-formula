#!/usr/bin/env python3
"""MBF9 batch: the job list of CANDIDATES section 3, run at most N at a time (default 3), each under nice -n 10 with
OMP_NUM_THREADS=1. A job whose run record exists is skipped. Usage: mbf9_batch.py <group> [N]
Groups: prep (L* relaxations), ms, ss, t30, checks, stream, mutate, all."""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable
sys.path.insert(0, HERE)
import mbf9_run as RUN  # noqa: E402
FOOT = ["canonical", "alt"]


def job(args, mutate=False):
    return dict(args=args, mutate=mutate)


def prep():
    J = []
    for sysn in ("Pal4", "Pal3"):
        for fo in FOOT:
            for which in ("efe", "iso"):
                J.append(job(f"--sys {sysn} --footing {fo} --screen Lstar --start relax --which {which}"))
            J.append(job(f"--sys {sysn} --footing {fo} --screen Lstar --start relax --which efe --relax_scale 10"))
    return J


def starts(sysn, scr, reading, long_only=False):
    dto = "--dtout 0.5" if sysn == "WB" else "--dtout 2"
    base = f"--sys {sysn} --screen {scr} --reading {reading} {dto}"
    L = []
    if long_only:
        L += ["--start slow --T 30", "--start form1 --T 30"]
        return [base + " " + x for x in L]
    L += ["--start hold", "--start rel --residual_R"]
    L += ["--start cof --R rtlaw", "--start cof --R rt"]
    if sysn != "WB":
        primary = "rtlaw" if scr == "bare" else "rt"
        L += [f"--start cof --R {primary} --pert p1", f"--start cof --R {primary} --pert p2"]
        if reading == "MS":
            L += [f"--start cofr --R {primary}"]
    L += ["--start slow --T 10", "--start form1 --T 10", "--start form2 --bracket i", "--start form2 --bracket ii"]
    return [base + " " + x for x in L]


def group(name):
    J = []
    systems = [("WB", "bare"), ("Pal4", "bare"), ("Pal4", "Lstar"), ("Pal3", "Lstar")]
    if name == "prep":
        return prep()
    if name in ("ms", "ss"):
        rd = name.upper()
        for sysn, scr in systems:
            for fo in FOOT:
                J += [job(s.replace("--sys", f"--footing {fo} --sys")) for s in starts(sysn, scr, rd)]
        for fo in FOOT:
            J.append(job(f"--sys Pal3 --footing {fo} --screen bare --reading {rd} --dtout 2 --start rel --residual_R"))
    if name == "t30":
        for sysn, scr in systems:
            for fo in FOOT:
                J += [job(s.replace("--sys", f"--footing {fo} --sys")) for s in starts(sysn, scr, "MS", True)]
    if name == "checks":
        J += [job("--sys Pal4 --footing canonical --screen bare --reading MS --dtout 2 --res lo --start rel"),
              job("--sys Pal4 --footing canonical --screen bare --reading MS --dtout 2 --res lo --start cof --R rtlaw"),
              job("--sys WB --footing canonical --screen bare --reading MS --dtout 0.5 --res lo --start rel"),
              job("--sys WB --footing canonical --screen bare --reading MS --dtout 0.5 --res lo --start cof --R rtlaw"),
              job("--sys WB --footing canonical --screen bare --reading MS --dtout 0.5 --rin_fac 0.15 --start rel"),
              job("--sys WB --footing canonical --screen bare --reading MS --dtout 0.5 --rin_fac 0.15 --start cof "
                  "--R rtlaw")]
    if name == "stream":
        for st in ("--start rel", "--start cof --R rtlaw"):
            J.append(job(f"--sys Pal4 --footing canonical --screen bare --reading SS --dtout 0.5 --stream --core pass "
                         f"--tend 0.6 {st}"))
    if name == "extra":
        J.append(job("--sys WB --footing canonical --screen bare --reading MS --dtout 0.5 --res lo --start form2 "
                     "--bracket ii"))
    if name == "mutate":
        for sysn, dto in (("WB", "0.5"), ("Pal4", "2")):
            for st in ("--start hold", "--start rel"):
                J.append(job(f"--sys {sysn} --footing canonical --screen bare --reading MS --dtout {dto} {st}", True))
    return J


def priority(j):
    """run order (wall time on a shared machine): controls and mutation; MS S-COF at the primary R; MS formation and
    slow-release starts; MS S-COF at the second R; MS perturbations and S-COF-R; convergence checks; SS; long ramps"""
    s = j["args"]
    if j["mutate"]:
        return 1
    if "--stream" in s or "--T 30" in s:
        return 9
    if "--res lo" in s or "--rin_fac" in s:
        if "--start form2" in s:
            return 3.35
        return 2 if ("--sys WB" in s and "--start cof" in s) else 6
    if "--reading SS" in s:
        if "--sys Pal4 --screen bare" in s and ("--start rel" in s or "--start cof --R rtlaw" in s) and "--pert" not in s:
            return 3.08 if "--footing canonical" in s else 7
        return 8
    if "--start rel" in s or "--start hold" in s:
        return 0
    bare = "--screen bare" in s
    if "--footing canonical" in s and "--sys Pal4" in s and "--pert p1" in s:
        return 2.9 if bare else 3.05
    if "--footing canonical" in s and "--sys Pal4" in s and bare and "--start cof --R rt" in s and "rtlaw" not in s:
        return 2.95
    if "--start cof --R" in s and "--pert" not in s:
        prim = (bare and "--R rtlaw" in s) or (not bare and "--R rt" in s and "--R rtlaw" not in s)
        if prim or (not bare and "--R rtlaw" in s):
            return 2
        return 3.3 if "--footing canonical" in s else 4
    canon = "--footing canonical" in s
    if "--start cofr" in s:
        return 4.5 if (canon and "--screen Lstar" in s and "--sys Pal4" in s) else 5
    if "--start slow" in s or "--start form" in s:
        if canon:
            return 3.1 if "--sys Pal3" in s else 3.0
        return 3.32 if ("--sys WB" in s and "--start form2" in s) else 3.6
    return 5


def live():
    """number of this lane's run processes alive (all of them are this lane's own: the path is unique to it)"""
    out = subprocess.run(["pgrep", "-f", "MBF9_cofalling_start/mbf9_run.py"], capture_output=True, text=True).stdout
    return len(out.split())


def limit(N):
    try:
        return int(open(os.path.join(HERE, "logs", "maxjobs")).read().strip())
    except (OSError, ValueError):
        return N


def main():
    name = sys.argv[1]
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    groups = ["prep", "ms", "ss", "t30", "checks", "stream", "mutate"] if name == "all" else name.split(",")
    J = []
    for g in groups:
        J += group(g)
    J.sort(key=priority)
    os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
    running = []
    t0 = time.time()
    for j in J:
        logname = j["args"].replace("--", "").replace(" ", "_") + ("_MUTATE" if j["mutate"] else "")
        logp = os.path.join(HERE, "logs", logname + ".log")
        if "relax" not in j["args"]:
            tag = RUN.tag_of(RUN.parser().parse_args(j["args"].split()))
            if os.path.exists(os.path.join(HERE, "runs", tag + ("_MUTATE1" if j["mutate"] else "") + ".json")):
                continue
        elif os.path.exists(logp) and "converged" in open(logp).read():
            continue
        ps = subprocess.run(["pgrep", "-f", "mbf9_run.py " + j["args"] + "$"], capture_output=True, text=True).stdout
        if ps.split():
            continue                                  # already running (launched by an earlier scheduler)
        while True:
            running = [p for p in running if p.poll() is None]
            if live() < min(limit(N), 3):
                break
            time.sleep(3)
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        if j["mutate"]:
            env["MBF9_MUTATE"] = "1"
        cmd = ["nice", "-n", "10", PY, os.path.join(HERE, "mbf9_run.py")] + j["args"].split()
        fh = open(logp, "w")
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=HERE)
        print(f"[{time.time() - t0:7.0f}s] pid {p.pid} start {logname}", flush=True)
        running.append(p)
    for p in running:
        p.wait()
    print(f"[{time.time() - t0:7.0f}s] batch {name} done", flush=True)


if __name__ == "__main__":
    main()

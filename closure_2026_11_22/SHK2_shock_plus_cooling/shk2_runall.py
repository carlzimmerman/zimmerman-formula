#!/usr/bin/env python3
"""SHK2 run driver (FROZEN_CRITERIA.md section 1 order). Runs shk2_fluid.py jobs, at most SHK2_PROCS (6) at once, each
under nice -n 19, with SHK1's S1 settings (equal zones, DTFAC 0.25, p 1.5). Usage:
    python3 -I -B shk2_runall.py STAGE [BEST_POINTS]       STAGE in s1, s2, s3 ; BEST_POINTS like "1:3,3:5" (stage s3)
Logs: run_<STAGE>.txt (one line per job: wall seconds, command, the run's JSON line). kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, time, subprocess
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
PROCS = int(os.environ.get("SHK2_PROCS", "6"))
GRID = [(c, n) for c in (0.3, 1.0, 3.0, 10.0) for n in (3, 5)]
FOOT = ("canonical", "alt")
KTH1 = json.load(open(os.path.join(HERE, "shk1_kth_S1_copy.json")))
BASEENV = dict(SHK1_ZGRID="equal", SHK1_DTFAC="0.25", SHK2_OUTD="runs")


def kth(fo, m, sup="S1"):
    if sup == "S2":
        return json.load(open(os.path.join(HERE, "shk1_kth_S2_copy.json")))[f"{fo}|{m:g}"]["k_th"]
    if m in (9.4, 10.45):
        return KTH1[f"{fo}|{m:g}"]["k_th"]
    return json.load(open(os.path.join(HERE, "shk2_kth_1150.json")))[f"{fo}|{m:g}"]["k_th"]


def job(arm, fo, m, cool=None, mask="all", NZ=400, extra=None, kv=None, cap=None):
    env = dict(BASEENV); env["SHK2_CPSI"] = "none" if cool is None else repr(float(cool[0]))
    if cool is not None:
        env["SHK2_NCOOL"] = str(cool[1]); env["SHK2_COOLMASK"] = mask
    if extra:
        env.update(extra)
    if cap:
        env["SHK2_CAP_S"] = str(cap)
    k = "nan" if arm == "base" else repr(kth(fo, m) if kv is None else kv)
    return (env, ["python3", "-I", "-B", "shk2_fluid.py", arm, fo, f"{m:g}", "1.5", k, str(NZ)])


def stage(name, best=None):
    J = []
    if name == "s1":
        J.append(({}, ["python3", "-I", "-B", "shk2_fluid.py", "ka"]))
        for fo in FOOT:
            for m in (9.4, 10.45, 11.5):
                J.append(job("base", fo, m))
        for fo in FOOT:
            for m in (9.4, 10.45):
                J.append(job("main", fo, m))                                   # C1 = SHK1 MAIN (MZ)
        J.append(job("main", "canonical", 9.4, cool=(1e6, 3)))                 # KA-COOL (b) continuity
        for c, n in GRID:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("main", fo, m, cool=(c, n)))
        for c, n in GRID:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("base", fo, m, cool=(c, n)))                  # C0
    elif name == "s2":
        for fo in FOOT:
            for m in (9.4, 10.45):
                for arm, mask in (("m1", "all"), ("main", "unswitched")):     # MU, MC at the reference point (1, 3)
                    J.append(job(arm, fo, m, cool=(1.0, 3), mask=mask))
        for fo in FOOT:
            J.append(job("main", fo, 11.5))                                    # C1 at 11.5
        for c, n in GRID:
            for fo in FOOT:
                J.append(job("main", fo, 11.5, cool=(c, n)))
        for c in (0.3, 1.0, 3.0, 10.0):
            for fo in FOOT:
                J.append(job("base", fo, 11.5, cool=(c, 3)))                   # C0 at 11.5, n = 3
    elif name == "s3":
        pts = [tuple(float(x) for x in p.split(":")) for p in best.split(",")]
        for c, n in pts:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    if (c, n) != (1.0, 3.0):
                        J.append(job("m1", fo, m, cool=(c, int(n))))
                        J.append(job("main", fo, m, cool=(c, int(n)), mask="unswitched"))
                    J.append(job("main", fo, m, cool=(c, int(n)), NZ=200))      # RES
                    lam = {9.4: "0.4496251698570734", 10.45: "0.6996441979480941"}[m]
                    J.append(job("main", fo, m, cool=(c, int(n)), kv=kth(fo, m, "S2"), cap=180,
                                 extra=dict(SHK1_LAMBDA_9p4="0.4496251698570734", SHK1_LAMBDA_10p45="0.6996441979480941", SHK2_OUTD="runs_S2")))
    elif name == "a3":                                                         # A3 (POST HOC): SHK1's pooled-payment arm pp + cooling + core
        pts = [tuple(float(x) for x in p.split(":")) for p in best.split(",")]
        for c, n in pts:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("pp", fo, m, cool=(c, int(n)), extra=dict(SHK2_COOLRMIN="0.3")))
    elif name == "a1x":                                                        # A1 (POST HOC): 11.5 core MAIN; C1 canonical 11.5 with a 900 s cap
        J.append(job("main", "canonical", 11.5, cap=900, extra=dict(SHK2_OUTD="runs_cap900")))
        pts = [tuple(float(x) for x in p.split(":")) for p in best.split(",")]
        for c, n in pts:
            for fo in FOOT:
                J.append(job("main", fo, 11.5, cool=(c, int(n)), extra=dict(SHK2_COOLRMIN="0.3")))
    elif name in ("a1m", "a1c"):                                               # A1 split: MAIN only / C0 only
        pts = [tuple(float(x) for x in p.split(":")) for p in best.split(",")]
        for c, n in pts:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("main" if name == "a1m" else "base", fo, m, cool=(c, int(n)), extra=dict(SHK2_COOLRMIN="0.3")))
    elif name == "a1":                                                         # AMENDMENTS A1 (POST HOC, reported): core diagnostic
        pts = [tuple(float(x) for x in p.split(":")) for p in best.split(",")]
        for c, n in pts:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("main", fo, m, cool=(c, int(n)), extra=dict(SHK2_COOLRMIN="0.3")))
        for c, n in pts:
            for fo in FOOT:
                for m in (9.4, 10.45):
                    J.append(job("base", fo, m, cool=(c, int(n)), extra=dict(SHK2_COOLRMIN="0.3")))
    log = open(os.path.join(HERE, f"run_{name}.txt"), "a")
    log.write(f"# stage {name} start {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}, {len(J)} jobs, {PROCS} at once\n"); log.flush()

    def one(e_c):
        env, cmd = e_c
        full = dict(os.environ); full.update(env)
        t = time.time()
        p = subprocess.run(["nice", "-n", "19"] + cmd, cwd=HERE, env=full, capture_output=True, text=True)
        dt = time.time() - t
        envs = " ".join(f"{k}={v}" for k, v in env.items())
        line = f"{dt:8.1f} s | {envs} nice -n 19 {' '.join(cmd)} | rc {p.returncode} | {p.stdout.strip().splitlines()[-1] if p.stdout.strip() else ''} {p.stderr.strip()[-300:] if p.returncode else ''}"
        log.write(line + "\n"); log.flush()
        return line
    T = time.time()
    with ThreadPoolExecutor(PROCS) as ex:
        for ln in ex.map(one, J):
            pass
    log.write(f"# stage {name} end {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}, wall {time.time() - T:.0f} s\n"); log.close()


if __name__ == "__main__":
    stage(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)

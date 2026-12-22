#!/usr/bin/env python3
"""LDR1 addendum A4: the programs of LDR1 and LDR2 that use simulated halos, run unchanged but for the sky area (WFI2's 3833 square degrees is too large) and the folder they write to. Real fits do not depend on the area and are kept once.
python3 -W ignore -B ldr1_a4.py all | step <area> <program> [arguments] | read -> tmp/a4_<area>/, ldr1_a4.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, pickle, shutil, subprocess, sys, time; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
L1 = os.path.dirname(os.path.abspath(__file__)); Z = os.path.dirname(L1); L2 = os.path.join(Z, "LDR2_central_speed_fresh_sky"); AREAS = ("2650", "3000"); OLD = "3833"; T = os.path.join(L1, "tmp"); AD = lambda a: os.path.join(T, f"a4_{a}"); KEEP = os.path.join(T, "a4_need")
def once(need, row):
    """a real fit, kept on disk under its row and its place in the row"""
    n = [0]
    def f(*a, **k):
        p = os.path.join(KEEP, f"{row}_{n[0]}.pkl"); n[0] += 1
        if not os.path.exists(p): r = need(*a, **k); pickle.dump(r, open(p + ".part", "wb"), 4); os.replace(p + ".part", p)
        return pickle.load(open(p, "rb"))
    return f
FLOOR = {"2650": 9.225, "3000": 9.323}      # simulation's scale; the same 9.2 on DESI's scale that 9.5 was at 3833 (first run kept 9.5: ldr1_a4_first_run.out, DEPARTURES D11)
def lower(W, area):
    """the simulation loaded down to the same DESI star mass as at the old area, hosts of the frozen ladder too"""
    s = open(W.__file__).read(); a, b, c, d = (s.index(x) for x in ("def simcat():", "def scales(", "def mock(", "def cached(")); f, m = s[a:b], s[c:d]; assert f.count("10 ** 9.5") == 1 and m.count("lm >= 10.35") == 1; exec(f.replace("10 ** 9.5", f"10 ** {FLOOR[area]}") + m.replace("lm >= 10.35", "lm >= 9.95"), W.__dict__)
def step(area, prog, args):
    sys.path[:0] = [L1, L2, os.path.join(Z, "WFI2_same_average_company")]; import wfi2_lib; wfi2_lib.AREA = float(area); area == OLD or lower(wfi2_lib, area); d = AD(area); os.makedirs(os.path.join(d, "real"), exist_ok=True); os.makedirs(KEEP, exist_ok=True); path = os.path.join(L2 if prog.startswith("ldr2") else L1, prog + ".py"); s = open(path).read(); G = dict(__name__="__main__", __file__=path, D_=d, once=once)
    def sub(o, n, c=1): nonlocal s; assert s.count(o) >= c, (prog, o); s = s.replace(o, n)
    if prog in ("ldr1_rival", "ldr1_fair", "ldr1_real"): sub('TMP = os.path.join(HL, "tmp")', "TMP = D_")
    if prog == "ldr1_real": sub("ROWS = {", f"need = once(need, {args[0].replace(' ', '_')!r}); ROWS = {{")
    if prog == "ldr1_fair": sub("os.path.join(HL, ", "os.path.join(D_, ", 2)
    if prog == "ldr1_read": sub("H = os.path.dirname(os.path.abspath(__file__))", "H = D_"); sub('"tmp", "real"', '"real"')
    if prog in ("ldr2_sim", "ldr2_halos", "ldr2_simlone"): sub("from ldr2_core import *", "from ldr2_core import *; T2 = D_")
    if prog == "ldr2_halos": sub('os.path.join(HL, "tmp", f"fair_{x}.npz")', 'os.path.join(D_, f"fair_{x}.npz")')
    if prog == "ldr2_lonesize": sub("from ldr2_simlone import *", "from ldr2_simlone import *; T2 = D_")
    if prog in ("ldr2_simlone", "ldr2_lonesize"): sub("os.path.join(H2, ", "os.path.join(D_, ")
    sys.argv = [path] + args; exec(compile(s, path, "exec"), G)
def run(jobs, n=5):
    from concurrent.futures import ThreadPoolExecutor
    def one(j):
        t = time.time(); r = subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__), "step"] + [str(x) for x in j], capture_output=True, text=True); print(f"{time.time() - t:5.0f} s  {'ok ' if r.returncode == 0 else 'BAD'} {' '.join(map(str, j))}" + ("" if r.returncode == 0 else "\n" + r.stderr[-1500:]), flush=True); return r.returncode == 0
    with ThreadPoolExecutor(n) as e: ok = list(e.map(one, jobs))
    if not all(ok): sys.exit("a step failed")
def rows(): return [json.load(open(os.path.join(T, "real", f)))["row"] for f in sorted(os.listdir(os.path.join(T, "real")))]
def everything():
    for a in AREAS + (OLD,):
        os.makedirs(AD(a), exist_ok=True)
        for f in ("ka2.json", "weigh.json", "fair_real.json"): shutil.copy(os.path.join(T, f), AD(a))
        for f in ["ka.json"] + [f"ls_{i}_real.json" for i in ("0.5", "0.7", "1.0")] + [f"lone_{x}_both{i}.json" for x in ("canonical", "alt") for i in ("0.5", "0.7", "1.0")]: shutil.copy(os.path.join(L2, "tmp", f), AD(a))
    run([(OLD, "ldr1_rival"), (OLD, "ldr1_fair", "sim", 0), (OLD, "ldr2_sim", 0), (OLD, "ldr2_simlone", "sim", 1, "1.0")] + [(a, "ldr1_rival") for a in AREAS] + [(a, "ldr1_fair", "sim", x) + n for a in AREAS for n in ((), ("0.1",), ("0.2",)) for x in range(3)] + [(a, "ldr2_sim", x) for a in AREAS for x in range(3)] + [(a, "ldr2_simlone", "sim", x, i) for a in AREAS for x in range(3) for i in ("0.5", "0.7", "1.0")], 4)
    run([(OLD, "ldr1_real", r) for r in rows()], 5)
    run([(a, "ldr1_real", r) for a in AREAS for r in rows()] + [(a, "ldr1_fair", w) for a in AREAS for w in ("fit", "fitnoveto")] + [(a, "ldr1_fair", "fit", 0, n) for a in AREAS for n in ("0.1", "0.2")] + [(a, "ldr2_halos", f, h) + s for a in AREAS for f, h in (("canonical", "sorted"), ("canonical", "noisy"), ("canonical", "blind"), ("alt", "sorted")) for s in ((), ("sdss",))] + [(a, "ldr2_simlone", "fit", i, h) for a in AREAS for i in ("0.5", "0.7", "1.0") for h in ("sorted", "noisy", "blind")] + [(a, "ldr2_lonesize", i, "sim") for a in AREAS for i in ("0.5", "0.7", "1.0")], 5)
    run([(a, "ldr1_read") for a in AREAS + (OLD,)] + [(a, "ldr1_fair", "join") for a in AREAS] + [(a, p, "join") for a in AREAS for p in ("ldr2_simlone", "ldr2_lonesize")], 4)
if __name__ == "__main__":
    if sys.argv[1] == "step": step(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif sys.argv[1] == "all": everything()

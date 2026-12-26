"""TRN1 part 2: galaxies whose halo spins, run forward under the theory (FDS1's program with lines that write out what turns). python3 -B trn1_runs.py [workers]
Each run is kept in _external_data/trn1/runs and never made twice. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, subprocess, sys, time; import numpy as np
from multiprocessing.pool import ThreadPool
H = os.path.dirname(os.path.abspath(__file__)); X = os.path.abspath(H + "/../../_external_data"); E = X + "/trn1"; SET = "/runs2" if "settled" in sys.argv else "/runs"; os.makedirs(E + SET, exist_ok=True)   # settled: the same runs again with the lines of D5
sys.path.insert(0, H + "/../../closure_2026_12_24/HTG1_gas_keeps_the_charge_warm"); sys.dont_write_bytecode = True; import htg1 as T
A0 = {"canonical": "a0=9.3603e-11", "alt": "a0=1.1312e-10"}; MB = (3e9, 3e10)
def disc(M): f = T.share(M, 0); return f, 3. * ((1 - f) * M / 1e10) ** .3, T.rhi(M, f) / 3, 1.2 * T.rhi(M, f)   # gas share, length of the stars, of the gas, last ring: HTG1's usual disc
def matter(M):
    """rings and layers: stars and gas exponential, stars a tenth of their length thick, gas 0.15 kpc (sech^2)"""
    n = E + "/matter_%g.txt" % M
    if os.path.exists(n): return n
    f, hs, hg, L = disc(M); Rc = (np.arange(400) + .5) * (10 * max(hs, hg) / 400); u = (np.arange(24) + .5) / 24; o = []
    for m, h, z0 in (((1 - f) * M, hs, .1 * hs), (f * M, hg, .15)):
        w = Rc * np.exp(-Rc / h); w *= m / w.sum(); o += [(R, z0 * np.arctanh(q), a / 24) for R, a in zip(Rc, w) for q in u]
    open(n + ".p", "w").write("".join("%.6g %.6g %.8g\n" % x for x in o)); os.rename(n + ".p", n); return n
def shells(f, M):
    n = E + "/shells_%s_%g.txt" % (f, M)
    if not os.path.exists(n): subprocess.run([X + "/fds1/halo", "mb=%.6e" % M, "n=6000", "loose=0", "own=2", "k=500", "q=.15", "wb=900", A0[f], "rat=20", "aa=1", "tg=3", "tau=1.5", "prof=" + n + ".p", "tend=3"], stdout=subprocess.DEVNULL, check=True); os.rename(n + ".p", n)
    return n
def job(name, f, args): return name, ["nice", "-n", "8", E + ("/flat2" if SET == "/runs2" else "/flat"), A0[f], "rat=20", "tg=3", "tau=1.5"] + args
def jobs():
    J = [job("mw_%s_1" % f, f, ["matter=" + X + "/fds1/matter.txt", "shells=" + X + "/fds1/shells_%s_20_1_3_1.5_3.txt" % f, "nc=60000", "spin=1", "rl=20"]) for f in A0]
    for M in MB:
        g = ["hr=.2", "hz=.12"] if M < 1e10 else ["hr=.3", "hz=.2"]
        J += [job("m%g_%s_%g" % (M, f, s), f, ["matter=" + matter(M), "shells=" + shells(f, M), "nc=60000", "spin=%g" % s, "rl=%.3f" % disc(M)[3]] + g) for f in A0 for s in (0, .3, .6, 1)]
    return J
def one(j):
    n = E + SET + "/" + j[0] + ".out"
    if os.path.exists(n): return
    t = time.time(); p = subprocess.run(j[1], capture_output=True, text=True, env=dict(os.environ, VECLIB_MAXIMUM_THREADS="1"))
    if "TURN" in p.stdout: open(n, "w").write(p.stdout)
    print("%5.0f s %s %s" % (time.time() - t, j[0], "" if "TURN" in p.stdout else "NOTHING " + p.stdout[-200:]), flush=True)
if __name__ == "__main__":
    for M in MB: print("%g Msun: gas share %.2f, stars %.2f kpc, gas %.2f kpc, last ring %.1f kpc" % ((M,) + disc(M)), flush=True)
    J = [j for j in jobs() if SET == "/runs" or j[0][0] == "m" and j[0][:2] != "mw" and not j[0].endswith("_0")]; ThreadPool(int(sys.argv[1]) if len(sys.argv) > 1 else 5).map(one, J, 1); print("DONE", flush=True)

"""HOP1 part B: SDR1's 26 satellites when each halo has a push of its own (FROZEN_CRITERIA.md section 4). Host, list, orbits and bodies at rest are SDR1's, imported and unchanged.
python3 -B hop1_sat.py check [sabotage] | run <foot> <row> <procs>. One line a run in _external_data/hop1/sat_<foot>_<row>.jsonl; goes on where it stopped. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED"""
import sys, os, json, struct, subprocess, tempfile, time; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../SDR1_satellites_under_the_drag"); E = HERE + "/../../_external_data/hop1"; BIN = E + "/sim"
import sdr1_orbits as o, sdr1_body as b
from sdr1_body import G, CM, D0, A0, EPS
ROWS = dict(main={}, seed2=dict(seed=2), f_Mb8=dict(Mb=8e10, N=2000), g_half=dict(half=1, N=2000), h_light=dict(light=1, N=1000), i_K333=dict(K=333., N=2000), main2000=dict(N=2000), letter=dict(push=1., N=2000), keep=dict(N=2000, keep=1.), fine=dict(N=8000, fine=2., seed=3), poorhost=dict(N=2000, uh=0.))
def build(): subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIN, HERE + "/hop1_sim.c", "-lm"], check=True)
def latest(z, H, qK, K):
    """SDR1's arrival that has met less, with the depth of the host's push along it as twelfth column"""
    B = []
    for k in (0., qK):
        P = o.arrival(o.follow(z["X"], z["V"], H, k), H)
        if isinstance(P, str): return None
        if P is not None: B.append((o.met(P, H, K), k, P))
    m, k, P = min(B, key=lambda q: q[0]); y = np.concatenate([np.cumsum((.5 * (H.gc[1:] + H.gc[:-1]) * np.diff(H.r))[::-1])[::-1], [0]]); r = np.linalg.norm(P[::-1, 1:4], axis=1)
    return np.c_[o.table(P, H, k), np.interp(r, H.r, y)], m, P[-1, 0] * o.TU
def body(Ms, Rh, sig, tab, foot, K=500., q=.15, N=5000, ns=1500, seed=1, a=None, light=0, push=0., uh=0., u0=None, keep=0., fine=1.):
    """SDR1's body and header, word for word where it can be, with marks and purses"""
    a = a or Rh; np.random.seed(seed); rh = 1.3048 * a; a0s = A0[foot] if light else b.gift(Ms, a, sig); B = b.body(Ms, a, a0s, 0. if light else 3.); r, Mc, g, re, s2, nu = B; e = np.argmax(Mc >= Mc[-1]) + 1
    m = Mc[-1] / N; rc = np.interp((np.arange(N) + .5) / N * Mc[-1], Mc[:e], r[:e]); C = np.c_[b.ball(rc, 0), np.zeros((N, 3))]
    u = np.random.rand(ns) * .985; rs = a / np.sqrt(u ** (-2 / 3) - 1); S = np.c_[b.ball(rs, 0), np.random.randn(ns, 3) * np.sqrt(np.interp(rs, r, s2))[:, None]]
    rr = min(rh, re); vc = np.sqrt(rr * np.interp(rr, r, g)); dt = min(.04 * rr / vc, .3 * rr / 250) / fine; Rb = 1.1 * re; u0 = 1.1 * np.sqrt(G * Ms * a0s) if u0 is None else u0
    H = [m, K * CM * 200, q, a0s, D0, EPS, Ms, a, rh, Rb, 3 * Rb, dt, re, 0., Rh, push, 0., u0, uh, keep] + [0.] * 4; fd, p = tempfile.mkstemp(prefix="hop1_"); os.close(fd)
    with open(p, "wb") as f: f.write(struct.pack("3i", N, ns, len(tab)) + np.array(H).tobytes() + C.tobytes() + S.tobytes() + np.ascontiguousarray(tab).tobytes())
    out = subprocess.run(["nice", "-n", "10", BIN, p, str(seed)], capture_output=True, text=True).stdout.split(); os.remove(p); d = dict(zip("t size sig Min own touch dv off thalf tsize bp be steps over taken least".split(), map(float, out)))
    d.update(a0s=a0s, re=re, Mc=Mc[-1], start=float(b.spread(B, a)), T=tab[-1, 0], u0=u0, vesc=float(np.sqrt(2 * G * (Mc[-1] + Ms) / re))); return d
def one(j):
    z, foot, name = j; w = dict(ROWS[name]); Mb = w.pop("Mb", 6.6e10); H = o.Host(foot, Mb); K = w.get("K", 500.); a = z["Rh"] / 2 if w.pop("half", 0) else z["Rh"]; t = latest(z, H, .15 * K, K)
    if t is None: r = dict(broken=False, kind="not touched")
    else:
        w.setdefault("uh", 1.1 * np.sqrt(G * Mb * A0[foot])); t0 = time.time(); r = body(z["Ms"], z["Rh"], z["sig"], t[0], foot, a=a, **w); r.update(met=t[1], gyr=t[2], sec=time.time() - t0, broken=bool(b.broken(r, r["start"] if w.get("light") else z["sig"])))
    r["name"] = z["name"]; r = {k: float("%.5g" % v) if isinstance(v, float) else v for k, v in r.items()}
    with open(E + "/sat_%s_%s.jsonl" % (foot, name), "a") as f: f.write(json.dumps(r) + "\n")
    return r
def job(foot, name, procs):
    F = E + "/sat_%s_%s.jsonl" % (foot, name); done = {json.loads(l)["name"] for l in open(F)} if os.path.exists(F) else set()
    with Pool(procs) as p: [None for _ in p.imap_unordered(one, [(z, foot, name) for z in o.satellites() if z["name"] not in done])]
def test(j):
    kind, z = j; H = o.Host("canonical"); t = latest(z, H, 75., 500.)
    if t is None: return None
    q = t[0].copy()
    if kind == "d": q[:, 5:8] = 0; r = body(z["Ms"], z["Rh"], z["sig"], q, "canonical", K=0., N=2000)
    if kind == "e": q[:, 1] = 0; q[:, 5:11] = 0; r = body(z["Ms"], z["Rh"], z["sig"], q, "canonical", N=2000)
    if kind == "b": r = body(z["Ms"], z["Rh"], z["sig"], q, "canonical", N=2000, uh=9e9)
    if kind == "s": r = body(z["Ms"], z["Rh"], z["sig"], q, "canonical", N=2000, push=1., uh=1.1 * np.sqrt(G * 6.6e10 * A0["canonical"]))
    return kind, z["name"], r, z["sig"], t[2], bool(b.broken(r, z["sig"]))
def check(sab):
    build(); Z = o.satellites(); L, ok = [], True
    if sab: J = [("s", z) for z in [z for z in Z if np.linalg.norm(z["X"]) < o.Host("canonical").edge][:4]]
    else: J = [(k, z) for k in "de" for z in Z[:4]] + [("b", z) for z in Z[:2]]
    with Pool(5) as p: R = [r for r in p.map(test, J, 1) if r]
    for k, n, r, s, gy, br in R:
        if k in "de": g = abs(r["size"] - 1) < .15 and abs(r["sig"] / s - 1) < .1; T = "(%s) %s, %s: size %.2f, spread %.2f of the start after %.2f Gyr" % (k, "nothing met" if k == "d" else "alone and at rest, its own charge meeting itself", n, r["size"], r["sig"] / s, gy)
        if k == "b": g = r["bp"] < 1e-9 and r["be"] < 1e-9; T = "(d) books of every touch and going over, %s: momentum %.1e, energy with purses %.1e; gone over %.2f" % (n, r["bp"], r["be"], r["over"])
        if k == "s": g = not br; T = "SABOTAGE, the host's push on its own charge, %s: size %.2f, spread %.2f, charge left %.2f: %s" % (n, r["size"], r["sig"] / s, r["own"], "broken" if br else "holds")
        ok &= bool(g); L.append(("PASS  " if g else "FAULT ") + T); print(L[-1])
    ref = sab and all(r[5] for r in R); L.append(("REFUSED" if ref else "NOT REFUSED") if sab else "ALL PASS" if ok else "FAULT"); print(L[-1])
    open(HERE + ("/check_sat_SABOTAGE.out" if sab else "/check_sat.out"), "w").write("\n".join(L) + "\nHOP1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled\n"); sys.exit(1 if (ref if sab else not ok) else 0)
if __name__ == "__main__":
    c = sys.argv[1:]; os.makedirs(E, exist_ok=True)
    if c[0] == "check": check(len(c) > 1)
    if c[0] == "run": build() if not os.path.exists(BIN) else None; [job(f, r, int(c[3])) for r in c[2].split(",") for f in c[1].split(",")]

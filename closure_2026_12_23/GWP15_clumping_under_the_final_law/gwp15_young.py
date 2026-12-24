"""GWP15: young halos under the final law (FROZEN_CRITERIA.md section 2), GWP14's own cluster program and law. nice python3 -u -W ignore -B gwp15_young.py N -> _external_data/gwp15/young.json (cold and ordinary pull over a0 at 28 radii from 0.03 to 5 r200c).
Every halo is brought to one size: lengths, speeds and pulls times lam, masses times lam^3, times and densities untouched, so a0 and w_b times lam and the same rate of meetings. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + "/../.."); sys.path.insert(0, ROOT + "/closure_2026_12_23/GWP14_drag_and_breaking"); sys.dont_write_bytecode = True
import numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed
BIG = ROOT + "/_external_data/gwp15"; XR = np.geomspace(.03, 5., 28); MS = (1e10, 1e11, 3e11, 1e12, 3e12, 1e13, 3e13, 1e14); FIVE = (1e11, 1e12, 3e12, 1e13, 3e13); ZR = (2.2, 3.0, 4.4)
SETS = dict(main={}, fast=dict(e=.2), slow=dict(e=.4), calm=dict(wb=1e6), wide=dict(R2=1000.), seed=dict(seed=2), fine=dict(nodes=1.5))   # wide: ordinary matter joins at 2 r200c; calm: nothing ever breaks free
def body(M, z, R2):
    """M200c in Msun at z, brought to r200c = R2 kpc: FRZ1's gas (core .1 r200c) inside, an NFW share outside, laid out to the 2000 kpc where the program takes falling ordinary shells into the body"""
    import gwp14_lib as L; T = L.T; Hz = T.Hof(1 / (1 + z)); rc = 3 * Hz ** 2 / (8 * math.pi * T.G); r2 = (3 * M / (4 * math.pi * 200 * rc)) ** (1 / 3); c = max(10.14 * (M * 1.2 * .674 / 2e12) ** -.081 / (1 + z) ** 1.01 / 1.05, 1.5); nf = lambda x: np.log(1 + x) - x / (1 + x)
    lam = R2 / r2; Mp = M * lam ** 3; fb = 1 / 6.41; core = .1 * R2; gb = lambda x: x / core - np.arctan(x / core); r = np.unique(np.round(np.concatenate([np.geomspace(8, R2, 18), np.geomspace(R2, 2000., 6)]), 3))
    m = np.where(r <= R2, fb * Mp * gb(np.minimum(r, R2)) / gb(R2), fb * Mp * nf(c * r / R2) / nf(c)); return dict(name="hz", z=z, Mt=float(m[-1]), r=r.tolist(), m=m.tolist()), r2, lam
def one(a):
    name, f, M, z, born = a; o_ = SETS[name]; R2 = o_.get("R2", 1500.); import gwp14_lib as L; T = L.T; B, r2, lam = body(M, z, R2); nm = "y%g_%g_%g" % (M, z, R2); T.BODY[nm] = B; T.RAD = XR * R2; ff = "%s_%g_%g_%g" % (f, M, z, R2); T.A0[ff] = T.A0[f] * lam
    for q in (L.S, L.W7):
        if ff not in q.VS: q.VS[ff] = q.VS[f] * lam
    LL = L.S.L; f0 = getattr(LL, "_c0", LL.cluster); LL._c0 = f0; LL.cluster = lambda *q, **k: f0(*q, **{**k, "span": .25}); c0 = getattr(LL, "_call0", LL.call); LL._call0 = c0; KEEP = {}
    def call(par, *q, **k): o, i, n = c0(par, *q, **k); KEEP["b"] = float(i[0] / par["Mt"]); KEEP["full"] = bool((np.asarray(o)[:, -1, 0] > 0).all()); return o, i, n
    LL.call = call; t = time.time(); o = L.cluster(nm, ff, o_.get("e", .3), seed=o_.get("seed", 1), nodes=o_.get("nodes", 3.), born=born, wb=o_.get("wb", 900.) * lam)
    return a, dict(K=o["K"], b=o["b"], r200=r2, lam=lam, free=o["free"], body=KEEP["b"], full=KEEP["full"], sec=time.time() - t)
key = lambda a: "%s %s %.0e %g %d" % a
def jobs():
    J = []
    for s, MM in (("main", MS), ("wide", MS), ("fast", FIVE), ("slow", FIVE), ("calm", (1e13, 3e13, 1e14))):
        for z in ZR:
            for M in MM: J += [(s, "canonical", M, z, 1), (s, "alt", M, z, 1)] + [(s, "canonical", M, z, 0)] * (s != "calm")
    return J + [(s, f, M, 3.0, b) for s in ("seed", "fine") for M in (1e12, 1e13) for f, b in (("canonical", 1), ("alt", 1), ("canonical", 0))]
if __name__ == "__main__":
    p = BIG + "/young.json"; O = json.load(open(p)) if os.path.exists(p) else {}; J = [a for a in jobs() if key(a) not in O]; t = time.time()
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for n, q in enumerate(as_completed([ex.submit(one, a) for a in J])):
            a, o = q.result(); O[key(a)] = o; json.dump(O, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); g = np.array(o["K"]) + np.array(o["b"])
            print("%3d of %d %5.0f s | %-28s %4.0f s r200 %4.0f kpc, body %.2f, all moments read %s | pull over a0 at r/r200 %s: %s | free %s" % (n + 1, len(J), time.time() - t, key(a), o["sec"], o["r200"], o["body"], o["full"], " ".join("%.2f" % x for x in XR[::4]), " ".join("%.2f" % x for x in g[::4]), " ".join("%.2f" % x for x in o["free"])), flush=True)
    print("done", len(O))

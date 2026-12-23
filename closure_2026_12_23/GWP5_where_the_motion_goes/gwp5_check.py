"""GWP5 known answers (section 4).  python3 -W ignore -B gwp5_check.py -> gwp5_check.out   |   MUTATE -> gwp5_MUTATE.out, exit 1: thrown shells get twice the energy the pool pays
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from concurrent.futures import ProcessPoolExecutor
from gwp5_lib import *; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
GX, GW = np.polynomial.legendre.leggauss(8)
def field(r, q, a0, D0, eps):
    """energy of the push field, a0^2/G int (D E - L) r^2 dr, for charge q[k] between r[k] and r[k+1], out to where the push stops"""
    y0 = D0 / (1 - D0); end = math.sqrt(Q.G * q[-1] / (a0 * D0)); e = np.append(r, max(end, r[-1])); w = .5 * (e[1:] - e[:-1]); c = .5 * (e[1:] + e[:-1]); x = c[:, None] + w[:, None] * GX; D = Q.G * q[:, None] / (a0 * x * x)
    E1 = (D - D0) / eps; b = 1 + eps - D; E2 = (-b + np.sqrt(b * b + 4 * eps * D)) / (2 * eps); E = np.where(D <= D0, 0., np.where(E1 <= y0, E1, E2)); Lg = np.where(E <= y0, D0 * E, D0 * y0 + (E - np.log1p(E)) - (y0 - math.log1p(y0))) + eps * E * E / 2
    return a0 * a0 / Q.G * float(((D * E - Lg) * x * x * w[:, None] * GW).sum())
def ball(mode, pay=1.):
    """a lone ball of 1e11 Msun of charge round 1e10 Msun, at rest, 150 kpc, no expansion, F = 1; 8 Gyr. mode: none (no loss), loss (nothing thrown), books"""
    n, Mc, M = 3000, 1e11, 1e10; m = np.full(n, Mc / n); q = np.cumsum(m); R = 150. * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.05); s.p.Ec, s.p.sc, s.p.form = 1e30, 1e7, 1
    s.L2 = .02 * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); C.c_double.in_dll(NEW[1], "QZ").value = 0.; start(NEW[1], 300. / (math.sqrt(3) * 1e7) if mode == "books" else 1e6, 7, pay)
    def en():
        k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k]); K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); return K, U, field(r, q, s.p.a0, s.D0, s.p.eps)
    a = en(); tau = 1e9 if mode == "none" else 2. / Q.TU
    for t in np.arange(0, 8.): NEW[1].slow(C.byref(s.p), t / Q.TU, (t + 1) / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau, .05, s.met, s.gone)
    b = en(); return dict(a=a, b=b, d=sum(b) - sum(a), th=int((np.ctypeslib.as_array(NEW[1].th_now(), (n,)) > 0).sum()), out=float((s.R > 300).mean()), **books(NEW[1]))
def one(k):
    if k in ("none", "loss", "books"): return ball(k)
    if k == "twice": return ball("books", .5)
    if k == "gal": return galaxy("alt", 1e11, 3, vtf=1e6)
    if k == "cl": return cluster("clash", "alt", .4, vtf=1e6)
if __name__ == "__main__":
    if sys.argv[1:] == ["MUTATE"]: o = ball("books", .5); x = abs(o["d"] + o["pool"]) / o["lost"]; s = "thrown shells get twice what the pool pays: the total is off by %.0f per cent of the energy handed over (line 2): %s, exit %d" % (100 * x, "refused" if x > .02 else "NOT CAUGHT", x > .02); print(s); open(HERE + "/gwp5_MUTATE.out", "w").write(s + "\n" + END + "\n"); sys.exit(int(x > .02))
    J = ["cl", "gal", "none", "loss", "books"]
    with ProcessPoolExecutor(5) as ex: R = dict(zip(J, ex.map(one, J)))
    g = json.load(open(BIG4 + "/gal/alt_1e+11_03_OWN.json")); d = np.abs(np.array(g["d"]) - np.array(R["gal"]["d"])).max(); ok(d < 1e-12, "(a) galaxy alt 1e11, history 3, nothing thrown: against GWP4's stored run, largest difference %.1e dex" % d)
    g = json.load(open(BIG4 + "/cl/clash_alt_e0.4_OWN_x1.json")); d = np.abs(np.log(np.array(g["q"]) / np.array(R["cl"]["q"]))) / .2; d = max(d[1], d[-1]); ok(d < .05, "(a) cluster CLASH alt, history 0.4, nothing thrown: against GWP4's stored run C moves by at most %.3f at the radii read" % d)
    o = R["none"]; k = abs(o["d"]) / o["a"][0] if o["a"][0] else 0; x = abs(o["d"]) / R["loss"]["lost"]; LG.append("     the lone ball without any loss: total energy moves by %.2f per cent of what the loss takes in the next line" % (100 * x)); print(LG[-1])
    o = R["loss"]; x = abs(o["d"] + o["lost"]) / o["lost"]; ok(x < .02, "(b) lone ball, loss without books: the total falls by the energy lost, to %.2f per cent (%.3e of %.3e)" % (100 * x, -o["d"], o["lost"]))
    o = R["books"]; x = abs(o["d"] + o["pool"]) / o["lost"]; ok(x < .02 and o["th"] > 20, "(b) lone ball, books kept: motion + gravity + push + pools stay within %.2f per cent of the energy handed over; %d of 3000 shells thrown at 300 km/s, %.1f per cent beyond 300 kpc at the end" % (100 * x, o["th"], 100 * o["out"]))
    x = max(abs(o["lost"] - o["thrown"] - o["pool"]) / o["lost"] for o in (R["books"], R["loss"], R["gal"]["books"])); ok(x < 1e-6, "(c) lost = thrown + in the pools, largest gap %.1e" % x)
    LG += ["ALL PASS" if not bad else "%d FAIL" % bad, END]; print(LG[-2]); open(HERE + "/gwp5_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)

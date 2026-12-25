#!/usr/bin/env python3
"""STA1, claim S3 at tiny lam, and S6's algebra (FROZEN_CRITERIA.md 70d4f8c8d9; DEPARTURES.md D3). The patch of sta1_patch.py holds matter still by hand in flat space; that leaves a false term of the size of the density (EWG1, D2).
Here the clock is a field T = t + tau in a space-time described without it, so the covariant part (gravity, matter) does not contain tau at all, and a resting body cannot be charged for tilted slices.
Gauge h_zm = 0 (z along the ripple). All other parts of the metric, tau, the potential, calm, free matter. The even calm charge is held neutral by an equal charge at rest (as the mean does in the action).
  python3 -B sta1_rest.py  -> sta1_rest.out
c = 0: the action on record, whose rates at every lam are known from two programs (EWG1): the test of this way. c = 1: the candidate.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1")
from multiprocessing import Pool
import sympy as sp, mpmath as mp
from sta1_action import E, Q, HERE
LG, bad = [], []; t, z, ep = E.t, E.z, E.ep; G, lam, s0, p0, K, F0, sn, cs, k, w = E.G, E.lam, E.s0, E.p0, E.K, E.F0, E.sn, E.cs, E.k, E.w; r0, r1 = E.rho[0], E.rho[1]
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
NM = ["h00", "h0x", "h0y", "hxx", "hxy", "hyy", "tau", "u", "X0", "Y0", "Z0", "X1", "Y1", "Z1"]; f = {n: sp.Function(n)(t, z) for n in NM}
def cut(e): e = sp.expand(e); return sum(e.coeff(ep, i) * ep ** i for i in range(3))
def rootof(x): return cut(1 + x / 2 - x ** 2 / 8)                               # sqrt(1 + x)
def power(b, p): x = b - 1; return cut(1 + p * x + p * (p - 1) / 2 * x ** 2)
def action(c):
    c = sp.nsimplify(c); X = (t, sp.Symbol("x"), sp.Symbol("y"), z); eta = sp.diag(-1, 1, 1, 1); H = sp.Matrix([[f["h00"], f["h0x"], f["h0y"], 0], [f["h0x"], f["hxx"], f["hxy"], 0], [f["h0y"], f["hxy"], f["hyy"], 0], [0, 0, 0, 0]])
    d = lambda a, e: sp.diff(e, X[a]); up = eta * H * eta; tr = sum(eta[a, a] * H[a, a] for a in range(4)); dv = [sum(eta[a, a] * d(a, H[a, b]) for a in range(4)) for b in range(4)]
    FP = sum(-eta[l, l] * d(l, H[a, b]) * d(l, up[a, b]) / 4 for l in range(4) for a in range(4) for b in range(4)) + sum(eta[b, b] * dv[b] * (dv[b] - d(b, tr)) / 2 for b in range(4)) + sum(eta[l, l] * d(l, tr) ** 2 for l in range(4)) / 4
    g = eta + ep * H; gi = (eta - ep * up + ep ** 2 * eta * H * eta * H * eta).applyfunc(sp.expand); T_ = [1 + ep * d(0, f["tau"]), 0, 0, ep * d(3, f["tau"])]; det = cut(1 + ep * tr + ep ** 2 * (tr ** 2 - sum(H[a, b] * up[a, b] for a in range(4) for b in range(4))) / 2); vol = rootof(det - 1)
    X2 = cut(-sum(gi[a, b] * T_[a] * T_[b] for a in range(4) for b in range(4))); rate = rootof(X2 - 1); N = power(rate, -1)                                                                                                      # |dT|, N = 1/|dT|
    nup = [cut(-N * sum(gi[a, b] * T_[b] for b in range(4))) for a in range(4)]; th = sum(d(a, cut(vol * nup[a])).coeff(ep, 1) for a in range(4))
    Y_ = [ep * d(0, f["u"]), s0 * sn, 0, s0 * cs + ep * d(3, f["u"])]                                                                                                                                                              # d(N^c y), slope s0 at an angle to z
    sq = cut(sum(gi[a, b] * Y_[a] * Y_[b] for a in range(4) for b in range(4)) + cut(sum(nup[a] * Y_[a] for a in range(4))) ** 2); q = cut(sq * power(rate, 2 * c)); x = sp.expand((q - s0 ** 2) / s0 ** 2); ds = cut(s0 * (x / 2 - x ** 2 / 8)); L = cut(vol * (F0 + p0 * ds + K * ds ** 2 / 2))
    for j, rh in ((0, r0), (1, r1)):
        xi = [f["%s%d" % (a, j)] for a in "XYZ"]; at = lambda e_: ep * e_ + ep ** 2 * sp.diff(e_, z) * xi[2]; v = [sp.diff(a, t) for a in xi]; L += -rh * rootof(-at(f["h00"]) - 2 * ep ** 2 * (f["h0x"] * v[0] + f["h0y"] * v[1]) - ep ** 2 * sum(a * a for a in v))
        if j == 0:          # charge m f y n_m dx^m = -m Z N^(1-c) d_m T dx^m, Z = N^c y; and the even opposite charge, held at rest
            one = 1 + ep * (cut(power(N, 1 - c)).coeff(ep, 1) + d(0, f["tau"])); L += -rh * cut((at(f["u"]) + ep * s0 * (sn * xi[0] + cs * xi[2])) * one) + rh * cut(ep * f["u"] * one)
    return sp.expand((FP - lam * th ** 2) / (16 * sp.pi * G) + sp.expand(L).coeff(ep, 2))
def matrix(L):
    old = E.f; E.f = {**f}; E.NAMES, keep = NM, E.NAMES
    try: return E.matrix(L, NM)
    finally: E.f, E.NAMES = old, keep
MM = {}
def start(m): MM.update(m)
g = lambda v, q: mp.mpf(v[q].p) / v[q].q
def formula(c, v):
    kk, S, C, P, s, L_ = g(v, k), g(v, sn), g(v, cs), g(v, p0), g(v, s0), g(v, lam) * g(v, k) ** 2 / (8 * mp.pi)
    return (g(v, K) * C ** 2 + P / s * S ** 2) / (P * C) ** 2 * (P * s * C ** 2 - L_) * kk ** 2 if c == 0 else kk ** 2 * (C ** 2 + P / (s * g(v, K)) * S ** 2) * (1 + L_ / (P * s * S ** 2))
def one(job):
    """every root at the full density and at a millionth of it: a true motion of the clock stays, the root that belongs to flat space not being at rest under matter runs off as 1/density"""
    c, ft, x, an, wl, l_ = job; out = []
    for thin in (1, 1e-6):
        v = E.patch(E.FOOT[ft], x, 3e6 * thin, 1e6 * thin, 0, l_, 0, an, 2 * mp.pi / wl); kk = g(v, k); r, still = E.roots(MM[c], v, 20); im = max(float(abs(q.imag / q.real)) for q in r); r = [q.real for q in r]; four = 4 * mp.pi * 4e6 * thin * E.GM; want = formula(c, v)
        slow, fast = [q for q in r if abs(q) < 1e4 * four], [q for q in r if abs(q) >= 1e4 * four]; o = min(fast, key=lambda q: abs(q / want - 1)); rest = sorted((q for q in fast if q is not o), key=lambda q: abs(q / kk ** 2 - 1)); e = 0 if o < 0 else int(mp.sign(E.energy(MM[c], v, mp.sqrt(o) * (1 + mp.mpf(10) ** -30))))
        out.append(dict(o=float(o), k2=float(o / kk ** 2), e=e, off=float(abs(o / want - 1)), gw=[float(abs(q / kk ** 2 - 1)) for q in rest[:2]], false=[float(q / kk ** 2) for q in rest[2:]], slow=[float(q / four) for q in slow if abs(q) > 1e-9 * four], im=im))
    return job, out
def main():
    say("STA1: tiny lam and lam = 0, matter truly at rest"); mats = {c: matrix(action(c)) for c in (0, 1)}; U = (E.C_ / E.KPC) ** 2
    for c in (0, 1):
        v = E.patch(E.FOOT["canonical"], .3, 3e6, 1e6, 0, 1e-3, 0, 45, 2 * mp.pi / 10); n = (E.count(mats[c], v)[0], E.count(mats[c], {**v, sn: 0, cs: 1})[0]); ok("COUNT c = %d" % c, n == ((10, 10) if c == 0 else (10, 9)), "%s motions at 45 degrees, %s along the flux; two are gravity waves, three belong to each of two kinds of matter, one is the false root of matter in flat space (below)" % n)
    jobs = [(c, ft, x, an, wl, l_) for c in (0, 1) for ft in E.FOOT for x in (.0805, .3, 1., 10., 100.) for an, wl in ((1, 100), (5, 10), (45, 10), (45, 1), (80, 100), (89, 10)) for l_ in (1e-9, 1e-12, 0)]
    with Pool(3, start, (mats,)) as p: res = p.map(one, jobs, chunksize=5)
    for c in (0, 1):
        say("\nc = %d, %s" % (c, "the action on record; EWG1's rates with y = kap = 0 on the patch" if c == 0 else "the candidate")); q = [r for r in res if r[0][0] == c]; sick = lambda a: a["o"] < 0 or a["e"] < 0; ill = [r for r in q if any(sick(a) for a in r[1])]
        for (c_, ft, x, an, wl, l_), (a, b) in q:
            if ft == "canonical" and x in (.3, 10.) and wl != 1: say("  pull %-4g angle %-3d wave %-4g lam %-6g: %s; formula off by %.1e, thinned %.1e; gravity waves to %.1e; false root %s, thinned %s; matter %s" % (x, an, wl, l_, "grows by e in %.3g yr" % float(1 / mp.sqrt(-a["o"] * U) / E.YR) if a["o"] < 0 else "rings at %.5g k^2, energy %s" % (a["k2"], "+" if a["e"] > 0 else "-"), a["off"], b["off"], max(a["gw"]), " ".join("%.2g" % z for z in a["false"]), " ".join("%.2g" % z for z in b["false"]), ", ".join("%.4f" % z for z in a["slow"])))
        full, thin = max(r[1][0]["off"] for r in q), max(r[1][1]["off"] for r in q); rest = max(max(a["gw"]) for r in q for a in r[1]); runs = min(abs(b["false"][0] / a["false"][0]) for _, (a, b) in q if a["false"] and b["false"]); im = max(a["im"] for r in q for a in r[1])
        say("  worst of the formula: %.1e at the full density, %.1e thinned; gravity waves to %.1e; the false root moves by a factor of at least %.3g when matter is thinned a million times; largest imaginary part %.0e" % (full, thin, rest, runs, im))
        if c == 0: ok("KNOWN ANSWER, this way finds EWG1's rates at every lam", max(full, thin) < .01 and len(ill) == len(q), "%d patches, %d grow or ring with negative energy" % (len(q), len(ill)))
        else: ok("S3 at lam = 1e-9, 1e-12 and 0", not ill and max(full, thin) < .01 and rest < 1e-3, "%d patches, %d ill" % (len(q), len(ill)))
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: STA1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "sta1_rest.out"), "w").write("\n".join(LG) + "\n"); return 1 if bad else 0
if __name__ == "__main__": sys.exit(main())

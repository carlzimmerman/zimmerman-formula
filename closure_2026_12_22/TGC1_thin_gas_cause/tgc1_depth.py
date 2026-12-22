#!/usr/bin/env python3
"""TGC1 tests A3 (depth of the extra potential), B (energy per nucleon) and C (a key on the depth). FROZEN_CRITERIA.md, DEPARTURES.md D1, D2.
    nice -n 10 python3 -W ignore -B tgc1_depth.py [MUTATE] -> tgc1_depth[_MUTATE].out, .json
Depth at r = Int_r u dr, u = pull of settled matter beyond the cold part's own pull. Three ends: range term (OVL1's class Round, executed read-only, n 2, xi 1000), and the law ending where law(b) = e, e = 0.008 and 0.016 a0.
n1 is read from tgc1_growth.json (test A1). MUTATE: a0 x 1e-4; all depths must fall below the main limit, exit 1. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, math, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); OVL = os.path.join(HERE, "..", "OVL1_count_once"); MUT = "MUTATE" in sys.argv[1:]; sys.argv = [sys.argv[0]]; sys.dont_write_bytecode = True; sys.path.insert(0, OVL)
import numpy as np
np.seterr(all="ignore"); OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
s = open(os.path.join(OVL, "ovl1_round.py")).read(); G = {"__file__": os.path.join(OVL, "ovl1_round.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 part B')], "ovl1_round.py", "exec"), G)
Round, M200 = G["Round"], G["M200"]; GN, MS, KPC, CL = 6.6743e-11, 1.98892e30, 3.0856775814913673e19, 2.99792458e8; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; H0 = 67.4e3 / (1e3 * KPC); RC = 3 * H0 ** 2 / (8 * math.pi * GN); OM, FB = 0.315, 1 / 6.41
if MUT:
    A0 = {k: 1e-4 * v for k, v in A0.items()}; G["G_"]["A0"].update({k: 1e-4 * v for k, v in G["G_"]["A0"].items()})
MASS = (1e9, 3e9, 1e10, 3e10, 6e10, 1e11); RAD = (5.0, 8.0, 20.0); EE = (0.008, 0.016); mn = lambda x: np.log1p(x) - x / (1 + x); law = lambda b, a: b / 2 + np.sqrt(b * b / 4 + a * b); asc = lambda M: 1.95 * (M / 1e10) ** 0.3
def halo(M): Mh = M200(M); return Mh, 5.71 * (Mh / (2e12 / 0.7)) ** -0.084, (3 * Mh * MS / (800 * math.pi * RC)) ** (1 / 3) / KPC
def cold(M, r): Mh, c, R2 = halo(M); return GN * MS * (1 - FB) * Mh * mn(np.minimum(r, R2) * c / R2) / mn(c) / (r * KPC) ** 2
def extra(b, c, a):
    """u of settled matter over the cold part's own pull; zero where the pulls are locked"""
    T = law(b, a); return np.where(T <= b + c, 0.0, np.maximum(T - a * c / np.maximum(a - c, 1e-3 * a), 0))
def end(Mfed, e, a): return math.sqrt(GN * MS * Mfed * (1 + e) / a) / e / KPC                                            # law(b) = e a0  <=>  b = e^2 a0 / (1 + e)
def integral(f, lo, hi, n=6000):
    if hi <= lo: return 0.0
    r = np.geomspace(lo, hi, n); v = f(r) * r * KPC; return float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(np.log(r))))
def depth_e(M, r0, e, a, bare=False): return integral(lambda r: extra(GN * MS * M * (1 if bare else (r / (r + asc(M))) ** 2) / (r * KPC) ** 2, 0 * r if bare else cold(M, r), a), r0, end(M, e, a))
def depth_range(f, M):
    w = Round(f, 2, 0.0, M, asc(M) / 1e3, M200(M), xi=1000.0); w.solve(); return [float((w.eb - np.interp(math.log(q / 1e3), w.t, w.eta)) * CL ** 2) for q in RAD], w.eb
kms = lambda x: math.copysign(math.sqrt(abs(x)), x) / 1e3
P(f"TGC1, depth of the extra potential{' MUTATE (a0 x 1e-4)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== Checks")
if not MUT:
    v = [end(M, 0.008, A0["canonical"]) for M in (1e10, 1e11)]; check("K1", abs(v[0] / 484 - 1) < 0.02 and abs(v[1] / 1531 - 1) < 0.02, f"end of the law at e = 0.008, canonical: {v[0]:.0f} and {v[1]:.0f} kpc (OVL1: 484, 1531)")
    a = A0["canonical"]; q = integral(lambda r: extra(GN * MS * 1e10 / (r * KPC) ** 2, 0 * r, a), 100, 300); want = math.sqrt(GN * MS * 1e10 * a) * math.log(3); check("K2", abs(q / want - 1) < 0.05, f"bare point mass, 100 to 300 kpc: {kms(q):.1f} km/s against {kms(want):.1f} in closed form")
P("\n== A3. Square root of the depth, km/s, at 5 / 8 / 20 kpc")
for f in A0:
    for M in MASS:
        d = {}; d["range"], eb = depth_range(f, M)
        for e in EE: d[str(e)] = [depth_e(M, r, e, A0[f]) for r in RAD]
        r = np.geomspace(1, 3000, 4000); op = extra(GN * MS * M * (r / (r + asc(M))) ** 2 / (r * KPC) ** 2, cold(M, r), A0[f]) > 0; i = np.nonzero(op[1:] != op[:-1])[0]; least = min(min(v[0], v[2]) for v in d.values()); RES[f"{f}|{M:g}"] = dict(depth=d, least=least, eta_bar=eb, M200=halo(M)[0], R200=halo(M)[2], switches=[float(r[k]) for k in i])
        P(f"[{f}] {M:.0e} Msun (halo {halo(M)[0]:.2g}, R200 {halo(M)[2]:.0f} kpc; law {'open' if op[0] else 'shut'} at 1 kpc, changes at " + (", ".join(f"{r[k]:.0f}" for k in i) or "no radius") + " kpc): " + "; ".join(f"{'range term only' if k == 'range' else 'e ' + k} " + " / ".join(f"{kms(x):.0f}" for x in v) for k, v in d.items()) + f"; smallest at 5 or 20 kpc {kms(least):.0f}")
P("\n== A. The limit c^2 ln(n2 / n1)")
KT = 1.380649e-23 / (0.6 * 1.67262192e-27); nb0 = OM * FB * RC / 1.67262192e-27 * 1e-6; J = os.path.join(HERE, "tgc1_growth.json"); n1 = json.load(open(J))["n1"] if os.path.exists(J) else {f: None for f in A0}; WORD = {}
P(f"mean gas density today {nb0:.2e} nucleons per cm^3; thermal speed of gas at 1e4 K {math.sqrt(KT * 1e4) / 1e3:.1f} km/s")
for f in A0:
    kind = KT * 2e4 * math.log(0.3 / (nb0 * 5.2 ** 3)); main = KT * 1e4 * max(math.log(0.02 / n1[f]), 0) if n1[f] else 0.0; big = {M: RES[f"{f}|{M:g}"]["least"] for M in MASS}
    w = "STABLE" if all(v < main for v in big.values()) else "UNSTABLE" if any(v > kind for M, v in big.items() if M >= 1e10) else "NARROW"; WORD[f] = w; RES[f"limit|{f}"] = dict(main=main, kind=kind, word=w, n1=n1[f])
    P(f"[{f}] n1 {n1[f] if n1[f] else 'none'}: main limit ({kms(main):.0f} km/s)^2, kind limit ({kms(kind):.0f} km/s)^2; smallest depths " + ", ".join(f"{M:.0e}: {kms(v):.0f}" for M, v in big.items()) + f" -> {w}" + (f"; above the kind limit at " + ", ".join(f"{M:.0e}" for M, v in big.items() if v > kind) if any(v > kind for v in big.values()) else ""))
P("\n== B. Energy per nucleon")
for f in A0:
    d = RES[f"{f}|{6e10:g}"]["depth"]; x = min(v[1] for v in d.values()); ev = 1.67262192e-27 * x / 1.602176634e-19; RES[f"B|{f}"] = ev; P(f"[{f}] at 8 kpc of 6e10 Msun, smallest depth ({kms(x):.0f} km/s)^2 = {ev:.1f} eV per nucleon (hydrogen's ionisation energy 13.6; line 1e-6) -> {'FAILS' if ev > 1e-6 else 'passes'}")
P("\n== D1 (b). The even universe as OVL1 wrote it (not centred), n 2")
for xi in (1e3, 3e4):
    P(f"xi {xi:g}: " + "; ".join(f"z {z}: eta_bar {q:.1e} = ({math.sqrt(q) * CL / 1e3:.0f} km/s)^2, {q * 938272:.1f} keV per nucleon, line shift {q * CL / 1e3:.1f} km/s" for z, q in ((z, Round('canonical', 2, z, 1e10, 2e-3, xi=xi).eb) for z in (0.0, 2.5, 6.0))))
P("\n== C. A key on the depth: does the lit region stop growing? (1e10 Msun)")
rb = OM * FB * RC * KPC ** 3 / MS
def fed(M, R): Mh, c, R2 = halo(M); return M + max(0.0, FB * Mh * mn(min(R, R2) * c / R2) / mn(c) - M) + 4 / 3 * math.pi * R ** 3 * rb
def edge(M, R, e, a): Mf = fed(M, R); return integral(lambda r: extra(GN * MS * Mf / (r * KPC) ** 2, cold(M, r), a), R, end(Mf, e, a), 1500)
for f in A0:
    for e in EE:
        R = np.geomspace(20, 1e4, 300); E = np.array([edge(1e10, q, e, A0[f]) for q in R]); o = {}
        for nm, D in (("main, D = depth of 1e9 Msun", RES[f"{f}|{1e9:g}"]["depth"][str(e)][0]), ("kind, D = depth of 1e10 Msun", RES[f"{f}|{1e10:g}"]["depth"][str(e)][0])):
            st = np.nonzero(E <= D)[0]; o[nm] = dict(D=D, stop=float(R[st[0]]) if len(st) else None, last=float(R[st[-1]]) if len(st) else None); q = o[nm]; q["word"] = "RUNS AWAY" if q["stop"] is None else "HOLDS" if q["stop"] < 1000 else "UNDECIDED"
        RES[f"C|{f}|{e}"] = dict(R=R.tolist(), E=E.tolist(), **{"res": o})
        P(f"[{f}] e {e}: edge depth, km/s, at 20 / 50 / 100 / 200 / 500 / 1000 / 2000 / 5000 kpc: " + " / ".join(f"{kms(float(np.interp(math.log(q), np.log(R), E))):.0f}" for q in (20, 50, 100, 200, 500, 1000, 2000, 5000)) + "; " + "; ".join(f"{k} ({kms(v['D']):.0f} km/s)^2: " + ("never stops" if v["stop"] is None else f"stops at {v['stop']:.0f} kpc, last such radius {v['last']:.0f}") + f" -> {v['word']}" for k, v in o.items()))
if MUT: bad = [f for f in A0 if WORD[f] == "STABLE" or all(RES[f"{f}|{M:g}"]["least"] < RES[f"limit|{f}"]["main"] for M in MASS)]; P(f"\nMUTATE: all depths below the main limit on {bad}"); BAD += bad
P(f"\nchecks failed: {BAD}"); t = "_MUTATE" if MUT else ""; json.dump(RES, open(os.path.join(HERE, f"tgc1_depth{t}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"tgc1_depth{t}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

#!/usr/bin/env python3
"""RNG1: is there a ring of matter near 11.5 kpc behind the step in the Milky Way's speeds? Rules: FROZEN_CRITERIA.md. Data: rng1_data.json.
  python3 -B rng1.py known   the checks KA1, KA2 and the predicted columns (no measured column is read)
  python3 -B rng1.py fit     the fits, variants, mistakes on purpose
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
import sys, json, math; sys.dont_write_bytecode = True
import numpy as np
from scipy.special import j0, j1
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "OMW1_one_field_for_the_milky_way")); import omw1 as O
M = O.MOD; FT = ("canonical", "alt"); G = O.G; U = 1e6; TR = getattr(np, "trapezoid", None) or np.trapz   # Msun/kpc^2 per Msun/pc^2
RINGS = dict(main=dict(canonical=(0.75, 11.5, 2.0), alt=(0.60, 11.5, 2.0)), narrow=dict(canonical=(0.40, 12.0, 0.7), alt=(0.34, 12.0, 0.7)))   # 1e10 Msun, kpc, kpc (OMW1 omw1_posthoc.out)
KK = np.concatenate([np.linspace(1e-4, 3, 1500), np.linspace(3.003, 45, 2200)])   # 1/kpc
def hankel(sig, rmax=60.0): r = np.linspace(1e-4, rmax, 6001); s = sig(r); return np.array([TR(s * j0(k * r) * r, r) for k in KK])
def side(z, h, vert):   # int zeta(z') sign(z - z') exp(-k |z - z'|) dz'
    t = np.linspace(-12 * h, 12 * h, 1601); w = np.exp(-np.abs(t) / h) if vert == "exp" else 1 / np.cosh(t / (2 * h)) ** 2; w = w / TR(w, t); d = z - t; return np.array([TR(w * np.sign(d) * np.exp(-k * np.abs(d)), t) for k in KK])
def flat(h, vert): t = np.linspace(-12 * h, 12 * h, 1601); w = np.exp(-np.abs(t) / h) if vert == "exp" else 1 / np.cosh(t / (2 * h)) ** 2; w = w / TR(w, t); return np.array([TR(w * np.exp(-k * np.abs(t)), t) for k in KK])
class Disc:
    """a disc: column sig(R) in Msun/pc^2, height law. kz(R, z) = K_z / 2 pi G in Msun/pc^2; v2(R) = V^2 of its pull in the plane"""
    def __init__(s, sig, h, vert): s.H = hankel(sig); s.h, s.v = h, vert; s.F = flat(h, vert); s.S = {}
    def kz(s, R, z):
        if z not in s.S: s.S[z] = side(z, s.h, s.v)
        return np.array([TR(KK * s.H * s.S[z] * j0(KK * r), KK) for r in np.atleast_1d(R)])
    def v2(s, R): return np.array([2 * math.pi * G * U * r * TR(KK * s.H * s.F * j1(KK * r), KK) for r in np.atleast_1d(R)])
_c = {k: Disc(lambda r, c=c: M.sigma_of_R(c, r * M.KPC) / M.MSUN_PC2, c["zd"] / M.KPC, c["vert"]) for k, c in M.MC.items()}
MB, AB = M.MBULGE / M.MSUN, M.ABULGE / M.KPC
def discs_kz(R, z): R = np.atleast_1d(R).astype(float); r = np.hypot(R, z); return sum(c.kz(R, z) for c in _c.values()) + MB * r ** 2 / (r + AB) ** 2 / r ** 2 * z / r / (2 * math.pi) / U
def discs_v2(R): R = np.atleast_1d(R).astype(float); return sum(c.v2(R) for c in _c.values()) + G * MB * R / (R + AB) ** 2
def cloud_kz(V2, R, z): R = np.atleast_1d(R).astype(float); r = np.hypot(R, z); return np.interp(r, R_, V2) / r * z / r / (2 * math.pi * G) / U   # round cloud: V2 on R_
R_ = np.array(O.SEAL["grids"]["P2_R"])
def cloud(ft, rd="RMv"): return np.array(O.sealed(ft, rd, "B1_s1")) ** 2 - discs_v2(R_)   # the cold cloud's V^2 = sealed curve minus the discs' own pull
def ring(m, a, w):
    n = TR(np.exp(-0.5 * ((np.linspace(0, 60, 6001) - a) / w) ** 2) * np.linspace(0, 60, 6001), np.linspace(0, 60, 6001)) * 2 * math.pi * U; S0 = m * 1e10 / n; D = Disc(lambda r: S0 * np.exp(-0.5 * ((r - a) / w) ** 2), 0.3, "exp"); D.S0 = S0; D.sig = lambda r: S0 * np.exp(-0.5 * ((np.asarray(r) - a) / w) ** 2); q = np.linspace(0, 60, 6001); c = np.concatenate([[0], np.cumsum(D.sig(q)[1:] * q[1:] * np.diff(q))]) * 2 * math.pi * U; D.Mr = np.interp(O.RG, q, c); return D
def ring_cloud(ft, D):   # what the ring adds to the round cold cloud: law with it minus law without it, ordinary parts taken off
    B0 = O.bar_sph(1.0); B1 = B0 + G * D.Mr / O.RG; a0 = O.A0[ft]; f = lambda B: B * O.nu(B / O.RG / a0); return np.interp(np.log(R_), O.lnR, f(B1) - B1 - f(B0) + B0)
def predict(ft, R, z, rg, rd="RMv"): D = ring(*rg[ft]); a, b = discs_kz(R, z), cloud_kz(cloud(ft, rd), R, z); c, d = D.kz(R, z), cloud_kz(ring_cloud(ft, D), R, z); return a, b, c, d
class Out(O.Out): pass
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else float(x)); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")

def known():
    say, R = Out(), {}; say("RNG1 known answers and predictions (Msun/pc^2, K_z / 2 pi G)"); D = ring(1.0, 11.5, 4.0); k = float(D.kz([11.5], 1.1)[0] / D.S0); D9 = ring(1.0, 11.5, 2.0); say(f"KA1 wide ring (sigma 4 kpc) at its middle: K_z / 2 pi G over its column within 1.1 kpc {k / (1 - math.exp(-1.1 / 0.3)):.3f} (the ring of the test, sigma 2 kpc: {float(D9.kz([11.5], 1.1)[0] / D9.S0) / (1 - math.exp(-1.1 / 0.3)):.3f}) -> {'PASS' if abs(k / (1 - math.exp(-1.1 / 0.3)) - 1) <= 0.1 else 'FAIL'}")
    v = discs_v2([8.0, 12.0, 20.0]); o = O.bar_plane(np.array([8.0, 12.0, 20.0]), 1.0); say(f"  the census discs' and bulge's own speed in the plane at 8, 12, 20 kpc: {np.sqrt(v).round(1)} (this lane's integral), {np.sqrt(o).round(1)} (what OMW1 took out of the sealed RM-v curves)")
    rec = dict(canonical=70.8, alt=75.0); ok = []
    for ft in FT: a, b = discs_kz([8.122], 1.1)[0], cloud_kz(cloud(ft), [8.122], 1.1)[0]; ph = cloud_kz(cloud(ft, "RMphi"), [8.122], 1.1)[0]; ok.append(abs((a + b) / rec[ft] - 1) <= 0.03); R[ft] = dict(sun=a + b); say(f"KA2 [{ft}] at the Sun: discs {a:.1f} + cloud {b:.1f} = {a + b:.1f} (RM-v; with the RM-phi reading {a + ph:.1f}), record {rec[ft]}: {100 * ((a + b) / rec[ft] - 1):+.1f} per cent -> {'PASS' if ok[-1] else 'FAIL'}")
    r = np.arange(7.0, 14.1, 1.0)
    for ft in FT: a, b, c, d = predict(ft, r, 1.1, RINGS["main"]); n = ring(*RINGS["narrow"][ft]).kz(r, 1.1); R[ft].update(R=r, discs=a, cloud=b, ring=c, ring_cloud=d); say(f"[{ft}] R " + " ".join(f"{x:6.0f}" for x in r)); [say(f"   {nm:22s}" + " ".join(f"{x:6.1f}" for x in q)) for nm, q in (("form B, no ring", a + b), ("ring adds", c + d), ("narrow ring adds", n))]
    R["KA1"], R["KA2"] = k, ok; save(R, say, "rng1_known")

def table():
    d = json.load(open(os.path.join(HERE, "rng1_data.json"))); T = {}; h = d["horta"]; R = np.array(h["R_kpc"], float); S = np.array(h["S"]); vc = 229.0 - 1.7 * (R - 8.122); corr = vc / (math.pi * G * R) * (-1.7) * h["z_kpc"] / U; e = np.maximum(np.array(h["err"]), 0.05 * S); C = np.outer(e, e) * np.array([[1.0 if i == j else 0.5 if abs(i - j) == 1 else 0.0 for j in range(len(R))] for i in range(len(R))]); T["Horta"] = (h["z_kpc"], R, S + corr, C)
    q = {k: d["cheng_" + k] for k in ("thin", "thick")}; R = np.array(q["thin"]["R_kpc"]); hb = {k: 0.5 * (np.array(v["hi"]) - np.array(v["lo"])) for k, v in q.items()}; s = {k: np.array(v["S"]) for k, v in q.items()}
    T["Cheng"] = (1.0, R, 0.5 * (s["thin"] + s["thick"]), np.diag(np.maximum(np.hypot(0.5 * (hb["thin"] + hb["thick"]), 0.5 * (s["thin"] - s["thick"])), 0.05 * s["thin"]) ** 2))
    for k in q: T["Cheng " + k] = (1.0, R, s[k], np.diag(np.maximum(hb[k], 0.05 * s[k]) ** 2))
    return T
def solve(S, C, m, r, sk):
    A = np.stack([np.append(m, 1.0), np.append(r, 0.0)], 1); y = np.append(S, 1.0); W = np.zeros((len(y),) * 2); W[:-1, :-1] = np.linalg.inv(C); W[-1, -1] = 1 / sk ** 2; V = np.linalg.inv(A.T @ W @ A); x = V @ A.T @ W @ y; d = y - A @ x; A0 = A[:, :1]; x0 = float((A0.T @ W @ y)[0] / (A0.T @ W @ A0)[0, 0]); d0 = y - A0[:, 0] * x0; return x[0], x[1], math.sqrt(V[1, 1]), float(d @ W @ d), float(d0 @ W @ d0), x0
def word(f, e):
    if (1 - f) / e >= 3 and f <= 2 * e: return "NO RING"
    if f / e >= 3 and abs(f - 1) <= 2 * e: return "RING"
    if f / e >= 3 and (1 - f) / e >= 3: return "PARTLY"
    return "NOT DECIDED"
def fit():
    say, OUT, T = Out(), {}, table(); say("RNG1: measured(R) = k x form B without the ring + f x the ring's column. f = 1: the ring the speeds ask for; f = 0: none")
    for nm, (z, R, S, C) in T.items(): say(f"  {nm:12s} z {z}: " + "  ".join(f"{r:g}: {s:.1f}+-{e:.1f}" for r, s, e in zip(R, S, np.sqrt(np.diag(C)))))
    for ft in FT:
        OUT[ft] = {}; say(f"\n[{ft}]")
        for nm, (z, R, S, C) in T.items():
            a, b, c, d = predict(ft, R, z, RINGS["main"]); k, f, e, c2, c20, k0 = solve(S, C, a + b, c + d, 0.15); w = word(f, e); var = {}
            for vn, kw in (("k prior doubled", dict(sk=0.30)), ("k prior halved", dict(sk=0.075))): q = solve(S, C, a + b, c + d, **kw); var[vn] = (q[1], q[2], word(q[1], q[2]))
            n = predict(ft, R, z, RINGS["narrow"]); q = solve(S, C, a + b, n[2] + n[3], 0.15); var["narrow ring"] = (q[1], q[2], word(q[1], q[2])); g = R < 12; q = solve(S[g], C[np.ix_(g, g)], (a + b)[g], (c + d)[g], 0.15); var["inside 12 kpc only"] = (q[1], q[2], word(q[1], q[2]))
            ph = predict(ft, R, z, RINGS["main"], "RMphi"); q = solve(S, C, ph[0] + ph[1], c + d, 0.15); var["RM-phi reading (added)"] = (q[1], q[2], word(q[1], q[2])); m1 = ring(RINGS["main"][ft][0], 5.0, 2.0); q1 = solve(S, C, a + b, m1.kz(R, z), 0.15); q2 = solve(S + c + d, C, a + b, c + d, 0.15); m2 = q2[1] - f
            OUT[ft][nm] = dict(k=k, f=f, err=e, chi2=c2, chi2_noring=c20, k_noring=k0, word=w, variants=var, model=a + b, ring=c + d, M1=q1[1], M2=m2); mv = [v for v, t in var.items() if t[2] != w and "added" not in v]
            say(f"  {nm:12s} f = {f:+.2f} +- {e:.2f} -> {w}{' FRAGILE (' + ', '.join(mv) + ')' if mv else ''}; scale k {k:.2f}; chi^2 {c2:.1f}, without a ring {c20:.1f} (k {k0:.2f}), {len(R)} numbers"); say("               form B without the ring " + " ".join(f"{x:.1f}" for x in a + b) + " | ring adds " + " ".join(f"{x:.1f}" for x in c + d) + " | measured minus k x form B " + " ".join(f"{x:+.1f}" for x in S - k0 * (a + b))); say("               " + "; ".join(f"{v}: {t[0]:+.2f} +- {t[1]:.2f} {t[2]}" for v, t in var.items())); say(f"               M1 ring moved to 5 kpc: f {q1[1]:+.2f} ({'BITES' if abs(q1[1] - f) > e else 'does not bite'}); M2 a planted ring comes back as f {m2:+.2f} ({'BITES' if abs(m2 - 1) <= 0.1 else 'FAILS'})")
        ws = {OUT[ft][n]["word"] for n in ("Horta", "Cheng")}; OUT[ft]["word"] = ws.pop() if len(ws) == 1 else "CONTESTED"; say(f"  WORD [{ft}]: {OUT[ft]['word']}  (Horta {OUT[ft]['Horta']['word']}, Cheng {OUT[ft]['Cheng']['word']})")
    save(OUT, say, "rng1")
if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    known() if c == "known" else fit() if c == "fit" else print(__doc__)

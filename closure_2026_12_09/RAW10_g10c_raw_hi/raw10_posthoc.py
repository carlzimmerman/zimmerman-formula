#!/usr/bin/env python3
"""RAW10 POST HOC (information only, written after raw10.out was read; not in any word).
(1) where the symmetry set's -0.20 pipeline offset comes from: our inclination vs SPARC's, our V vs SPARC's last V,
    our M_b vs SPARC's (M/L_disc 0.5, gas 1.33 M_HI); (2) bootstrap interval of the HUD - SPARC(pipe) differential;
(3) the joint favourable corner of the frozen sweep ends (q0 0.20, H0 74, M/L x0.5, K x1.10).
  nice -n 15 python3 -I -B raw10_posthoc.py   -> raw10_posthoc.out"""
import os, sys, io, contextlib, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
with contextlib.redirect_stdout(io.StringIO()):
    src = open(os.path.join(HERE, "raw10.py")).read()
    NS = {"__file__": os.path.join(HERE, "raw10.py"), "__name__": "raw10_posthoc"}
    exec(compile(src, "raw10.py", "exec"), NS)      # re-runs the cached chain (measurements cached; same seeds)
g = NS
SPT = {}
for ln in open(os.path.join(g["DATA"], "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) >= 19:
        try: SPT[p[0]] = dict(D=float(p[2]), inc=float(p[5]), L36=float(p[7]), MHI=float(p[13]), Vf=float(p[15]))
        except ValueError: pass
P("RAW10 POST HOC (information only; not in any word). kappa = 1/2 and 5.41 FITTED.")
P(f"Central K = {g['Kcen']:.3f}.")
P("\n(1) symmetry set, per galaxy: our i (q0 0.30) vs SPARC i; our V = K W50 / 2 sin i vs SPARC last V; log M_b ours - SPARC; D ours / SPARC")
rows = []
for t in g["sp_t"]:
    o = g["OBJ"][t]; m = g["MEAS"][t]; ph = g["physical"](o, m); s = SPT[o["name"]]
    i = float(g["incl"](ph["q"], 0.30)); V = g["Kcen"] * ph["W50"] / (2 * math.sin(math.radians(i)))
    a = np.loadtxt(os.path.join(g["DATA"], "sparc_data", o["name"] + "_rotmod.dat"), comments="#")
    Mb_sp = 0.5 * s["L36"] * 1e9 + 1.33 * s["MHI"] * 1e9
    # same V but at SPARC's inclination: isolates the inclination part of the offset
    Vsi = g["Kcen"] * ph["W50"] / (2 * math.sin(math.radians(s["inc"])))
    d_ours = float(g["delta"](ph["W50"], ph["q"], ph["Mb"], ph["R"], g["FOOTS"]["canonical"], K=g["Kcen"]))
    qsp = math.sqrt(0.09 + 0.91 * math.cos(math.radians(s["inc"])) ** 2)
    d_spi = float(g["delta"](ph["W50"], qsp, ph["Mb"], ph["R"], g["FOOTS"]["canonical"], K=g["Kcen"]))
    rows.append((o["name"], i, s["inc"], V, a[-1, 1], math.log10(ph["Mb"] / Mb_sp), ph["D"] / s["D"], d_ours, d_spi))
    P(f"  {o['name']:9s} i {i:5.1f} / {s['inc']:4.1f}   V {V:6.1f} / {a[-1,1]:6.1f}   dlogMb {math.log10(ph['Mb']/Mb_sp):+.2f}   D {ph['D']/s['D']:.2f}"
      f"   Delta ours {d_ours:+.3f} -> at SPARC's i {d_spi:+.3f}")
r = np.array([x[1:] for x in rows])
P(f"  medians: i ours - SPARC {np.median(r[:,0]-r[:,1]):+.1f} deg; log V ours / SPARC last {np.median(np.log10(r[:,2]/r[:,3])):+.3f};"
  f" dlogMb {np.median(r[:,4]):+.3f}; D ratio {np.median(r[:,5]):.3f}; Delta at our i {np.median(r[:,6]):+.3f} vs at SPARC's i {np.median(r[:,7]):+.3f}")

P("\n(2) differential HUD - SPARC(pipe), bootstrap of both samples (4000 draws, q redrawn)")
def bdist(ts, a0, K, seed, **rk):
    rr = [g["physical"](g["OBJ"][t], g["MEAS"][t], **rk) for t in ts]
    W = np.array([x["W50"] for x in rr]); q = np.array([x["q"] for x in rr]); sq = np.array([x["sq"] for x in rr])
    Mb = np.array([x["Mb"] for x in rr]); R = np.array([x["R"] for x in rr]); rng = np.random.default_rng(seed); n = len(rr)
    idx = rng.integers(0, n, (4000, n)); qd = np.clip(q[idx] + sq[idx] * rng.standard_normal((4000, n)), 0.05, 1)
    return np.median(g["delta"](W[idx], qd, Mb[idx], R[idx], a0, K=K), axis=1)
for f, a0 in g["FOOTS"].items():
    d = bdist(g["hud_t"], a0, g["Kcen"], 1) - bdist(g["sp_t"], a0, g["Kcen"], 2)
    P(f"  [{f}] {np.median(d):+.3f} [{np.percentile(d,2.5):+.3f}, {np.percentile(d,97.5):+.3f}]; line -0.10")

P("\n(3) joint favourable corner of the frozen sweep ends (q0 0.20, H0 74, M/L x0.5, K x1.10), HUD and SPARC(pipe)")
for f, a0 in g["FOOTS"].items():
    for nm, ts in (("HUD", g["hud_t"]), ("SPARC", g["sp_t"])):
        rr = [g["physical"](g["OBJ"][t], g["MEAS"][t], H0=74.0, ml=0.5) for t in ts]
        b = g["boot"](rr, a0, q0=0.20, K=1.10 * g["Kcen"])[:3]
        P(f"  [{f}] {nm:5s} {b[0]:+.3f} [{b[1]:+.3f}, {b[2]:+.3f}]")
open(os.path.join(HERE, "raw10_posthoc.out"), "w").write("\n".join(OUT) + "\n")

P("\n(4) the symmetry set at SPARC's own distances (TRGB / Cepheid / flow as SPARC lists them) instead of our v_CMB / H0:"
  " removes the Hubble-flow error that only the nearby SPARC dwarfs carry; HUDs (30-110 Mpc) keep ours")
_phys = g["physical"]
def phys_sparcD(o, m, **kw):
    ph = _phys(o, m, **kw); Ds = SPT[o["name"]]["D"]; k = Ds / ph["D"]
    ph = dict(ph); ph["Mb"] *= k * k; ph["R"] *= k; ph["D"] = Ds; return ph
for f, a0 in g["FOOTS"].items():
    rr = [phys_sparcD(g["OBJ"][t], g["MEAS"][t]) for t in g["sp_t"]]
    b = g["boot"](rr, a0, K=g["Kcen"])[:3]; ref = g["SYM"][f]["S_ref"]
    W = np.array([x["W50"] for x in rr]); q = np.array([x["q"] for x in rr]); sq = np.array([x["sq"] for x in rr])
    Mb = np.array([x["Mb"] for x in rr]); R = np.array([x["R"] for x in rr]); rng = np.random.default_rng(2); n = len(rr)
    idx = rng.integers(0, n, (4000, n)); qd = np.clip(q[idx] + sq[idx] * rng.standard_normal((4000, n)), 0.05, 1)
    sd = np.median(g["delta"](W[idx], qd, Mb[idx], R[idx], a0, K=g["Kcen"]), axis=1)
    d = bdist(g["hud_t"], a0, g["Kcen"], 1) - sd
    P(f"  [{f}] SPARC(pipe, SPARC D) {b[0]:+.3f} [{b[1]:+.3f}, {b[2]:+.3f}] vs S_ref {ref:+.3f}: |diff| {abs(b[0]-ref):.3f}"
      f" -> {'within' if abs(b[0]-ref) <= 0.15 else 'outside'} 0.15; differential HUD - SPARC {np.median(d):+.3f} [{np.percentile(d,2.5):+.3f}, {np.percentile(d,97.5):+.3f}]")
open(os.path.join(HERE, "raw10_posthoc.out"), "w").write("\n".join(OUT) + "\n")

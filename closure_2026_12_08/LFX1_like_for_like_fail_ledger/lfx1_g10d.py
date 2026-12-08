#!/usr/bin/env python3
"""LFX1 row G10d (LFX1_CRITERIA.md, committed alone first): LCDM's predicted halo on QX18's chain, the 7 Humphrey+2006
X-ray ellipticals at 2 / 4 / 8 R_e, line |D| <= 0.15. QX18's own mass models are exec'd read-only (its definitions up to
its first graded line). M_pred = Hernquist stars (Kroupa) + NFW with M200c from the SHMR at z = 0 and c(M).
  nice -n 15 python3 -I -B lfx1_g10d.py            -> lfx1_g10d.json / .out
  nice -n 15 python3 -I -B lfx1_g10d.py --mutate   -> lfx1_g10d_MUTATE.json / .out (halo x 0 = Newton)
LCDM's component is LCDM's halo. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import json, math, os, sys
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
QX = os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")
MUT = "--mutate" in sys.argv; STEM = "lfx1_g10d" + ("_MUTATE" if MUT else ""); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
src = open(QX).read(); cut = src.index("RES = dict(tag=TAG"); NSQ = {"__file__": QX, "__name__": "qx18_lib"}
_a = sys.argv; sys.argv = [QX]; exec(compile(src[:cut], QX, "exec"), NSQ); sys.argv = _a
GAL, A0, RADII, LINE = NSQ["GAL"], NSQ["A0"], NSQ["RADII"], NSQ["LINE"]
RES = dict(lane="LFX1", row="G10d", mutate=MUT, checks={}, runs={})
P("LFX1 G10d: LCDM's predicted halo on QX18's 7 X-ray ellipticals. kappa = 1/2 FITTED; footings never pooled.")

# K(f): the law's nu against UDP1's nu (formula quoted from udp1.py line 63)
def nu_lane(y): return 0.5 + np.sqrt(0.25 + 1.0 / np.asarray(y, float))
ul = open(os.path.join(REPO, "closure_2026_11_19", "UDP1_udg_population_host_field", "udp1.py")).read().splitlines()
assert "return 0.5 + np.sqrt(0.25 + 1.0 / y)" in ul[62], ul[62]
def nu_udp1(y): y = np.maximum(np.asarray(y, float), 1e-14); return 0.5 + np.sqrt(0.25 + 1.0 / y)
dn = max(abs(float(nu_lane(y) - nu_udp1(y))) for y in (1e-3, 0.1, 1.0, 10.0, 1e3))
# and QX18's glaw is g = nu(gN/a0) gN
dg = max(abs(NSQ["glaw"](gN, A0["canonical"]) / (float(nu_lane(gN / A0["canonical"])) * gN) - 1) for gN in (1e-12, 1e-11, 1e-10, 1e-9))
RES["checks"]["Kf_nu"] = dict(max_abs=dn, glaw_rel=dg, pass_=dn <= 1e-12 and dg <= 1e-12)
P(f"K(f) nu vs udp1.py line 63: max |d| {dn:.1e}; QX18 glaw = nu gN: max rel {dg:.1e} -> {'PASS' if RES['checks']['Kf_nu']['pass_'] else 'FAIL'}")

# K0(e): QX18's D reproduced
k0 = {}
for f, a0 in A0.items():
    per, _ = NSQ["offsets"](a0, "uk"); k0[f] = float(np.mean(per))
okk = abs(k0["canonical"] - 0.210) <= 1e-3 and abs(k0["alt"] - 0.189) <= 1e-3
RES["checks"]["K0e_qx18"] = dict(D=k0, pass_=okk); P(f"K0(e) QX18 D (Kroupa) {k0['canonical']:+.4f} / {k0['alt']:+.4f} vs +0.210 / +0.189 -> {'PASS' if okk else 'FAIL'}")
if not (okk and RES["checks"]["Kf_nu"]["pass_"]): P("A K check failed: NOT COMPUTED."); sys.exit(1)

# LCDM ingredients (criteria): SHMR-M (Moster 2013, z = 0, M200c), SHMR-B (Behroozi 2013 z = 0, M_vir read as M200c),
# c-DM (Dutton & Maccio 2014, 200c, z = 0), c-D (Duffy 2008, 200c, z = 0); h 0.7; rho_crit 277.5 h^2 Msun/kpc^3
h = 0.7; RHOC = 277.5 * h * h
def moster(lM): M1 = 10 ** 11.590; r = 10 ** lM / M1; return math.log10(2 * 0.0351 * 10 ** lM / (r ** -1.376 + r ** 0.608))
def behroozi(lM):
    le, lM1, al, de, ga = -1.777, 11.514, -1.412, 3.508, 0.316
    f = lambda x: -math.log10(10 ** (al * x) + 1) + de * (math.log10(1 + math.exp(x))) ** ga / (1 + math.exp(min(10 ** (-x), 700.0)))
    return le + lM1 + f(lM - lM1) - f(0.0)
def inv(fs, lMs):
    g = lambda l: fs(l) - lMs
    return 16.5 if g(16.5) < 0 else (8.0 if g(8.0) > 0 else brentq(g, 8.0, 16.5, xtol=1e-10))
def conc(M, kind): return 10 ** (0.905 - 0.101 * math.log10(M * h / 1e12)) if kind == "DM" else 5.71 * (M / (2e12 / h)) ** (-0.084)
mn = lambda y: math.log(1 + y) - y / (1 + y)
HM = 0.0 if MUT else 1.0
def Mpred(g, r, ups, shmr, ck):
    Ms = g[ups] * g["LK"]; lMh = inv(moster if shmr == "M" else behroozi, math.log10(g["uk"] * g["LK"]))   # SHMR read on the Kroupa mass
    Mh = 10 ** lMh; c = conc(Mh, ck); R2 = (3 * Mh / (4 * math.pi * 200 * RHOC)) ** (1 / 3); rs = R2 / c
    return g["Mstar"](r, g[ups]) + HM * Mh * mn(min(r, R2) / rs) / mn(c), Mh, c, R2
def Drun(shmr="M", ck="DM", ups="uk", plant_obs=None):
    per = {}; pts = {}
    for g in GAL:
        ds = []
        for m in RADII:
            r = m * g["Re"]; mp = Mpred(g, r, ups, shmr, ck)[0]; mo = g["Mobs"](r) if plant_obs is None else plant_obs(g, r)
            ds.append(math.log10(mo / mp))
        per[g["name"]] = float(np.mean(ds)); pts[g["name"]] = ds
    return float(np.mean(list(per.values()))), per, pts
word = lambda D: "PASSES" if abs(D) <= LINE else "FAILS"
VARS = [("primary: Moster13 + DM14, Kroupa", dict()), ("SHMR-B", dict(shmr="B")), ("c-D (Duffy08)", dict(ck="D"))]
for lab, kw in VARS:
    D, per, pts = Drun(**kw); RES["runs"][lab] = dict(D=D, per=per, pts=pts, word=word(D))
    P(f"[{lab}] D {D:+.4f} -> {word(D)}")
    if lab.startswith("primary"):
        for g in GAL:
            _, Mh, c, R2 = Mpred(g, 2 * g["Re"], "uk", "M", "DM")
            P(f"    {g['name']:8s} log M* {math.log10(g['uk'] * g['LK']):.2f} log M200c(pred) {math.log10(Mh):.2f} (Humphrey fit Mvir {math.log10(g['Mvir']):.2f}) c {c:.1f}  d {per[g['name']]:+.3f}  pts " + ", ".join(f"{x:+.3f}" for x in pts[g["name"]]))
Ds, _, _ = Drun(ups="us"); RES["runs"]["information: Salpeter stars, same halo"] = dict(D=Ds); P(f"[information] Salpeter stars, same halo: D {Ds:+.4f}")
w0 = RES["runs"]["primary: Moster13 + DM14, Kroupa"]["word"]; fr = [l for l, _ in VARS if RES["runs"][l]["word"] != w0]
RES["word"] = w0 + ("" if not fr else " (FRAGILE: " + ", ".join(f"{l} {RES['runs'][l]['word']}" for l in fr) + ")")
P(f"WORD G10d LCDM (no footing): {RES['word']}   (form B graded +0.210 / +0.189, FAILS at the line; decision 12-08a NOT DECIDED (RED TEAM))")
if not MUT:
    Dm, _, _ = Drun(plant_obs=lambda g, r: Mpred(g, r, "uk", "M", "DM")[0]); RES["checks"]["mock"] = dict(D=Dm, pass_=abs(Dm) <= 1e-12)
    P(f"Planted mock (M_obs := LCDM primary): D {Dm:+.1e} -> {'PASS' if abs(Dm) <= 1e-12 else 'FAIL'}")
else:
    Dn = []; dmax = 0.0
    for g in GAL:
        for m in RADII:
            r = m * g["Re"]; dmax = max(dmax, abs(Mpred(g, r, "uk", "M", "DM")[0] / g["Mstar"](r, g["uk"]) - 1))
    newton = float(np.mean(NSQ["offsets"](A0["canonical"], "uk", law=NSQ["gnewt"])[0]))
    Dz = RES["runs"]["primary: Moster13 + DM14, Kroupa"]["D"]
    J = json.load(open(os.path.join(HERE, "lfx1_g10d.json")))
    bites = abs(Dz - J["runs"]["primary: Moster13 + DM14, Kroupa"]["D"]) > 0.05
    RES["checks"]["MUTATE"] = dict(mass_eq_newton_rel=dmax, D_halo0=Dz, D_newton_qx18=newton, bites=bites)
    P(f"MUTATE halo x 0: M_pred = stars to {dmax:.1e}; D {Dz:+.4f} vs QX18's Newton {newton:+.4f} (|d| {abs(Dz - newton):.1e}); moves from primary: {'BITES' if bites else 'NO'}")
P("kappa = 1/2 FITTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(OUT) + "\n")

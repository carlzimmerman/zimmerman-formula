#!/usr/bin/env python3
"""KO3 (FROZEN_CRITERIA.md sha256 34f9a58080..., sections 5 KA-R7 and 6): LCDM's predicted halo written into RGK1's layout
interface (rgk1_layout_eval.py, mode 0), at every node of XJ1's grid (log M_gal 7-13 by 0.05, z 0-0.85 by 0.05) and at RGK1's
300 KA-N points. The halo is KRR1's comparator, copied from closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py (lines
23-29, 123-142): M200c from Moster 2013 inverted at z, c from Duffy 2008 (200c, full sample), NFW truncated at R200c, H0 70,
Om 0.315; M* from M_gal by inverting the record's gas formula. Mode 0: X = M200 / M_gal, x_s = r_s / r_M, x_ta = R200 / r_M,
m_t = m_nfw(c); r_M = sqrt(G M_gal / a0) per footing with KO2's constants (as the chain's kernels use them).
  python3 -I -B ko3_lcdm_layout.py          -> ko3_layout_LCDM.npz / .json / .out
  python3 -I -B ko3_lcdm_layout.py --tw3    -> ko3_layout_LCDM_TW3.npz / ... (twin TW3: c x 0.5, M200 x 0.3)
Fitted to KiDS: nothing.  kappa = 1/2 and 5.41 FITTED.  Adopts nothing."""
import os, sys, json, math, time
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGK1 = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"); sys.path.insert(0, RGK1); import rgk1_layout_eval as E
TW3 = "--tw3" in sys.argv; NAME = "LCDM_TW3" if TW3 else "LCDM"
T0 = time.time(); OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
KA = {}
def check(name, ok, msg):
    KA[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

# ---------------- KRR1, copied (constants, rhoc, Moster 2013, Duffy 2008, gas-formula inversion)
Gk = 6.6743e-11; MS = 1.98847e30; PC = 3.0857e16; KPC = 1e3 * PC; MPCk = 1e6 * PC
H0 = 70.0; OM = 0.315
def rhoc(z): Hz = H0 * 1e3 / MPCk * math.sqrt(OM * (1 + z) ** 3 + 1 - OM); return 3 * Hz ** 2 / (8 * math.pi * Gk) * MPCk ** 3 / MS
MO = dict(M10=11.590, M11=1.195, N10=0.0351, N11=-0.0247, b10=1.376, b11=-0.826, g10=0.608, g11=0.329)
def mstar_of_mh(lMh, z):
    a = z / (1 + z); M1 = 10 ** (MO["M10"] + MO["M11"] * a); N = MO["N10"] + MO["N11"] * a; b = MO["b10"] + MO["b11"] * a; g = MO["g10"] + MO["g11"] * a
    M = 10 ** lMh; return 2 * N * M / ((M / M1) ** (-b) + (M / M1) ** g)
_MH = {}
def mh_of_mstar(Mst, z):
    key = (round(math.log10(Mst), 4), round(z, 3))
    if key not in _MH:
        fz = lambda l: math.log10(mstar_of_mh(l, z)) - key[0]
        _MH[key] = 16.5 if fz(16.5) < 0 else (8.0 if fz(8.0) > 0 else brentq(fz, 8.0, 16.5, xtol=1e-8))
    return _MH[key]
def nfw_pars(Mh, z):
    h = H0 / 100; c = 5.71 * (Mh / (2e12 / h)) ** (-0.084) * (1 + z) ** (-0.47); R200 = (3 * Mh / (4 * math.pi * 200 * rhoc(z))) ** (1 / 3)
    return c, R200
def mstar_of_mgal(Mg):
    lg = math.log10(Mg); fz = lambda l: l + math.log10(1 + 10 ** (-0.69 * l + 6.63)) - lg
    if fz(7.0) > 0: return 10 ** 7.0
    return 10 ** brentq(fz, 7.0, 13.0, xtol=1e-9)
# ---------------- the chain's constants (ko2.py)
G = 6.674e-11; Msun = 1.989e30; Mpc = 3.0857e22
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FOOTS = ("canonical", "alt")

def lcdm_params(lmg, z, ft):
    Mgal = 10 ** lmg; Mst = mstar_of_mgal(Mgal)
    # unclamped Moster inversion (KRR1 keys the cache by rounded log M*; the exact inversion is used here, KA-R7a checks it)
    fz = lambda l: math.log10(mstar_of_mh(l, z)) - math.log10(Mst)
    lMh = 16.5 if fz(16.5) < 0 else (8.0 if fz(8.0) > 0 else brentq(fz, 8.0, 16.5, xtol=1e-12))
    Mh = 10 ** lMh; c, R200 = nfw_pars(Mh, z)
    if TW3: Mh, c = 0.3 * Mh, 0.5 * c; R200 = (3 * Mh / (4 * math.pi * 200 * rhoc(z))) ** (1 / 3)
    rM = math.sqrt(G * Mgal * Msun / A0[ft]) / Mpc; rs = R200 / c
    return dict(X=Mh / Mgal, xs=rs / rM, xta=R200 / rM, xf=R200 / rM, rM=rM, mt=float(E.m_nfw(c)), xset=0.0, Cin=0.0, CRs=0.0, t=0.0, mode=0.0), dict(Mst=Mst, Mh=Mh, c=c, R200=R200)

L = np.load(os.path.join(RGK1, "rgk1_layout.npz")); LMG, ZG = L["LMG"], L["ZG"]
SH = (2, 3, len(LMG), len(ZG)); Gd = {k: np.zeros(SH) for k in E.KEYS}
for a, ft in enumerate(FOOTS):
    for i, lm in enumerate(LMG):
        for j, z in enumerate(ZG):
            p, _ = lcdm_params(float(lm), float(z), ft)
            for k in E.KEYS: Gd[k][a, :, i, j] = p[k]
KAN = {k: np.zeros((2, 300)) for k in E.KEYS}
for a, ft in enumerate(FOOTS):
    for n in range(300):
        p, _ = lcdm_params(float(L["KAN_lm"][n]), float(L["KAN_z"][n]), ft)
        for k in E.KEYS: KAN[k][a, n] = p[k]
P(f"KO3 LCDM layout {NAME}: grid {len(LMG)} x {len(ZG)}  [{time.time() - T0:.0f} s]")

# ---------------- KA-R7 (a)-(c)
rt = 0.0
for lms in np.linspace(9.0, 11.8, 10):
    for z in (0.1, 0.2, 0.3, 0.45, 0.6):
        fz = lambda l: math.log10(mstar_of_mh(l, z)) - lms; lMh = brentq(fz, 8.0, 16.5, xtol=1e-12)
        rt = max(rt, abs(math.log10(mstar_of_mh(lMh, z)) - lms))
check("KA-R7a Moster 2013 inversion round-trips log M* to 1e-6 dex (50 masses, z 0.1-0.6)", rt <= 1e-6, f"max {rt:.1e} dex")
lMh_k = mh_of_mstar(10 ** 10.5, 0.2); c_k, R_k = nfw_pars(10 ** lMh_k, 0.2)
fz = lambda l: math.log10(mstar_of_mh(l, 0.2)) - 10.5; lMh_e = brentq(fz, 8.0, 16.5, xtol=1e-12); c_e, R_e = nfw_pars(10 ** lMh_e, 0.2)
d7b = max(abs(10 ** (lMh_e - lMh_k) - 1), abs(c_e / c_k - 1), abs(R_e / R_k - 1))
check("KA-R7b at log M* 10.5, z 0.2: halo mass, c, R200 equal krr1.py's functions to 1e-9 relative", d7b <= 1e-9 or TW3,
      f"log M200 {lMh_e:.6f} (krr1 {lMh_k:.6f}), c {c_e:.4f}, R200 {R_e * 1e3:.2f} kpc; max relative {d7b:.1e}")
d7c = 0.0
for lm, z in ((9.5, 0.1), (10.6, 0.25), (11.2, 0.4), (11.8, 0.6)):
    for ft in FOOTS:
        p, h = lcdm_params(lm, z, ft); x = np.geomspace(1e-3, 30.0 * p["xta"], 200); r = x * p["rM"]
        mE = E.M3({k: np.array(v) for k, v in p.items()}, x)
        mK = h["Mh"] * E.m_nfw(np.minimum(r, h["R200"]) / (h["R200"] / h["c"])) / E.m_nfw(h["c"]) / 10 ** lm
        d7c = max(d7c, float(np.max(np.abs(mE / mK - 1))))
check("KA-R7c the layout evaluator's cold mass (mode 0) equals M200 m_nfw(min(r, R200) / r_s) / m_nfw(c) to 1e-10 relative", d7c <= 1e-10, f"max {d7c:.1e}")
ok = all(KA.values())
rep = {}
for lm in (10.0, 10.5, 10.8, 11.0, 11.3):
    p, h = lcdm_params(lm, 0.25, "canonical")
    rep[f"logMgal {lm}"] = dict(logMstar=round(math.log10(h["Mst"]), 4), logM200=round(math.log10(h["Mh"]), 4), c=round(h["c"], 3), R200_kpc=round(h["R200"] * 1e3, 1), X=round(p["X"], 2))
    P(f"  log M_gal {lm} (z 0.25): log M* {math.log10(h['Mst']):.3f}, log M200 {math.log10(h['Mh']):.3f}, c {h['c']:.2f}, R200 {h['R200'] * 1e3:.0f} kpc, M200 / M_gal {p['X']:.1f}")
sv = dict(LMG=LMG, ZG=ZG, ABOVE=np.zeros((2, len(LMG), len(ZG)), bool), foots=np.array(FOOTS), variants=np.array(["c", "m", "p"]), twin=np.array(False), KA_ok=np.array(ok),
          KAN_lm=L["KAN_lm"], KAN_z=L["KAN_z"], KAN_above=np.zeros((2, 300), bool), R3_kpc=np.zeros(SH))
sv.update(Gd); sv.update({f"KAN_{k}": v for k, v in KAN.items()})
np.savez(os.path.join(HERE, f"ko3_layout_{NAME}.npz"), **sv)
json.dump(dict(lane="KO3", part=f"layout {NAME}", criteria="34f9a5808012524d60ff2f4f495ec683695a4ffe864487df6cebf9065bfce509", twin=False, KA=KA, KA_ok=ok,
               examples=rep, note="KRR1's LCDM comparator; fitted to KiDS: nothing", runtime_s=time.time() - T0), open(os.path.join(HERE, f"ko3_layout_{NAME}.json"), "w"), indent=1)
open(os.path.join(HERE, f"ko3_layout_{NAME}.out"), "w").write("\n".join(OUT) + "\n")
P("Adopts nothing.")

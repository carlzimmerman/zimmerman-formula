#!/usr/bin/env python3
"""DR4EA1 phase 1: what DR4 epoch astrometry could detect (DRAFT, NOT IN FORCE). Numpy only (plus the frozen pipeline's
error table and mass-magnitude relation, imported read-only as DR4CS1's cs1_power.py does). No network, no data file,
no catalogue velocity. Fixed seeds.
  python3 -I -B ea1_sensitivity.py      (writes ea1_sensitivity.out / .json)
Grid: primary 0.5 and 1.0 Msun; distance 100, 250, 400 pc; noise level of G = 12, 14, 16 (all 18 combinations are run, the
physical ones flagged); companion separation a = 0.3-1000 AU; companion mass 0.01-1.0 Msun, dark (no light) or a main-sequence
star (light from the pipeline's M_G(M)); circular orbits, isotropic orientation, random phase, 300 draws per cell.
Detector: D1 | D2 | D3 at a per-star false-alarm rate of 1 % (0.33 % each), k = 1 (no field contamination of the scale).
"""
import json, os, socket, sys
sys.dont_write_bytecode = True
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4EA1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE); import ea1_engine as E; sys.path.pop(0)
sys.path.insert(0, os.path.join(REPO, "prep_2026/gaia_dr4_prep")); import wide_binary_pipeline as wbp; sys.path.pop(0)
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def LG(m):
    m = np.asarray(m, float)
    return np.where(m >= 0.08, 10 ** (-0.4 * wbp.MG_of_mass(np.maximum(m, 0.08))), 0.0)


def sig_mu(G):
    return wbp.sigma_pm(G, True) * E.FAC_REAL * E.FAC_INFL


pat = E.make_patterns(256, seed=20261203)
det = E.Detector(0.01)
A_LIST = [0.3, 1, 3, 10, 30, 100, 300, 1000]
M_LIST = [0.01, 0.02, 0.05, 0.08, 0.13, 0.2, 0.3, 0.5, 0.75, 1.0]
ND = 300
P("DR4EA1 sensitivity grid (DRAFT, NOT IN FORCE). Planning model of ea1_engine.py; circular orbits; FAR 1 % per star.")
P(f"sigma_mu (true, mas/yr per component) at G 12 / 14 / 16: {sig_mu(12):.4f} / {sig_mu(14):.4f} / {sig_mu(16):.4f}; "
  f"implied per-transit AL sigma_e {sig_mu(12) / np.sqrt(pat['cmu'].mean()):.3f} / {sig_mu(14) / np.sqrt(pat['cmu'].mean()):.3f} / "
  f"{sig_mu(16) / np.sqrt(pat['cmu'].mean()):.3f} mas")
P(f"thresholds: D1, D2 > {det.q[0]:.2f} (chi2 2 dof, p = {det.p:.4f}); D3 > {det.q[2]:.1f} (chi2 {E.N_TR - 9} dof)")
P(f"M_G(0.5) = {float(wbp.MG_of_mass(0.5)):.2f}, M_G(1.0) = {float(wbp.MG_of_mass(1.0)):.2f}: physical G at 100/250/400 pc "
  f"{[round(float(wbp.MG_of_mass(0.5)) + 5 * np.log10(dd / 10), 1) for dd in (100, 250, 400)]} (0.5 Msun), "
  f"{[round(float(wbp.MG_of_mass(1.0)) + 5 * np.log10(dd / 10), 1) for dd in (100, 250, 400)]} (1.0 Msun)")
P("Columns: a (AU), P (yr), rho (arcsec), m50 = smallest companion mass with detection probability >= 0.5 (dark / luminous),")
P("m50_RUWE = smallest mass with P(RUWE >= 1.4) >= 0.5 (dark), m_10% = smallest dark mass whose median |dv| >= 0.03 km/s")
P("(10 % of a 0.3 km/s wide-pair circular speed), dv(0.1 dark) and dv(0.3 lum) = median |bias of the 66-month proper motion| in km/s.")
rng = np.random.default_rng(31)
RES = []


def cell(M1, d, G, a, m, lum):
    n = ND
    Pyr = np.sqrt(a ** 3 / (M1 + m)) * np.ones(n)
    inc = np.arccos(rng.uniform(-1, 1, n)); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    idx = rng.integers(0, 256, n)
    x, y = E.kepler_offsets(Pyr, np.zeros(n), np.full(n, a), inc, Om, om, M0, pat["t"][idx])
    B = m / (M1 + m); beta = float(LG(m) / (LG(m) + LG(M1))) if lum else 0.0
    fac = -(B - beta) * 1000.0 / d                      # AU -> mas photocentre
    st = E.star_stats(pat, idx, np.full(n, sig_mu(G)), fac * x, fac * y, rng)
    dv = E.KMS_PER_MASYR_KPC * np.hypot(st["dmu_x"], st["dmu_y"]) * d / 1000
    return float(det.flag(st).mean()), float((st["ruwe"] >= 1.4).mean()), float(np.median(dv))


for M1 in (0.5, 1.0):
    for d in (100, 250, 400):
        Gphys = float(wbp.MG_of_mass(M1)) + 5 * np.log10(d / 10)
        for G in (12, 14, 16):
            phys = abs(G - Gphys) <= 1.5 or (G == 16 and Gphys > 16)
            P(f"\nM1 {M1} Msun, d {d} pc, noise of G {G}{'  [near physical G ' + format(Gphys, '.1f') + ']' if phys else ''}")
            P(f"{'a':>6s} {'P':>7s} {'rho':>6s} {'m50 dark':>9s} {'m50 lum':>8s} {'m50 RUWE':>9s} {'m_10%':>6s} {'dv(0.1d)':>9s} {'dv(0.3l)':>9s}")
            for a in A_LIST:
                rows = {}
                for lum in (False, True):
                    for m in M_LIST:
                        if lum and m > M1: continue
                        rows[(lum, m)] = cell(M1, d, G, a, m, lum)
                def m50(lum, col):
                    for m in M_LIST:
                        if (lum, m) in rows and rows[(lum, m)][col] >= 0.5: return m
                    return None
                m10 = next((m for m in M_LIST if rows[(False, m)][2] >= 0.03), None)
                f = lambda v: f"{v:.2f}" if v is not None else ">1"
                Pyr = np.sqrt(a ** 3 / (M1 + 0.1))
                dv01 = rows[(False, 0.13)][2] if (False, 0.13) in rows else float("nan")
                dv01 = rows[(False, 0.08)][2]
                dv03 = rows[(True, 0.3)][2]
                P(f"{a:6.1f} {Pyr:7.2f} {a / d:6.3f} {f(m50(False, 0)):>9s} {f(m50(True, 0)):>8s} {f(m50(False, 1)):>9s} {f(m10):>6s} {dv01:9.3f} {dv03:9.3f}")
                RES.append(dict(M1=M1, d=d, G=G, physical=bool(phys), a=a, P_yr=float(Pyr), rho=a / d, m50_dark=m50(False, 0), m50_lum=m50(True, 0),
                                m50_ruwe_dark=m50(False, 1), m_10pct=m10, dv_008_dark=dv01, dv_03_lum=dv03))
P("\nNote: dv(0.1d) column uses m = 0.08 Msun (dark); 'm50 lum' only up to m = M1. Circular orbits only; eccentric orbits widen the")
P("detectable window at long period slightly (periastron passages) and are used in ea1_power.py.")
json.dump(RES, open(os.path.join(HERE, "ea1_sensitivity.json"), "w"), indent=1)
open(os.path.join(HERE, "ea1_sensitivity.out"), "w").write("\n".join(OUT) + "\n")

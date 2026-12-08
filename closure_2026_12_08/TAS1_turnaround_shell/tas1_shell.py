#!/usr/bin/env python3
"""TAS1 closed forms for a gravitating shell's lensing (criteria section 2) and K1 (math) against direct quadrature.
Units: R, r_s in Mpc; M in Msun; Sigma and DeltaSigma in Msun / Mpc^2 (divide by 1e12 for Msun / pc^2).
    python3 -I -B tas1_shell.py    -> tas1_k1.out / tas1_k1.json
Derivation (thin shell, mass M_s at radius r_s, x = R / r_s):
  Sigma(R) = 2 int_R^inf rho r dr / sqrt(r^2 - R^2) with rho = M_s delta(r - r_s) / (4 pi r_s^2)
           = M_s / (2 pi r_s sqrt(r_s^2 - R^2))  (R < r_s), 0 (R > r_s).
  M_2D(R) = M_s - (mass at |z| ... outside the cylinder) = M_s (1 - sqrt(1 - x^2)) (R < r_s) [the cap fraction of a
  sphere outside the cylinder is sqrt(1 - x^2)], M_s (R > r_s).
  DeltaSigma = M_2D / (pi R^2) - Sigma. Small x: M_2D / (pi R^2) -> M_s (1/2 + x^2/8) / (pi r_s^2),
  Sigma -> M_s (1/2 + x^2/4) / (pi r_s^2): DeltaSigma -> -M_s x^2 / (8 pi r_s^2) < 0. Outside: M_s / (pi R^2) > 0.
Top-hat thick shell r1 < r < r2 = uniform sphere (r2) minus uniform sphere (r1) at one density rho:
  uniform sphere radius a, density rho: M_2D = (4/3) pi rho a^3 (1 - (1 - R^2/a^2)^{3/2}), Sigma = 2 rho sqrt(a^2 - R^2) (R < a).
Carl's idea (2026-12-08). Adopts nothing."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))

def _sph(R, a, rho):
    R = np.asarray(R, float); x2 = np.clip((R / a) ** 2, 0, 1); m = (4 / 3) * math.pi * rho * a ** 3
    M2 = m * (1 - (1 - x2) ** 1.5); S = np.where(R < a, 2 * rho * np.sqrt(np.maximum(a * a - R * R, 0)), 0.0); return M2, S
def thick(R, rs, Ms, w):
    r1, r2 = rs * (1 - w / 2), rs * (1 + w / 2); rho = Ms / ((4 / 3) * math.pi * (r2 ** 3 - r1 ** 3))
    a2, s2 = _sph(R, r2, rho); a1, s1 = _sph(R, r1, rho); return a2 - a1, s2 - s1
def dsig_thick(R, rs, Ms, w):
    R = np.asarray(R, float); M2, S = thick(R, rs, Ms, w); return M2 / (math.pi * R ** 2) - S
def sig_thin(R, rs, Ms):
    R = np.asarray(R, float); return np.where(R < rs, Ms / (2 * math.pi * rs * np.sqrt(np.maximum(rs * rs - R * R, 1e-300))), 0.0)
def m2_thin(R, rs, Ms):
    R = np.asarray(R, float); return np.where(R < rs, Ms * (1 - np.sqrt(np.maximum(1 - (R / rs) ** 2, 0))), Ms)
def dsig_thin(R, rs, Ms):
    R = np.asarray(R, float); return m2_thin(R, rs, Ms) / (math.pi * R ** 2) - sig_thin(R, rs, Ms)

if __name__ == "__main__":
    from scipy.integrate import quad
    OUT = []; say = lambda s: (print(s, flush=True), OUT.append(s))
    rs, Ms, w = 1.0, 1.0, 0.2; r1, r2 = rs * (1 - w / 2), rs * (1 + w / 2); rho = Ms / ((4 / 3) * math.pi * (r2 ** 3 - r1 ** 3))
    def sig_num(R):     # line of sight: Sigma(R) = 2 int rho dz over the shell
        lo = math.sqrt(max(r1 * r1 - R * R, 0.0)); hi = math.sqrt(max(r2 * r2 - R * R, 0.0))
        if hi <= 0: return 0.0
        return 2 * quad(lambda z: rho, lo, hi, epsabs=0, epsrel=1e-13)[0]
    def m2_num(R):      # M_2D = int_0^R 2 pi R' Sigma(R') dR' with the inner edge as a break point
        pts = [p for p in (r1, r2) if p < R]; edges = [0.0] + pts + [R]; s = 0.0
        for a, b in zip(edges[:-1], edges[1:]): s += quad(lambda q: 2 * math.pi * q * sig_num(q), a, b, epsabs=0, epsrel=1e-12, limit=400)[0]
        return s
    Rs = [0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 0.85, 1.15, 1.3, 1.6, 2.2, 3.0]
    worst = 0.0; rows = []
    for R in Rs:
        num = m2_num(R) / (math.pi * R * R) - sig_num(R); cf = float(dsig_thick(R, rs, Ms, w)); ref = Ms / (math.pi * R * R)
        e = abs(num - cf) / ref; worst = max(worst, e); rows.append(dict(R=R, numerical=num, closed=cf, rel_to_MsPiR2=e))
        say(f"K1 thick shell R/r_s {R:5.2f}: closed {cf:+.8e}, quadrature {num:+.8e}, |d| / (M_s/pi R^2) {e:.1e}")
    ka = worst <= 1e-4
    w2 = 1e-4; worst2 = 0.0
    for R in [0.05, 0.2, 0.5, 0.8, 0.95, 0.98, 1.02, 1.05, 1.5, 3.0]:
        a = float(dsig_thick(R, rs, Ms, w2)); b = float(dsig_thin(R, rs, Ms)); e = abs(a - b) / (Ms / (math.pi * R * R)); worst2 = max(worst2, e)
    kb = worst2 <= 1e-4
    small = [float(dsig_thin(x, 1.0, 1.0) / (-(x ** 2) / (8 * math.pi))) for x in (1e-2, 3e-2)]
    say(f"K1a thick closed form vs quadrature: worst {worst:.1e} (line 1e-4) -> {'PASS' if ka else 'FAIL'}")
    say(f"K1b thin closed form vs thick at w = 1e-4 (|R/r_s - 1| > 0.01): worst {worst2:.1e} -> {'PASS' if kb else 'FAIL'}")
    say(f"small-x limit DeltaSigma_thin / (-M_s x^2 / 8 pi r_s^2) at x 0.01, 0.03: {small[0]:.6f}, {small[1]:.6f} (-> 1)")
    say(f"sign: DeltaSigma_thin < 0 at every R < r_s sampled: {all(dsig_thin(x, 1.0, 1.0) < 0 for x in np.linspace(0.01, 0.999, 500))}")
    json.dump(dict(K1a=dict(worst=worst, ok=ka, rows=rows), K1b=dict(worst=worst2, ok=kb), small_x=small), open(os.path.join(HERE, "tas1_k1.json"), "w"), indent=1)
    open(os.path.join(HERE, "tas1_k1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if (ka and kb) else 1)

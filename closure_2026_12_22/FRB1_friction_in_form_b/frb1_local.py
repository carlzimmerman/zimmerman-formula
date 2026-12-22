#!/usr/bin/env python3
"""FRB1, local: a light mass moving straight through a uniform patch of the galaxy (hot stars, and either a hot halo or held charge at rest).
Linear response in wavevector space, k from 1/r to 1/b0, density at distance 1/k averaged as in SSC1's formula.
Gives the known answers K1, K2, K3, K5, the straight-line friction (i) of A-soft, how well held charge keeps up, and what that does to the stars' wake.
--planted: the clock's push on its charge turned round (w0^2 negative).    kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import os, sys
import numpy as np
from scipy.special import wofz, k0, k1
from frb1_model import G, GYR, R, A0, GALS, SOFT, Gal, drag, cells, nu, fchi
PL = "--planted" in sys.argv; out = []; ok = []
def P(*a): print(*a); out.append(" ".join(map(str, a)))
def T(name, cond, note=""): ok.append(bool(cond)); P(("PASS " if cond else "FAIL ") + name, note)
Zf = lambda z: 1j * np.sqrt(np.pi) * wofz(z)                                            # plasma dispersion function
GL = np.polynomial.legendre.leggauss
def hot(k, w, rho, sig): z = w / (np.sqrt(2) * k * sig); return 4 * np.pi * G * rho / (k * sig) ** 2 * (1 + z * Zf(z))       # -4 pi G chi/k^2: density answer of a hot medium to a point mass (own gravity left out)
def Mm1(x, cg): cl, cp = 1 / (1 + x) ** 2, 1 / (1 + x); return 1 / (cl * cg ** 2 + cp * (1 - cg ** 2)) - 1                     # M - 1; cg = cosine between k and the pull
def patch(gal, r, m, eta=0.05, n=(60, 48, 24)):
    """pull along x, motion along y (circular orbit). Returns averages over the stars' wake"""
    V = gal.at(gal.Vc, r); x = gal.at(gal.x, r); ss = gal.at(gal.sb, r); O = V / r; b0 = np.hypot(G * m / (V ** 2 + 2 * ss ** 2), SOFT)
    lk = np.linspace(np.log(1 / r), np.log(1 / b0), n[0]); a, wa = GL(n[1]); f = (np.arange(n[2]) + 0.5) * np.pi / n[2]; k, c, ph = np.meshgrid(np.exp(lk), a, f, indexing="ij"); wt = np.gradient(lk)[:, None, None] * wa[None, :, None] * np.ones_like(ph) / n[2]
    from scipy.integrate import cumulative_trapezoid as ct
    def mean(rho): K = ct(rho * R, R, initial=0) + 0.5 * rho[0] * R[0] ** 2; b = 1 / k; return (np.interp(r + b, R, K) - np.interp(np.abs(r - b), R, K)) / (2 * r * b)
    w = k * V * c + 1j * eta * O; cg = np.sqrt(1 - c ** 2) * np.cos(ph); W2 = 4 * np.pi * G * mean(gal.rt); w02 = W2 * Mm1(x, cg) * (-1 if PL else 1); D = W2 / (w02 - w ** 2); D0 = W2 / w02
    h = hot(k, w, mean(gal.rb), ss); pw = k ** 2 * c * wt; base = (pw * h.imag).sum(); dyn = (pw * (h * (1 + D) ** 2).imag).sum(); sta = (pw * h.imag * (1 + D0) ** 2).sum()
    return dict(stars=dyn / base, law=sta / base, keep=(pw * h.imag * D.real).sum() / (pw * h.imag * D0).sum(), w0=float(np.sqrt(np.abs(w02).mean()) / O), W=float(np.sqrt(W2.mean()) / O))
if __name__ == "__main__":
    g = Gal("D8", "canonical"); V, s = 20.0, 15.0; rho = 3e7; a, wa = GL(400); pref = lambda f: (G / (2 * np.pi ** 2)) * 2 * np.pi * f
    for nm, sg, v in (("K1 Newton, stars only", 15.0, 20.0), ("K2 ordinary hot halo", 23.0, 27.0)):
        k = 1.7; F = pref((k ** 2 * a * wa * hot(k, k * v * a, rho, sg).imag).sum()); C = 4 * np.pi * G ** 2 * rho * fchi(v / (np.sqrt(2) * sg)) / v ** 2; T(nm + ": drag per unit ln k from linear response over Chandrasekhar's", abs(F / C - 1) < 0.05, f"{F / C:.6f}")
    x = 0.2; h = 1e-5; law = lambda q: q * q / (1 + q); al = 2 * h / (law(x + h) - law(x - h)); ac = x / law(x); sg = -1 if PL else 1; e = max(abs((1 + sg / Mm1(x, 1)) / al - 1), abs((1 + sg / Mm1(x, 0)) / ac - 1)); T("K3 static answer of held charge against the law differentiated numerically, along and across", e < 0.01, f"worst {e:.1e}")
    w = np.linspace(-60, 60, 600001); W2, w2 = 4.0, 0.7 * (-1 if PL else 1); D = W2 / (w2 - (w + 0.02j) ** 2); sm = np.trapz(w * D.imag, w) / np.pi; T("K5 sum rule: strength of the answer over the charge's mass", abs(sm / W2 - 1) < 0.01, f"{sm / W2:.4f}")
    z = 0.01; T("second route for the straight line: energy left in independent swinging charge elements over 4 pi G^2 M^2 rho/V^2 ln(V/(w0 b))", abs(z * k0(z) * k1(z) / np.log(1 / z) - 1) < 0.05 and not PL, f"{z * k0(z) * k1(z) / np.log(1 / z):.4f} at w0 b/V = 0.01 (it is ln(1.12 V/(w0 b)))")
    P("\n(i) straight line through held charge at rest. Friction times in Gyr; ratios t/t_world. keep = in-step answer over static (law) answer; stars = stars' wake over Newton's; law = what the law would make it (not times 0.66)")
    P("    w0/Om, W/Om: swing frequency and free-fall frequency of the charge over the orbit's")
    for foot in A0:
        rows = []
        for n in GALS:
            q = Gal(n, foot)
            for f in (0.5, 1.0, 2.0):
                r = f * q.Re; v = q.at(q.Vc, r)
                for m in (1e5, 1e6):
                    p = patch(q, r, m); p2 = patch(q, r, m, eta=0.1); s_, h_ = drag(q, "H", r, m, cold=True, parts=True); S, L, H = [drag(q, w, r, m) for w in "SLH"]; A = s_ * p["stars"] + h_; rows.append((A / S, A / L, A / H, h_ / A, p["keep"]))
                    P(f"  {foot:9s} {n:3s} r {r:4.2f} m {m:.0e}: t {v / A * GYR:6.2f}  t/tS {S / A:.3f} t/tL {L / A:5.2f} t/tH {H / A:.2f}  charge's share {h_ / A:.2f}  keep {p['keep']:+.2f} ({p2['keep']:+.2f})  stars {p['stars']:+.2f} ({p2['stars']:+.2f}) law {p['law']:5.1f}  w0/Om {p['w0']:.2f} W/Om {p['W']:.2f}")
        q = np.median(np.array(rows), 0); P(f"  {foot}: medians  rate over S {q[0]:.1f}, over L {q[1]:.2f}, over H {q[2]:.2f}; charge's share {q[3]:.2f}; keep {q[4]:+.2f}; cells within 25 per cent of H: {int(sum(0.8 <= 1 / a[2] <= 1.25 for a in rows))} of {len(rows)}, of L: {int(sum(0.8 <= 1 / a[1] <= 1.25 for a in rows))}, of S: {int(sum(0.8 <= 1 / a[0] <= 1.25 for a in rows))}")
    P(f"{sum(ok)} of {len(ok)} checks pass"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "frb1_local_PLANTED.out" if PL else "frb1_local.out"), "w").write("\n".join(out) + "\n"); sys.exit(sum(ok) != len(ok))

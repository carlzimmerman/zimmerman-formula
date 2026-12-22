#!/usr/bin/env python3
"""FRB1, beyond first order: up to 1e5 elements of held charge round the orbit of a star cluster. Each swings about its place with the local frequency of
the first-order theory (4 pi G rho (M - 1), mean over directions) and may be thrown far; streams may cross. Shows what the first-order modes leave out:
charge near the cluster's path that is scattered at every passage. The spin (circle) and the energy gained by the charge give the friction.
Usage: frb1_elements.py [--planted]     --planted: elements without the spring (free cold matter), which must break check E1.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import ctypes as C, os, subprocess, sys, tempfile
import numpy as np
from frb1_model import G, GYR, R, SOFT, Gal, drag
from frb1_global import orbit, worlds, FG
PL = "--planted" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); D = C.POINTER(C.c_double); ptr = lambda a: a.ctypes.data_as(D)
so = os.path.join(tempfile.mkdtemp(), "frb1_elements.so"); subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", so, os.path.join(HERE, "frb1_elements.c")], check=True); lib = C.CDLL(so)
lib.swing.argtypes = [C.c_long, D, D, D, D, D, C.c_long, D, D, D, C.c_double, C.c_double, C.c_double, C.c_long, D]
def go(g, f, M, ratio=1, norb=10, n=40000, seed=1, eps=SOFT, free=False, shell=None, per=None):
    """rings of 16 elements, placed with more of them near the path; shell = (b1, b2): only charge at these distances from the path (circle)"""
    r0 = f * g.Re; V = g.at(g.Vc, r0); per = per or int(2 * np.pi * r0 / (0.2 * np.hypot(eps, G * M / V ** 2))); per = 1280 * max(1, round(per / 1280)); t, rc, ph, Tc = orbit(g, r0, ratio, norb, norb * per + 1); rng = np.random.default_rng(seed); nr = n // 16
    bmax = 2.0 * r0
    if ratio == 1:                                                                                          # polar coordinates b, psi round the circle, uniform in ln b
        b1, b2 = shell or (0.3 * eps, 0.98 * r0); b = np.exp(np.log(b1) + (rng.permutation(nr) + rng.random(nr)) / nr * np.log(b2 / b1)); ps = 2 * np.pi * rng.random(nr); q, z = r0 + b * np.cos(ps), b * np.sin(ps); w = 2 * np.pi * q * 2 * np.pi * b ** 2 * np.log(b2 / b1) / nr
    else: ra, rp = rc.max(), rc.min(); q = rng.uniform(0.02 * r0, ra * 1.3, nr); zz = 1.3 * r0; u = rng.uniform(-1, 1, nr); s0 = 0.02 * r0; z = np.sign(u) * s0 * (np.exp(np.abs(u) * np.log(1 + zz / s0)) - 1); w = 2 * np.pi * q * (ra * 1.3 - 0.02 * r0) * 2 * np.log(1 + zz / s0) * (np.abs(z) + s0) / nr
    r = np.hypot(q, z); a = rng.random(nr) * 2 * np.pi; A = (a[:, None] + 2 * np.pi * np.arange(16)[None, :] / 16).ravel(); q, z, w, r = [np.repeat(k, 16) for k in (q, z, w / 16, r)]; m = w * g.at(g.rt, r); x = g.at(g.x, r); w2 = FG * g.at(g.rt, r) * (x + x * x / 3 + x / 3 * 1) * (0 if free else 1)
    X = np.ascontiguousarray(np.stack([q * np.cos(A), q * np.sin(A), z], 1)); v = np.zeros_like(X); ramp = np.clip(t / Tc, 0, 1); ramp = ramp ** 2 * (3 - 2 * ramp); keep = per // 10; out = np.zeros((len(t) // keep + 2, 2)); cx, cy, gm = [np.ascontiguousarray(k) for k in (rc * np.cos(ph), rc * np.sin(ph), G * M * ramp)]
    lib.swing(len(X), ptr(X), ptr(v), ptr(X.copy()), ptr(np.ascontiguousarray(w2)), ptr(np.ascontiguousarray(m)), len(t) - 1, ptr(cx), ptr(cy), ptr(gm), eps ** 2, t[1] - t[0], V, keep, ptr(out)); k = np.arange((len(t) - 1) // keep + 1) * keep; L, E = out[: len(k)].T; tt = t[k]; i = tt >= Tc * 0.999
    v2 = (np.gradient(rc, t) ** 2 + (rc * np.gradient(ph, t)) ** 2)[t >= Tc].mean(); orb = (t, rc, ph, None, None, Tc); s = lambda y: np.polyfit(tt[i], y[i], 1)[0]
    return (s(L) / (M * r0 * V) if ratio == 1 else np.nan), s(E) / (M * v2), (tt, L, E, Tc)
if __name__ == "__main__":
    out = []; ok = []
    def P(*a): print(*a, flush=True); out.append(" ".join(map(str, a)))
    def T(name, cond, note=""): ok.append(bool(cond)); P(("PASS " if cond else "FAIL ") + name, note)
    from frb1_global import Halo, graded
    g = Gal("UDG", "canonical"); cold = lambda f, M: drag(g, "H", f * g.Re, M, cold=True, parts=True)[1] / g.at(g.Vc, f * g.Re); unit = lambda M: FG * G * M * g.at(g.rt, 1.9) / g.at(g.Vc, 1.9) ** 3
    a, a2 = np.array(go(g, 1.0, 1e4, n=16000, eps=0.05, shell=(0.3, 1.8), free=PL)[:2]) / unit(1e4)
    T("E1 light cluster on a circle, charge 0.3 to 1.8 kpc from the path: friction (from energy) over the straight-line value per unit log below 0.1, as the first-order modes say", abs(a2) < 0.1, f"{a2:+.3f} (from the spin {a:+.3f}, which carries sampling noise for a light cluster)")
    H = Halo(g, lmax=16, eps=0.16); per = graded(H, 1.0, ratio=3)[0].sum(); b = [go(g, 1.0, 1e5, ratio=3, n=32000, eps=0.16, seed=k, free=PL)[1] * 10 for k in (1, 2)]
    T("E2 elongated orbit, cluster of 1e5 Msun blurred over 0.16 kpc: elements with one local frequency against the whole-galaxy modes (same blur, l to 16), within a factor 1.5", 1 / 1.5 < np.mean(b) / per < 1.5, f"{b[0] / per:.2f}, {b[1] / per:.2f} (two random starts)")
    a = [go(g, 1.0, 1e6, n=k)[1] / cold(1.0, 1e6) for k in (8000, 16000, 32000)]; T("E3 number of elements: 16,000 against 32,000 within 5 per cent", abs(a[1] / a[2] - 1) < 0.05, " ".join(f"{q:.3f}" for q in a))
    a = [go(g, 1.0, 1e6, n=16000, shell=q)[1] for q in ((0.0015, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 1.86))]; P("   where the friction on a circle comes from (1e6 Msun, share by distance from the path 0 to 0.05, 0.1, 0.2, 0.4, 1.9 kpc): " + " ".join(f"{q / sum(a):.2f}" for q in a)); T("E4 it comes from charge near the path (at least 90 per cent within 0.4 kpc)", sum(a[:4]) / sum(a) > 0.9)
    P(f"{sum(ok)} of {len(ok)} checks pass"); open(os.path.join(HERE, "frb1_elements_PLANTED.out" if PL else "frb1_elements.out"), "w").write("\n".join(out) + "\n"); sys.exit(sum(ok) != len(ok))

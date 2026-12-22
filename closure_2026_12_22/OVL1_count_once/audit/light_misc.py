#!/usr/bin/env python3
"""Audit of OVL1 light: (1) Planck lensing ratio, own Limber integral; (2) where the demands L1 to L3 sit against the web's own pull; (3) L0 against the solved run, web by web; (4) how far m^2 moves with the local K, which the web solver leaves out.
   python3 -W ignore -B light_misc.py      prints only"""
import os, sys, math, json, importlib.util
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, ".."); sys.argv = ["x"]
import numpy as np, camb
from scipy.interpolate import RegularGridInterpolator
FN = os.path.join(LANE, "ovl1_light.py"); src = open(FN).read(); g = {"__file__": FN, "__name__": "lib"}; exec(compile(src[:src.index('P("\\n== 1. Known answers")')], FN, "exec"), g)
print("== 1. Planck"); p = camb.CAMBparams(); p.set_cosmology(H0=67.36, ombh2=.02237, omch2=.12, mnu=.06, omk=0); p.InitPower.set_params(ns=.965, As=2.1e-9); p.set_for_lmax(2600, lens_potential_accuracy=2); p.WantTransfer = True; r = camb.get_results(p); s0 = r.get_sigma8_0(); p.InitPower.set_params(ns=.965, As=2.1e-9 * (.811 / s0) ** 2)
PI = camb.get_matter_power_interpolator(p, nonlinear=True, hubble_units=False, k_hunit=False, kmax=20, zmax=30); r = camb.get_results(p); full = r.get_lens_potential_cls(2500)[:, 0]
cs = r.comoving_radial_distance(1089.9); c = np.linspace(15, cs * .999, 6000); zz = r.redshift_at_comoving_radial_distance(c); L = np.unique(np.r_[np.arange(2, 30, 2), np.geomspace(30, 2500, 45).astype(int)]); w = ((1 - c / cs) * (1 + zz)) ** 2
Pk = np.array([[PI.P(min(z, 29.9), k)[0] if np.ndim(PI.P(min(z, 29.9), k)) else PI.P(min(z, 29.9), k) for z, k in zip(zz[::20], (l + .5) / c[::20])] for l in L]).reshape(len(L), -1).astype(float) * (np.where(zz[::20] > 29.9, 30.9 / (1 + zz[::20]), 1) ** 2)[None]
Pk = np.exp(np.array([np.interp(c, c[::20], np.log(np.maximum(q, 1e-30))) for q in Pk])); K = (L[:, None] + .5) / c[None]
def ratio(run, f, mod=lambda R, K, z: R):
    z_, kk, T = g["Rtab"](run, f); I = RegularGridInterpolator((z_, np.log(kk)), T); R = np.exp(I(np.stack([np.minimum(np.broadcast_to(zz, K.shape), 3.2), np.log(np.clip(K, kk[0], kk[-1]))], -1))); R = np.where(zz[None] > 3.2, 1, mod(R, K, zz[None])); return (Pk * w * R).sum(1) / (Pk * w).sum(1)
bp, FC, CB, WB = g["bp"], g["FC"], g["CB"], g["WB"]; amp = lambda V: (lambda u: (u @ CB @ (bp[:, 4] + FC)) / (u @ CB @ u))(WB @ V); X = np.zeros(2501); X[:2501] = full[:2501]; ell = np.maximum(np.arange(2501.), 2)
print(f"amplitude of the standard spectrum against the bandpowers {amp(X):.3f} +- {1 / math.sqrt((WB @ X) @ CB @ (WB @ X)):.3f} (lane {g['planck']('one', 'canonical')[0]:.3f})")
for run in ("first", "L1", "L2", "L3", "r4", "x100", "s4", "t4"):
    for f in ("canonical", "alt"):
        try: th = g["planck"](run, f)
        except Exception: continue
        rr = lambda **k: 100 * (amp(X) / amp(X * np.interp(np.log(ell), np.log(L), ratio(run, f, **k))) - 1); print(f"[{f}] {run}: amplitude moved by own {rr():+.2f}, lane {100 * (th[1] - 1):+.2f} per cent; own with R = 1 below k 0.055 (outside the box) {rr(mod=lambda R, K, z: np.where(K < .055, 1, R)):+.2f}; with R = 1 above z 1.1 {rr(mod=lambda R, K, z: np.where(z > 1.1, 1, R)):+.2f}", flush=True)
print("\n== 2. Demands against the web's own pull")
sys.argv = ["x"]; sp = importlib.util.spec_from_file_location("w", os.path.join(LANE, "ovl1_web.py")); W = importlib.util.module_from_spec(sp); sp.loader.exec_module(W)
for f in ("canonical", "alt"):
    for n in ("L1", "L2", "L3", "K50", "K100"): lg, B = W.demand(n, f); M = np.exp(lg); o = B > 1; print(f"[{f}] {n}: demanded at total Newton pulls M {M[o].min():.4f} to {M[o].max():.4f} a0, B {B[o].min():.2f} to {B.max():.2f}, largest at M {M[B.argmax()]:.4f}; at most the first equation's own law(fM)/M: {bool(np.all(B <= np.maximum(W.demand('L0', f)[1], 1) * 1.04))}")
for z in ("0", "0.3", "0.5"): q = json.load(open(os.path.join(LANE, "cache_light", "R_L1_canonical_120_11.json")))["z"][z]; print(f"   web's own rms Newton pull at z {z}: {q['rms']:.4f} a0")
print("\n== 3. L0 (bound applied everywhere) over the solved run without range term, power, 64^3 against 128^3")
for f in ("canonical", "alt"):
    for s in (11, 12):
        a, b = (json.load(open(os.path.join(LANE, "cache_light", f"R_{n}_{f}_120_{s}{t}.json")))["z"] for n, t in (("L0", ""), ("open", "_64"))); print(f"[{f}] web {s}: " + "; ".join(f"z {z} " + " ".join(f"{np.interp(k, a[z]['k'], a[z]['R']) / np.interp(k, b[z]['k'], b[z]['R']):.2f}" for k in (.1, .2, .3, .5, .8, 1.)) for z in ("0", "0.3", "0.75")))
print("\n== 4. Local K"); G = W.G; ra = open(os.path.join(LANE, "ovl1_round.py")).read(); sys.argv = ["x"]; R_ = {"__file__": os.path.join(LANE, "ovl1_round.py"), "__name__": "lib"}; exec(compile(ra[:ra.index('P(f"OVL1 part B, round systems')], "r", "exec"), R_)
for run, n, xi in (("first", 8, 1.29e4), ("r4", 4, 1.3e6)):
    for z in (0.3, 0.0):
        a = 1 / (1 + z); N = 64; bx = W.Box(N, 120.); d = np.load(os.path.join(LANE, "cache_light", "pm_120_11.npz"))[f"{z:g}"].astype(float).reshape(N, 2, N, 2, N, 2).mean((1, 3, 5)); dh = bx.f(d); dh[bx.ny] = 0; s = dh * W.CG / W.A0["canonical"] / a ** 2; v = np.random.default_rng(12).normal(size=3); v *= G["long_rms"](2 * math.pi / 120) / W.A0["canonical"] / np.linalg.norm(v); e = v * G["D"](a) / a ** 2; m2 = xi * W.K0 ** 2 * W.E2(a) ** (n / 2) * a * a
        res = {}
        for q in (0, 1): Yh, Eh, o = bx.solve(s, W.fb * s, m2, ext=e * q, maxit=1500, ks=(.2, 1.), tol=1e-4); res[q] = [bx.T(Yh, Eh, s, k)[0] for k in (.1, .2, .5, 1.)]
        w = R_["Round"]("canonical", n, z, 1e10, 2e-3, 1e11, xi=xi); eta = bx.b(Eh) * a * w.a0; t = (w.Te(eta + w.eb) - w.Teb) / (w.Teb / w.eb * eta); print(f"{run} z {z}: range term's force with the local K over the one used, percentiles 0.1 / 1 / 50 / 99 {np.round(np.percentile(t, (.1, 1, 50, 99)), 3)}, weighted by eta^2 {(t * eta ** 2).sum() / (eta ** 2).sum():.3f}; mean response along Newton at k 0.1, 0.2, 0.5, 1 with / without the uniform outside pull {np.round(res[1], 3)} / {np.round(res[0], 3)}", flush=True)

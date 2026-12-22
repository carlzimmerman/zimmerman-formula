#!/usr/bin/env python3
"""OVL1 light, part 1 (FROZEN_CRITERIA_LIGHT.md section 2): the real, non-linear web and the pull on light in it.
    python3 -B ovl1_web.py pm L seed                              -> cache_light/pm_L_seed.npz      own particle-mesh run under Newton's gravity (128^3 particles, force mesh 384^3, single precision), density contrast on 128^3 at six redshifts
    python3 -B ovl1_web.py solve RUN footing L seed [z,z,..] [N]  -> cache_light/R_RUN_footing_L_seed[_N].json   power of the pull on light over power of Newton's pull, R(k, z)
RUN: first (n 8) | second (threshold, n 2) | open (first, no range term) | x10 | x30 | x100 | x1000 (first, xi times that) | r4 | r6 (first, n 4 or 6 with the shorter reach of FROZEN_CRITERIA_LIGHT.md section 8) | s4 | t4 (n 4, still shorter, section 9) | g1 | g2 | g4 (fourth version: only settled ordinary matter feeds the law, share 0.011, doubled, times four; n 2, xi 1000; section 11) | huge (xi 1e12: must give R = 1) | linear (first, on the linear web of ovl1_growth.py: must give its table) | L0 L1 L2 L3 (least any local theory must do; L0 = every place where the first equation has the law, to be checked against open) | K<kpc> (the same least, 3e9 to 1e11 Msun, law demanded only out to that radius; information, not in the criteria)
The static solver is ovl1_growth.py's, library part executed unchanged. Ordinary matter is f of the mass everywhere. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, scipy.fft as sf
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = [sys.argv[0]]
src = open(os.path.join(HERE, "ovl1_growth.py")).read(); G = {"__file__": os.path.join(HERE, "ovl1_growth.py"), "__name__": "growth_lib"}; exec(compile(src[:src.index('P(f"OVL1 growth')], "ovl1_growth.py", "exec"), G)
A0, XI, CG, fb, K0, E2, D, Om, H0 = (G[k] for k in ("A0", "XI", "CG", "fb", "K0", "E2", "D", "Om", "h")); C = os.path.join(HERE, "cache_light"); os.makedirs(C, exist_ok=True); ZS = (1.1, 0.75, 0.5, 0.3, 0.15, 0.0); S2 = (1 - math.sqrt(1 - fb)) ** 2; REACH = {("canonical", 4): 1.3e6, ("alt", 4): 7e5, ("canonical", 6): 1.0e6, ("alt", 6): 6e5}; SHORT = {"s4": 4e6, "t4": 1.2e7}; SHARE = {"g1": 0.0035 / 0.315, "g2": 0.007 / 0.315, "g4": 0.014 / 0.315}
class Box(G["Box"]):                                                                                  # the same box, faster transforms
    def f(s, x): return sf.rfftn(x, axes=(-3, -2, -1))
    def b(s, x): return sf.irfftn(x, s=(s.n,) * 3, axes=(-3, -2, -1))
def cic(x, n):
    """density contrast on n^3 from positions in units of the box, cloud in cell"""
    q = (x * n) % n; i = np.floor(q).astype(np.int32); d = q - i; i %= n; j = (i + 1) % n; r = np.zeros(n ** 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): r += np.bincount(((j if a else i)[:, 0].astype(np.int64) * n + (j if b else i)[:, 1]) * n + (j if c else i)[:, 2], weights=(d[:, 0] if a else 1 - d[:, 0]) * (d[:, 1] if b else 1 - d[:, 1]) * (d[:, 2] if c else 1 - d[:, 2]), minlength=n ** 3)
    return r.reshape((n,) * 3) * n ** 3 / len(x) - 1
def pull(x, n, kk):
    """-grad of inverse Laplacian of the density contrast at the particles, box units"""
    dh = sf.rfftn(cic(x, n).astype(np.float32)); k = (2 * np.pi * np.fft.fftfreq(n, 1 / n)).astype(np.float32); kz = (2 * np.pi * np.fft.rfftfreq(n, 1 / n)).astype(np.float32); k2 = k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz[None, None] ** 2; k2[0, 0, 0] = 1; dh /= k2; dh[0, 0, 0] = 0; del k2
    q = (x * n) % n; i = np.floor(q).astype(np.int32); d = q - i; i %= n; j = (i + 1) % n; out = np.zeros_like(x)
    for ax, K in enumerate((k[:, None, None], k[None, :, None], kz[None, None])):
        g = sf.irfftn(1j * K * dh, s=(n,) * 3)                                                        # delta_k / k^2 * i k = - grad(inverse Laplacian of delta)
        for a in (0, 1):
            for b in (0, 1):
                for c in (0, 1): out[:, ax] += g[(j if a else i)[:, 0], (j if b else i)[:, 1], (j if c else i)[:, 2]] * (d[:, 0] if a else 1 - d[:, 0]) * (d[:, 1] if b else 1 - d[:, 1]) * (d[:, 2] if c else 1 - d[:, 2])
    return out
def pm(L, seed, n=128, m=384, a0_=0.02):
    t0 = time.time(); bx = Box(n, L); w = G["web"](bx, seed); q = np.stack(np.meshgrid(*[np.arange(n) / n] * 3, indexing="ij"), -1).reshape(-1, 3); psi = np.stack([bx.b(1j * k * w * bx.ik2).ravel() for k in bx.k], -1) / L        # displacement today, linear, box units
    E = lambda a: math.sqrt(E2(a)); f = (Om / a0_ ** 3 / E2(a0_)) ** 0.55; Dd = lambda a: D(a); x = q + Dd(a0_) * psi; p = a0_ ** 2 * E(a0_) * f * Dd(a0_) * psi                                                                                     # p = a^2 dx/dt, H0 = 1
    stops = [1 / (1 + z) for z in ZS]; grid = [a0_]
    for s in stops: k = max(1, int(math.ceil(math.log(s / grid[-1]) / 0.035))); grid += list(np.exp(np.linspace(math.log(grid[-1]), math.log(s), k + 1))[1:])
    I = lambda g, a, b: float(np.trapz([g(v) for v in np.linspace(a, b, 21)], np.linspace(a, b, 21))); kick = lambda a, b: I(lambda v: 1 / (v * v * E(v)), a, b); drift = lambda a, b: I(lambda v: 1 / (v ** 3 * E(v)), a, b); F = 1.5 * Om * pull(x, m, None); out = {}
    for a, b in zip(grid[:-1], grid[1:]):
        h_ = math.sqrt(a * b); p += F * kick(a, h_); x += p * drift(a, b); F = 1.5 * Om * pull(x, m, None); p += F * kick(h_, b)
        if any(abs(b - s) < 1e-12 for s in stops): z = round(1 / b - 1, 6); out[f"{z:g}"] = cic(x, n).astype(np.float32); print(f"   z {z:g}: rms density contrast {out[f'{z:g}'].std():.2f}, largest {out[f'{z:g}'].max():.0f}, {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(os.path.join(C, f"pm_{L:g}_{seed}.npz"), **out); print(f"pm L {L:g} seed {seed}: {len(grid) - 1} steps, {time.time() - t0:.0f} s", flush=True)
def shells(bx, A, kb): i = np.digitize(bx.km, kb) - 1; ok = (i >= 0) & (i < len(kb) - 1) & (bx.k2 > 0) & ~bx.ny; return np.bincount(i[ok], weights=(bx.w * A)[ok], minlength=len(kb) - 1)
def demand(name, foot):
    """least pull on light in the mix over Newton's, as a function of Newton's pull M there (a0 = 1), from the places where the law is demanded"""
    J = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB = np.array(J["lgMb"]); LR = np.array(J["lgM200"]["a"]) - LB; kpc, GM = 3.0856775814913673e19, 6.6743e-11 * 1.98847e30; mn = lambda x: np.log1p(x) - x / (1 + x); rho = 3 * (70e3 / (1e3 * kpc)) ** 2 / (8 * math.pi * 6.6743e-11 * 1.98847e30) * kpc ** 3; law = lambda b: b / 2 + np.sqrt(b * b / 4 + b); lgM, B = np.linspace(math.log(1e-4), math.log(1.0), 400), np.ones(400)
    if name == "L0": M = np.exp(lgM); return lgM, np.maximum(law(fb * M) / M, 1.0)
    for lg in ([10.0] if name == "L1" else np.arange(9.5, 11.001, 0.05)):
        Mb = 10 ** lg; Mh = Mb * 10 ** float(np.interp(lg, LB, LR)); c = 5.71 * (Mh / (2e12 / 0.7)) ** -0.084; R2 = (3 * Mh / (800 * math.pi * rho)) ** (1 / 3); r = np.geomspace(1, 1000, 3000); x = r / (2.8 * (Mb / 1e10) ** 0.3); b = GM * Mb * (1 - (1 + x) * np.exp(-x)) / (r * kpc) ** 2 / A0[foot]; cc = GM * 5.41 / 6.41 * Mh * mn(np.minimum(r, R2) * c / R2) / mn(c) / (r * kpc) ** 2 / A0[foot]
        ok = (law(b) > b + cc) & (b < cc / 5.41) & (r <= float(name[1:]) if name[0] == "K" else {"L1": (r >= 100) & (r <= 300), "L2": r <= 300, "L3": r >= R2 / 2}[name]); Mm = cc / (1 - fb)
        for i, l in enumerate(lgM):
            w = ok & (np.abs(np.log(Mm) - l) < 0.03)
            if w.any(): B[i] = max(B[i], float((law(b) / Mm)[w].max()))
    return lgM, B
def solve(run, foot, L, seed, zs, N=128):
    bx = Box(N, L); n = {"second": 2, "r4": 4, "s4": 4, "t4": 4, "r6": 6, "g1": 2, "g2": 2, "g4": 2}.get(run, 8); mult = {"x10": 10.0, "x30": 30.0, "x100": 100.0, "x1000": 1000.0, "huge": 1e12 / XI[foot, 8]}.get(run, 1.0); G["THR"] = S2 if run == "second" else 0.0; v = np.random.default_rng(12).normal(size=3); v *= G["long_rms"](2 * math.pi / L) / A0[foot] / np.linalg.norm(v); kb = np.geomspace(2 * math.pi / L * 0.999, math.pi * N / L, 19); T = dict(run=run, foot=foot, L=L, seed=seed, N=N, kb=kb.tolist(), z={})
    if run != "linear": W = np.load(os.path.join(C, f"pm_{L:g}_{seed}.npz"))
    for z in zs:
        a = 1 / (1 + z); t0 = time.time()
        if run == "linear": dh = G["web"](bx, seed) * D(a)
        else:
            d = W[f"{z:g}"].astype(float); r = 128 // N; d = d.reshape(N, r, N, r, N, r).mean((1, 3, 5)); dh = bx.f(d); dh[bx.ny] = 0
        s = dh * CG / A0[foot] / a ** 2; e = v * D(a) / a ** 2; Nh = -s * bx.ik2
        if run[0] in "LK" and run[1:].isdigit():
            lgM, B = demand(run, foot); g = np.array(bx.grad(Nh)) + np.array(e)[:, None, None, None]; m = np.sqrt((g ** 2).sum(0)); g *= np.interp(np.log(np.maximum(m, 1e-12)), lgM, B); Lh = -bx.div(g) * bx.ik2; o = dict(it=0, res=0, law=float((np.interp(np.log(np.maximum(m, 1e-12)), lgM, B) > 1).mean()), y=float(np.sqrt((m ** 2).mean())), u=0)
        else:
            m2 = 0.0 if run == "open" else mult * SHORT.get(run, REACH.get((foot, n), XI.get((foot, n)))) * K0 ** 2 * E2(a) ** (n / 2) * a * a; ks = tuple(k for k in (0.2, 1.0, 3.0) if 1.5 * 2 * math.pi / L < k < 0.7 * math.pi * N / L); Yh, Eh, o = bx.solve(s, SHARE.get(run, fb) * s, m2, ext=e, maxit=1500, ks=ks, tol=2e-4 if N == 128 else 5e-5); Lh = Yh + Eh
        P0, PL, PX = (shells(bx, bx.k2 * q, kb) for q in (np.abs(Nh) ** 2, np.abs(Lh) ** 2, (Lh * np.conj(Nh)).real)); Pd, Nm = shells(bx, np.abs(dh) ** 2, kb), shells(bx, np.ones_like(bx.km), kb); ok = P0 > 0; km = np.sqrt(kb[1:] * kb[:-1])[ok]
        T["z"][f"{z:g}"] = dict(k=km.tolist(), R=(PL / np.where(ok, P0, 1))[ok].tolist(), T=(PX / np.where(ok, P0, 1))[ok].tolist(), Pk=((Pd / np.where(Nm > 0, Nm, 1)) * L ** 3 / N ** 6)[ok].tolist(), law=o["law"], rms=o["y"], extra=o["u"], it=o["it"], res=o["res"])
        q = lambda k: float(np.interp(math.log(k), np.log(km), np.array(T["z"][f"{z:g}"]["R"]))); print(f"[{foot}] {run:6s} L {L:3g} seed {seed} N {N} z {z:4.2f}: R at k " + ", ".join(f"{k} {q(k):.3f}" for k in (0.06, 0.1, 0.2, 0.5, 1, 2, 3, 5) if km[0] <= k <= km[-1]) + f" | law open in {100 * o['law']:.0f} per cent of space; rms cold pull {o['y']:.4f} a0; {o['it']} steps, change {o['res']:.0e}, {time.time() - t0:.0f} s", flush=True)
    json.dump(T, open(os.path.join(C, f"R_{run}_{foot}_{L:g}_{seed}{'' if N == 128 else '_' + str(N)}.json"), "w"))
if __name__ == "__main__":
    if ARG[0] == "pm": pm(float(ARG[1]), int(ARG[2]))
    else: solve(ARG[1], ARG[2], float(ARG[3]), int(ARG[4]), [float(z) for z in ARG[5].split(",")] if len(ARG) > 5 and ARG[5] != "all" else ZS, int(ARG[6]) if len(ARG) > 6 else 128)

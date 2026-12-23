#!/usr/bin/env python3
"""MFG1: mfg_pool.py's grid (where clusters are after ten billion years) with all galaxies stepped together on the graphics chip. Same formula, same steps, same start orbits.
  python3 -B mfg_grid.py WORLD FOOT VARIANT [no=160] [--check] [--compiled]
Only the 28 (galaxy mass, radius) cells next to a galaxy of the sample are filled, the rest stays empty (nan), unless --all is given. --compiled: mfg_step.c, step length set by the orbit, instead of equal steps on the chip. --check: friction off must keep the spread of radii.
Writes $MFG_CACHE/pool_WORLD_FOOT_VARIANT.npz, the file mfg_compare.py reads. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np, torch
from mfg_model import fast, shape, HERE, sf
from mfg_pool import LM, LR, SS, MC, creep
os.environ.setdefault("SSC1_CACHE", os.environ.get("MFG_CACHE", "/tmp"))
DEV = "mps" if torch.backends.mps.is_available() else "cpu"
def cells(everything=False):
    if everything: return [(i, j) for i in range(len(LM)) for j in range(len(LR))]
    s = json.load(open(os.path.join(HERE, "mfg_sample_blind.json"))); C = set()
    for g in s["galaxies"].values():
        i = int(np.clip((g["logM"] - LM[0]) / 0.5, 0, len(LM) - 1.001)); j = int(np.clip((np.log10(g["Re"]) - LR[0]) / 0.25, 0, len(LR) - 1.001)); C |= {(a, b) for a in (i, i + 1) for b in (j, j + 1)}
    return sorted(C)
def make(world, foot, var, ms, Re, cal):
    c = cal[world]; ns = float(var[1:]) if var in ("n0.6", "n1.1") else 0.8; key = var if world in "LS" and var in ("n0.6", "n1.1") and var in cal.get("L_shape", {}) else None
    if key: c = dict(c, **cal["L_shape"][key])
    F = fast(world, foot, ms, Re, ns, c["C"], 0.0, gas=ms if var == "gas" else 0.0, lnfac=float(var[2:]) if var[:2] == "ln" else 1.0); F.build()
    if "a" in c and var != "nocreepstop": creep(F, dict(c, e=0.0) if var == "stop" else c, ms, Re)
    return F
def march(Fs, X, V, M, gyr, dt=0.002, keep=None, off=False):
    """Fs: one table set per galaxy; X, V: (galaxies, orbits, 3); M: (orbits,) cluster masses. Leapfrog with friction, as in ssc1_step.c"""
    T = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=DEV); ng, no = X.shape[:2]; F0 = Fs[0]; nq = len(F0.q); g = T(np.stack([F.tab[0].cpu().numpy() for F in Fs])).ravel(); R = T(np.stack([F.R.cpu().numpy() + np.log(F.C * F.lnfac) for F in Fs])).ravel(); nR = R.numel() // ng
    k0 = torch.arange(ng, device=DEV)[:, None]; oq, oR = k0 * nq, k0 * nR; (la, ha, na), (lb, hb, nb), (lc, hc, nc) = F0.ax; pc = ((torch.log(T(M)) - lc) / (hc - lc) * (nc - 1)).clamp(0, nc - 1.001); ic = pc.long(); fc = pc - ic; x, v = T(X), T(V)
    def force(x, v):
        d = x.norm(dim=2).clamp(min=5e-3); ld = torch.log(d); p = ((ld - F0.q[0]) / F0.dq).clamp(0, nq - 1.01); i = p.long(); f = p - i; i = i + oq; gg = g[i] * (1 - f) + g[i + 1] * f; a = -(gg / d)[..., None] * x
        if off: return a, torch.zeros_like(d)
        pa = ((ld - la) / (ha - la) * (na - 1)).clamp(0, na - 1.001); ia = pa.long(); fa = pa - ia; pb = ((0.5 * torch.log((v ** 2).sum(2) + 1e-9) - lb) / (hb - lb) * (nb - 1)).clamp(0, nb - 1.001); ib = pb.long(); fb = pb - ib; b0 = (ia * nb + ib) * nc + ic + oR; b1 = b0 + nb * nc
        t = (1 - fa) * ((1 - fb) * ((1 - fc) * R[b0] + fc * R[b0 + 1]) + fb * ((1 - fc) * R[b0 + nc] + fc * R[b0 + nc + 1])) + fa * ((1 - fb) * ((1 - fc) * R[b1] + fc * R[b1 + 1]) + fb * ((1 - fc) * R[b1 + nc] + fc * R[b1 + nc + 1]))
        return a, torch.exp(t)
    n = int(round(gyr / sf.GY / dt)); keep = keep or int(round(0.5 / sf.GY / dt)); a, k = force(x, v); out = []
    for s in range(n):
        v = (v + 0.5 * dt * a) * torch.exp(-0.5 * dt * k)[..., None]; x = x + dt * v; a, k = force(x, v); v = v * torch.exp(-0.5 * dt * k)[..., None] + 0.5 * dt * a
        if s % keep == 0: out.append(x.norm(dim=2)); out = out[-4:]
        if s % 200 == 0 and DEV == "mps": torch.mps.synchronize()
    return torch.stack(out, -1).cpu().numpy()
def lean(F, x, v, m, gyr, off=False, rstop=0.02, eta=0.07):
    """one galaxy with mfg_step.c: step length set by the orbit; radii at 8.5, 9, 9.5 and 10 billion years"""
    import ctypes as c, subprocess
    so = os.path.join(os.environ.get("MFG_CACHE", "/tmp"), "mfg_step.so"); src = os.path.join(HERE, "mfg_step.c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.run(["clang", "-O3", "-ffast-math", "-shared", "-o", so + str(os.getpid()), src], check=True); os.replace(so + str(os.getpid()), so)
    class P(c.Structure): _fields_ = [("q0", c.c_double), ("dq", c.c_double), ("eta", c.c_double), ("rstop", c.c_double), ("C", c.c_double), ("nq", c.c_int), ("off", c.c_int), ("n", c.c_int * 3), ("lo", c.c_double * 3), ("st", c.c_double * 3)]
    D = c.POINTER(c.c_double); q = lambda a: a.ctypes.data_as(D); A = lambda a: np.ascontiguousarray(a, dtype=np.float64); g, R, x, v, m = A(F.tab[0].cpu().numpy()), A(F.R.cpu().numpy()), A(x).copy(), A(v).copy(), A(np.log(m)); mark = (gyr - np.array([1.5, 1.0, 0.5, 0.0])) / sf.GY; out = np.empty((len(x), 4))
    p = P(F.q[0], F.dq, eta, rstop, float(F.C) * F.lnfac, len(g), int(off), (c.c_int * 3)(*[a[2] for a in F.ax]), (c.c_double * 3)(*[a[0] for a in F.ax]), (c.c_double * 3)(*[(a[1] - a[0]) / (a[2] - 1) for a in F.ax])); lib = c.CDLL(so); lib.go.restype = c.c_long; lib.go.argtypes = [c.POINTER(P), D, D, c.c_long, D, D, D, c.c_int, D, D]; part = np.array_split(np.random.default_rng(0).permutation(len(x)), 4); X, V, M, O = [x[i] for i in part], [v[i] for i in part], [m[i] for i in part], [np.empty((len(i), 4)) for i in part]
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda k: lib.go(c.byref(p), q(g), q(R), len(part[k]), q(X[k]), q(V[k]), q(M[k]), 4, q(mark), q(O[k])), range(4)))
    for i, o in zip(part, O): out[i] = o
    return out
def grid(world, foot, var, cal, C, no=160, gyr=10.0, off=False, starts=SS):
    Fs, X, V = [], [], []
    for i, j in C:
        ms, Re = 10 ** LM[i], 10 ** LR[j]; F = make(world, foot, var, ms, Re, cal); Fs.append(F); xs, vs = [], []
        for q, s in enumerate(starts):
            rng = np.random.default_rng([1, SS.index(s)]); a, b = F.M.sample(no, shape(Re * s, 1.0), F.g, min(60.0, 40 * Re * s), rng); xs.append(np.repeat(a[None], len(MC), 0)); vs.append(np.repeat(b[None], len(MC), 0))
        X.append(np.stack(xs).reshape(-1, 3)); V.append(np.stack(vs).reshape(-1, 3))
    M = np.broadcast_to(MC[None, :, None], (len(starts), len(MC), no)).ravel()
    if "--compiled" in sys.argv: o = np.stack([lean(F, x, v, M, gyr, off, 0.03 * 10 ** LR[j], 0.07 if no >= 160 else 0.1) for F, x, v, (i, j) in zip(Fs, X, V, C)])
    else: o = march(Fs, np.stack(X), np.stack(V), M, gyr, off=off)
    return o.reshape(len(C), len(starts), len(MC), no * 4), np.linalg.norm(np.stack(X), axis=2).reshape(len(C), len(starts), len(MC), no)
if __name__ == "__main__":
    w, foot, var = sys.argv[1:4]; kw = dict(a.split("=") for a in sys.argv[4:] if "=" in a); no = int(kw.get("no", 160)); cal = json.load(open(os.path.join(HERE, "mfg_calibration.json"))); t = time.time(); C = cells("--all" in sys.argv)
    if "--check" in sys.argv:
        o, x0 = grid(w, foot, var, cal, C[::9], no, off=True); print("friction off: median radius at the end over the start, per galaxy and start:"); print(np.round(np.median(o, -1).mean(2) / np.median(x0, -1).mean(2), 2)); sys.exit()
    o, _ = grid(w, foot, var, cal, C, no); R = np.full((len(LM), len(LR), len(SS), len(MC), no * 4), np.nan, dtype=np.float32)
    for (i, j), a in zip(C, o): R[i, j] = a
    np.savez_compressed(os.path.join(os.environ.get("MFG_CACHE", "/tmp"), f"pool_{w}_{foot}_{var}.npz"), R=R, LM=LM, LR=LR, SS=SS, MC=MC); print(f"{w} {foot} {var}: {len(C)} galaxies, {no} orbits, {time.time() - t:.0f} s", flush=True)

#!/usr/bin/env python3
"""MFG1 wake simulation: SSC1's ssc1_wake.py for any galaxy (MS, RE, NS from the environment, output in MFG1/runs). Worlds: L (law on ordinary matter, QUMOND form, live stars), H (live stars + live halo of the law's shape,
Newton), S (live stars, extra pull fixed in space, Newton's wake).
  python3 ssc1_wake.py WORLD FOOT mass r0 ecc gyr [n=160] [half=8] [seed=1] [tag=]      python3 ssc1_wake.py --k1
Units kpc, km/s, Msun. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
import numpy as np, torch
from mfg_model import Dwarf, G, r as RR, nu
MS, RE, NS = (float(os.environ.get(k, d)) for k, d in (("MS", 1.2e8), ("RE", 1.9), ("NS", 0.61))); GAL = f"M{MS:.1e}_R{RE}_n{NS}_"; Model = lambda foot: Dwarf(foot, MS, RE, NS); HT = 7 * RE / 1.9; RT = 10 * RE / 1.9
dev = torch.device("mps"); T = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=dev); HERE = os.path.dirname(os.path.abspath(__file__))
class Mesh:
    def __init__(s, n, half):
        s.n, s.L, s.h = n, half, 2 * half / n; k = np.minimum(np.arange(2 * n), 2 * n - np.arange(2 * n)) * s.h; d = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + k[None, None, :] ** 2)
        d[0, 0, 0] = s.h / 2.38; s.K = torch.fft.rfftn(T(-G / d))                              # 1/r averaged over one cell
    def cells(s, x): q = (x + s.L) / s.h - 0.5; ok = ((q > 1) & (q < s.n - 3)).all(1); q = q.clamp(1, s.n - 3); i = q.floor(); return i.long(), q - i, ok
    def weights(s, c):
        i, f, _ = c
        for k in range(8):
            a, b, e = k >> 2, (k >> 1) & 1, k & 1; yield ((i[:, 0] + a) * s.n + i[:, 1] + b) * s.n + i[:, 2] + e, (f[:, 0] if a else 1 - f[:, 0]) * (f[:, 1] if b else 1 - f[:, 1]) * (f[:, 2] if e else 1 - f[:, 2])
    def deposit(s, c, m):
        rho = torch.zeros(s.n ** 3, device=dev); m = m * c[2]
        for j, w in s.weights(c): rho.index_add_(0, j, w * m)
        return rho.view(s.n, s.n, s.n)
    def solve(s, mass): n = s.n; return torch.fft.irfftn(torch.fft.rfftn(mass, s=(2 * n,) * 3) * s.K, s=(2 * n,) * 3)[:n, :n, :n]
    def grad(s, p): return torch.stack([(torch.roll(p, -1, a) - torch.roll(p, 1, a)) / (2 * s.h) for a in range(3)])
    def pull(s, mass, a0=None):
        """-grad of the potential; with a0 the law in its QUMOND form: div g = div(nu(g_N) g_N)"""
        n = s.n
        if a0 is None: return -s.grad(s.solve(mass))
        p = s.solve(mass); F = []                                                            # fluxes on cell faces, so that no mass is lost
        c = [(torch.roll(p, -1, a) - p) / s.h for a in range(3)]; g = s.grad(p); ph = torch.zeros_like(p)
        for a in range(3):
            t = [c[a] if b == a else 0.5 * (g[b] + torch.roll(g[b], -1, a)) for b in range(3)]; y = torch.sqrt(t[0] ** 2 + t[1] ** 2 + t[2] ** 2).clamp(min=1e-3); f = (torch.sqrt(0.25 + a0 / y) - 0.5) * c[a]
            f.select(a, n - 1).zero_(); f.select(a, n - 2).zero_(); f.select(a, 0).zero_(); ph += (f - torch.roll(f, 1, a)) / s.h
        return -s.grad(p + s.solve(ph * s.h ** 3 / (4 * np.pi * G)))
    def at(s, g, c):
        g = g.reshape(3, -1); out = torch.zeros(len(c[0]), 3, device=dev)
        for j, w in s.weights(c): out += w[:, None] * g[:, j].T
        return out
def k1(foot="canonical", n=160, half=8):
    """known answer: pull of the smooth star sphere, and of a lone point, against g = nu(g_N) g_N"""
    M, S = Model(foot), Mesh(n, half); x = (np.arange(n) + 0.5) * S.h - half; d = np.sqrt(x[:, None, None] ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2); g = S.pull(T(np.interp(d, RR, M.rho) * S.h ** 3), M.a0); out = {}
    for q in (0.5, 1, 2, 3, 5):
        u = np.random.default_rng(1).normal(size=(200, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; a = S.at(g, S.cells(T(u * q))).cpu().numpy(); out[q] = [float(-(a * u).sum(1).mean()), float(np.interp(q, RR, M.g))]
    for q, (a, b) in out.items(): print(f"  sphere, {foot}, r = {q} kpc: grid {a:.1f}, exact {b:.1f}, ratio {a / b:.4f}")
    m = T([1e6]); g = S.pull(S.deposit(S.cells(T([[0.03, 0.02, -0.04]])), m), M.a0); P = {}
    for q in (0.25, 0.5, 1, 2, 4): u = np.random.default_rng(2).normal(size=(200, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; a = S.at(g, S.cells(T(u * q + np.array([0.03, 0.02, -0.04])))).cpu().numpy(); e = nu(G * 1e6 / q ** 2, M.a0) * G * 1e6 / q ** 2; P[q] = float(-(a * u).sum(1).mean() / e); print(f"  lone point 1e6 Msun, r = {q}: ratio {P[q]:.3f}")
    return all(abs(a / b - 1) < 0.02 for a, b in out.values())
def run(world, foot, mc, r0, ecc, gyr, n=160, half=8.0, seed=1, tag="", ns=250000, nh=400000, dt=0.003, clusters=None):
    t0 = time.time(); M, S = Model(foot), Mesh(n, half)
    def draw(kind, num, dens):                                                                # samples kept outside the repository, one file per footing and seed
        f = os.path.join(os.environ.get("MFG_CACHE", "/tmp"), f"mfg_{GAL}{kind}_{foot}_{num}_{seed}.npz")
        if not os.path.exists(f): a, b = M.sample(num, dens, M.g, RT, np.random.default_rng([seed, len(kind)])); np.savez(f + f".{os.getpid()}.npz", a=a, b=b); os.replace(f + f".{os.getpid()}.npz", f)
        z = np.load(f); return z["a"], z["b"]
    xs, vs = draw("stars", ns, M.rho); ms = np.full(ns, M.m[RR < RT][-1] / ns); X, V, W = [xs], [vs], [ms]
    if world == "H": d = M.rhoh / (1 + (RR / HT) ** 12); xh, vh = draw("halo", nh, d); mh = np.interp(RT, RR, np.cumsum(4 * np.pi * RR ** 2 * d * np.gradient(RR))); X.append(xh); V.append(vh); W.append(np.full(nh, mh / nh))
    x, v, m = np.concatenate(X), np.concatenate(V), np.concatenate(W); x -= np.average(x, axis=0, weights=m); v -= np.average(v, axis=0, weights=m); vc = np.sqrt(np.interp(r0, RR, M.g * RR))
    if clusters is None: xc, vcl, mcl = np.array([[r0, 0, 0.0]]), np.array([[0, vc * np.sqrt(1 - ecc), 0.0]]), np.array([mc])          # ecc = 0 circular; starts at its farthest point
    else: xc, vcl, mcl = clusters
    nc = len(mcl); x, v, m = T(np.concatenate([xc, x])), T(np.concatenate([vcl, v])), T(np.concatenate([mcl, m])); st = slice(nc, nc + ns); a0 = M.a0 if world == "L" else None; tab = T(np.interp(np.arange(4000) * 0.005, RR, M.g - M.gN)) if world == "S" else None
    live = m > 0
    def acc(x):
        c = S.cells(x); a = S.at(S.pull(S.deposit(c, m), a0), c); d = x.norm(dim=1).clamp(min=1e-3); out = ~c[2]
        if out.any(): Mt = m.sum(); gn = G * Mt / d ** 2; gg = gn * (0.5 + torch.sqrt(0.25 + a0 / gn)) if a0 else gn; a = torch.where(out[:, None], -(gg / d)[:, None] * x, a)
        if tab is not None: q = (d / 0.005).clamp(max=3998); i = q.long(); a = a - ((tab[i] + (tab[i + 1] - tab[i]) * (q - i)) / d)[:, None] * x
        return a
    a = acc(x); steps = int(gyr / GYR / dt) if False else int(round(gyr * 1.0 / 0.9777922 / dt)); log = []
    for k in range(steps + 1):
        if k % 20 == 0:
            q = x[st]; c = q.median(0).values if False else q.mean(0); cv = v[st].mean(0); d = (q - c).norm(dim=1); rel = x[:nc] - c; vel = v[:nc] - cv; h = torch.quantile(d[:100000], torch.tensor([0.1, 0.5], device=dev)); J = torch.linalg.cross(rel, vel).norm(dim=1)
            log.append([k * dt * 0.9777922] + h.cpu().tolist() + (rel.norm(dim=1).cpu().tolist() if nc > 1 else [rel.norm().item(), J.item(), vel.norm().item()]))
        v = v + 0.5 * dt * a; x = x + dt * v; a = acc(x); v = v + 0.5 * dt * a
    res = dict(ms=MS, re=RE, ns=NS, world=world, foot=foot, mc=float(mc), r0=r0, ecc=ecc, n=n, half=half, seed=seed, dt=dt, seconds=time.time() - t0, columns="Gyr, r10 of stars, r50 of stars, cluster radius (then J, speed for one cluster)", log=np.round(log, 4).tolist())
    if clusters is not None: res["masses"] = list(map(float, mcl))
    nm = f"runs/{GAL}{world}_{foot}_m{mc:.1e}_r{r0}_e{ecc}_n{n}_L{half}_s{seed}{tag}.json"; json.dump(res, open(os.path.join(HERE, nm), "w")); return res, nm
if __name__ == "__main__":
    if sys.argv[1] == "--k1": ok = [k1(f) for f in ("canonical", "alt")]; print("K1", "PASS" if all(ok) else "FAILS"); sys.exit(not all(ok))
    w, f, mc, r0, e, gy = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:7]); kw = dict(a.split("=") for a in sys.argv[7:]); kw = {k: (v if k == "tag" else int(v) if k in ("n", "seed", "ns", "nh") else float(v)) for k, v in kw.items()}
    R, nm = run(w, f, mc, r0, e, gy, **kw); L = np.array(R["log"]); print(nm, "%.0f s" % R["seconds"], "stars r50 %.3f -> %.3f" % (L[0, 2], L[-1, 2]), "cluster radius at 0, 1/4, 1/2, 3/4, end:", [round(L[int(q * (len(L) - 1)), 3], 2) for q in (0, .25, .5, .75, 1)])

#!/usr/bin/env python3
"""MFG2: where star clusters are after 8 and 10 billion years in each Perseus dwarf, at its own mass, radius and Sersic index. MFG1's formula, settings and stepping (mfg_grid.py march, on the graphics chip), nothing refitted.
  MFG_CACHE=dir python3 -B mfg2_orbits.py WORLD,FOOT,VARIANT ...   (all named sets are stepped together)     WORLD L, H, S or E; VARIANT base | m2 | m0.5 (stellar mass) | cut (halo ends at 3 effective radii, H) | half (settling radius halved where the Sersic index is above 1.1: L, E, S) | x1.7, x2.4, x4 (friction stronger by that factor, after the opening, information only) | pair (clusters pull on each other; several worlds at once, as LHSE,canonical,pair)
  MFG_CACHE=dir python3 -B mfg2_orbits.py check                  friction off keeps the radii; chip against compiled code; two galaxies of MFG1's grid are repeated and compared with MFG1's file (MFG1_POOL=file)
Writes $MFG_CACHE/orb_WORLD_FOOT_VARIANT.npz: R[age (10, 8 billion years), galaxy, start size, cluster mass, orbit x 2 late moments], distance in kpc (pair: lists of clusters with their masses; COMPILED=1: in ssc1_step.c).
Base: all 105 galaxies that pass the cuts (59 of them with a radius); variants: the 59. World E: the law's strengthening is taken at sqrt(g_N^2 + g_Ne^2), g_Ne from the weight of the Perseus cluster.
Settings from MFG1's mfg_calibration.json; E uses L's. Sersic 0.6 uses L_shape (L, E, S); above 1.1 there is no wake run and a = 0.8 is carried. S settles near the middle as L does. kappa = 1/2 FITTED. Adopts nothing."""
import json, os, sys, time
import numpy as np, torch
HERE = os.path.dirname(os.path.abspath(__file__)); M1 = os.path.join(HERE, "..", "MFG1_many_faint_galaxies"); sys.path.insert(0, M1); os.environ.setdefault("SSC1_CACHE", os.environ["MFG_CACHE"])
import mfg_model as mm
from mfg_model import sf, r as RR, G, A0, nu, shape
from mfg_pool import creep
from mfg_grid import march, DEV
torch.set_num_threads(1); CACHE = os.environ["MFG_CACHE"]
ALL = json.load(open(os.path.join(HERE, "mfg2_sample_blind.json")))["galaxies"]; S2 = sorted([g for g in ALL if g["cut2"] == ""], key=lambda g: (not g["radius"], g["id"])); S1 = [g for g in S2 if g["radius"]]
SS = (0.35, 0.6, 1.0, 1.5, 2.0, 3.0, 4.5, 6.5, 9.0); MC = 10 ** np.arange(4.93, 6.4, 0.24)                             # start sizes in effective radii; cluster masses 8.5e4 to 2.3e6 (0.67 times the turnover up to the last that carry weight)
SEED = int(os.environ.get("SEED", 7))
class Even:
    """numpy's generator, but the first draw (the start radii) is evenly spread: less chance noise in the radii"""
    def __init__(s, seed): s.g = np.random.default_rng(seed); s.first = True
    def random(s, n):
        if s.first: s.first = False; return (s.g.permutation(n) + s.g.random(n)) / n
        return s.g.random(n)
    def normal(s, **k): return s.g.normal(**k)
def number(g): return int(str(g.get("id", "0")).split("-")[-1])
def outside(Rkpc, foot): x = 1.2 * Rkpc / 358; g = G * 6.65e14 * (np.log(1 + x) - x / (1 + x)) / (np.log(6) - 5 / 6) / (1.2 * Rkpc) ** 2; return g * g / (A0[foot] + g)
def settings(w):
    c = json.load(open(os.path.join(M1, "mfg_calibration.json"))); d = dict(c["L" if w == "E" else w]); d["shape"] = c.get("L_shape", {}); return d
def tables(w, foot, g, fac=1.0, cut=False, off=False, ns=None, half=False, push=1.0):
    ms, Re, ns = 10 ** g["logM"] * fac, g["Re"], ns or round(round(np.clip(g["n"], 0.6, 2.4) / 0.2) * 0.2, 1); e = outside(g["Rcl"], foot) if w == "E" else 0.0; b = "L" if w == "E" else w; c = settings(w); old = sf.Model
    def make(*a):
        M = mm.Dwarf(foot, ms, Re, ns)
        if w == "E": M.g = nu(np.sqrt(M.gN ** 2 + e ** 2), A0[foot]) * M.gN
        if cut: M.rhoh = np.where(RR < 3 * Re, M.rhoh, 0); M.g = M.gN + G * np.interp(np.minimum(RR, 3 * Re), RR, M.mh) / RR ** 2
        return M
    sf.Model = make
    try: F = sf.Fast(b, foot, 0.0 if off else c["C"] * push)
    finally: sf.Model = old
    if w == "E": F.tab[1] = torch.sqrt(F.tab[1] ** 2 + e ** 2)
    F.build()
    if half and ns > 1.1 and "a" in c: c = dict(c, a=c["a"] / 2)
    if "a" in c and not off: creep(F, dict(c, **c["shape"].get("n0.6", {})) if ns <= 0.6 else c, ms, Re)                      # slower settling near the middle: L, E and S
    om = np.sqrt(np.interp(0.1 * Re, RR, F.g) / (0.1 * Re)); return F, ms, Re, 0.002 if om * 0.002 < 0.25 else 0.001 if om * 0.001 < 0.25 else 0.0005
def starts_of(F, ms, Re, no, starts, nm, gid):
    """for every start size (mass x orbit, 3) places and speeds: other draws for each galaxy, start and cluster mass, the same ones in every world"""
    return [F.M.sample(no * nm, shape(Re * s, 1.0), F.g, min(60.0, 40 * Re * s), Even([SEED, SS.index(s), gid])) for s in starts]
def many(w, foot, gs, no, off=False, starts=SS, masses=MC, ns=None, gyr=10.02, **kw): return batch([(w, foot, g, dict(off=off, ns=ns, **kw)) for g in gs], no, off, starts, masses, gyr)
def batch(jobs, no, off=False, starts=SS, masses=MC, gyr=10.02):
    """all jobs (world, footing, galaxy, options) together on the graphics chip (MFG1's march): r3[late (10, 8 billion years), galaxy, start, mass, orbit x 2], the two moments being the age itself and one billion years before it"""
    R = np.empty((2, len(jobs), len(starts), len(masses), no * 2), dtype=np.float32); r0 = np.empty((len(jobs), len(starts), no)); T = [tables(w, foot, g, **kw) for w, foot, g, kw in jobs]; M = np.broadcast_to(np.asarray(masses)[None, :, None], (len(starts), len(masses), no)).ravel()
    for dt in sorted({t[3] for t in T}):
        use = [i for i, t in enumerate(T) if t[3] == dt]; X, V = [], []
        for i in use:
            ab = starts_of(*T[i][:3], no, starts, len(masses), number(jobs[i][2])); r0[i] = [np.linalg.norm(a, axis=1)[:no] for a, _ in ab]; X.append(np.concatenate([a for a, _ in ab])); V.append(np.concatenate([b for _, b in ab]))
        o = march([T[i][0] for i in use], np.stack(X), np.stack(V), M, gyr, dt=dt, keep=int(round(1 / sf.GY / dt)), off=off)                       # moments 7, 8, 9, 10 billion years
        for q, k in enumerate(((2, 3), (0, 1))): R[q, use] = o[..., list(k)].reshape(len(use), len(starts), len(masses), no * 2)
    return R, r0
def march_pair(Fs, gal, x, v, m, gyr, dt, keep, eps=0.03):
    """as march, for whole systems whose clusters pull on each other as in ssc1_step.c: x, v (systems, clusters, 3), m (systems, clusters), 0 where a place is empty; gal: the galaxy of each system"""
    t = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32, device=DEV); F0 = Fs[0]; nq = len(F0.q); g, gn = (t(np.stack([F.tab[k].numpy() for F in Fs])).ravel() for k in (0, 1)); R = t(np.stack([F.R.numpy() + np.log(F.C) for F in Fs])).ravel(); nR = R.numel() // len(Fs)
    gal = torch.tensor(gal, device=DEV)[:, None]; law, a0 = (t([q(F) for F in Fs])[gal][..., None] for q in (lambda F: float(F.w == "L"), lambda F: F.a0)); oq, oR = gal * nq, gal * nR; x, v, m = t(x), t(v), t(m); (la, ha, na), (lb, hb, nb), (lc, hc, nc) = F0.ax; axis = lambda y, lo, hi, k: ((y - lo) / (hi - lo) * (k - 1)).clamp(0, k - 1.001); pc = axis(torch.log(m.clamp(min=1.0)), lc, hc, nc); ic = pc.long(); fc = pc - ic
    def force(x, v):
        d = x.norm(dim=2).clamp(min=5e-3); ld = torch.log(d); p = ((ld - F0.q[0]) / F0.dq).clamp(0, nq - 1.01); i = p.long(); f = p - i; i = i + oq; a = -((g[i] * (1 - f) + g[i + 1] * f) / d)[..., None] * x
        D = x[:, None] - x[:, :, None]; d2 = (D ** 2).sum(3) + eps ** 2; gp = G * m[:, None] / d2
        gb = (gn[i] * (1 - f) + gn[i + 1] * f)[:, :, None]; gp = gp * (1 + law * (torch.sqrt(0.25 + a0 / torch.sqrt(gb ** 2 + gp ** 2)) - 0.5))                    # worlds L and E only
        a = a + (D * (gp / torch.sqrt(d2))[..., None]).sum(2); pa = axis(ld, la, ha, na); ia = pa.long(); fa = pa - ia; pb = axis(0.5 * torch.log((v ** 2).sum(2) + 1e-9), lb, hb, nb); ib = pb.long(); fb = pb - ib; k = 0
        for u, fu in ((0, 1 - fa), (1, fa)):
            for z, fz in ((0, 1 - fb), (1, fb)): q = ((ia + u) * nb + ib + z) * nc + ic + oR; k = k + fu * fz * ((1 - fc) * R[q] + fc * R[q + 1])
        return a, torch.exp(k)
    a, k = force(x, v); out = []
    for s in range(int(round(gyr / sf.GY / dt))):
        v = (v + 0.5 * dt * a) * torch.exp(-0.5 * dt * k)[..., None]; x = x + dt * v; a, k = force(x, v); v = v * torch.exp(-0.5 * dt * k)[..., None] + 0.5 * dt * a
        if s % keep == 0: out = (out + [x.norm(dim=2)])[-2:]
        if s % 100 == 0 and DEV == "mps": torch.mps.synchronize()
    return torch.stack(out, -1).cpu().numpy()
def systems(g, T, seed, real=330):
    """whole systems of one galaxy: masses log-normal (turnover 1.28e5, 0.4 dex); for every start size [x, v, m] as (systems, clusters, ..)"""
    F, ms, Re, dt = T; nc = int(np.clip(round(g["NGC"]), 5, 140)); nr = max(3, int(np.ceil(real / nc))); out = []
    for j, s in enumerate(SS): rng = np.random.default_rng([seed, j, number(g)]); a, b = F.M.sample(nr * nc, shape(Re * s, 1.0), F.g, min(60.0, 40 * Re * s), Even([seed, j, number(g)])); out.append((a.reshape(nr, nc, 3), b.reshape(nr, nc, 3), np.clip(1.28e5 * 10 ** (0.4 * rng.normal(size=(nr, nc))), 2.1e4, 1e7)))
    return out
def paired(ws, foot, gs, seed=11, gyr=10.02):
    """every galaxy in several worlds at once, with clusters that pull on each other: for each world, galaxy and start (masses, distances) of all clusters at 9 and 10 billion years"""
    I0 = [(w, i) for w in ws for i in range(len(gs))]; T = [tables(w, foot, gs[i]) for w, i in I0]; S = [systems(gs[i], t, seed) for (w, i), t in zip(I0, T)]; nc = np.array([s[0][0].shape[1] for s in S]); out = [[None] * len(SS) for _ in I0]
    if "COMPILED" in os.environ:                                                                                             # the same steps in ssc1_step.c, one system after another
        for (w, i), t, s, o in zip(I0, T, S, out):
            for j, (x, v, m) in enumerate(s): q = np.linalg.norm(sf.run_c(t[0], x, v, m, gyr, dt=t[3], pair=True, keep=int(round(1 / sf.GY / t[3])))[2][-2:, ..., :3], axis=-1); o[j] = (np.concatenate([m.ravel(), m.ravel()]).astype(np.float32), q.reshape(-1).astype(np.float32))
        return {w: out[k * len(gs):(k + 1) * len(gs)] for k, w in enumerate(ws)}
    for lo, hi in ((0, 18), (18, 45), (45, 140)):
        for dt in sorted({t[3] for t in T}):
            use = [i for i in range(len(I0)) if lo < nc[i] <= hi and T[i][3] == dt]
            if not use: continue
            n = max(nc[use]); pad = lambda a: np.concatenate([a, np.zeros((a.shape[0], n - a.shape[1]) + a.shape[2:])], 1); far = lambda a: np.concatenate([a, np.full((a.shape[0], n - a.shape[1], 3), 50.0)], 1); I = [(k, i, j) for k, i in enumerate(use) for j in range(len(SS))]
            o = march_pair([T[i][0] for i in use], np.concatenate([np.full(len(S[i][j][0]), k) for k, i, j in I]), np.concatenate([far(S[i][j][0]) for _, i, j in I]), np.concatenate([pad(S[i][j][1]) for _, i, j in I]), np.concatenate([pad(S[i][j][2]) for _, i, j in I]), gyr, dt, int(round(1 / sf.GY / dt))); c = 0
            for _, i, j in I: nr = len(S[i][j][0]); q = o[c:c + nr, :nc[i]]; c += nr; m = S[i][j][2]; out[i][j] = (np.concatenate([m.ravel(), m.ravel()]).astype(np.float32), np.concatenate([q[..., 0].ravel(), q[..., 1].ravel()]).astype(np.float32))
    return {w: out[k * len(gs):(k + 1) * len(gs)] for k, w in enumerate(ws)}
OPT = {"base": {}, "m2": dict(fac=2.0), "m0.5": dict(fac=0.5), "cut": dict(cut=True), "half": dict(half=True), "more": {}, "x1.7": dict(push=1.7), "x2.4": dict(push=2.4), "x4": dict(push=4.0)}
def save(names):
    """names: WORLD,FOOT,VARIANT ... stepped together"""
    t = time.time(); L = [a.split(",") for a in names]; path = lambda w, f, v: os.path.join(CACHE, f"orb_{w}_{f}_{v}.npz")
    if L[0][2] == "pair":
        ws, foot = L[0][0], L[0][1]; P = {w: [] for w in ws}
        for c in range(0, len(S1), 15):                                                                                    # blocks of 15 galaxies keep the memory small; each is kept in the cache until the set is whole
            b = os.path.join(CACHE, f"block_{ws}_{foot}_{c}.npy")
            if not os.path.exists(b): np.save(b, np.array(paired(ws, foot, S1[c:c + 15]), dtype=object), allow_pickle=True); print("block", ws, foot, c, f"{time.time() - t:.0f} s", flush=True)
            for w, q in np.load(b, allow_pickle=True).item().items(): P[w] += q
        for w, P in P.items(): f = path(w, foot, "pair"); np.savez_compressed(f + ".part.npz", ids=[g["id"] for g in S1], n=[[len(q[0]) for q in p] for p in P], m=np.concatenate([q[0] for p in P for q in p]), r=np.concatenate([q[1] for p in P for q in p]), SS=SS); os.replace(f + ".part.npz", f)
    else:
        few = L[0][2] == "more"; A = dict(starts=SS[1:7], masses=MC[1:6]) if few else dict(starts=SS, masses=MC)                    # "more" (after the opening): further orbits with other random numbers (SEED=8 NO=336) where the fits need them
        no = int(os.environ.get("NO", 112)); U = [S2 if v == "base" else S1 for _, _, v in L]; R = batch([(w, f, g, OPT[v]) for (w, f, v), u in zip(L, U) for g in u], no, **A)[0]; c = 0
        for (w, f, v), u in zip(L, U): f = path(w, f, v); np.savez_compressed(f + ".part.npz", R=R[:, c:c + len(u)], ids=[g["id"] for g in u], SS=A["starts"], MC=A["masses"], cal=json.dumps(settings(w))); os.replace(f + ".part.npz", f); c += len(u)
    print(" ".join(names), f"{time.time() - t:.0f} s; settings", json.dumps({w: {k: v for k, v in settings(w).items() if k in ("C", "a", "p", "e")} for w in "LHSE"}), flush=True)
def check():
    gs = [S1[i] for i in (0, 20, 40)]
    for w in "LH": R, r0 = many(w, "canonical", gs, 160, off=True, starts=(1.0, 3.0), masses=MC[:1]); print(w, "friction off, median radius now / at the start (3 galaxies, starts 1 and 3):", np.round(np.median(R[0, :, :, 0], -1) / np.median(r0, -1), 2).tolist(), flush=True)
    for w in "LE":                                                                                                           # chip against compiled code (double precision), same start
        g = S1[5]; R, _ = many(w, "canonical", [g], 160, starts=(1.5,), masses=MC[1:6:2]); F, ms, Re, dt = tables(w, "canonical", g); a, b = (q.reshape(3, 160, 3).transpose(1, 0, 2) for q in starts_of(F, ms, Re, 160, (1.5,), 3, number(g))[0])
        o = sf.run_c(F, a, b, np.tile(MC[1:6:2], (160, 1)), 10.02, dt=dt, pair=False, keep=int(round(1 / sf.GY / dt)))[2]; c = np.linalg.norm(o[[9, 10], ..., :3], axis=-1).transpose(2, 1, 0); print(w, g["id"], "median radius, chip:", np.round(np.median(R[0, 0, 0], -1), 3).tolist(), "compiled:", np.round(np.median(c, (1, 2)), 3).tolist(), flush=True)
    for w in "LH":                                                                                                           # systems that pull on each other: chip against compiled code after 0.5 and 10 billion years
        g = next(q for q in S1 if 14 < q["NGC"] < 24 and q["logM"] < 8.3); T = tables(w, "canonical", g); x, v, m = systems(g, T, 11)[4]; dt = T[3]
        for gyr in (0.52, 10.02):
            kp = int(round(0.5 / sf.GY / dt)); o = march_pair([T[0]], np.zeros(len(x), int), x, v, m, gyr, dt, kp)[..., -1]; c = np.linalg.norm(sf.run_c(T[0], x, v, m, gyr, dt=dt, pair=True, keep=kp)[2][-1][..., :3], axis=-1); print(w, g["id"], f"pull on each other, {gyr - 0.02:.1f} billion years: median radius chip {np.median(o):.3f}, compiled {np.median(c):.3f}; median difference of one cluster {np.median(abs(o - c)):.4f} kpc", flush=True)
    p = os.environ.get("MFG1_POOL")
    if p:
        z = np.load(p); w, foot = os.path.basename(p).split("_")[1:3]; MM = z["MC"]
        for i, j in ((3, 2), (4, 3)):
            R, _ = many(w, foot, [dict(logM=z["LM"][i], Re=10 ** z["LR"][j], Rcl=400.0, n=0.8)], 320, starts=(1.0, 2.0, 4.5), masses=MM[2:7:2]); q = z["R"][i, j][[0, 2, 4]][:, 2:7:2]; print(w, foot, f"galaxy 10^{z['LM'][i]:.2f} Msun, {10 ** z['LR'][j]:.2f} kpc: median radius here / MFG1's grid (160 orbits), starts 1, 2, 4.5 (rows), clusters {MM[2:7:2].round(-3)}\n", np.round(np.median(R[0, 0], -1), 2), "\n", np.round(np.median(q, -1), 2), flush=True)
if __name__ == "__main__":
    if sys.argv[1] == "check": check(); sys.exit()
    save([a for a in sys.argv[1:] if not os.path.exists(os.path.join(CACHE, "orb_" + a.replace(",", "_") + ".npz"))])

#!/usr/bin/env python3
"""OVL1 light, the fourth version with settled matter where the galaxies are (FROZEN_CRITERIA_LIGHT.md section 12).
    python3 -B ovl1_placed.py pm L seed                         -> cache_light/placed/x_L_seed_z.npy    particle positions of ovl1_web.py's own particle-mesh run (executed unchanged)
    python3 -B ovl1_placed.py galaxies L seed z                 -> cache_light/placed/gal_L_seed_z.npz  haloes round density peaks, masses in rank order on Tinker et al.'s counts, settled mass by the lane's counted relation
    python3 -B ovl1_placed.py solve foot L seed z wave N [even] -> cache_light/placed/P_*.json          R(k) and the extra pull round every galaxy; wave = rms, or a point (0 to 1) of the Maxwell distribution of the long waves; even = settled matter spread like all matter
    python3 -B ovl1_placed.py single [48]                       -> cache_light/placed/single[_48].json  known answers P4 and P7 (48: the cell size of the webs)
    python3 -B ovl1_placed.py [MUTATE]                          -> ovl1_placed[_MUTATE].out, .json      reads the above, gives the words
First field energy; the extra field is fed by stars and cold gas in galaxies only; thin gas counts with cold dark energy; light feels y + u; n 2, xi 1000. The rule about thin gas is by hand.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. MUTATE: every galaxy alone in the world (S = 1), the lens word must become KEPT; exit 1 if the real word is another."""
import os, sys, math, json, time, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; ARG_ = sys.argv[1:]; sys.argv = [sys.argv[0]]
import numpy as np
from scipy.stats import chi
with contextlib.redirect_stdout(io.StringIO()): import ovl1_web as W
A0, CG, D, E2, Om, H0, Box, cic, shells = (getattr(W, k) for k in ("A0", "CG", "D", "E2", "Om", "H0", "Box", "cic", "shells")); C = os.path.join(HERE, "cache_light", "placed"); os.makedirs(C, exist_ok=True); long_rms, K0 = W.G["long_rms"], W.K0
GN, MS, MPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e22; GMS = GN * MS / MPC ** 2; h = 0.674; RHC = 3 * (100 * h * 1e3 / MPC) ** 2 / (8 * math.pi * GN) * MPC ** 3 / MS; RHM = RHC * Om; ZS = W.ZS; law = lambda b: b / 2 + np.sqrt(b * b / 4 + b); FS = 0.0035 / 0.315; XI = 1000.0
J = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LM = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]); TOP = 11.3
R200 = lambda m, z: (3 * m / (800 * math.pi * RHC * E2(1 / (1 + z)))) ** (1 / 3)                                                        # physical Mpc; E2 of ovl1_growth.py takes a
RAD = np.array([0.15, 0.2, 0.25, 0.3, 0.35, 0.42, 0.5, 0.6, 0.7, 0.85, 1.0, 1.2, 1.4, 1.7, 2.0, 2.4, 2.8, 3.4, 4.0])                                 # physical Mpc
def central(m):
    """settled mass of the central galaxy. The lane's relation counts hot gas above 2e11 Msun, so from there on it goes as M200^0.35 (big central galaxies)"""
    l = np.log10(m); t = float(np.interp(TOP, LB, LM)); return 10 ** np.where(l < t, np.interp(l, LM, LB), TOP + 0.35 * (l - t))
sats = lambda m: 0.012 * m * (1 - np.exp(-m / 1e13))
def tinker(z):
    s = open(os.path.join(HERE, "ovl1_anytheory.py")).read(); i, j = s.index("KL = np.geomspace"), s.index("conc = lambda"); g = dict(np=np, math=math, os=os, G={"C": os.path.join(HERE, "cache_light"), "DT": np.array([D(1 / (1 + q)) for q in np.linspace(0, 3, 301)])}, ZT=np.linspace(0, 3, 301), RHM=RHM, Om=Om, E2=lambda q: E2(1 / (1 + q))); exec(compile(s[i:j], "ovl1_anytheory.py", "exec"), g); n, b = g["halos"](z); return g["M"], n
def pm(L, seed):
    zs, old = list(ZS), W.cic
    def keep(x, n):
        if n == 128: np.save(os.path.join(C, f"x_{L:g}_{seed}_{zs.pop(0):g}.npy"), (x % 1).astype(np.float32))
        return old(x, n)
    W.cic = keep; W.C = C; W.pm(L, seed)
def galaxies(L, seed, z):
    from scipy.spatial import cKDTree; from scipy.ndimage import maximum_filter
    x = np.load(os.path.join(C, f"x_{L:g}_{seed}_{z:g}.npy")).astype(float); x[x >= 1] = 0; mp = RHM * L ** 3 / len(x); a = 1 / (1 + z); m = 384 if L > 100 else 256; d = cic(x, m); pk = np.argwhere((d == maximum_filter(d, size=3, mode="wrap")) & (d > (15 if L > 100 else 20))); pk = pk[np.argsort(-d[tuple(pk.T)])]; del d; T = cKDTree(x, boxsize=1.0); cen, mass = [], []; lim = 200 * RHC * E2(a)
    for p in pk / m:
        for rr in (0.25, 0.15, 0.1): i = T.query_ball_point(p, rr / L); p = (p + ((x[i] - p + 0.5) % 1 - 0.5).mean(0)) % 1 if i else p
        k = 256
        while True:
            r = T.query(p, k=k)[0] * L * a; q = np.arange(1, k + 1) * mp / (4 / 3 * math.pi * np.maximum(r, 1e-9) ** 3); w = np.flatnonzero(q[19:] < lim)
            if len(w) or k >= 200000: break
            k *= 4
        n = 19 + int(w[0]) if len(w) else k
        if n >= 20: cen.append(p); mass.append(n * mp)
    cen, mass = np.array(cen), np.array(mass); o = np.argsort(-mass); cen, mass = cen[o], mass[o]; keep = np.ones(len(o), bool); t = cKDTree(cen, boxsize=1.0)
    for i in range(len(o)):
        if keep[i]: j = np.array(t.query_ball_point(cen[i], R200(mass[i], z) / a / L)); keep[j[j > i]] = False
    cen, mass = cen[keep], mass[keep]; M, dn = tinker(z); lM = np.log(M); up = np.r_[np.cumsum((0.5 * (dn[1:] + dn[:-1]) * np.diff(lM))[::-1])[::-1], 1e-300]; num = np.interp(np.log(mass), lM, up) * L ** 3; rank = (np.arange(len(mass)) + 0.5) / L ** 3; mt = np.exp(np.interp(np.log(rank), np.log(up[::-1]), lM[::-1])); c = central(mt); s = sats(mt); low = M < mt[-1]; miss = float(np.trapz(np.where(low, dn * central(M), 0), lM)) / RHM
    np.savez(os.path.join(C, f"gal_{L:g}_{seed}_{z:g}.npz"), pos=cen, found=mass, m200=mt, cen=c, sat=s, miss=miss, over=np.array([(mass > q).sum() / max(np.interp(math.log(q), lM, up) * L ** 3, 1e-9) for q in (1e11, 3e11, 1e12, 3e12)]))
    print(f"L {L:g} seed {seed} z {z:g}: {len(pk)} peaks, {len(mass)} haloes, smallest {mass[-1]:.1e} (counted {mt[-1]:.1e}); found over Tinker above 1e11, 3e11, 1e12, 3e12: " + ", ".join(f"{(mass > q).sum() / (np.interp(math.log(q), lM, up) * L ** 3):.2f}" for q in (1e11, 3e11, 1e12, 3e12)) + f"; settled share: centrals {c.sum() / RHM / L ** 3:.4f}, satellites {s.sum() / RHM / L ** 3:.4f}, too small {miss:.4f}", flush=True)
def cicw(p, w, n):
    q = (p * n) % n; i = np.floor(q).astype(int); d = q - i; i %= n; j = (i + 1) % n; r = np.zeros((n,) * 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): np.add.at(r, ((j if a else i)[:, 0], (j if b else i)[:, 1], (j if c else i)[:, 2]), w * (d[:, 0] if a else 1 - d[:, 0]) * (d[:, 1] if b else 1 - d[:, 1]) * (d[:, 2] if c else 1 - d[:, 2]))
    return r
_g = np.arange(64) + 0.5; DIR = np.stack([np.sqrt(1 - (1 - 2 * _g / 64) ** 2) * np.cos(math.pi * (1 + 5 ** 0.5) * _g), np.sqrt(1 - (1 - 2 * _g / 64) ** 2) * np.sin(math.pi * (1 + 5 ** 0.5) * _g), 1 - 2 * _g / 64], 1)
def round_(F, p, rc, n):
    """mean radial part of the vector field F (3, n, n, n) on spheres of comoving radius rc (box units) round the points p"""
    from scipy.ndimage import map_coordinates as mc; q = ((p[:, None, None] + rc[None, :, None, None] * DIR[None, None]) % 1) * n; v = np.array([mc(f, q.reshape(-1, 3).T, order=1, mode="grid-wrap").reshape(q.shape[:3]) for f in F]); return (v * np.moveaxis(DIR, 1, 0)[:, None, None]).sum(0).mean(-1)
def ball(F, p, R, n):
    """mean vector of F in a ball of comoving radius R (box units) round the points p"""
    from scipy.ndimage import map_coordinates as mc; rr = R * (np.arange(6) + 0.5) / 6; w = rr ** 2 / (rr ** 2).sum(); q = ((p[:, None, None] + rr[None, :, None, None] * DIR[None, None]) % 1) * n; return np.array([(mc(f, q.reshape(-1, 3).T, order=1, mode="grid-wrap").reshape(q.shape[:3]).mean(-1) * w).sum(1) for f in F]).T
prox = W.G["prox"]
class BoxU(Box):
    """the lane's solver with one more unknown: the uniform part U of the extra pull. Waves longer than the box pull settled matter too, and that share feeds the extra field. The uniform part is treated as one wave of wave number keff, so the
    range term costs it (m^2 / (4 keff^2)) U^2. pl = (settled pull of the long waves, keff). Returns the flux of the extra field as well"""
    def solve(s, stot, sbar, m2a2, ext, pl, sq=0.05, tol=1e-4, maxit=1500, ks=(0.2,), rtol=3e-3):
        c3 = lambda v: np.array(v, float)[:, None, None, None]; ex, pv = c3(ext), np.array(pl[0], float); kap = m2a2 / (2 * pl[1] ** 2); Yh = -stot * s.ik2; dY = s.grad(Yh) + ex; Eh = np.zeros_like(Yh); dE = np.zeros_like(dY); la, mu = np.zeros_like(dY), np.zeros_like(dY); ref = np.sqrt((dY ** 2).sum(0).mean()); last, calm, r, d = None, 0, 9.0, 9.0; U = np.zeros(3)
        for it in range(1, maxit + 1):
            a_, b_ = dY + la, dE + mu; P0, Q0 = np.sqrt((a_ ** 2).sum(0)), np.sqrt((b_ ** 2).sum(0)); Y, V = prox(P0, Q0, 1.0, sq); p = a_ * (Y / np.maximum(P0, 1e-300)); q = b_ * (V / np.maximum(Q0, 1e-300)); w = q - mu
            Yh = (-stot - s.div(p - la)) * s.ik2; Eh = np.where(s.k2 > 0, (-sbar - sq * s.div(w)) / np.where(s.k2 > 0, sq * s.k2 + 0.5 * m2a2, 1), 0); U = (pv + sq * w.mean((1, 2, 3))) / (kap + sq); oE = dE; dY, dE = s.grad(Yh) + ex, s.grad(Eh) + c3(U); la += dY - p; mu += dE - q
            if it % 25 == 0:
                r = math.sqrt(((dY - p) ** 2 + (dE - q) ** 2).sum(0).mean()) / ref; d = math.sqrt(((dE - oE) ** 2).sum(0).mean()) / ref; t = np.array([v for k in ks for v in s.T(Yh, Eh, stot, k)] + list(U / ref)); calm = calm + 1 if last is not None and np.abs(t - last).max() < tol else 0; last = t
                if calm >= 3 and r < rtol: break
                rq = math.sqrt(((dE - q) ** 2).sum(0).mean())
                if it <= 400 and rq > 3 * d * ref: sq *= 2; mu /= 2
                elif it <= 400 and d * ref > 3 * rq: sq /= 2; mu *= 2
        return Yh, Eh, dict(it=it, res=max(r, d), law=float((np.sqrt((q ** 2).sum(0)) > 0).mean()), y=float(np.sqrt((dY ** 2).sum(0).mean())), u=float(np.sqrt((dE ** 2).sum(0).mean())), U=U, flux=sq * mu)
BIAS = 1.3                                                                                              # pull of settled matter over its even share, waves below k 0.25, measured on the placed webs (1.2 to 1.4)
def keff(L, z, x=0.015):
    """wave number of the one wave that stands for all waves longer than the box: it keeps the same share of its response to settled matter as they do on average (weight: their pull), at total pull x"""
    a = 1 / (1 + z); m = XI * K0 ** 2 * E2(a) * a * a / 2 / (x * (2 + x) / (1 + x) ** 2); k = np.geomspace(1e-4, 2 * math.pi / L, 2000); w = W.G["PK"](k) * k; v = float(np.trapz(w / (1 + m / k ** 2), np.log(k)) / np.trapz(w, np.log(k))); return math.sqrt(m * v / (1 - v))
def solve(foot, L, seed, z, wave, N, even=False, long=True):
    """long: settled matter in the waves longer than the box feeds the extra field (off = the first runs of this section, which left it out)"""
    a = 1 / (1 + z); t0 = time.time(); bx = (BoxU if long else Box)(N, L); x = np.load(os.path.join(C, f"x_{L:g}_{seed}_{z:g}.npy")).astype(float); d = cic(x, N); del x; dh = bx.f(d); dh[bx.ny] = 0; u0 = CG / A0[foot] / a ** 2; s = dh * u0; g = np.load(os.path.join(C, f"gal_{L:g}_{seed}_{z:g}.npz"))
    e = longwave(foot, L, seed, z, wave); sb = FS * s if even else bx.f(cicw(g["pos"], (g["cen"] + g["sat"]) / (RHM * (L / N) ** 3), N) + float(g["miss"]) * (1 + d)) * u0; share = float(sb[0, 0, 0].real) / N ** 3 / u0; sb[bx.ny] = 0; sb[0, 0, 0] = 0; del d; kb = np.geomspace(2 * math.pi / L * 0.999, math.pi * N / L, 19 if L > 100 else 23)
    m2 = XI * K0 ** 2 * E2(a) * a * a; ks = tuple(k for k in (0.2, 1.0, 3.0) if 1.5 * 2 * math.pi / L < k < 0.7 * math.pi * N / L); pl = ((FS if even else share * BIAS) * e, keff(L, z)); Yh, Eh, o = bx.solve(s, sb, m2, ext=e, maxit=1500, ks=ks, tol=1e-4, **(dict(pl=pl) if long else {})); Nh = -s * bx.ik2; Lh = Yh + Eh; P0, PL, PX = (shells(bx, bx.k2 * q, kb) for q in (np.abs(Nh) ** 2, np.abs(Lh) ** 2, (Lh * np.conj(Nh)).real)); ok = P0 > 0; km = np.sqrt(kb[1:] * kb[:-1])[ok]
    X = np.array(bx.grad(Lh - Nh)); U = o.get("U", np.zeros(3)); fl = o.pop("flux", None); NN = np.array(bx.grad(Nh)) + e[:, None, None, None]; w = (g["cen"] >= 1e9) & (g["cen"] <= 3e11); rc = RAD / a / L; T = dict(foot=foot, L=L, seed=seed, z=z, wave=wave, N=N, even=even, k=km.tolist(), R=(PL[ok] / P0[ok]).tolist(), T=(PX[ok] / P0[ok]).tolist(), law=o["law"], rms=o["y"], extra=o["u"], it=o["it"], res=o["res"], ext=float(np.linalg.norm(e)), long=long, U=[float(v) for v in U], share=share, pl=float(np.linalg.norm(pl[0])), keff=pl[1])
    if not even: from scipy.spatial import cKDTree; p, mb = g["pos"], g["cen"]; tr = cKDTree(p, boxsize=1.0); iso = np.array([not any(mb[j] > 0.5 * mb[i] for j in tr.query_ball_point(p[i], 1.0 / a / L) if j != i) for i in np.flatnonzero(w)]); T.update(mb=mb[w].tolist(), m200=g["m200"][w].tolist(), iso=iso.tolist(), X=round_(X, p[w], rc, N).tolist(), Nr=round_(NN, p[w], rc, N).tolist(), e=np.linalg.norm(ball(NN, p[w], 0.6 / a / L, N), axis=1).tolist()); T.update(ev=ball(NN, p[w], 0.6 / a / L, N).tolist(), **({} if fl is None else dict(pv=ball(fl, p[w], 1.0 / a / L, N).tolist())))
    json.dump(T, open(os.path.join(C, f"P_{foot}_{L:g}_{seed}_{z:g}_{wave}_{N}{'_even' if even else ''}{'_long' if long else ''}.json"), "w")); q = lambda k: float(np.interp(math.log(k), np.log(km), np.array(T["R"]))); print(f"[{foot}] L {L:g} seed {seed} z {z:g} wave {wave} N {N}{' even' if even else ''}{'' if long else ' (long waves without settled matter)'}: R at k " + ", ".join(f"{k} {q(k):.3f}" for k in (0.06, 0.1, 0.2, 0.5, 1, 2, 3, 6) if km[0] <= k <= km[-1]) + f" | law open in {100 * o['law']:.0f} per cent of space; rms cold pull {o['y']:.4f}, long waves {T['ext']:.4f} a0, uniform extra {np.linalg.norm(U):.4f}; {o['it']} steps, change {o['res']:.0e}, {time.time() - t0:.0f} s", flush=True)
_h = np.arange(200) + 0.5; DF = np.stack([np.sqrt(1 - (1 - 2 * _h / 200) ** 2) * np.cos(math.pi * (1 + 5 ** 0.5) * _h), np.sqrt(1 - (1 - 2 * _h / 200) ** 2) * np.sin(math.pi * (1 + 5 ** 0.5) * _h), 1 - 2 * _h / 200], 1)
def formula(b, c, ev, pv):
    """extra pull over Newton's, radial part averaged over directions, round a galaxy with settled pull b and halo pull c, in two uniform outside pulls: ev of all matter, pv of settled matter (vectors; all in a0). The state is taken point by point:
    with N the pull of all matter and P that of settled matter, u = 0 where law(|P|) <= |N|, else |y| + |u| = law(|P|), Fc'(|y|) = |N| - |P|, y along N, u along P"""
    b, c = np.asarray(b, float)[..., None], np.asarray(c, float)[..., None]; ev, pv = np.asarray(ev, float), np.asarray(pv, float); er, pr = ev @ DF.T, pv @ DF.T; er, pr = (q.reshape(q.shape[:-1] + (1,) * (b.ndim - q.ndim) + q.shape[-1:]) if q.ndim > 1 else q for q in (er, pr)); e2, p2 = (np.asarray((q ** 2).sum(-1)) for q in (ev, pv)); e2, p2 = (q.reshape(q.shape + (1,) * (b.ndim - q.ndim)) if q.ndim else q for q in (e2, p2))
    M = b + c; Nn = np.sqrt(np.maximum(M * M + 2 * M * er + e2, 1e-24)); Pn = np.sqrt(np.maximum(b * b + 2 * b * pr + p2, 1e-24)); q = np.clip(Nn - Pn, 1e-12, 0.9); y = q / (1 - q); T = law(Pn); return np.where(T > Nn, y * (M + er) / Nn + (T - y) * (b + pr) / Pn - (M + er), 0).mean(-1)
def single(N=128):
    """one galaxy with its counted halo in a box of 8 Mpc. N = 48 has the cell of the webs (0.17 against 0.16 Mpc)"""
    L, z = 8.0, 0.0; bx = Box(N, L); R = {}; g = (np.arange(N) - N // 2) * L / N; rr = np.sqrt(g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None] ** 2); c200 = lambda m: 5.71 * (m / (2e12 / 0.7)) ** -0.084; mn = lambda x: np.log1p(x) - x / (1 + x)
    for f in A0:
        for mb in (1e10, 1e11):
            m = 10 ** float(np.interp(math.log10(mb), LB, LM)); Rv, cc = R200(m, z), c200(m); mc = m * 5.41 / 6.41; q = np.where(rr < Rv, 1 / (np.maximum(rr, L / N / 2) * cc / Rv * (1 + rr * cc / Rv) ** 2), 0); q *= mc / q.sum(); p = np.zeros((N,) * 3); p[N // 2, N // 2, N // 2] = mb; p = bx.f(p) * np.exp(-bx.k2 * (L / N) ** 2 / 2); q = bx.f(q); u = 4 * math.pi * GN * MS / MPC ** 2 / A0[f] / (L / N) ** 3; sb, sc = p * u, q * u
            for s_ in (sb, sc): s_[bx.ny] = 0; s_[0, 0, 0] = 0
            for e in (0.0, 0.005, 0.01, 0.02):
                v = np.array([0.48, 0.6, 0.64]) * e; Yh, Eh, o = bx.solve(sb + sc, sb, XI * K0 ** 2, ext=v, maxit=3000, ks=(2.0, 6.0), tol=3e-5); X = np.array(bx.grad(Yh + Eh + (sb + sc) * bx.ik2)); r = RAD[(RAD >= 0.3) & (RAD <= 2.0)]; w = round_(X, np.full((1, 3), 0.5), r / L, N)[0]; b = GMS * mb / r ** 2 / A0[f]; c = GMS * mc / r ** 2 / A0[f]; x0 = np.maximum(law(b) - b - c, 0); fo = formula(b, c, v, 0 * v); R[f"{f}|{mb:.0e}|{e}"] = dict(r=r.tolist(), box=w.tolist(), alone=x0.tolist(), formula=fo.tolist(), it=o["it"], res=o["res"]); print(f"[{f}] one galaxy {mb:.0e}, outside pull {e}: r " + ", ".join(f"{q:g}" for q in r) + " Mpc; box over the galaxy alone " + ", ".join(f"{q:.2f}" for q in w / x0) + "; formula " + ", ".join(f"{q:.2f}" for q in fo / x0) + f"; {o['it']} steps, {o['res']:.0e}", flush=True)
    json.dump(R, open(os.path.join(C, "single.json" if N == 128 else f"single_{N}.json"), "w"))
ZL = 10.0
def settled(L, seed, z, foot, N, T):
    """pull of the web's settled matter (3, N, N, N), a0: the box's own, plus what is left of the long waves' share after the range term"""
    a = 1 / (1 + z); bx = Box(N, L); g = np.load(os.path.join(C, f"gal_{L:g}_{seed}_{z:g}.npz")); d = cic(np.load(os.path.join(C, f"x_{L:g}_{seed}_{z:g}.npy")).astype(float), N); s = bx.f(cicw(g["pos"], (g["cen"] + g["sat"]) / (RHM * (L / N) ** 3), N) + float(g["miss"]) * (1 + d)) * CG / A0[foot] / a ** 2; s[bx.ny] = 0; s[0, 0, 0] = 0; ev = np.array(T["extv"]); lg = ev / np.linalg.norm(ev) * T["pl"] - XI * K0 ** 2 * E2(a) * a * a / 2 / T["keff"] ** 2 * np.array(T["U"]); return np.array(bx.grad(-s * bx.ik2)) + lg[:, None, None, None]
def longwave(foot, L, seed, z, wave):
    a = 1 / (1 + z); amp = long_rms(2 * math.pi / L) / A0[foot] * D(a) / a ** 2; v = np.random.default_rng(12 if wave == "rms" else int(1000 * float(wave)) + 100 * seed).normal(size=3); return v / np.linalg.norm(v) * amp * (1.0 if wave == "rms" else float(chi.ppf(float(wave), 3)) / math.sqrt(3))
def zoom(foot, seed, wave, z=0.3, N=128):
    """three isolated galaxies of one lens solve again, each in a box of 10 Mpc (comoving) with cells of 0.06 Mpc (physical): the web's particles and galaxies there, faded out beyond 4 Mpc, and two uniform pulls that restore, at the galaxy, the web's pull of all matter and of settled matter"""
    a = 1 / (1 + z); T = get(foot, 40, seed, z, wave); T["extv"] = longwave(foot, 40, seed, z, wave).tolist(); mb = np.array(T["mb"]); iso = np.array(T["iso"]); rng = np.random.default_rng(1000 * seed + int(1e4 * float(wave))); g = np.load(os.path.join(C, f"gal_40_{seed}_{z:g}.npz")); w = np.flatnonzero((g["cen"] >= 1e9) & (g["cen"] <= 3e11)); x = np.load(os.path.join(C, f"x_40_{seed}_{z:g}.npy")).astype(float); u0 = CG / A0[foot] / a ** 2; bx = Box(N, ZL); bu = BoxU(N, ZL); ax = (np.arange(N) - N // 2) * ZL / N; f1 = np.where(abs(ax) < 4, 1.0, np.cos(np.clip(abs(ax) - 4, 0, 1) * math.pi / 2) ** 2); fade = f1[:, None, None] * f1[None, :, None] * f1[None, None]; o = []
    N40 = 128; b4 = Box(N40, 40.0); d4 = b4.f(cic(x, N40)); d4[b4.ny] = 0; Nb = np.array(b4.grad(-d4 * u0 * b4.ik2)) + np.array(T["extv"])[:, None, None, None]; Sb = settled(40, seed, z, foot, N40, T)
    for lo, hi in ((3e9, 1e10), (1e10, 3e10), (3e10, 2e11)):
        i = int(rng.choice(np.flatnonzero((mb >= lo) & (mb < hi) & iso))); p0 = g["pos"][w[i]]; q = ((x - p0 + 0.5) % 1 - 0.5) * 40.0; q = q[(abs(q) < ZL / 2).all(1)]; d = cic(q / ZL + 0.5, N) + 1; d *= len(q) / len(x) * (40.0 / ZL) ** 3; gq = ((g["pos"] - p0 + 0.5) % 1 - 0.5) * 40.0; k = (abs(gq) < ZL / 2).all(1); st = cicw(gq[k] / ZL + 0.5, (g["cen"] + g["sat"])[k] / (RHM * (ZL / N) ** 3), N); dh = bx.f((d - 1) * fade); sb = bx.f((st + float(g["miss"]) * d) * fade); dh[bx.ny] = 0; sb[bx.ny] = 0; dh[0, 0, 0] = 0; sb[0, 0, 0] = 0; dh *= u0; sb *= u0; Nh = -dh * bx.ik2; N1, S1 = np.array(bx.grad(Nh)), np.array(bx.grad(-sb * bx.ik2)); cen = np.full((1, 3), 0.5)
        ex, px = (ball(q1, p0[None], 1.0 / a / 40.0, N40)[0] - ball(q2, cen, 1.0 / a / ZL, N)[0] for q1, q2 in ((Nb, N1), (Sb, S1))); t0 = time.time(); Yh, Eh, s_ = bu.solve(dh, sb, XI * K0 ** 2 * E2(a) * a * a, ex, (px, 1e6), ks=(1.0, 3.0)); X = round_(np.array(bx.grad(Yh + Eh - Nh)), cen, RAD / a / ZL, N)[0]; ev, pv = (ball(q2 + q3[:, None, None, None], cen, 0.6 / a / ZL, N)[0] for q2, q3 in ((N1, ex), (S1, px)))
        o.append(dict(mb=float(mb[i]), m200=float(T["m200"][i]), X=X.tolist(), ev=ev.tolist(), pv=pv.tolist(), web=T["X"][i], it=s_["it"], law=s_["law"])); print(f"[{foot}] zoom seed {seed} wave {wave}: {mb[i]:.1e} Msun, web pulls {np.linalg.norm(ev):.4f} a0 (big mesh {T['e'][i]:.4f}), its settled matter {1e4 * np.linalg.norm(pv):.2f}e-4; {s_['it']} steps, law open in {100 * s_['law']:.0f} per cent, {time.time() - t0:.0f} s", flush=True)
    json.dump(o, open(os.path.join(C, f"zoom_{foot}_{seed}_{wave}_long.json"), "w"))
def get(f, L, q, z, wave, N=128, tail="_long"): return json.load(open(os.path.join(C, f"P_{f}_{L:g}_{q}_{z:g}_{wave}_{N}{tail}.json")))
if __name__ == "__main__" and ARG_ and ARG_[0] != "MUTATE":
    a = ARG_
    if a[0] == "pm": pm(float(a[1]), int(a[2]))
    elif a[0] == "galaxies": galaxies(float(a[1]), int(a[2]), float(a[3]))
    elif a[0] == "solve": solve(a[1], float(a[2]), int(a[3]), float(a[4]), a[5], int(a[6]), "even" in a, "nolong" not in a)
    elif a[0] == "zoom": zoom(a[1], int(a[2]), a[3])
    elif a[0] == "single": single(int(a[1]) if len(a) > 1 else 128)
    sys.exit(0)
MUT = "MUTATE" in ARG_; OUT, RES, BAD = [], {}, []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
def save(tag=""): json.dump(RES, open(os.path.join(HERE, f"ovl1_placed{tag}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_placed{tag}.out"), "w").write("\n".join(OUT) + "\n")
LENS = [(11, "0.0625"), (12, "0.1875"), (13, "0.3125"), (14, "0.4375"), (11, "0.5625"), (12, "0.6875"), (13, "0.8125"), (14, "0.9375")]; TB = np.geomspace(0.0018, 0.11, 13); TM = np.sqrt(TB[1:] * TB[:-1]); mn = lambda x: np.log1p(x) - x / (1 + x); CC = lambda m, z: 5.71 * (m / (2e12 / 0.7)) ** -0.084 * (1 + z) ** -0.47; line = lambda q, w=5, n=2: " ".join(f"{v:{w}.{n}f}" for v in q)
def halo(m, r, z, foot): R = R200(m, z); return GMS * m * 5.41 / 6.41 * mn(np.minimum(r, R) * CC(m, z) / R) / mn(CC(m, z)) / r ** 2 / A0[foot]
def alone(mb, m200, z, foot, r=RAD):
    """settled pull, halo pull (counted halo, cut at R200) and the rule's extra pull round one galaxy alone, a0"""
    mb, m200, r = np.asarray(mb, float)[:, None], np.asarray(m200, float)[:, None], np.asarray(r)[None]; b = GMS * mb / r ** 2 / A0[foot]; c = halo(m200, r, z, foot); return b, c, np.maximum(law(b) - b - c, 0)
WP = {}
def galaxy(foot, L, seed, wave, N=128, z=0.3):
    """one solve's galaxies with the two pulls of the web on them: all matter's and settled matter's (balls of 0.6 Mpc)"""
    k = (foot, L, seed, wave, N, z)
    if k not in WP:
        T = get(foot, L, seed, z, wave, N); T["extv"] = longwave(foot, L, seed, z, wave).tolist(); g = np.load(os.path.join(C, f"gal_{L:g}_{seed}_{z:g}.npz")); w = (g["cen"] >= 1e9) & (g["cen"] <= 3e11); T["sv"] = ball(settled(L, seed, z, foot, 128, T), g["pos"][w], 0.6 * (1 + z) / L, 128); WP[k] = {q: (np.array(v) if q in ("mb", "m200", "iso", "X", "Nr", "ev", "sv") else v) for q, v in T.items()}
    return WP[k]
def fchunk(b, c, ev, pv): return np.concatenate([formula(b[i:i + 300], c[i:i + 300], ev[i:i + 300], pv[i:i + 300]) for i in range(0, len(b), 300)])
def stack(foot, runs, isolated, lo=3e9, hi=2e11, N=128):
    """S = extra pull in the web over extra pull alone, against law(b), from the solve and from the formula"""
    A, EV, PV = [], [], []
    for q, wv in runs:
        T = galaxy(foot, 40, q, wv, N); ok = (T["mb"] >= lo) & (T["mb"] <= hi) & (T["iso"] if isolated else True); b, c, x0 = alone(T["mb"][ok], T["m200"][ok], 0.3, foot); F = fchunk(b, c, T["ev"][ok], T["sv"][ok]); i = np.digitize(law(b), TB) - 1; use = (RAD[None] >= 0.35) & (i >= 0) & (i < len(TM)) & (x0 > 0); A.append([np.bincount(i[use], weights=q_[use], minlength=len(TM)) for q_ in (T["X"][ok], F, x0)]); EV.append(T["ev"][ok]); PV.append(T["sv"][ok])
    A = np.array(A); t = A.sum(0); S, SF = t[0] / np.maximum(t[2], 1e-30), t[1] / np.maximum(t[2], 1e-30); jk = np.array([(t[0] - A[j, 0]) / np.maximum(t[2] - A[j, 2], 1e-30) for j in range(len(A))]); return S, SF, np.sqrt((len(A) - 1) / len(A) * ((jk - jk.mean(0)) ** 2).sum(0)), np.concatenate(EV), np.concatenate(PV)
P(f"OVL1 light, fourth version with settled matter where the galaxies are{' MUTATE (every galaxy alone in the world)' if MUT else ''}. Solver repaired (FROZEN_CRITERIA_LIGHT.md section 13): after a repair, not blind. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED; the rule about thin gas is by hand\n\n== 1. Known answers")
x = np.load(os.path.join(C, "x_120_11_0.3.npy")).astype(float); d0 = np.load(os.path.join(HERE, "cache_light", "pm_120_11.npz"))["0.3"]; d1 = cic(x, 128); del x; v = float(np.sqrt(((d1 - d0) ** 2).mean() / (d0 ** 2).mean())); check("P1", v < 1e-3, f"kept particles against the cached 120 Mpc web, z 0.3: rms difference {v:.1e} of the rms contrast"); del d0, d1
g = [np.load(os.path.join(C, f"gal_40_{q}_0.3.npz")) for q in (11, 12, 13, 14)]; ov = np.mean([q["over"] for q in g], 0); check("P2", 1 / 1.5 < ov[1] < 1.5, "haloes found over Tinker et al., 40 Mpc, z 0.3, mean of four webs, above 1e11, 3e11, 1e12, 3e12 Msun: " + ", ".join(f"{q:.2f}" for q in ov)); sh = np.mean([(q["cen"].sum() + q["sat"].sum()) / RHM / 40.0 ** 3 + float(q["miss"]) for q in g]); check("P3", abs(sh / FS - 1) < 0.3, f"settled matter placed: {sh:.4f} of all matter (counted {FS:.4f})")
def single_against(fn):
    J1 = json.load(open(os.path.join(C, fn))); w0, lo, hi = 0.0, 1.0, -1.0
    for k, q in J1.items():
        f, mb, e = k.split("|"); mb, e = float(mb), float(e); r = np.array(q["r"]); b, c, x0 = (v[0] for v in alone([mb], [10 ** np.interp(math.log10(mb), LB, LM)], 0.0, f, r)); F = formula(b, c, np.array([0.48, 0.6, 0.64]) * e, np.zeros(3)); X = np.array(q["box"]); u = (r >= 0.4) & (r <= 1.0) & (x0 > 0.2 * (law(b) - b))
        if e == 0: w0 = max(w0, float(np.abs(X / x0 - 1)[u].max()))
        elif e < 0.015: d = ((F - X) / x0)[u]; lo, hi = min(lo, float(d.min())), max(hi, float(d.max()))
    return w0, lo, hi
w0, lo, hi = single_against("single.json"); check("P4'", w0 < 0.05 and lo > -0.05, f"one galaxy with its halo, 0.4 to 1 Mpc: solver against the rule within {w0:.3f}; with an outside pull of 0.005 and 0.01 a0 the formula lies {lo:+.2f} to {hi:+.2f} of the rule's extra pull above the solver: an upper estimate")
w0, lo, hi = single_against("single_48.json"); P(f"     the same on a mesh as coarse as the webs' (cell 0.17 Mpc): solver against the rule within {w0:.2f}; formula {lo:+.2f} to {hi:+.2f} above the solver")
a_, b_ = get("canonical", 120, 11, 0.3, "rms", 128, "_even"), json.load(open(os.path.join(HERE, "cache_light", "R_g1_canonical_120_11.json")))["z"]["0.3"]; v = float(np.abs(np.array(a_["R"]) - np.array(b_["R"])).max()); check("P5", v < 0.002, f"evenly spread settled matter through this code, uniform part off, against run g1: R differs by at most {v:.4f}")
a_, b_ = get("canonical", 40, 12, 0.3, "rms", 128), get("canonical", 40, 12, 0.3, "rms", 192); kk = np.array([0.3, 0.5, 1, 2, 3, 5.0]); q = lambda T: np.interp(np.log(kk), np.log(T["k"]), T["R"]); v = float(np.abs(q(a_) / q(b_) - 1).max()); S1, S2 = (stack("alt", [(11, "0.5625")], False, N=n)[0] for n in (128, 192)); w = float(np.abs(S1 - S2).max()); check("P6'", v < 0.05 and w < 0.05, f"mesh 128^3 against 192^3: R below k 5 within {v:.3f}, S within {w:.3f}")
def Sbox(L, r0=1.0):
    t = np.zeros(2)
    for q in (11, 12): T = get("canonical", L, q, 0.3, "rms"); mb = np.array(T["mb"]); ok = (mb >= 1.5e10) & (mb <= 2e11); x0 = alone(mb[ok], np.array(T["m200"])[ok], 0.3, "canonical")[2]; i = int(np.argmin(abs(RAD - r0))); t += (np.array(T["X"])[ok][:, i].sum(), x0[:, i].sum())
    return t[0] / t[1]
s4, s12 = Sbox(40), Sbox(120); check("P8", abs(s4 - s12) < 0.05, f"canonical, z 0.3, long waves at their rms, centrals of 1.5e10 to 2e11 Msun: S at 1 Mpc {s4:.3f} in the 40 Mpc boxes, {s12:.3f} in the 120 Mpc boxes")
P("\n== 2. How much of the law's extra pull is left round real galaxies (z 0.3, 40 Mpc, four webs, eight strengths of the long waves)")
from scipy.interpolate import interp1d; SS = {}
for f in A0:
    for iso, nm in ((True, "no neighbour above half its mass within 1 Mpc"), (False, "every central galaxy")):
        S, SF, er, ev, pv = stack(f, LENS, iso); SS[f, iso] = (S, SF, ev, pv); lo, hi = stack(f, LENS, iso, 3e9, 2e10)[0], stack(f, LENS, iso, 2e10, 2e11)[0]; e, p = np.linalg.norm(ev, axis=1), np.linalg.norm(pv, axis=1); RES[f"S|{f}|{iso}"] = dict(t=TM.tolist(), S=S.tolist(), formula=SF.tolist(), err=er.tolist(), light=lo.tolist(), heavy=hi.tolist(), e=[float(np.percentile(e, q)) for q in (16, 50, 84)], p=float(np.median(p)), n=len(e))
        P(f"[{f}] {nm} ({len(e)} galaxies in eight solves): the web pulls on them with {np.percentile(e, 50):.4f} a0 (16 to 84 per cent: {np.percentile(e, 16):.4f} to {np.percentile(e, 84):.4f}); its settled matter with {1e4 * np.median(p):.1f}e-4 a0, whose law's pull is {float(law(np.median(p))):.4f} a0")
        P("      law's pull there, a0:       " + line(TM, 6, 4)); P("      radius round 1e10 Msun, kpc:" + " ".join(f"{1e3 * math.sqrt(GMS * 1e10 / A0[f] * (1 + q)) / q:6.0f}" for q in TM))
        for tag, q in (("left, field equation", S), ("error (webs)", er), ("left, formula", SF), ("3e9 to 2e10 Msun", lo), ("2e10 to 2e11 Msun", hi)): P(f"      {tag:28s}" + line(q, 6))
P("\n== 2b. Fine boxes (cells of 0.06 Mpc) round isolated galaxies of the same solves: extra pull, sum over the galaxies, over the sum of the same galaxies alone")
for f in A0:
    Q = [q for sd, wv in LENS for fn in [os.path.join(C, f"zoom_{f}_{sd}_{wv}_long.json")] if os.path.exists(fn) for q in json.load(open(fn))]
    if not Q: P(f"[{f}] none"); continue
    mb, m2, X, w, ev, pv = (np.array([q[k] for q in Q]) for k in ("mb", "m200", "X", "web", "ev", "pv")); b, c, x0 = alone(mb, m2, 0.3, f); F = formula(b, c, ev, pv); use = (RAD >= 0.2) & (RAD <= 2.8); RES[f"zoom|{f}"] = dict(n=len(Q), r=RAD[use].tolist()); P(f"[{f}] {len(Q)} galaxies, web's pull {np.median(np.linalg.norm(ev, axis=1)):.4f} a0; r, Mpc                 " + line(RAD[use]))
    for tag, q in (("fine box", X), ("formula", F), ("web's own mesh", w)): t = (np.where(x0 > 0, q, 0).sum(0) / np.maximum(x0.sum(0), 1e-30))[use]; RES[f"zoom|{f}"][tag] = t.tolist(); P(f"      {tag:50s}" + line(t))
P("\n== 3. The isolated lenses (line 30.58, six halo set-ups) and row G11a (line 73.68) with what is left")
s = open(os.path.join(HERE, "ovl1_where.py")).read(); Wh = {"__file__": os.path.join(HERE, "ovl1_where.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P("OVL1, how far out')], "ovl1_where.py", "exec"), Wh)
Lb, fun0 = Wh["L"], Wh["fun0"]; old = json.load(open(os.path.join(HERE, "ovl1_lens.json"))); pull0 = Wh["G"]["pull"]; LG, RG = np.arange(8.0, 12.61, 0.1), np.geomspace(20.0, 6000.0, 61); TAB = {}
def table(f, iso, hl, scale=1.0):
    """share of the rule's extra pull that is left by the formula, mean over 80 of the galaxies with the web's pulls on them (times scale), on a grid of settled mass and radius (kpc); hl = share of the counted halo that is there"""
    if (f, iso, hl, scale) not in TAB:
        ev, pv = SS[f, iso][2:]; o = np.argsort(np.linalg.norm(ev, axis=1))[((np.arange(80) + 0.5) / 80 * len(ev)).astype(int)]; m = 10 ** np.interp(LG, LB, LM)[:, None]; r = RG[None] / 1e3; b = GMS * 10 ** LG[:, None] / r ** 2 / A0[f]; ch = hl * halo(m, r, 0.3, f); x0 = law(b) - b - ch; TAB[f, iso, hl, scale] = np.clip(np.where(x0 > 0, np.mean([formula(b, ch, scale * ev[j], scale * pv[j]) for j in o], 0) / np.where(x0 > 0, x0, 1), 1.0), 0, 1)
    return TAB[f, iso, hl, scale]
def lenses(f, iso, on, hl=1.0, how="solver", scale=1.0):
    """chi^2 of the six isolated-lens set-ups and of row G11a. on: with the web's pull. how: solver = the share left from the solves, inside 0.35 Mpc from the formula; formula = from the formula everywhere"""
    from scipy.interpolate import RegularGridInterpolator as RGI; S = SS[f, iso][0]; tab = RGI((LG, np.log(RG)), table(f, iso, hl, scale), bounds_error=False, fill_value=None) if on else None; Wh["G"]["pull"] = lambda arm, f_, Mb, r, C: pull0(arm, f_, Mb, r, hl * C)
    def left(Mb, r):
        r = np.asarray(r, float); q = np.clip(tab(np.c_[np.full(r.size, np.clip(math.log10(Mb), LG[0], LG[-1])), np.log(np.clip(r.ravel(), RG[0], RG[-1]))]).reshape(r.shape), 0, 1); return q if how == "formula" else np.where(r < 350, q, np.clip(np.interp(np.log(law(GMS * Mb / (r / 1e3) ** 2 / A0[f])), np.log(TM), S), 0, 1))
    def fun(a, f_, edge, scat, z=Lb.ZL):
        if a == "bc": return fun0("bc", f_, edge, scat, z)
        F0, Fb = fun0("max", f_, edge, scat, z), fun0("bc", f_, edge, scat, z)
        def F(Mb, r): r = np.maximum(np.asarray(r, float), 1e-6); lo = Fb(Mb, r); return lo + (left(Mb, np.atleast_1d(r)).reshape(np.shape(r)) if on else 1.0) * np.maximum(F0(Mb, r) - lo, 0)
        return F
    Wh["G"]["fun"] = fun; li = []
    for ed, env, sc, d in Wh["SET"]: a, b = Lb.L.parts(Wh["G"]["fun"]("max", f, ed, sc), dlg=d); li.append(float(Lb.L.chi2(a + b + (Lb.SLI[env] if env else 0.))))
    k = float(Wh["G"]["rows"]("max", f, *Wh["SET"][0])[3]); Wh["G"]["fun"] = fun0; Wh["G"]["pull"] = pull0; return li, k
LW = {}; say = lambda q: ", ".join(f"{v:.1f}" for v in q[0]) + f" ({sum(v <= 30.58 for v in q[0])} of 6 pass); G11a {q[1]:.0f}"
for f in A0:
    one = lenses(f, True, False); P(f"[{f}] the same halos without the law: " + ", ".join(f"{old[f'{n}|{f}|no law'][0]:.1f}" for n in Wh["NAMES"]) + f"; G11a {old[Wh['NAMES'][0] + '|' + f + '|no law'][3]:.0f}. Every galaxy alone (S = 1): {say(one)}"); n = {}
    for iso, nm in ((True, "isolated galaxies"), (False, "all centrals")):
        for how in ("solver", "formula"): q = lenses(f, iso, True, how=how); n[iso, how] = sum(v <= 30.58 for v in q[0]); RES[f"lens|{f}|{iso}|{how}"] = dict(li=q[0], KRR=q[1], passes=n[iso, how]); P(f"[{f}] with the web's pull, {nm}, share left by the {how}: {say(q)}")
    LW[f] = "NOT EVALUABLE" if BAD else (lambda q: "KEPT" if q == 6 else "PARTLY" if q >= 3 else "LOST")(max(n.values())); RES[f"lens word|{f}"] = LW[f]; P(f"[{f}] lens advantage, the kindest of the four lines: {LW[f]}")
if MUT: n1 = {f: sum(q <= 30.58 for q in lenses(f, True, False)[0]) for f in A0}; ch = [f for f in A0 if n1[f] == 6 and LW[f] != "KEPT"]; P(f"MUTATE, every galaxy alone: {n1} of 6 pass, the word becomes KEPT where it was not: {ch}"); save("_MUTATE"); sys.exit(1 if ch else 0)
for f in A0:
    for sc in (0.7, 0.5, 0.35, 0.25): q = lenses(f, True, True, how="formula", scale=sc); RES[f"scaled|{f}|{sc}"] = dict(li=q[0], KRR=q[1]); P(f"[{f}] information: both pulls of the web times {sc} (median {sc * np.median(np.linalg.norm(SS[f, True][2], axis=1)):.4f} a0), formula: {say(q)}")
save(); P("\n== 4. Raw cosmic shear and Planck, settled matter in its galaxies and spread evenly")
s = open(os.path.join(HERE, "ovl1_light.py")).read(); G = {"__file__": os.path.join(HERE, "ovl1_light.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index('P(f"OVL1 light in the web')], "ovl1_light.py", "exec"), G)
fit, klass, KEEP, KK, Z, on = (G[k] for k in ("fit", "klass", "KEEP", "KK", "Z", "on")); ONE = np.ones_like(KK); keepL = KEEP & np.array([r[4] >= 10 if r[0] == 0 else r[4] >= 60 for r in G["ROW"]]); base = fit(ONE); b0 = dict(free=fit(ONE, free=True)["chi2"], wide=fit(ONE, wide=2.0)["chi2"], noIA=fit(ONE, ia=False)["chi2"], large=fit(ONE, keep=keepL)["chi2"]); m0 = fit(ONE, full=True)["model"]; kk = np.geomspace(0.004, 200, 160); zz = sorted(ZS); LD = json.load(open(os.path.join(HERE, "ovl1_light.json"))); lk = np.log(kk); at = lambda T, cap: np.interp(np.log(np.minimum(kk, cap)), np.log(T["k"]), np.log(np.maximum(T["R"], 1e-3)))
def grid_placed(f, seeds=(11, 12)): return np.array([np.mean([np.where(kk >= 0.3, at(get(f, 40, sd, z, "rms"), 6.0), at(get(f, 120, sd, z, "rms"), 3.0)) for sd in seeds], 0) for z in zz])
def grid_even(f): g1 = {sd: json.load(open(os.path.join(HERE, "cache_light", f"R_g1_{f}_120_{sd}.json")))["z"] for sd in (11, 12)}; return np.array([np.mean([at(get(f, 120, sd, z, "rms", 128, "_even_long") if z <= 0.5 else g1[sd][f"{z:g}"], 2.0) for sd in (11, 12)], 0) for z in zz])
def grade(f, T, nm):
    T = np.array(list(T) + [np.zeros(len(kk))] * 2); zs = np.array(zz + [2.2, 3.2])
    def Rg(run, foot, seeds=0, K=KK, Zg=Z, low=False, cross=False): i = np.clip(np.interp(np.log(K), lk, np.arange(len(kk))), 0, len(kk) - 1.001); j = np.clip(np.interp(Zg, zs, np.arange(len(zs))), 0, len(zs) - 1.001); return np.exp(on(T, i, j))
    G["Rgrid"] = Rg; R = Rg("", f); q = fit(R, full=True); d = q["chi2"] - base["chi2"]; sc = max(float(np.median((q["model"] / m0)[KEEP & (G["IS"] == 0)])), 1.0) ** 2; rob = dict(free=fit(R, free=True)["chi2"] - b0["free"], wide=fit(R, wide=2.0)["chi2"] - b0["wide"], noIA=fit(R, ia=False)["chi2"] - b0["noIA"], large=fit(R, keep=keepL)["chi2"] - b0["large"], half=fit(1 + (R - 1) / 2)["chi2"] - base["chi2"], cov=fit(R, scale=sc)["chi2"] - fit(ONE, scale=sc)["chi2"]); r = G["planck"]("placed", f)[1]; w = klass(d, list(rob.values())) if not BAD else "NOT EVALUABLE"; ok = abs(r - 1) <= 0.048
    for z in zz: P(f"[{f}] {nm}: R at z {z:g}, k 0.1 / 0.2 / 0.31 / 0.5 / 1 / 3 / 6: " + " / ".join(f"{math.exp(np.interp(math.log(k), lk, T[zz.index(z)])):.3f}" for k in (0.1, 0.2, 0.31, 0.5, 1.0, 3.0, 6.0)))
    P(f"[{f}] {nm}, shear: d {d:+.1f}; robust " + ", ".join(f"{k} {v:+.1f}" for k, v in rob.items()) + f" -> {w}; Planck lensing: amplitude moved by {100 * (r - 1):+.1f} per cent (line 4.8): {'passes' if ok else 'FAILS'}"); return dict(d=d, robust=rob, word=w, planck=r, passes=ok)
for f in A0:
    a, b = grade(f, grid_even(f), "spread evenly"), grade(f, grid_placed(f), "in galaxies"); RES[f"even|{f}"], RES[f"shear|{f}"] = a, b; mets = not json.load(open(os.path.join(HERE, "ovl1_settled.json")))[f]["missed"]; w = [q["word"] for q in (a, b)]; ok = a["passes"] and b["passes"]; door = "NOT EVALUABLE" if BAD else "OPEN" if mets and ok and w == ["CONSISTENT"] * 2 else "AJAR" if mets and "EXCLUDED" not in w and ok else "CLOSED"; RES[f"door|{f}"] = door; P(f"[{f}] FOURTH VERSION: door {door}, lens advantage {LW[f]}")
    for sd in (11, 12): q = grade(f, grid_placed(f, (sd,)), f"in galaxies, web {sd} alone (beside the rule)"); RES[f"shear|{f}|{sd}"] = q
save(); P("\n== 5. Information, added after the words were fixed: the stronger pull wins, with thinner halos (the web's pulls unchanged, formula)")
for f in A0:
    for hl in (1.0, 1 / 3, 0.2, 0.0): o = [lenses(f, True, on_, hl, "formula") for on_ in (False, True)]; RES[f"thin|{f}|{hl:.2f}"] = [dict(li=q[0], KRR=q[1]) for q in o]; P(f"[{f}] halo {hl:.2f} of the counted one: galaxy alone {say(o[0])}; with the web's pull {say(o[1])}")
P(f"\nknown answers failed: {BAD}"); save(); sys.exit(1 if BAD else 0)

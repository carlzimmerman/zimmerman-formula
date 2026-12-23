#!/usr/bin/env python3
"""ACW1, step 1: boxes of ttg1_box.py (committed functions, run unedited); at z 1, 0.5, 0.25 the extra pull of TTG1's law on that ordinary matter is solved, and the maps are kept on a 128^3 grid, wave by wave.
    TTG1_SCRATCH=<tables> ACW1_OUT=<folder> python3 -B acw1_box.py <off|canonical|alt> <L> <N> <M> <seed>   -> $ACW1_OUT/maps_<web>_L.._s..._a....npz
web = whose ordinary matter: off = Newton's web (graded for both footings), canonical / alt = that footing's own web.
ACW1_ETA=x (DEPARTURES 13, beside the criteria): ordinary matter feels only x times the cold component's pull, from redshift ACW1_ETAZ on (all times if not given); the maps are then called maps_<web>e<x>[z<redshift>]_...
Rules: FROZEN_CRITERIA.md. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); T1 = os.path.join(HERE, "../TTG1_three_theory_gates"); sys.path.insert(0, T1); OUTD = os.environ["ACW1_OUT"]; os.makedirs(OUTD, exist_ok=True)
from ttg1_box import *
ETA = float(os.environ.get("ACW1_ETA", "1")); ZOFF = float(os.environ.get("ACW1_ETAZ", "1000")); web, L, N_, M_, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); NM = f"L{L:g}_N{N_}_M{M_}_s{seed}"; AS = {"0.500": 1.0, "0.667": 0.5, "0.800": 0.25}; FC = 1 - FB; TAG = "" if ETA == 1 else f"e{ETA:g}" + (f"z{ZOFF:g}" if ZOFF < 1000 else ""); t0 = time.time()
class Grid:
    """the 128^3 grid the search runs on: same waves up to its own limit; C >= 0 is asked of cells twice as wide, which is kinder"""
    def __init__(s, B, m):
        s.B, s.m, h = B, m, m // 2; ix = torch.tensor(np.r_[0:h, B.M - h:B.M], device=DEV); s.ix = ix; s.kz = h + 1; s.k2 = B.k2[ix][:, ix][:, :, :s.kz].contiguous(); s.k2z = B.k[2][:, :, :s.kz]; s.f = (m / B.M) ** 3; z = torch.ones(m, device=DEV); z[h] = 0; s.ok = z[:, None, None] * z[None, :, None] * z[None, None, :s.kz]
    def cut(s, fk): return fk[s.ix][:, s.ix][:, :, :s.kz] * s.f * s.ok if s.m < s.B.M else fk
    F = lambda s, f: torch.fft.rfftn(f)
    I = lambda s, f: torch.fft.irfftn(f, s=(s.m,) * 3)
def main():
    B = Box(L, M_); ai = 0.02; (xb, pb), (xc, pc) = start(L, N_, seed, ai); a = ai; steps = [ai]; out = [0.5, 1 / 1.5, 0.8]
    while steps[-1] < 0.8: steps.append(min(0.8, steps[-1] + min(0.05 * steps[-1], 0.0075)))
    steps = sorted(set([q for q in steps if min(abs(q - o) for o in out) > 0.002] + out)); I_ = lambda f_, a1, a2: sum(w_ * f_(a1 + (a2 - a1) * x_) for x_, w_ in ((0.5 - math.sqrt(0.15), 5 / 18), (0.5, 8 / 18), (0.5 + math.sqrt(0.15), 5 / 18))) * (a2 - a1); dt = lambda q: 1 / (q * E(q)); dx = lambda q: 1 / (q ** 3 * E(q)); a0 = None if web == "off" else A0[web] / UA
    Q = Grid(B, min(128, M_)); keep = lambda f: Q.cut(f).cpu().numpy().astype(np.complex64)
    def law(foot, src, a):
        """extra pull (transform of u) from the ordinary matter src (transform of a contrast), solved from nothing until it moves by less than 2 per cent"""
        u0 = B.u; B.u = None; ms_ = missing(L, a, foot, 8)
        for _ in range(15):
            u = B.law(src, a, A0[foot] / UA, T4(E(a), foot, 8), ms_, 8).clone(); e = B.err
            if e < 0.02: break
        B.u = u0; return keep(u), e
    def grade(a, bk, ck, uk):
        db = B.I(bk); sm = torch.exp(-0.5 * B.k2 * 1.0 ** 2); o = dict(a=a, L=L, b=keep(bk), c=keep(ck), bs=keep(bk * sm)); thr = 200.0 if L < 100 else 20.0; m = (db + 1) * (db + 1 > thr); tot = float(m.mean()); o["settled_raw"] = tot
        if L < 100: o["held"] = (0.3 * FC * (db + 1) * (db + 1 > 500)).reshape(Q.m, B.M // Q.m, Q.m, B.M // Q.m, Q.m, B.M // Q.m).mean((1, 3, 5)).cpu().numpy()
        for foot in (FOOT if web == "off" else (web,)):
            o["u_" + foot], e1 = law(foot, bk, a); o["us_" + foot], e2 = law(foot, bk * sm, a); e3 = 0
            if tot > 0: o["uq_" + foot], e3 = law(foot, B.F(m * (0.075 / tot) - 0.075), a)
            o["err_" + foot] = [e1, e2, e3]; print(f"{web} {NM} a {a:.3f} {foot} {time.time() - t0:.0f} s: law moved by {e1:.3f}, {e2:.3f}, {e3:.3f} at the last step", flush=True)
        np.savez(os.path.join(OUTD, f"maps_{web}{TAG}_{NM}_a{a:.3f}.npz"), **o)
    def acc(a, snap=False):
        bk, ck = B.F(B.dens(xb)) * B.sm, B.F(B.dens(xc)) * B.sm; psi = -1.5 * Om / a * (FB * bk + (1 - FB) * ck) * B.ik2; on = web != "off" and a > 0.16; uk = B.law(bk, a, a0, T4(E(a), web, 8), missing(L, a, web, 8), 3) if on else None
        if snap: grade(a, bk, ck, uk)
        g = B.grad(psi); Ac = np.stack([-B.gather(q, xc) for q in g], 1)
        if ETA != 1 and a > 1 / (1 + ZOFF): g = B.grad(-1.5 * Om / a * (FB * bk + ETA * (1 - FB) * ck) * B.ik2)
        if on: g = [p + q for p, q in zip(g, B.grad(uk))]
        return np.stack([-B.gather(q, xb) for q in g], 1), Ac
    Ab, Ac = acc(a)
    for i in range(len(steps) - 1):
        a1, a2 = steps[i], steps[i + 1]; am = math.sqrt(a1 * a2); k1, k2_, d = I_(dt, a1, am), I_(dt, am, a2), I_(dx, a1, a2); pb += Ab * k1; pc += Ac * k1; xb += pb * d; xc += pc * d; Ab, Ac = acc(a2, any(abs(a2 - o) < 1e-9 for o in out)); pb += Ab * k2_; pc += Ac * k2_
    print(f"{web} {NM} done {time.time() - t0:.0f} s", flush=True)
main()

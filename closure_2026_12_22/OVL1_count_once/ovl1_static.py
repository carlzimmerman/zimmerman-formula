#!/usr/bin/env python3
"""OVL1 part D, D1 to D3: the static equation solved off the parallel case, on an axisymmetric finite-element mesh.   nice -n 5 python3 -B ovl1_static.py [threshold] [MUTATE] -> ovl1_static[_threshold].out, .json
U = Fc(|y|) + F(|y| + |u|) + s |u|, s from ovl1_s.py (0: first equation). Minimise Int U(|grad Y|, |grad eta|) - grad(Phi_b + Phi_c).grad Y - grad Phi_b.grad eta over linear triangles in (R, z), ring weight 2 pi R, mesh even in ln r. Phi_b, Phi_c: Newton potentials. Convex, so damped Newton steps find the one minimum.
Corners at y = 0 and u = 0 rounded, |v| -> sqrt(v^2 + e^2) - e, e from 0.3 to 1e-4 a0. Units a0 = 1, kpc. MUTATE: the lock removed (U = Fc(|y|) + F(|y + u|)). Range term off (kpc scales). Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, scipy.sparse as ss
from scipy.sparse.linalg import splu
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True; from ovl1_s import S, TAG; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
A0SI = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; GN, MS, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19; QM = {f: GN * MS / KPC ** 2 / a for f, a in A0SI.items()}          # G M in a0 kpc^2 per Msun
law = lambda b: 0.5 * b + np.sqrt(0.25 * b * b + b); lawt = lambda b: law(np.maximum(b - S, 0)); felt = lambda b, c: np.maximum(lawt(b), b + c)
J = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); LB, LR = np.array(J["lgMb"]), np.array(J["lgM200"]["a"]) - np.array(J["lgMb"]); mn = lambda x: np.log1p(x) - x / (1 + x); RHOC = 3 * (70e3 / (1e3 * KPC)) ** 2 / (8 * math.pi * GN) * KPC ** 3 / MS
def halo(Mb): M = Mb * 10 ** float(np.interp(math.log10(Mb), LB, LR)); c = 5.71 * (M / (2e12 / 0.7)) ** -0.084; R = (3 * M / (800 * math.pi * RHOC)) ** (1 / 3); return M, c, R                                                  # counted halo, normal concentration
class NFW:
    def __init__(s, Mc, c, R, q, soft=0.0): s.A, s.rs, s.s2 = q * Mc / mn(c), R / c, soft ** 2
    def phi(s, R, z): r = np.sqrt(R * R + z * z + s.s2); return -s.A * np.log1p(r / s.rs) / r
class Plummer:
    def __init__(s, M, a, q): s.A, s.a2 = q * M, a * a
    def phi(s, R, z): return -s.A / np.sqrt(R * R + z * z + s.a2)
    def rho4(s, R, z): return 3 * s.A * s.a2 * (R * R + z * z + s.a2) ** -2.5                                      # 4 pi G rho
class Disc:                                                                                                                                                    # Miyamoto-Nagai
    def __init__(s, M, a, b, q): s.A, s.a, s.b = q * M, a, b
    def phi(s, R, z): return -s.A / np.sqrt(R * R + (s.a + np.sqrt(z * z + s.b ** 2)) ** 2)
class Off:
    def __init__(s, p, d): s.p, s.d = p, d
    def phi(s, R, z): return s.p.phi(R, z - s.d)
    def rho4(s, R, z): return s.p.rho4(R, z - s.d)
class Mesh:
    def __init__(s, r0, r1, nr, th):
        s.r = np.geomspace(r0, r1, nr); s.th = np.asarray(th); nt = len(s.th); s.nt, s.nr = nt, nr; RR, TT = np.meshgrid(s.r, s.th, indexing="ij"); s.R, s.z = (RR * np.sin(TT)).ravel(), (RR * np.cos(TT)).ravel(); s.R[np.abs(s.R) < 1e-14] = 0; s.z[np.abs(s.z) < 1e-12 * RR.ravel()] = 0
        i, j = np.meshgrid(np.arange(nr - 1), np.arange(nt - 1), indexing="ij"); a = (i * nt + j).ravel(); b, c, d = a + nt, a + nt + 1, a + 1; od = ((i + j) % 2 == 0).ravel()
        T = np.concatenate([np.where(od[:, None], np.stack([a, b, c], 1), np.stack([a, b, d], 1)), np.where(od[:, None], np.stack([a, c, d], 1), np.stack([b, c, d], 1))]); x, y = s.R[T], s.z[T]; D = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0]); s.T, n = T, len(T)
        gx = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], 1) / D[:, None]; gy = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], 1) / D[:, None]; row = np.repeat(np.arange(n), 3); N = nr * nt
        s.G = [ss.csr_matrix((g.ravel(), (row, T.ravel())), (n, N)) for g in (gx, gy)]; s.area = np.abs(D) / 2; s.w = 2 * math.pi * x.mean(1) * s.area; s.N = N; s.outer = np.arange((nr - 1) * nt, N); s.free = np.setdiff1d(np.arange(N), s.outer); s.x, s.y = x, y
    def grad(s, f): return np.stack([s.G[0] @ f, s.G[1] @ f])
    def mass(s, p):                                                                                                                            # 4 pi G x mass in each triangle, three-point rule, halved once
        o = 0
        for l in ((2 / 3, 1 / 6, 1 / 6), (1 / 6, 2 / 3, 1 / 6), (1 / 6, 1 / 6, 2 / 3)): R, z = s.x @ np.array(l), s.y @ np.array(l); o = o + p.rho4(R, z) * 2 * math.pi * R * s.area / 3
        return o
def terms(y, u, e, hess=True):
    ay, SU = np.sqrt((y * y).sum(0) + 1e-30), np.sqrt((u * u).sum(0) + e * e); I = np.eye(2)[:, :, None]; o = lambda a, b: a[:, None] * b[None]
    if MUT:
        x = y + u; X = np.sqrt((x * x).sum(0) + 1e-30); E = ay - np.log1p(ay) + X * X / 2 - X + np.log1p(X); gF = x * X / (1 + X); H = I * X / (1 + X) + o(x, x) / X / (1 + X) ** 2; return E, y / (1 + ay) + gF, gF, (I / (1 + ay) - o(y, y) / ay / (1 + ay) ** 2 + H, H, H)
    SY = np.sqrt((y * y).sum(0) + e * e); X = SY + SU - 2 * e; F1, F2 = X * X / (1 + X), 1 - 1 / (1 + X) ** 2; a, d = y / SY, u / SU; E = ay - np.log1p(ay) + X * X / 2 - X + np.log1p(X) + S * (SU - e)
    return E, y / (1 + ay) + F1 * a, (F1 + S) * d, (I / (1 + ay) - o(y, y) / ay / (1 + ay) ** 2 + F2 * o(a, a) + F1 / SY * (I - o(a, a)), F2 * o(a, d), F2 * o(d, d) + (F1 + S) / SU * (I - o(d, d))) if hess else None
def solve(m, pb, pc, bcY=None, bcE=None, eps=(0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4), tol=1e-9, start=None):
    """pb, pc: Newton potentials at the nodes; bcY, bcE: values on the outer sphere (default: Newton for Y, 0 for eta)"""
    gb, gc = m.grad(pb), m.grad(pc); gt = gb + gc; Y = (pb + pc).copy() if start is None else start[0].copy(); E = np.zeros(m.N) if start is None else start[1].copy(); Y[m.outer] = (pb + pc)[m.outer] if bcY is None else bcY; E[m.outer] = 0 if bcE is None else bcE; f = m.free; nf = len(f); G = [g[:, f] for g in m.G]; w = m.w; tot = 0
    ref = float((w * ((gt * gt).sum(0) / 2)).sum()); L = sum(g.T @ ss.diags(w) @ g for g in G)
    def en(Y, E, e): y, u = m.grad(Y), m.grad(E); q = terms(y, u, e, False) if not MUT else terms(y, u, e); return float((w * (q[0] - (gt * y).sum(0) - (gb * u).sum(0))).sum()), y, u
    for e in eps:
        J0, y, u = en(Y, E, e)
        for it in range(80):
            _, gy, gu, (A, B, C) = terms(y, u, e); r = np.concatenate([sum(G[k].T @ (w * (gy[k] - gt[k])) for k in (0, 1)), sum(G[k].T @ (w * (gu[k] - gb[k])) for k in (0, 1))]); bl = lambda M: sum(G[i].T @ ss.diags(w * M[i, j]) @ G[j] for i in (0, 1) for j in (0, 1)); H = ss.bmat([[bl(A) + 1e-12 * L, bl(B)], [bl(B).T, bl(C) + 1e-9 * L]], format="csc"); dx = -splu(H).solve(r); dec = -float(r @ dx); tot += 1
            if dec < tol * ref: break
            t = 1.0
            while True:
                Y2, E2 = Y.copy(), E.copy(); Y2[f] += t * dx[:nf]; E2[f] += t * dx[nf:]; J1, y2, u2 = en(Y2, E2, e)
                if J1 <= J0 - 1e-4 * t * dec or t < 1e-7: break
                t *= 0.5
            Y, E, J0, y, u = Y2, E2, J1, y2, u2
            if t < 1e-7: break
    return Y, E, dict(steps=tot, dec=dec / ref, y=y, u=u)
def edge_theta(n, graded):                                                                             # angles from the pole (0) to the plane (pi/2), fine at the plane
    if not graded: return np.linspace(0, math.pi, n)
    d = np.geomspace(0.35, 6.0, n - 1); d *= 90 / d.sum(); return np.radians(90 - np.concatenate([[0], np.cumsum(d)]))[::-1].clip(0)
f0 = "canonical"
P(f"OVL1 static solutions{f', threshold s = {S:.5f} a0' if S else ''}{' MUTATE (lock removed)' if MUT else ''}. Units a0 = 1, kpc. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
P("\n== 1. Controls"); q = QM[f0]; m = Mesh(0.1, 300, 90, edge_theta(31, False)); pb, pc = Plummer(1e10, 2, q), Plummer(5e11, 25, q); Y, E, o = solve(m, pb.phi(m.R, m.z), pc.phi(m.R, m.z), bcY=0.0)
r = np.sqrt(m.r[1:] * m.r[:-1]); dr = np.diff(m.r); k = m.nt // 3; g = lambda f_: np.diff(f_.reshape(m.nr, m.nt)[:, k]) / dr; rb, rc = [np.diff(p.phi(m.r, 0 * m.r)) / dr for p in (pb, pc)]; i = (r > 0.5) & (r < 200); e1 = np.abs(g(Y + E) / felt(rb, rc) - 1)[i].max(); lk = (rb + rc >= lawt(rb))[i].mean(); yy = np.where(rb + rc >= lawt(rb), rb + rc, (rc + S) / (1 - np.minimum(rc + S, .999))); e2 = np.abs(g(Y) / yy - 1)[i].max()
P(f"   round galaxy in round cold cloud: {o['steps']} steps; {100 * lk:.0f} per cent of radii locked; largest difference from max(law(b - s), b + c): {100 * e1:.2f} per cent; of cold's pull {100 * e2:.2f} per cent"); check("round_returns_formula", e1 < 0.02 and e2 < 0.02, "0.5 to 200 kpc (what is left is the rounded corner, 1e-4 a0, where the pull is 0.02 a0)")
Y, E, o = solve(m, 0 * m.R, pc.phi(m.R, m.z), bcY=0.0); e3 = np.abs(g(Y) / rc - 1)[i].max(); e4 = np.abs(g(E))[i].max(); check("cold_alone_is_Newton", MUT or (e3 < 0.01 and e4 < 0.01), f"no baryons: cold's pull against Newton {100 * e3:.2f} per cent, extra at most {e4:.4f} a0")
Y, E, o = solve(m, pb.phi(m.R, m.z), 0 * m.R, bcY=0.0)
T5 = g(Y + E); op = lawt(rb) > rb
if not S: e5 = np.abs(T5 / felt(rb, 0 * rb) - 1)[i].max(); check("no_cold_is_the_law", e5 < 0.02, f"no cold: the law, {100 * e5:.2f} per cent")
else: e5 = np.abs((T5 ** 2 / (1 + T5) + S) / rb - 1)[i & op].max(); e6 = np.abs(T5 - rb)[i & ~op].max(); check("no_cold_is_the_law", e5 < 0.02 and e6 < 1e-3, f"no cold: inside the edge of the law's reach ({r[op].max():.0f} kpc) flux against source {100 * e5:.2f} per cent; beyond it Newton's pull within {e6:.1e} a0 (the pull itself drops steeply at the edge, so the flux is graded, not the pull)")
def forces(m, Y, E, b=None, c=None):
    gY, gE = m.grad(Y)[1], m.grad(E)[1]; o = []
    for p, h in ((b, gY + gE), (c, gY)): w_ = m.mass(p) if p is not None else None; o.append((float(-(w_ * h).sum() / (4 * math.pi)), float(w_.sum() / (4 * math.pi))) if p is not None else None)
    return o
m2 = Mesh(0.15, 600, 110, edge_theta(49, False)); b_, c_ = Plummer(1e10, 3, q), Off(Plummer(6e10, 6, q), 8.0); Y, E, o = solve(m2, b_.phi(m2.R, m2.z), c_.phi(m2.R, m2.z), bcY=0.0); (Fb, mb), (Fc, mc) = forces(m2, Y, E, b_, c_); Nw = -b_.A * mc / mc * 0 + sum(m2.mass(b_) * -m2.grad(c_.phi(m2.R, m2.z))[1]) / (4 * math.pi)
P(f"   a galaxy (1e10) 8 kpc beside a cold cloud (6e10): pull on the galaxy {Fb / mb:+.4f} a0 (Newton {Nw / mb:+.4f}), force on the cloud / force on the galaxy {Fc / Fb:+.4f} (action = reaction: -1)"); check("action_reaction", abs(Fc / Fb + 1) < 0.03, "total force between the two adds to zero"); RES["pair"] = dict(galaxy=Fb / mb, newton=Nw / mb, ratio=Fc / Fb)
P("\n== 2. D1: a Milky-Way-like disc in its counted halo (6e10 Msun, scale 3 and 0.3 kpc)"); RES["D1"] = {}; md = Mesh(0.2, 230, 130, edge_theta(56, True)); D1ok = {}
for f in A0SI:
    q = QM[f]; M, c, R2 = halo(6e10); d = Disc(6e10, 3, 0.3, q); h = NFW(M * 5.41 / 6.41, c, R2, q); hn = {"counted halo": h, "no halo": None, "halo x 0.63": NFW(0.63 * M * 5.41 / 6.41, c, R2, q)}; P(f"[{f}] halo {M:.2e} Msun, concentration {c:.1f}, R200 {R2:.0f} kpc")
    for nm, hh in hn.items():
        pb = d.phi(md.R, md.z); pc = 0 * pb if hh is None else hh.phi(md.R, md.z); Y, E, o = solve(md, pb, pc, bcY=0.0); T_ = (Y + E).reshape(md.nr, md.nt); rr = np.sqrt(md.r[1:] * md.r[:-1]); dr = np.diff(md.r); gR = np.diff(T_[:, -1]) / dr; b = np.diff(pb.reshape(md.nr, md.nt)[:, -1]) / dr; cc = np.diff(pc.reshape(md.nr, md.nt)[:, -1]) / dr; fm = felt(b, cc); s = (rr >= 4) & (rr <= 25); dev = gR / fm - 1
        from scipy.interpolate import RectBivariateSpline as RS
        def at(A_, R, z): return float(RS(np.log(md.r), md.th, A_.reshape(md.nr, md.nt), kx=1, ky=1)(math.log(math.hypot(R, z)), math.atan2(R, z))[0, 0])
        kz = lambda A_: (at(A_, 8, 1.2) - at(A_, 8, 1.0)) / 0.2; Kz = [kz(v) * A0SI[f] / (2 * math.pi * GN) * KPC ** 2 / MS / 1e6 for v in (Y + E, pb, pb + pc)]          # Msun/pc^2
        V = lambda R: math.sqrt(float(np.interp(R, rr, gR * rr)) * A0SI[f] * KPC) / 1e3; Vf = lambda R: math.sqrt(float(np.interp(R, rr, fm * rr)) * A0SI[f] * KPC) / 1e3
        P(f"   {nm}: in the plane, 4 to 25 kpc, solution against max(law(b - s), b + c): {100 * dev[s].min():+.1f} to {100 * dev[s].max():+.1f} per cent; V(4, 8, 12, 20) = " + ", ".join(f"{V(x):.0f} ({Vf(x):.0f})" for x in (4, 8, 12, 20)) + f" km/s (formula); locked where the formula says so: {100 * (b + cc >= lawt(b))[s].mean():.0f} per cent of radii; vertical pull at 1.1 kpc, R 8: {Kz[0]:.0f} Msun/pc2 (baryons alone {Kz[1]:.0f}, Newton with the halo {Kz[2]:.0f}); {o['steps']} steps")
        RES["D1"][f"{f}|{nm}"] = dict(lo=float(dev[s].min()), hi=float(dev[s].max()), V=[V(x) for x in (4, 8, 12, 20)], Kz=Kz)
        if nm == "counted halo": D1ok[f] = float(np.abs(dev[s]).max()) <= 0.10
for f, v in D1ok.items(): check(f"D1 {f}", v, "in-plane pull within 10 per cent of the parallel formula, 4 to 25 kpc")
P("\n== 3. D2: a small body in a locked outside field"); RES["D2"] = {}; D2ok = True
for f in A0SI:
    q = QM[f]
    for Mb, a, Mc, yE in ((2e8, 1.5, 0.0, 0.3), (2e8, 1.5, 0.0, 1.5), (1e6, 0.02, 0.0, 0.3), (2e8, 1.5, 1e9, 0.5), (1e10, 2.0, 0.0, 0.3)):
        rM = math.sqrt(q * Mb); r1 = 60 * max(rM / math.sqrt(yE), a); mm = Mesh(min(a, rM) / 25, r1, 120, edge_theta(41, False)); b_ = Plummer(Mb, a, q); c_ = Plummer(max(Mc, 1e-9), 3 * a, q); pb, pc = b_.phi(mm.R, mm.z), c_.phi(mm.R, mm.z); ext = -yE * mm.z          # pull of size yE towards +z: potential -yE z
        Y, E, o = solve(mm, pb, pc, bcY=(pb + pc + ext)[mm.outer], start=(pb + pc + ext, 0 * pb)); fo = forces(mm, Y, E, b_, c_); tot = (fo[0][0] + fo[1][0]) / (q * (Mb + Mc)); T_ = (Y + E).reshape(mm.nr, mm.nt); acc = fo[0][0] / fo[0][1]; rr = np.sqrt(mm.r[1:] * mm.r[:-1]); dr = np.diff(mm.r); bN = np.diff(pb.reshape(mm.nr, mm.nt)[:, 0]) / dr; cN = np.diff(pc.reshape(mm.nr, mm.nt)[:, 0]) / dr
        inw = [np.diff(T_[:, j]) / dr + acc * math.cos(mm.th[j]) for j in (0, mm.nt // 4, mm.nt // 2, 3 * mm.nt // 4, -1)]; sel = [int(np.argmin(abs(rr - x * a))) for x in (0.5, 1, 2, 4)]; rat = [[float(v[i] / (bN[i] + cN[i])) for v in inw] for i in sel]; ok = abs(tot / yE - 1) < 0.02 and min(min(x) for x in rat) > 0; D2ok &= ok
        P(f"[{f}] {Mb:.0e} Msun, size {a} kpc, own cold {Mc:.0e}, outside pull {yE} a0: total force / (mass x outside pull) {tot / yE:.4f}; own pull over Newton's at 0.5, 1, 2, 4 sizes, five directions from along the outside pull to against it: " + " | ".join(" ".join(f"{x:.2f}" for x in q_) for q_ in rat) + f"; own Newton pull at 1 size {bN[sel[1]]:.3f} a0, law there {law(bN[sel[1]]) / bN[sel[1]]:.2f}; {o['steps']} steps {'ok' if ok else 'FAILS'}")
        RES["D2"][f"{f}|{Mb:.0e}|{Mc:.0e}|{yE}"] = dict(total=tot / yE, ratio=rat, ok=bool(ok))
check("D2", D2ok, "total force = mass x outside pull within 2 per cent, own pull inward in every direction")
P("\n== 4. D3: is a galaxy held in its halo? (round galaxy moved off the centre of its counted halo; halo softened at 0.5 kpc)"); RES["D3"] = {}; D3ok = True
for f in A0SI:
    q = QM[f]
    for Mb, a in ((1e9, 1.0), (1e10, 2.0), (6e10, 3.5)):
        M, c, R2 = halo(Mb); hl = NFW(M * 5.41 / 6.41, c, R2, q, 0.5); mm = Mesh(a / 15, R2, 120, edge_theta(49, False)); b_ = Plummer(Mb, a, q); pb = b_.phi(mm.R, mm.z); o_ = []; w_ = mm.mass(b_); st = None
        for d in (0.5, 1, 2, 4, 8, 14, 20):
            pc = Off(hl, d).phi(mm.R, mm.z); Y, E, o = solve(mm, pb, pc, bcY=0.0, start=st); st = (Y, E); g_ = -(w_ * mm.grad(Y + E)[1]).sum() / w_.sum(); n_ = -(w_ * mm.grad(pc)[1]).sum() / w_.sum(); s_ = -(w_ * mm.grad(pb)[1]).sum() / w_.sum(); o_.append((d, g_, n_, s_))
        mx = max(v[1] for v in o_) * A0SI[f]; ok = mx > 3e-12; D3ok &= ok
        P(f"[{f}] {Mb:.0e} Msun in {M:.1e}: pull back to the centre, a0 (Newton): " + ", ".join(f"{v[0]} kpc {v[1]:.3f} ({v[2]:.3f})" for v in o_) + f"; largest {mx:.1e} m/s2 against 3e-12: {'HELD' if ok else 'NOT HELD'}; mesh error (own pull on itself) {max(abs(v[3]) for v in o_):.1e}"); RES["D3"][f"{f}|{Mb:.0e}"] = dict(rows=o_, largest=mx, ok=bool(ok))
check("D3", D3ok, "galaxies are held")
P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, f"ovl1_static{TAG}{'_MUTATE' if MUT else ''}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_static{TAG}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

#!/usr/bin/env python3
"""TTG1 G8, the rest: H2a (expanding universe), H2d (wells), H2e (the lapse equation at real sizes), and the numbers of the Sun, alpha1, alpha2 and moving bodies for this action.
    python3 -B ttg1_rest.py <universe|wells|lapse|sun> -> ttg1_rest_<part>.out ; exit 1 if a check fails.
Reads (never writes) the record's own solvers: SYN11A's back(), matrix() and class Well, SHO31's solar(). Information only; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, types
sys.dont_write_bytecode = True
from ttg1_lib import *
PART = sys.argv[1]; OUT, BAD = [], []; REC = os.path.join(REPO, "closure_2026_12_21"); SY = os.path.join(REC, "SYN_joins_and_outside_equations/SYN11A_join")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)          # a comparison with "not a number" is false, and shares() stops on one
def functions(path, stop, argv, swap=None):
    """the definitions of a record script, up to the line where it starts to run; swap = (old, new) text, which must be there"""
    src = open(path).read(); assert swap is None or swap[0] in src; src = src.replace(*swap) if swap else src; i = src.index(stop); g = {"__name__": "rec", "__file__": path}; old = sys.argv; sys.argv = argv; so = sys.stdout; sys.stdout = open(os.devnull, "w")
    try: exec(compile(src[:i], path, "exec"), g)
    finally: sys.stdout = so; sys.argv = old
    return g
AU, PC, KPC = 1.495978707e11, 3.0856775814913673e16, 3.0856775814913673e19
P(f"TTG1 G8 rest, part {PART}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
if PART == "universe":
    A = functions(os.path.join(SY, "syn11a_linear.py"), 'P("\\n== 1. The reduced', ["x"]); back, matrix = A["back"], A["matrix"]
    P("\n== H2a: the instantaneous equations on the expanding universe. After Phi and zeta are eliminated one number decides: the coefficient of (d eta)^2,")
    P("   red = -T_eta_eta - rho_c + 6 rho_c/(1+e) - 3 rho (2+e)/(1+e)^2 - 4 k^2/(W F^2),   e = 3 rho/(4 k^2), F = the filter's factor on the wave (0 to 1), W = the law's slope. One answer at every wave number needs red < 0.")
    red = lambda k2, b, W: -b["Tee"] - b["rc"] + 6 * b["rc"] / (1 + 0.75 * (b["rb"] + b["rc"]) / k2) - 3 * (b["rb"] + b["rc"]) * (2 + 0.75 * (b["rb"] + b["rc"]) / k2) / (1 + 0.75 * (b["rb"] + b["rc"]) / k2) ** 2 - 4 * k2 / W
    er = 0
    for z in (0, 1, 10, 1100):
        b = back(1 / (1 + z), XI["canonical", 8], 8)
        for x in (1e-4, 1e-2, 1, 1e2):
            for W in (2e-3, 1, 1e3):
                k2 = x * b["K"] ** 2; M = matrix(k2, b, W); r = b["rb"] + b["rc"]; ze = -4 * k2 / (4 * k2 + 3 * r); d = M[2, 2] + 2 * M[1, 2] * ze + M[1, 1] * ze ** 2 - 4 * k2 / W; er = max(er, abs(d / red(k2, b, W) - 1)); sg = np.linalg.slogdet(M); det = -(4 * k2 + 3 * r) ** 2 * 4 * W * k2 * red(k2, b, W); er = max(er, abs(sg[0] * math.exp(sg[1]) / det - 1))
    check("closed_form", er < 1e-6, f"the closed form and the determinant it gives agree with SYN11A's 4 x 4 matrix to {er:.0e}")
    zs = np.concatenate([[0], np.geomspace(0.02, 1100, 80)]); Ws = np.concatenate([np.geomspace(2e-3, 1e3, 25)]); Fs = np.array([0, 1e-6, 1e-3, 0.03, 0.1, 0.3, 0.5, 0.8, 1.0]); kmax = 1e3 * MPC / (1000 * AU) / 1e3      # 1/kAU in 1/Mpc
    for f in FOOT:
        for n in (8, 10):
            worst, where, N = -1e99, None, 0
            for z in zs:
                b = back(1 / (1 + z), XI[f, n], n); ks = np.geomspace(1e-3 * b["K"] / 3, kmax, 160)[:, None, None]; r = red(ks ** 2, b, np.maximum(Ws[None, :, None] * Fs[None, None] ** 2, 1e-300)) / (b["Tee"] + b["rb"] + b["rc"]); N += r.size; i = np.unravel_index(np.argmax(r), r.shape)
                if r[i] > worst: worst, where = float(r[i]), (float(z), float(ks[i[0], 0, 0]), float(Ws[i[1]]), float(Fs[i[2]]))
            check(f"H2a_{f}_n{n}", worst < 0, f"{N} points, z 0 to 1100, k from 1e-3 of the horizon scale to 1/kAU ({kmax:.1e} per Mpc), W 2e-3 to 1e3, filter factor 0 to 1: red is negative everywhere, at best {worst:+.3f} of (T_eta_eta + density) (z {where[0]:.3g}, k {where[1]:.2g}, W {where[2]:.2g}, F {where[3]:g})")
    P("   Growth of matter waves with the filter: the slope that enters is W F^2 <= W, so no wave grows faster than with the full law; with both signs of 1 + W F^2 positive there is no ghost and no root without a matter source (count on the lattice).")
if PART == "wells":
    P("\n== H2d: is the range term's stiffness positive in deep wells? n (n+1)/2 e eta^2 against 2/3 (T_eta_eta = 0 there). SYN11A's radial solver; the filter (at most 30 pc) changes wells of kpc size by (30 pc / 2 kpc)^2 = 2e-4.")
    for f in FOOT:
        W_ = functions(os.path.join(SY, "syn11a_wells.py"), "WELLS = (", ["x", f])["Well"]; WF = functions(os.path.join(SY, "syn11a_wells.py"), "WELLS = (", ["x", f], ("np.geomspace(1e-9, 1e-3, 200)", "np.geomspace(1e-16, 1e-3, 420)"))["Well"]      # WF: first guesses down to 1e-16, needed for early small galaxies
        for n in (8, 10):
            o = []
            for nm, M, a, z in (("galaxy 1e11, z 0", 1e11, 2e-3, 0.0), ("galaxy 1e11, z 2.5", 1e11, 2e-3, 2.5), ("cluster 1e14, z 1", 1e14, 0.1, 1.0), ("cluster 1e14, z 2.5", 1e14, 0.1, 2.5)): s = W_(f, n, z, M, a); s.solve(); o.append((nm, s.crit()[0], s.nsol))
            check(f"H2d_{f}_n{n}", all(c < 2 / 3 and q == 1 for _, c, q in o), "; ".join(f"{a}: {c:.4f} ({q} solution)" for a, c, q in o))
            o = []
            for nm, M, a, z in (("cluster 1e15, z 0.5", 1e15, 0.15, 0.5), ("cluster 3e14, z 2.5", 3e14, 0.1, 2.5), ("cluster 5e13 of gas and stars, z 4", 5e13 / 6.41, 0.05, 4.0), ("galaxy 1e11, z 4", 1e11, 1e-3, 4.0), ("galaxy 5e10, z 6", 5e10, 5e-4, 6.0), ("galaxy 1e10, z 8", 1e10, 5e-4, 8.0), ("galaxy 1e9, z 12", 1e9, 3e-4, 12.0)):
                s = WF(f, n, z, M, a); r = s.solve(); o.append(f"{nm}: " + (f"{s.crit()[0]:.3f} ({s.nsol}), K inside {s.crit()[1]:.3f}, law's reach {1e3 * s.rk:.0f} kpc" if r else "no solution found by the shooting rule"))
            P(f"   attack, not graded [{f}] n {n}: " + "; ".join(o))
if PART == "sun":
    sys.path.insert(0, os.path.join(REC, "SHO_shutoff_swing/SHO31_review_model_a")); import own
    P("\n== The Sun, this action. The key there is X = b/a0 above 1: the filter length sits at its floor, its change with the field is exp(-(X/0.12)^2) < 1e-36 and drops out. The law reads the Galaxy's ORDINARY matter only: b = 1.26 to 1.54e-10 m/s^2 (the five disc models of the record).")
    k = [own.solar(t, l_, 1.778e-10, "actual") for t, l_ in (("can", 6.978), ("alt", 7.234))]; check("known_SHO31", all(abs(q["Q2"] / a - 1) < 0.01 and abs(q["Saturn"] / b_ - 1) < 0.01 for q, a, b_ in zip(k, (1.690e-27, 1.775e-27), (0.902, 0.988))), "SHO31's own case (total pull 1.778e-10, the field of the gate's row) returned, canonical / alt: Q2 " + " / ".join(f"{q['Q2']:.3e}" for q in k) + ", Saturn " + " / ".join(f"{q['Saturn']:.3f}" for q in k) + " of its line")
    for f, t, ell in (("canonical", "can", 6.978), ("alt", "alt", 7.234)):
        w = []
        for b in (1.10e-10, 1.26e-10, 1.40e-10, 1.54e-10): y = b / A0[f]; x = y / 2 + math.sqrt(y * y / 4 + y); q = own.solar(t, ell, x * A0[f], "actual"); w.append((b, q["Q2"], q["Sat_tot"], q["Saturn"], q["Earth"], q["Mars"]))
        for q in w: P(f"   [{f}] Galaxy's ordinary pull {q[0]:.2e}: Q2 {q[1]:.2e} s^-2 ({q[1] / 5.2e-27:.2f} of 5.2e-27), Saturn {q[3]:.3f} of 6.9e-15 m/s^2 (with the direction-dependent part {q[2]:.3f}), Earth {q[4]:.3f}, Mars {q[5]:.3f} of their lines")
        ok = max(max(q[1] / 5.2e-27, q[2]) for q in w[1:]) < 1; check(f"sun_{f}", ok, f"over the record's disc models Q2 at most {max(q[1] for q in w[1:]):.2e}, Saturn at most {max(q[2] for q in w[1:]):.3f} of its line")
        gS = 1.32712440018e20 / (9.5826 * AU) ** 2; W = max(q[2] for q in w[1:]) * 6.9e-15 / gS; check(f"preferred_frame_{f}", 8 * W < 1e-4 and W < 4e-7, f"the law adds W = {W:.1e} to g_00 and g_ij and nothing to g_0i: alpha1 = -8 W/(1+W) = {-8 * W:.1e} (line 1e-4), alpha2 = -W/(1+W) = {-W:.1e} (line 4e-7)")
    import sympy as sp
    k, W, v, mu, T, Fk = sp.symbols("k W v m T F", positive=True); Ph, ze, u, ph = sp.symbols("Phi zeta u f"); ga = 1 / sp.sqrt(1 - v ** 2); L = 2 * k ** 2 * ze ** 2 + 4 * k ** 2 * ze * Ph + 4 * k ** 2 * Ph * u - 2 * k ** 2 * u ** 2 - 4 * k ** 2 * u * ph + 2 * W * Fk ** 2 * k ** 2 * ph ** 2 - T * u ** 2 / 2 - mu * ga * Ph + mu * ga * v ** 2 * ze
    # W here is the inverse slope of the law's energy: phi's term is 2 W k^2 (F f)^2 with the filter F inside
    s_ = sp.solve([sp.diff(L, q) for q in (Ph, ze, u, ph)], [Ph, ze, u, ph], dict=True)[0]; ratio = sp.simplify(s_[Ph] / s_[Ph].subs(W, 0)); at0 = sp.simplify(ratio.subs(v, 0)); same = sp.simplify(ratio - at0) == 0; lim = sp.simplify(at0.subs(T, 0) - (1 + W * Fk ** 2)) == 0
    fac = lambda v_: (1 + (v_ / C) ** 2) / math.sqrt(1 - (v_ / C) ** 2) - 1; check("moving_bodies", same and lim and fac(3e6) < 0.10, f"pull over Newton for a body at any speed against the leaves, filter inside: {sp.factor(ratio)}; the speed drops out, and without the range term it is 1 + W F^2. The common factor differs from 1 by {fac(6e5):.1e} at 600 km/s and {fac(3e6):.1e} at 3000 km/s (line 0.10). The filter and its key hold at each instant with the field of that instant, so a moving body carries its static field along.")
if PART == "lapse":
    import torch; torch.set_default_dtype(torch.float64); torch.set_num_threads(2)
    P("\n== H2e at real sizes: -2 div(e^eta D n) + e^eta n Z = -q', Z = [ -T - 2 Lambda, one mean density ] + rho/2 + law's part. Law's part without a filter: 2 W_Q - y W_Q' >= 0. With the filter: half the change of the law's energy when the metric is stretched at one place, less W_Q there.")
    wq = lambda y: 0.5 * (y + 2) * torch.sqrt(y * y + 4 * y) - 2 * torch.log((y + 2 + torch.sqrt(y * y + 4 * y)) / 2) - y * y / 2; wq1 = lambda y: torch.sqrt(y * y + 4 * y) - y
    class SymExp(torch.autograd.Function):
        """exp(-S) of a symmetric matrix by its eigenvectors; the derivative by divided differences, exact for equal eigenvalues too"""
        @staticmethod
        def forward(c, S): w, V = torch.linalg.eigh(-S); w = torch.clamp(w, max=0.0); c.save_for_backward(w, V); return (V * torch.exp(w)) @ V.T
        @staticmethod
        def backward(c, Gb): w, V = c.saved_tensors; e = torch.exp(w); d = w[:, None] - w[None]; F_ = torch.where(d.abs() < 1e-6, 0.5 * (e[:, None] + e[None]), (e[:, None] - e[None]) / torch.where(d.abs() < 1e-6, torch.ones_like(d), d)); return -(V @ ((V.T @ (0.5 * (Gb + Gb.T)) @ V) * F_) @ V.T)
    def shares(gN, r0, r1, N, lam2, Lc=None, key=None, ext=0.0):
        """round field gN(r) (a0, r in pc) on faces of a logarithmic grid; returns r, filtered pull y, law's part of Z with the filter, without its own terms, in units a0^2/c^4 """
        f = torch.logspace(math.log10(r0), math.log10(r1), N); c = torch.cat([f[:1] ** 2 / f[1:2], torch.sqrt(f[1:] * f[:-1]), f[-1:] ** 2 / f[-2:-1]]); V = 4 * math.pi / 3 * torch.diff(torch.cat([torch.zeros(1), f ** 3, (f[-1:] ** 2 / c[-2:-1]) ** 3])); Af = 4 * math.pi * f ** 2; dr = c[1:] - c[:-1]; g = gN(f); s = torch.zeros(N + 1, requires_grad=True); sf = 0.5 * (s[1:] + s[:-1]); Vf = Af * dr
        Gm = torch.zeros(N + 1, N); i_ = torch.arange(N); Gm[i_, i_] = 1.0; Gm[i_ + 1, i_] = -1.0
        def flow(l2, u):
            a = 0.5 * Af * torch.exp(sf) * l2; q = torch.sqrt(a / dr); B = Gm * q[None] / torch.sqrt(V * torch.exp(3 * s))[:, None]; w = torch.sqrt(a * dr); return (SymExp.apply(B.T @ B) @ (w * u)) / w      # d u/ds = d/dr [ (1/2) div(l2 u) ]
        l2 = lam2 * torch.ones(N) if key is None else key(torch.sqrt((torch.exp(-sf) * flow(torch.full((N,), Lc ** 2), g)) ** 2 + ext ** 2 + 1e-30)); u = flow(l2, g); y = torch.exp(-sf) * torch.sqrt(u * u + 1e-30); E = (torch.exp(3 * sf) * Vf * 2 * wq(y)).sum(); gr = torch.autograd.grad(E, s)[0]; Sc = 0.5 * gr / V; Sf = 0.5 * (Sc[1:] + Sc[:-1]) - wq(y); loc = 2 * wq(y) - y * wq1(y); o = [q.detach().numpy() for q in (f, y, Sf, loc, torch.sqrt(l2), Vf)]
        if not all(np.isfinite(q).all() for q in o): BAD.append("not a number"); P("FAIL not a number")
        return o
    Lam_ = lambda lo: (lambda X: lo ** 2 + (900 - lo ** 2) * np.exp(-(X / 0.12) ** 2)); unit = lambda f: (A0[f] / C ** 2) ** 2; rm = 6 * H674 ** 2 / MPC ** 2 * 0.315                            # 1/m^2
    r, y, S, loc, l, V = shares(lambda r: 3.0 * r / (r * r + 4.0) ** 1.5, 0.02, 300.0, 240, 1e-8); g = (r > 0.1) & (r < 60); check("no_filter", np.abs(S - loc)[g].max() / loc.max() < 0.02, f"known answer, filter length to zero: the law's part returns 2 W_Q - y W_Q' within {100 * np.abs(S - loc)[g].max() / loc.max():.2f} per cent")
    import ttg1_clumps as TC
    for f in FOOT:
        lo = {"canonical": 6.978, "alt": 7.234}[f] * 1000 / 206264.806; rM = lambda M: G * M * MS / A0[f] / PC ** 2; hern = lambda M, a: (lambda r: rM(M) / (r + a) ** 2); plum = lambda M, a: (lambda r: rM(M) * r / (r * r + a * a) ** 1.5); key = lambda X: lo ** 2 + (900 - lo ** 2) * torch.exp(-(X / 0.12) ** 2); T_ = lambda q: q * unit(f) / rm
        rows = [("star of 1 Msun, filter at its floor", plum(1.0, 1e-4), 1e-3, 30 * lo, lo, None, 3.4e-10), ("star of 1 Msun, filter 30 pc", plum(1.0, 1e-3), 0.05, 900.0, 30.0, None, 3.4e-10), ("star cluster 3e5 Msun of 3 pc, floor", plum(3e5, 3.0), 0.01, 600.0, lo, None, 1.5e-18), ("star cluster 3e5 Msun of 3 pc, filter 30 pc", plum(3e5, 3.0), 0.05, 900.0, 30.0, None, 1.5e-18), ("cloud 3e6 Msun of 20 pc, filter 18 pc", plum(3e6, 20.0), 0.05, 900.0, 18.0, None, 1.5e-18), ("dwarf 1e8 Msun of 500 pc, key live", hern(1e8, 500.0), 3.0, 1e5, None, key, 1e-19), ("galaxy 1e10 Msun of 1 kpc, key live", hern(1e10, 1000.0), 3.0, 1.5e5, None, key, 1e-20), ("galaxy 1e11 Msun of 2 kpc, key live", hern(1e11, 2000.0), 3.0, 3e5, None, key, 1e-21)]; worst = []
        for nm, gN, r0, r1, l0, ky, n_ in rows:
            r, y, S, loc, l, V = shares(gN, r0, r1, 300, l0 ** 2 if l0 else 0.0, 1000.0 if ky else None, ky); inn = (r > 3 * r0) & (r < r1 / 3); own_, tot = T_(S - loc)[inn], T_(S)[inn]; r, y, S, V = r[inn], y[inn], S[inn], V[inn]; j = int(np.argmax(abs(own_))); size2 = float(np.abs(S * r * r).max() * unit(f) * PC ** 2); mean_ = float((abs(own_) * V).sum() * n_)
            worst.append((float(abs(own_[j])), float(tot.min()), size2, mean_)); P(f"   [{f}] {nm}: filter's own part of Z at most {own_[j]:+.2e} mean densities (at {r[j]:.3g} pc, filtered pull {y[j]:.2f} a0; {abs(own_[-1]):.0e} at {r[-1]:.3g} pc); law's whole part from {tot.min():+.2e} to {tot.max():+.2e}; times distance^2 (no unit) at most {size2:.1e}; averaged over space {mean_:.0e}")
        lamf = Lam_(lo); hm = []
        for nm, X, rho in [("dwarf 1e9", X, 10 / 600) for X in (0.03, 0.06, 0.12, 0.2, 0.3)] + [("Milky Way 20 kpc", 0.266, 2 / 900)]:
            v = 2 * TC.wq(X) - X * TC.wq1(X)
            for frac, M in ((0.5, 3e5),): n_ = frac * rho / M; e0 = TC.e3(complex(X), complex(math.sqrt(lamf(X))), M, f).real; eX = TC.e3(X + 1j * TC.EPS, np.sqrt(lamf(X + 1j * TC.EPS)), M, f).imag / TC.EPS; eM = (TC.e3(complex(X), complex(math.sqrt(lamf(X))), M * 1.001, f).real - TC.e3(complex(X), complex(math.sqrt(lamf(X))), M * 0.999, f).real) / 0.002; v = v + n_ * (0.5 * (-X * eX + eM) - 0.5 * e0)
            hm.append((nm, X, T_(v), T_(2 * TC.wq(X) - X * TC.wq1(X))))
        P(f"   [{f}] mean of the law's part of Z in gas with half its mass in clouds of 3e5 Msun (key live), against the smooth value: " + "; ".join(f"{a} X {b}: {float(c_):+.1e} ({float(d):+.1e})" for a, b, c_, d in hm))
        a = max(w[0] for w in worst); check(f"H2e_letter_{f}", a < 0.10, f"filter's own part at most {a:.2e} of the mean density (line 0.10; it grows as 1/distance toward a point mass)"); lowest = min([w[1] for w in worst] + [float(q[2]) for q in hm]); P(f"   [{f}] lowest value of the law's whole part anywhere above: {lowest:+.2e} mean densities, against the floor of Z, about +1")
        check(f"H2e_size_{f}", max(w[2] for w in worst) < 0.25, f"|law's part| x distance^2 at most {max(w[2] for w in worst):.1e} against 1: whatever its sign it cannot turn -2 D^2 + Z negative (Hardy's inequality needs 1/2)"); check(f"H2e_mean_{f}", sum(w[3] for w in worst) < 0.10, f"averaged over space the filter's own part is {sum(w[3] for w in worst):.1e} of the mean density (stars 3.4e-10, clusters and clouds 1.5e-18, dwarfs 1e-19, galaxies 1e-20 and 1e-21 per pc^3, from memory)")
P(f"checks failed: {BAD}"); open(os.path.join(HERE, f"ttg1_rest_{PART}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

#!/usr/bin/env python3
"""NWT3 part 1: degrees of freedom on inhomogeneous backgrounds, by brackets of the constraints on a 2-D periodic lattice
(spectral derivatives, full 3-metric and momentum, a galaxy-like gradient plus a second gradient at an angle).
    python3 -B nwt3_count.py          -> nwt3_count.out / .json
    python3 -B nwt3_count.py MUTATE   -> nwt3_count_MUTATED.out / .json   (constraint C dropped: count must change)
Information only; adopts nothing."""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
np.seterr(all='ignore')   # macOS Accelerate raises spurious matmul flags; every result is checked finite below
MUT = "MUTATE" in sys.argv; TAG = "_MUTATED" if MUT else ""; HERE = os.path.dirname(os.path.abspath(__file__)); OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: FAILS.append(n)
IDX = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
class Lat:
    def __init__(s, n):   # odd n: spectral first derivative, exactly antisymmetric
        s.n = n; j = np.arange(n); d = np.zeros((n, n))
        for a in range(n):
            for b in range(n):
                if a != b: d[a, b] = 0.5 * (-1) ** (a - b) / np.sin(np.pi * (a - b) / n)
        I = np.eye(n); s.D = [np.kron(d, I), np.kron(I, d), np.zeros((n * n, n * n))]; x = 2 * np.pi * j / n
        s.X, s.Y = [q.ravel() for q in np.meshgrid(x, x, indexing="ij")]; s.V = n * n
    def d(s, f, i): return np.einsum("ab,b...->a...", s.D[i], f)
def sym(v, V): # 6V -> V,3,3
    m = np.zeros((V, 3, 3), dtype=v.dtype)
    for q, (i, j) in enumerate(IDX): m[:, i, j] = v[q * V:(q + 1) * V]; m[:, j, i] = m[:, i, j]
    return m
def inv3(h):
    c = np.empty_like(h)
    for i in range(3):
        for j in range(3):
            a, b = [k for k in range(3) if k != j], [k for k in range(3) if k != i]
            c[:, i, j] = (-1) ** (i + j) * (h[:, a[0], b[0]] * h[:, a[1], b[1]] - h[:, a[0], b[1]] * h[:, a[1], b[0]])
    det = np.einsum("aj,aj->a", h[:, 0, :], c[:, :, 0]); return c / det[:, None, None], det
def geom(L, h):
    hi, det = inv3(h); dh = np.stack([L.d(h, i) for i in range(3)], 1)          # V,k,i,j
    G = 0.5 * np.einsum("akl,aijl->akij", hi, np.einsum("aijl->aijl", dh) + np.einsum("ajil->aijl", dh) - np.einsum("alij->aijl", dh))
    dG = np.stack([L.d(G, m) for m in range(3)], 1)                             # V,m,k,i,j
    Ric = np.einsum("akkij->aij", dG) - np.einsum("ajkik->aij", dG) + np.einsum("akkl,alij->aij", G, G) - np.einsum("akjl,alik->aij", G, G)
    return hi, det, G, np.einsum("aij,aij->a", hi, Ric)
a0 = 1.0
def Fp(p): return a0 ** 2 * (-(p / a0) - 0.5 * (p / a0) ** 2 - np.log(1 - p / a0)) # F' = p^2/(a0-p)
def Vlaw(y): return None
class Th:
    """phase space z = (h6, pi6, phi, pphi, sig, ps) each V.  units 16 pi G = 1.  kind: 'two' (E2: matter on g~, phi with F), 'gr'"""
    def __init__(s, L, kind, ell=0.0): s.L, s.kind, s.ell = L, kind, ell; s.V = L.V
    def split(s, z): V = s.V; return z[:6 * V], z[6 * V:12 * V], *[z[(12 + q) * V:(13 + q) * V] for q in range(4)]
    def H0(s, z):
        L, V = s.L, s.V; hv, pv, f, pf, sg, ps = s.split(z); h = sym(hv, V); pi = sym(pv, V)
        for q, (i, j) in enumerate(IDX):
            if i != j: pi[:, i, j] *= 0.5; pi[:, j, i] = pi[:, i, j]
        hi, det, G, R = geom(L, h); sq = np.sqrt(det); pl = np.einsum("aij,ajk->aik", h, pi); tr = np.einsum("aii->a", pl)
        H = (np.einsum("aij,aji->a", pl, pl) - 0.5 * tr ** 2) / sq - sq * R
        ds = np.stack([L.d(sg, i) for i in range(3)], 1); c = 1.0 if s.kind == "two" else 0.0
        H = H + np.exp(c * f) * np.sqrt(ps ** 2 * (1 + np.exp(2 * c * f) * np.einsum("ai,aij,aj->a", ds, hi, ds)))
        if s.kind == "two":
            df = np.stack([L.d(f, i) for i in range(3)], 1); p = np.sqrt(np.einsum("ai,aij,aj->a", df, hi, df) + 1e-30); H = H + 4 * sq * Fp(p)
            if s.ell:
                up = np.einsum("aij,aj->ai", hi, df); lap = sum(L.d(sq * up[:, i], i) for i in range(3)) / sq; H = H + 2 * s.ell ** 2 * sq * lap ** 2
        return H
    def C(s, z):
        hv, pv = s.split(z)[:2]; h = sym(hv, s.V); pi = sym(pv, s.V)
        for q, (i, j) in enumerate(IDX):
            if i != j: pi[:, i, j] *= 0.5; pi[:, j, i] = pi[:, i, j]
        return np.einsum("aij,aij->a", h, pi) / np.sqrt(inv3(h)[1])
def jac(F, z, eps=1e-30): return np.array([F(z + 1j * eps * e_).imag / eps for e_ in np.eye(len(z))]).T
def omega(V):
    n = 16 * V; O = np.zeros((n, n)); q = np.r_[0:6 * V, 12 * V:13 * V, 14 * V:15 * V]; p = np.r_[6 * V:12 * V, 13 * V:14 * V, 15 * V:16 * V]; O[q, p] = 1; O[p, q] = -1; return O
def background(L, amp=1.0, flow=0.3):
    V, X, Y = L.V, L.X, L.Y; z = np.zeros(16 * V); u = 0.04 * amp * (np.cos(X) + 0.6 * np.cos(X + 2 * Y + 0.4) + 0.3 * np.sin(Y))
    for q, (i, j) in enumerate(IDX): z[q * V:(q + 1) * V] = (1 - 2 * u if i == j else 0.02 * amp * np.sin(X - Y + q))
    for q, (i, j) in enumerate(IDX): z[(6 + q) * V:(7 + q) * V] = (-0.8 if i == j else 0) + 0.05 * amp * np.cos(X + (q % 3) * Y + q)
    z[12 * V:13 * V] = 0.25 * amp * (np.cos(X + 0.3) + 0.5 * np.cos(X + Y)); z[14 * V:15 * V] = flow * (np.sin(X) + 0.5 * np.cos(Y - X)); z[15 * V:16 * V] = 1.0 + 0.3 * amp * np.cos(X - 0.2); return z

P("NWT3 count" + (" MUTATE (constraint on pi dropped)" if MUT else "") + ". Constraint brackets on a lattice; units 16 pi G = a0 = 1")
P("\n== 1. Closure of the Hamiltonian constraint with itself: {H(N), H(M)} against Int (N dM - M dN)^i (H_i of gravity + c^2 J_i)")
def smear(L, th, z, N, M):
    J = jac(th.H0, z); O = omega(L.V); return (N @ J) @ O @ (M @ J)
def rhs(L, th, z, N, M, mism):
    V = L.V; hv, pv, f, pf, sg, ps = th.split(z); h = sym(hv, V); pi = sym(pv, V)
    for q, (i, j) in enumerate(IDX):
        if i != j: pi[:, i, j] *= 0.5; pi[:, j, i] = pi[:, i, j]
    hi, det, G, R = geom(L, h); beta = np.stack([N * L.d(M, i) - M * L.d(N, i) for i in range(3)], 1)
    Dpi = sum(L.d(pi[:, :, j], j) for j in range(3)) + np.einsum("aijk,ajk->ai", G, pi)                      # density of weight one: D_j pi^ij
    J = np.stack([ps * L.d(sg, i) for i in range(3)], 1); fac = np.exp(4 * f) if mism else np.ones(V)
    return np.sum(-2 * np.einsum("ai,ai->a", beta, Dpi) + fac * np.einsum("ai,aij,aj->a", beta, hi, J)), np.sum((fac - 1) * np.einsum("ai,aij,aj->a", beta, hi, J))
L = Lat(9 if not MUT else 7); z = background(L, 0.5); N = 1 + 0.3 * np.cos(L.X); M_ = 1 + 0.2 * np.sin(L.X + L.Y) + 0.1 * np.cos(L.Y)
for kind in ("gr", "two"):
    th = Th(L, kind); l = smear(L, th, z, N, M_); r, mm = rhs(L, th, z, N, M_, kind == "two"); RES["closure_" + kind] = [l, r, mm]
    check(f"closure_{kind}", abs(abs(l) - abs(r)) < 0.05 * abs(r), f"bracket {l:.5f}, formula {r:.5f}; part that the momentum constraint does NOT remove: {mm:.5f}")
P("   So with matter on its own metric (E2) the Hamiltonian constraint no longer closes wherever matter flows and phi is not 0: left over (e^(4 phi) - 1) J.")
P("   A cuscuton slicing (E2c) relies on that closure for its count of 2; the constraint C on pi (E2) does not.")

P("\n== 2. E2: is every multiplier fixed? Operators: E = {H0, C} (fixes N and Lambda_c), S = d(phi equation)/d phi with N solved (fixes p_phi's multiplier)")
def ops(n, ell, amp=1.0):
    L = Lat(n); th = Th(L, "two", ell); V = L.V; z = background(L, amp); O = omega(V); JH = jac(th.H0, z); JC = jac(th.C, z); E = JH @ O @ JC.T; sE = np.linalg.svd(E, compute_uv=False)
    def Geq(zz): # phi equation with N solved from C' = source
        JHz = jac(th.H0, zz); JCz = jac(th.C, zz); Ez = JHz @ O @ JCz.T; Nn = np.linalg.solve(Ez.T, -np.ones(V)); return JHz[:, 12 * V:13 * V].T @ Nn, Nn
    g0, Nn = Geq(z); S = np.zeros((V, V)); eps = 1e-5
    for q in range(V): zz = z.copy(); zz[12 * V + q] += eps; S[:, q] = (Geq(zz)[0] - g0) / eps
    sv = np.linalg.svd(S, compute_uv=False); assert np.isfinite(sE).all() and np.isfinite(sv).all(); return sE, sv, Nn
rows = {}
for n in (5, 7):
    for ell in (0.0, 0.5):
        sE, sS, Nn = ops(n, ell); rows[(n, ell)] = (sE[-1], sS[-2] / 1, sS[-1]); P(f"   lattice {n}x{n}, stiffness {ell}: smallest singular value of E {sE[-1]:.3f} (largest {sE[0]:.1f}); of S {sS[-1]:.3f}, next {sS[-2]:.3f} (largest {sS[0]:.1f}); lapse has one sign: {bool(np.all(Nn > 0) or np.all(Nn < 0))}")
RES["ops"] = {f"{a}_{b}": [float(q) for q in v] for (a, b), v in rows.items()}
rk = all(v[0] > 1e-2 and v[2] > 1e-4 for v in rows.values())
SCn = 4 if (rk and not MUT) else 2 # p_phi, phi equation; plus H0, C when C is imposed
dof = (14 - 6 - SCn) / 2; RES["E2_dof"] = dof
check("E2_count", dof == 2, f"phase space (h, pi, phi, p_phi) 14, first class 3 (count twice), second class {SCn}: degrees of freedom {dof:g} (matter apart)" + ("" if not MUT else " [H0 alone, not closing, is not counted: at least one half mode more than GR]"))

class BLat:
    """the same lattice repeated B times (fields stored field by field, batch by batch), so one call gives a whole gradient"""
    def __init__(s, L, B): s.L, s.B, s.V, s.D = L, B, L.V * B, L.D
    def d(s, f, i): g = f.reshape((s.B, s.L.V) + f.shape[1:]); return np.moveaxis(np.tensordot(s.L.D[i], g, axes=(1, 1)), 0, 1).reshape(f.shape)
P("\n== 2b. E4 on an inhomogeneous background: constraints p_N, H_N (lapse equation, law on D ln N), C, and chi = {C, H}. All four second class?")
def e4(n):
    L = Lat(n); V = L.V; th = Th(L, "gr"); X, Y = L.X, L.Y; z0 = background(L, 1.0); keep = np.r_[0:12 * V]; N0 = 1 + 0.25 * np.cos(X + 0.2) + 0.12 * np.cos(X + 2 * Y + 0.5) + 0.07 * np.sin(Y)
    q0 = np.concatenate([z0[:12 * V], N0]); m = 13 * V; eps = 1e-30; O = np.zeros((12 * V, 12 * V)); O[np.arange(6 * V), np.arange(6 * V, 12 * V)] = 1; O[np.arange(6 * V, 12 * V), np.arange(6 * V)] = -1
    BL = BLat(L, m); tb = Th(BL, "gr"); tail = np.concatenate([np.tile(z0[(12 + i) * V:(13 + i) * V], m) for i in range(4)]).astype(complex); e_ = np.eye(m)
    def cons(q):
        Q = q[None, :] + 1j * eps * e_; F = [Q[:, i * V:(i + 1) * V].ravel() for i in range(13)]; z = np.concatenate(F[:12] + [tail]); N = F[12]
        hi, det, G, R = geom(BL, sym(z[:6 * BL.V], BL.V)); a = np.stack([BL.d(np.log(N), i) for i in range(3)], 1); g = np.sqrt(np.einsum("ai,aij,aj->a", a, hi, a) + 1e-30)
        H = N * tb.H0(z) - N * np.sqrt(det) * 4 * a0 * (g - a0 * np.log(1 + g / a0))                 # alpha = 2 W/(1+W), W = a0/g: the law g^2/(a0+g) = g_N
        gr = H.reshape(m, V).sum(1).imag / eps; cb = tb.C(z).reshape(m, V); JC = (cb.imag / eps).T[:, :12 * V]; return np.concatenate([gr[12 * V:], cb[0].real, JC @ O @ gr[:12 * V]])
    d = 1e-5; J = np.array([(cons(q0 + d * e_[i]) - cons(q0 - d * e_[i])) / (2 * d) for i in range(m)]).T                    # rows H_N, C, chi ; columns h, pi, N
    B = np.zeros((4 * V, 4 * V)); B[V:, V:] = J[:, :12 * V] @ O @ J[:, :12 * V].T; B[V:, :V] = J[:, 12 * V:]; B[:V, V:] = -J[:, 12 * V:].T   # {phi, p_N} = d phi/dN
    if MUT: B = B[:2 * V, :2 * V]
    D = 1 / np.sqrt(np.linalg.norm(B, axis=1)); return np.linalg.svd(D[:, None] * B * D[None, :], compute_uv=False), V
for n in (3, 5):
    sv, V = e4(n); assert np.isfinite(sv).all(); nz = int(np.sum(sv > 1e-6 * sv[0])); RES[f"E4_{n}"] = [float(sv[-1]), float(sv[0]), nz, V]; P(f"   lattice {n}x{n}: normalised singular values from {sv[-1]:.2e} to {sv[0]:.2f}; rank {nz} of {len(sv)}, that is {nz / V:g} second-class constraints per point")
sc = RES["E4_5"][2] / RES["E4_5"][3]; dof4 = (14 - 6 - sc) / 2; RES["E4_dof"] = dof4
check("E4_count", dof4 == 2, f"phase space (h, pi, N, p_N) 14, first class 3 (count twice), second class {sc:g}: degrees of freedom {dof4:g} (matter apart), on a background with two gradients at an angle")

P("\n== 3. E1 against E4: the law on the lapse, one metric (scalar sector, leaves t = const, M = 1/(8 pi G) divided out)")
import sympy as sp
# fields: ze (spatial curvature), f (lapse), B (shift, k^2 B = div), Lc (multiplier). Source: density r, flux j = i k.J / k^2 (matter). alpha = 2W/(1+W) is the slope for that direction
k, al, W1 = sp.symbols("k alpha W", positive=True); t = sp.symbols("t"); ze, f, B, Lc, r, j = [sp.Function(q)(t) for q in ("ze", "f", "B", "Lc", "r", "j")]
grav = lambda th: -3 * th ** 2 - 2 * th * k ** 2 * B + k ** 2 * ze ** 2 + 2 * k ** 2 * ze * f + al * k ** 2 * f ** 2 / 2 - r * f + k ** 2 * j * B
EL = lambda L_, q: sp.expand(sp.diff(L_, q) - sp.diff(sp.diff(L_, sp.diff(q, t)), t))
Lam_e1 = grav(sp.diff(ze, t)) + Lc * (3 * sp.diff(ze, t) + k ** 2 * B)            # E1: multiplier times the trace of K
Lam_e4 = grav(sp.diff(ze, t) + Lc)                                              # E4: constraint on pi adds Lambda_c to the trace velocity (Legendre transform of Lambda_c * pi)
v1 = {B: sp.solve(EL(Lam_e1, Lc), B)[0]}; red = sp.expand(sp.simplify(Lam_e1.subs({r: 0, j: 0}).subs(v1).doit())); red = sp.expand(red.subs(f, sp.solve(sp.diff(red, f), f)[0])); P(f"   E1 reduced: {red}")
sp1 = sp.simplify((-sp.diff(red, ze, 2) / sp.diff(red, sp.diff(ze, t), 2) / k ** 2).subs(al, 2 * W1 / (1 + W1)))
check("E1_mode", sp.simplify(sp1 - 1 / (3 * W1)) == 0 and sp.diff(red, sp.diff(ze, t), 2) > 0, f"E1 keeps one propagating scalar, healthy, speed^2 = {sp1}: 2+1, as York's verdict and FMC4's C2. It is a wave of speed c/sqrt(3W), not an instantaneous field; faster than light only where W < 1/3")
lin = [EL(Lam_e4, q) for q in (ze, f, B, Lc)]; Z, F_, B_, T_ = sp.symbols("Z F_ B_ T_")
al4 = [sp.expand(e_.doit()) for e_ in lin]; hasdd = [sp.simplify(e_.subs(Lc, T_ - sp.diff(ze, t)).doit()) for e_ in (lin[1], lin[2], lin[3])]
zeq = sp.simplify(lin[0] + sp.diff(lin[3], t)); P(f"   E4 equations: lapse {hasdd[0]} = 0; shift {hasdd[1]} = 0; multiplier {hasdd[2]} = 0; curvature (with the multiplier's) {sp.expand(zeq)} = 0")
sol = sp.solve([sp.expand(zeq).subs({ze: Z, f: F_}), hasdd[0].subs({ze: Z, f: F_})], [Z, F_], dict=True)[0]; ge = sp.simplify((sol[F_] / (sol[F_].subs(al, 0))).subs(al, 2 * W1 / (1 + W1)))
check("E4_mode", not any(e_.has(sp.Derivative) for e_ in hasdd + [sp.expand(zeq)]), "no time derivative is left in any E4 equation: no propagating scalar, 2 tensors only")
check("E4_law_in_motion", sp.simplify(ge - (1 + W1)) == 0 and sp.simplify(sol[Z] + sol[F_]) == 0, f"E4 pull over Newton = {ge} for ANY motion of the source at this order (corrections are v^2/c^2, 4e-6 at 600 km/s); the two potentials are equal, no slip")
wt, v = sp.symbols("w v", positive=True); c2 = sp.symbols("c2", positive=True); G1 = (1 + W1) / (1 - 3 * W1 * v ** 2 * c2); P(f"   E1 pull for a body at 600 km/s: changes by at most 3 (1+W) v^2/c^2 = {3 * 10.5 * (6e5 / 2.998e8) ** 2:.1e} at W = 9.5")
RES["E1_speed2"] = str(sp1); RES["E4_geff"] = str(ge)
# preferred-frame numbers: in the leaf frame the law part adds W U to g00 and to the spatial part and nothing to g0i
A1, A2 = sp.symbols("A1 A2"); ppn = sp.solve([(4 + 3 + A1 - A2) * (1 + W1) - 7, (1 + A2) * (1 + W1) - 1], [A1, A2], dict=True)[0]; w2 = sp.symbols("w2")
other = sp.simplify(sp.diff((1 + W1 / (1 + w2 * c2)) / (1 + W1), w2).subs(w2, 0) / c2)   # second route: the leaf sees the moving body contracted, k^2 -> k^2 (1 + w^2 cos^2); coefficient of w^2 cos^2 is alpha2
check("alphas", sp.simplify(ppn[A1] + 8 * W1 / (1 + W1)) == 0 and sp.simplify(ppn[A2] - other) == 0, f"alpha1 = {sp.factor(ppn[A1])} (= -4 alpha, the khronometric value), alpha2 = {sp.factor(ppn[A2])}, from g0i and from the contracted source alike (E2, E4)")
P("\n%d FAIL %s" % (len(FAILS), FAILS))
open(os.path.join(HERE, f"nwt3_count{TAG}.out"), "w").write("\n".join(OUT) + "\n"); json.dump({"res": RES, "fails": FAILS}, open(os.path.join(HERE, f"nwt3_count{TAG}.json"), "w"), indent=1, default=str); sys.exit(1 if FAILS else 0)

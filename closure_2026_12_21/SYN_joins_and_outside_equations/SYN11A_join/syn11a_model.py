#!/usr/bin/env python3
"""SYN11A lattice model of the joined action, used by syn11a_count.py and syn11a_linear.py.  Brackets of the constraints of the joined action (CANDIDATES.md) on a 2-D periodic lattice, exact second derivatives (torch).
    python3 -B syn11a_count.py -> syn11a_count.out ;  MUTATE: the slicing condition dropped, count rises, exit 1.
Lattice, index and curvature conventions follow NWT3's nwt3_count.py (credit); constraints, matter, on-shell solver are new. Units 16 pi G = c = a0 = 1.
Information only; adopts nothing. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, torch
torch.set_num_threads(1); np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
IDX = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]; OFF = [1, 2, 4]; q0, qd = -2.4, 1.5   # condition pi = q sqrt h, dq/dt
F = {"h": 0, "pi": 6, "N": 12, "eta": 13, "phi": 14, "sb": 15, "pb": 16, "sc": 17, "pc": 18}; NF = 19
class Model:
    def __init__(s, n, power=8, xi=1.0, scold=1.0, bar=True, cold=True, law=True, smooth=0.0, form=1, dt=torch.float64, wconst=None, kap=1.0, outer=None, qd_=qd, q_=q0):
        s.wc, s.qd, s.q0 = wconst, qd_, q_; s.out = torch.tensor([0., 0., 0.] if outer is None else outer, dtype=dt); s.n, s.V, s.pw, s.xi, s.sc, s.bar, s.cold, s.law, s.form, s.dt = n, n * n, power, xi, scold, bar, cold, law, form, dt
        d = np.zeros((n, n))
        for a in range(n):
            for b in range(n):
                if a != b: d[a, b] = 0.5 * (-1) ** (a - b) / np.sin(np.pi * (a - b) / n)
        I = np.eye(n); D = [np.kron(d, I), np.kron(I, d)]; D = [kap * q for q in D]; s.kap = kap; s.D = [torch.tensor(q, dtype=dt) for q in D]; x = 2 * np.pi * np.arange(n) / n; s.X, s.Y = [q.ravel() for q in np.meshgrid(x, x, indexing="ij")]
        lap = D[0] @ D[0] + D[1] @ D[1]; s.S = torch.tensor(np.linalg.inv(np.eye(s.V) - smooth ** 2 * lap), dtype=dt)
    def g(s, f): return [torch.tensordot(s.D[0], f, 1), torch.tensordot(s.D[1], f, 1), torch.zeros_like(f)]
    def mats(s, z):
        z = z.reshape(NF, s.V); h = torch.zeros(s.V, 3, 3, dtype=s.dt); pi = torch.zeros(s.V, 3, 3, dtype=s.dt); H, PP = [[None] * 3 for _ in range(3)], [[None] * 3 for _ in range(3)]
        for q, (i, j) in enumerate(IDX): H[i][j] = H[j][i] = z[q]; PP[i][j] = PP[j][i] = z[6 + q] * (0.5 if i != j else 1.0)
        return z, torch.stack([torch.stack(r, -1) for r in H], -2), torch.stack([torch.stack(r, -1) for r in PP], -2)
    def Kof(s, p, eta):
        c = 0.75 * s.pw * s.xi * eta ** 2; b = -p / 2                      # K + c K^(n-1) = -p/2  (K0 = 1)
        with torch.no_grad():
            K = b.clone()
            for _ in range(60): K = K - (K + c * K ** (s.pw - 1) - b) / (1 + c * (s.pw - 1) * K ** (s.pw - 2))
        for _ in range(3): K = K - (K + c * K ** (s.pw - 1) - b) / (1 + c * (s.pw - 1) * K ** (s.pw - 2))
        return K
    def ham(s, z):
        """N H per site; also sqrt h, trace pi"""
        z, h, pi = s.mats(z); N, eta, phi, sb, pb, sc, pc = [z[F[k]] for k in ("N", "eta", "phi", "sb", "pb", "sc", "pc")]
        hi = torch.linalg.inv(h); det = torch.linalg.det(h); sq = torch.sqrt(det); dh = torch.stack(s.g(h), 1)
        G = 0.5 * torch.einsum("akl,aijl->akij", hi, dh + dh.permute(0, 2, 1, 3) - dh.permute(0, 2, 3, 1)); dG = torch.stack(s.g(G), 1)
        Ric = torch.einsum("akkij->aij", dG) - torch.einsum("ajkik->aij", dG) + torch.einsum("akkl,alij->aij", G, G) - torch.einsum("akjl,alik->aij", G, G); R = torch.einsum("aij,aij->a", hi, Ric)
        pl = torch.einsum("aij,ajk->aik", h, pi); tr = torch.einsum("aii->a", pl); p = tr / sq; A2 = (torch.einsum("aij,aji->a", pl, pl) - tr ** 2 / 3) / det
        K = s.Kof(p, eta); T = 2 / 3 * p * K + 2 / 3 * K ** 2 + s.xi * K ** s.pw * eta ** 2; gr = lambda f: torch.stack(s.g(f), -1); dot = lambda a, b: torch.einsum("ai,aij,aj->a", a, hi, b)
        H = N * sq * (A2 + T - R)
        if s.law:
            dN, de, df = gr(N), gr(eta), gr(phi) + s.out; dF = gr(s.S @ phi) + s.out; y = torch.sqrt(dot(dF, dF) + 1e-30); r = torch.sqrt(y * y + 4 * y); WQ = 0.5 * (y + 2) * r - 2 * torch.log((y + 2 + r) / 2) - y * y / 2
            if s.wc is not None: WQ = s.wc * dot(dF, dF)
            H = H - sq * (4 * dot(dN, de) - 2 * N * dot(de, de) - 4 * N * dot(de, df) + 2 * N * WQ)
        else: H = H + N * sq * (eta ** 2 + phi ** 2)          # plain GR: eta, phi made trivial
        if s.bar: d = gr(sb); H = H + N * torch.sqrt(pb ** 2 * (1 + dot(d, d)))
        if s.cold: d = gr(sc); H = H + N * torch.exp(-s.sc * eta) * torch.sqrt(pc ** 2 * (1 + dot(d, d)))
        return H, sq, tr, p, eta, K
    def mom(s, z):
        zz, h, pi = s.mats(z); pl = torch.einsum("aij,ajk->aik", h, pi); dh = torch.stack(s.g(h), 1); dp = s.g(pl)      # -2 D_j pi^j_i = -2 d_j pi^j_i + pi^jk d_i h_jk
        o = -2 * sum(dp[j][:, :, j] for j in range(3)) + torch.einsum("ajk,aijk->ai", pi, dh)
        if s.bar: o = o + zz[F["pb"]][:, None] * torch.stack(s.g(zz[F["sb"]]), -1)
        if s.cold: o = o + zz[F["pc"]][:, None] * torch.stack(s.g(zz[F["sc"]]), -1)
        return o.T.reshape(-1)
    def pb(s, a, b):   # {A,B} contracted over a site-summed gradient pair: a rows, b vector, both over z
        V = s.V; r = 0
        for q, p in ((0, 6), (15, 16), (17, 18)):
            w = 6 if q == 0 else 1; r = r + a[..., q * V:(q + w) * V] @ b[p * V:(p + w) * V] - a[..., p * V:(p + w) * V] @ b[q * V:(q + w) * V]
        return r
    def cons(s, z, full=False, graph=True):
        V = s.V; H, sq, tr, p, eta, K = s.ham(z); g = torch.autograd.grad(H.sum(), z, create_graph=graph)[0]; HN, Ee, Ef = g[12 * V:13 * V], g[13 * V:14 * V], g[14 * V:15 * V]
        C = tr - s.q0 * sq if s.form == 1 else K + s.q0 / 2
        # chi(x) = {C(x), H} - q' sqrt h ; with C = pi - q sqrt h: delta h = h, delta pi = -pi + (q/2) sqrt h h^-1
        zz, h, pi = s.mats(z); Gh, Gp = g[:6 * V].reshape(6, V), g[6 * V:12 * V].reshape(6, V); hi = torch.linalg.inv(h); hv = zz[:6]; pv = zz[6:12]
        hiv = torch.stack([hi[:, i, j] * (2.0 if i != j else 1.0) for i, j in IDX]); chi = ((pv - s.q0 / 2 * sq * hiv) * Gp - hv * Gh).sum(0) - s.qd * sq
        rows = [HN, Ee, Ef, C] + ([chi] if s.form == 1 else []); return torch.cat(rows + ([s.mom(z)] if full else []))
    def jac(s, z, full=False):
        z = z.detach().clone().requires_grad_(True); c = s.cons(z, full); J = torch.stack([torch.autograd.grad(c[i], z, retain_graph=True, allow_unused=True)[0] for i in range(len(c))]); return c.detach(), J.detach()
    def start(s, amp=1.0, ecc=0.25, cold=0.7, bar=0.25):
        X, Y, V = s.X, s.Y, s.V; z = np.zeros((NF, V)); u = 0.04 * amp * (np.cos(X) + 0.6 * np.cos(X + 2 * Y + 0.4) + 0.3 * np.sin(Y))
        for q, (i, j) in enumerate(IDX): z[q] = 1 - 2 * u if i == j else 0.02 * amp * np.sin(X - Y + q)
        for q, (i, j) in enumerate(IDX): z[6 + q] = (q0 / 3 if i == j else 0) + 0.05 * amp * np.cos(X + (q % 3) * Y + q)
        z[12] = 1 + 0.25 * amp * np.cos(X + 0.2) + 0.12 * amp * np.cos(X + 2 * Y + 0.5) + 0.07 * amp * np.sin(Y); z[13] = ecc * (1 + 0.5 * np.cos(X + 0.3) + 0.3 * np.cos(X + Y)); z[14] = 0.4 * amp * (np.cos(X - 0.1) + 0.5 * np.sin(X + 2 * Y)) + 0.2 * amp * np.cos(Y)
        z[15] = 0.3 * (np.sin(X) + 0.5 * np.cos(Y - X)); z[16] = bar * (1 + 0.3 * amp * np.cos(X - 0.2)); z[17] = 0.2 * (np.cos(Y) + 0.4 * np.sin(X + Y)); z[18] = cold * (1 + 0.3 * amp * np.sin(Y + 0.4)); return torch.tensor(z.ravel(), dtype=s.dt)
    def start_deep(s, cold=0.7, bar=0.25, con=0.5):
        """background well inside the horizon (box smaller than the Hubble length by kap): potentials small, density contrasts of order one"""
        X, Y, V, k = s.X, s.Y, s.V, s.kap; z = np.zeros((NF, V)); u = -(0.10 * np.cos(X) + 0.06 * np.cos(X + 2 * Y + 0.4) + 0.05 * np.sin(Y)) / k ** 2
        for q, (i, j) in enumerate(IDX): z[q] = 1 - 2 * u if i == j else 0.03 * np.sin(X - Y + q) / k ** 2
        for q, (i, j) in enumerate(IDX): z[6 + q] = (s.q0 / 3 if i == j else 0) + 0.05 * np.cos(X + (q % 3) * Y + q) / k
        z[12] = 1 + u; z[13] = cold / (2 * s.xi) + 0.3 * u; z[14] = 0.5 * u + 0.02 * np.sin(X + 2 * Y) / k ** 2; z[15] = 0.2 * (np.sin(X) + 0.5 * np.cos(Y - X)) / k; z[17] = 0.2 * (np.cos(Y) + 0.4 * np.sin(X + Y)) / k
        z[16] = bar * (1 + con * np.cos(X - 0.2)); z[18] = cold * (1 + con * (np.sin(Y + 0.4) + 0.4 * np.cos(X + Y)) / 1.4); return torch.tensor(z.ravel(), dtype=s.dt)
    def onshell(s, z):
        """minimum-norm Newton steps onto H_N = E_eta = E_phi = C = chi = 0 and the momentum constraints"""
        k = s.kap; S = torch.ones(NF, s.V, dtype=s.dt); S[:6] = 1 / k ** 2; S[6:12] = 1 / k; S[12:15] = 1 / k ** 2; S[15] = S[17] = 1 / k; S[16] = S[18] = 0.3; S = S.reshape(-1)     # natural sizes well inside the horizon
        c, J = s.jac(z, True); r = float(c.abs().max())
        for it in range(60):
            if r < 1e-10: break
            U, sv, Vt = torch.linalg.svd(J * S, full_matrices=False); g = sv > 1e-12 * sv[0]; dz = S * (Vt[g].T @ ((U[:, g].T @ -c) / sv[g])); t = 1.0
            while t > 1e-4:
                zn = z + t * dz; cn = s.cons(zn.detach().clone().requires_grad_(True), True, graph=False).detach()
                if torch.isfinite(cn).all() and float(cn.norm()) < (1 - 0.1 * t) * float(c.norm()): break
                t /= 2
            z = zn.detach(); c, J = s.jac(z, True); r = float(c.abs().max())
        return z, r, it
    def brackets(s, z, J=None, drop=False):
        V = s.V
        if J is None: _, J = s.jac(z)
        Q = J.numpy().astype(float); rows = [0, 1, 2, 3, 4] if s.form == 1 else [0, 2, 3]
        if drop: rows = [0, 1, 2]
        if s.form == 2 : pass
        Jr = np.concatenate([Q[r * V:(r + 1) * V] for r in rows]); m = len(Jr); np_ = 3 * V; B = np.zeros((m + np_, m + np_))
        for q, p in ((0, 6), (15, 16), (17, 18)): w = 6 if q == 0 else 1; a, b = Jr[:, q * V:(q + w) * V], Jr[:, p * V:(p + w) * V]; B[np_:, np_:] += a @ b.T - b @ a.T
        B[np_:, :np_] = Jr[:, 12 * V:15 * V]; B[:np_, np_:] = -B[np_:, :np_].T; nr = np.linalg.norm(B, axis=1); nr[nr == 0] = 1; D = 1 / np.sqrt(nr); return np.linalg.svd(D[:, None] * B * D[None, :], compute_uv=False)
def count(m, z, J=None, drop=False, cut=1e-7):
    sv = m.brackets(z, J, drop); nz = int((sv > cut * sv[0]).sum()); lost = len(sv) - nz; phase = 18 + 2 * m.bar + 2 * m.cold; per = (nz + lost if lost <= (2 if m.form == 1 and not drop else 4) else nz) / m.V   # global zeros: one pair, phi -> phi + const; without a condition on the lapse a second pair, N -> c N
    return (phase - 6 - per) / 2, nz, lost, sv, per
def line(tag, m, z, **k):
    d, nz, lost, sv, per = count(m, z, **k); keep = sv[:nz]; gap = keep[-1] / max(sv[nz], 1e-300) if lost else float("nan"); mat = m.bar + m.cold
    P(f"   {tag}: rank {nz} of {len(sv)} ({per:g} per point), smallest kept {keep[-1]:.1e} of {sv[0]:.2f}" + (f", {lost} zero(s) (largest {sv[nz]:.0e}, gap {gap:.0e})" if lost else "") + f": modes {d:g} = 2 tensors + {mat} matter + {d - 2 - mat:g}"); return d - 2 - mat, keep[-1] / sv[0], gap

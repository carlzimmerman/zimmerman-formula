#!/usr/bin/env python3
"""TTG1 G8 (H1, H2e) and G0b (Z1) on a lattice: the full non-linear constraints of the action with model A's filter K and its field-dependent key INSIDE.
    python3 -B ttg1_lattice.py <count|onshell|static|lapse>  -> ttg1_lattice_<part>.out ;  second argument MUTATE: count = slicing condition dropped, static = cold dark energy put on ordinary matter's lapse (scold = 0: the law then reads all matter); both must fail, exit 1.
Reuses SYN11A's reviewed lattice model (read only); only the field that enters the law's energy is replaced:  phi -> K phi,  K = exp( (1/2) D_i l^2(X) D^i ),  X = |D C phi|,  C = exp( (1/2) L_c^2 D^2 ),
D the derivative of the leaf's own metric, so that varying h, phi and the key is exact (second derivatives by torch). Units 16 pi G = c = a0 = 1, K0 = 1.
Information only; adopts nothing. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "../../closure_2026_12_21/SYN_joins_and_outside_equations/SYN11A_join"))
import syn11a_model as S; from syn11a_model import Model, NF, F, IDX, count, line; import numpy as np, torch
PART = sys.argv[1] if len(sys.argv) > 1 else "count"; MUT = "MUTATE" in sys.argv[2:]; BAD = []; P = S.P; OUT = S.OUT
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
class Got:                                                     # stands in for SYN11A's fixed smoothing matrix: "matrix @ phi" returns the filtered field
    def __init__(s, psi): s.psi = psi
    def __matmul__(s, phi): return s.psi
class MK(Model):
    """lo, hi, Lc in units of the box / 2 pi; Xc in a0; key = 'live' (varies with the fields), 'frozen' (l^2 held at the values given), 'off' (no filter)"""
    def __init__(s, n, lo=0.15, hi=0.7, Lc=0.5, Xc=0.3, key="live", uni=None, **k):
        s.lam = 0.0
        if uni is not None:                                    # (ordinary, cold): a consistent uniform universe with K = K0 = 1; Lambda closes the constraint
            b, c = uni; xi, nn, sc_ = k["xi"], k.get("power", 8), k.get("scold", 1.0); e = 1.0 if sc_ else 0.0
            for _ in range(60): e = sc_ * c * math.exp(-e) / (2 * xi)
            c1 = c * math.exp(-e); k.update(q_=-2 - 1.5 * nn * xi * e * e, qd_=1.5 * (b + c1)); s.lam = 2 / 3 + (nn - 1) * xi * e * e - b - c1; s.eb = e
        super().__init__(n, **k); s.lo, s.hi, s.Lc, s.Xc, s.key, s.fix = lo / s.kap, hi / s.kap, Lc / s.kap, Xc, key, None
    def flow(s, l2, hi, sq, phi):
        """exp of (1/2) D_i l^2 D^i on phi + outer x : the outer linear field is carried along"""
        V = s.V; A = 0; b = 0
        for i in range(2):
            for j in range(3):
                w = sq * hi[:, i, j] * l2
                if j < 2: A = A + s.D[i] @ (w[:, None] * s.D[j])
                b = b + s.D[i] @ (w * s.out[j])
        A = 0.5 * A / sq[:, None]; b = 0.5 * b / sq; M = torch.cat([torch.cat([A, b[:, None]], 1), torch.zeros(1, V + 1, dtype=s.dt)], 0) / 16; I = torch.eye(V + 1, dtype=s.dt); T = I
        for q in range(9, 0, -1): T = I + M @ T / q
        for _ in range(4): T = T @ T
        return T[:V, :V] @ phi + T[:V, V]
    def key_field(s, h, hi, sq, phi): c = s.flow(torch.full_like(phi, s.Lc ** 2), hi, sq, phi); d = torch.stack(s.g(c), -1) + s.out; return torch.sqrt(torch.einsum("ai,aij,aj->a", d, hi, d) + 1e-30)
    def l2(s, x): return s.lo ** 2 + (s.hi ** 2 - s.lo ** 2) * torch.exp(-(x / s.Xc) ** 2)
    def ham(s, z):
        zz, h, pi = s.mats(z); phi = zz[F["phi"]]
        if s.key == "off": s.S = Got(phi)
        else: hi = torch.linalg.inv(h); sq = torch.sqrt(torch.linalg.det(h)); s.S = Got(s.flow(s.l2(s.key_field(h, hi, sq, phi)) if s.key == "live" else s.fix, hi, sq, phi))
        o = Model.ham(s, z); return (o[0] + zz[12] * o[1] * s.lam,) + o[1:] if s.lam else o
    def rest(s, cold=0.7, bar=0.25, con=0.5, v=0.0):
        """a start on the uniform universe: matter at rest (v = 0) or slow, density contrasts of order one, potentials still zero"""
        z = np.zeros((NF, s.V)); x, y, k = s.X, s.Y, s.kap; z[:6] = [[1.0 if i == j else 0.0] * s.V for i, j in IDX]; z[6:12] = [[s.q0 / 3 if i == j else 0.0] * s.V for i, j in IDX]; z[12] = 1.0; z[13] = s.eb; z[14] = -0.25 * bar * con * np.cos(x - 0.2) / k ** 2; z[15] = v * (np.sin(x) + 0.5 * np.cos(y - x)) / k; z[17] = v * (np.cos(y) + 0.4 * np.sin(x + y)) / k
        z[16] = bar * (1 + con * np.cos(x - 0.2) + 0.4 * con * np.sin(x + 2 * y)); z[18] = cold * (1 + con * (np.sin(y + 0.4) + 0.4 * np.cos(x + y)) / 1.4); return torch.tensor(z.ravel(), dtype=s.dt)
    def settle(s, z, rho=1e-2, vel=1e-2):
        """SYN11A's Newton steps onto all constraints, but the densities and speeds are held (their steps are given small weight), so the potentials must do the work"""
        k = s.kap; W = torch.ones(NF, s.V, dtype=s.dt); W[:6] = 1 / k ** 2; W[6:12] = 1 / k; W[12:15] = 1 / k ** 2; W[15] = W[17] = vel / k; W[16] = W[18] = rho; W = W.reshape(-1); c, J = s.jac(z, True); r = float(c.abs().max())
        for it in range(25):
            if r < 3e-11: break
            U, sv, Vt = torch.linalg.svd(J * W, full_matrices=False); g = sv > 1e-13 * sv[0]; dz = W * (Vt[g].T @ ((U[:, g].T @ -c) / sv[g])); t = 1.0
            while t > 1e-3:
                zn = z + t * dz; cn = s.cons(zn.detach().clone().requires_grad_(True), True, graph=False).detach()
                if torch.isfinite(cn).all() and float(cn.norm()) < (1 - 0.1 * t) * float(c.norm()): break
                t /= 2
            z = zn.detach(); c, J = s.jac(z, True); r = float(c.abs().max())
        return z, r, it
    def show(s, z):
        zz, h, pi = s.mats(z); hi = torch.linalg.inv(h); sq = torch.sqrt(torch.linalg.det(h)); phi = zz[F["phi"]]; x = s.key_field(h, hi, sq, phi); l = torch.sqrt(s.l2(x)) * s.kap; k = s.flow(s.l2(x), hi, sq, phi); return x, l, float((k - phi).abs().max() / (phi.max() - phi.min()))
P(f"TTG1 lattice, part {PART}{' MUTATE' if MUT else ''}. Units 16 pi G = c = a0 = 1, K0 = 1. Information only; kappa = 1/2 FITTED")
def curv(s, z):
    """curvature scalar of the leaf (4 lap Psi at first order), SYN11A's own lines"""
    z, h, pi = s.mats(z); hi = torch.linalg.inv(h); dh = torch.stack(s.g(h), 1); G = 0.5 * torch.einsum("akl,aijl->akij", hi, dh + dh.permute(0, 2, 1, 3) - dh.permute(0, 2, 3, 1)); dG = torch.stack(s.g(G), 1)
    return torch.einsum("aij,aij->a", hi, torch.einsum("akkij->aij", dG) - torch.einsum("ajkik->aij", dG) + torch.einsum("akkl,alij->aij", G, G) - torch.einsum("akjl,alik->aij", G, G))
def tell(tag, m, z): x, l, d = m.show(z); P(f"   [{tag}] key X from {float(x.min()):.2g} to {float(x.max()):.2g} (switch at {m.Xc:g}); filter length from {float(l.min()):.2f} to {float(l.max()):.2f} (box 6.28); the filter moves phi by up to {d:.2f} of its range"); return float(l.max() / l.min())
if PART == "count":
    P("\n== H1a, off the constraint surface (exact second derivatives), key switching across the box")
    ex = {}
    for tag, n, kw in (("3x3", 3, dict(Xc=0.35)), ("5x5", 5, dict(Xc=0.35)), ("5x5, long filter", 5, dict(Xc=0.35, lo=0.3, hi=1.2)), ("5x5, power 10", 5, dict(Xc=0.35, power=10)), ("5x5, outer field", 5, dict(Xc=1.3, outer=(1.2, 0.5, 0.0))), ("7x7", 7, dict(Xc=0.35))):
        if MUT and n > 5: continue
        m = MK(n, **kw); z = m.start(); sp = tell(tag, m, z); ex[tag] = line(tag, m, z, drop=MUT); BAD += [] if sp > 1.5 else ["key hardly moves " + tag]
    m = MK(5, Xc=0.35); z = m.start(); a = m.cons(z.clone().requires_grad_(True), graph=False).detach(); zz, h, pi = m.mats(z); hi = torch.linalg.inv(h); sq = torch.sqrt(torch.linalg.det(h)); m.fix = m.l2(m.key_field(h, hi, sq, zz[F["phi"]])).detach(); m.key = "frozen"; b = m.cons(z.clone().requires_grad_(True), graph=False).detach(); V = m.V
    P("   what the key's own variation adds to each constraint (largest entry over the constraint's largest): " + ", ".join(f"{nm} {float((a - b)[i * V:(i + 1) * V].abs().max() / a[i * V:(i + 1) * V].abs().max()):.2g}" for i, nm in enumerate(("H_N", "E_eta", "E_phi", "C", "chi")))); check("key_is_live", float((a - b)[2 * V:3 * V].abs().max()) > 1e-3, "the variation of the key is in the equations")
    ref = Model(5); check("filter_to_zero", float((MK(5, lo=1e-6, hi=1e-6).cons(z.clone().requires_grad_(True), graph=False) - ref.cons(z.clone().requires_grad_(True), graph=False)).abs().max()) < 1e-9, "a filter of no length returns SYN11A's equations")
    P("\n== H1b, kinetic terms: second derivatives of N H along the momenta, with the filter in against without it")
    zt = z.clone().requires_grad_(True); m.key = "live"; mo = MK(5, key="off"); rows = {}
    for nm, i in (("tensor wave pi_yz", 10), ("flow of ordinary matter", 15), ("flow of cold dark energy", 17)):
        vec = torch.tensor(np.cos(m.X + 0.3)); r = []
        for q in (m, mo): g = torch.autograd.grad(q.ham(zt)[0].sum(), zt, create_graph=True)[0]; hv = torch.autograd.grad(g[i * V:(i + 1) * V] @ vec, zt)[0]; r.append(float(hv[i * V:(i + 1) * V] @ vec / (vec @ vec)))
        rows[nm] = r; P(f"   {nm}: {r[0]:.6f} with the filter, {r[1]:.6f} without")
    check("H1b_kinetic", all(r[0] > 0 and abs(r[0] - r[1]) < 1e-9 for r in rows.values()), "positive, and the filter does not touch them (it holds no momentum)")
    worst = max(v[0] for v in ex.values()); check("H1a_count_off_shell", worst == 0, f"extra modes at most {worst:g} in {len(ex)} backgrounds; smallest kept singular value over the largest {min(v[1] for v in ex.values()):.0e}, gap to the zeros at least {min(v[2] for v in ex.values()):.0e}")
if PART == "onshell":
    P("\n== H1a, ON the constraint surface: all constraints solved, box inside the horizon by kap, range term weak on the box (xi = 15), as in galaxies today")
    ex = {}
    for tag, n, kap, kw, st in (("3x3, kap 20", 3, 20., dict(Xc=6e-4), {}), ("5x5, kap 20, outer field", 5, 20., dict(Xc=2.2e-3, outer=(2e-3, 8e-4, 0.0)), dict(con=0.4)), ("3x3, kap 60", 3, 60., dict(Xc=2e-4), {}), ("3x3, long filter", 3, 20., dict(Xc=6e-4, lo=0.3, hi=1.2), {})):
        m = MK(n, xi=15.0, kap=kap, uni=(0.25, 0.7), **kw); z, r, it = m.settle(m.rest(v=0.03, **st), vel=0.3); q = z.reshape(NF, -1); sp = tell(tag, m, z); P(f"      residual {r:.0e} ({it} steps); lapse {float(q[12].min()):.4f} to {float(q[12].max()):.4f}; ordinary matter at least {float(q[16].min()):.2f}, cold at least {float(q[18].min()):.2f}"); ex[tag] = line(tag, m, z)
        if r > 1e-8 or sp < 1.2: BAD.append("onshell " + tag)
        if tag.startswith("5x5"): dr = line("the same with the slicing condition dropped", m, z, drop=True); check("drop_raises", dr[0] > 0, f"{dr[0]:g} extra mode(s) without the condition")
    worst = max(v[0] for v in ex.values()); check("H1a_count_on_shell", worst == 0, f"extra modes at most {worst:g}; smallest kept {min(v[1] for v in ex.values()):.0e}, gap at least {min(v[2] for v in ex.values()):.0e}")
if PART == "static":
    P("\n== G0b Z1: the static weak-field equations against the full constraints solved on the lattice")
    P("   Derived by varying the action at first order in the potentials (16 pi G = 1, so 4 pi G rho = rho/4):  lap(ln N - eta) = (rho_b + rho_c)/4 [Newton of all matter; rho_c = p_c exp(-eta), a factor 1 - 7e-6 in the real universe],  metric function Psi = ln N,")
    P("   lap phi = rho_b/4 + (T_eta - mean)/4 [law reads ordinary matter only],  4 lap eta = - d/dphi of 2 W_Q(|D K phi|) with the filter and the key varied [law's field].")
    ers = []
    for kap in (20., 40., 80.):
        m = MK(5, xi=15.0, kap=kap, Xc=0.044 / kap, uni=(0.25, 0.7), outer=(0.04 / kap, 0.016 / kap, 0.0), scold=0.0 if MUT else 1.0); z, r, it = m.settle(m.rest(con=0.4)); q = z.reshape(NF, -1); H, sq, tr, p, eta, K = m.ham(z); V = m.V; rb, rc = q[16] / sq, q[18] * torch.exp(-m.sc * eta) / sq; D2 = m.D[0] @ m.D[0] + m.D[1] @ m.D[1]; w_, U = torch.linalg.eigh(D2); iv = torch.where(w_.abs() > 1e-9, 1 / w_, 0 * w_); inv = lambda f: U @ (iv * (U.T @ (f - f.mean()))); c0 = lambda f: f - f.mean()
        T = 2 * m.xi * K ** m.pw * eta; phi_s = inv(rb / 4 + T / 4); lnN = torch.log(q[12]); newt = inv((rb + rc) / 4)
        ph = c0(phi_s).clone().requires_grad_(True); one = torch.eye(3, dtype=torch.float64).expand(V, 3, 3); u1 = torch.ones(V, dtype=torch.float64); psi = m.flow(m.l2(m.key_field(one, one, u1, ph)), one, u1, ph); d = torch.stack(m.g(psi), -1) + m.out; y = torch.sqrt((d ** 2).sum(-1)); rr = torch.sqrt(y * y + 4 * y); WQ = 0.5 * (y + 2) * rr - 2 * torch.log((y + 2 + rr) / 2) - y * y / 2; g = torch.autograd.grad(2 * WQ.sum(), ph)[0]; eta_s = -inv(g / 4)
        R3 = curv(m, z); psi_m = inv(R3 / 4); rel = lambda a, b: float((c0(a) - c0(b)).norm() / c0(b).norm()); e = dict(phi=rel(q[14], phi_s), eta=rel(eta, eta_s), lapse=rel(lnN, newt + eta_s), cold=rel(lnN - eta * m.sc, newt), slip=rel(psi_m, lnN)); ers.append(e); rat = float((c0(eta_s) * c0(newt)).sum() / (c0(newt) ** 2).sum())
        P(f"   box 1/{kap:g} of the horizon (residual {r:.0e}): relative differences, phi {e['phi']:.1e}, law's field eta {e['eta']:.1e}, lapse felt by ordinary matter against Newton + eta {e['lapse']:.1e}, lapse felt by cold against Newton alone {e['cold']:.1e}, Psi against Phi {e['slip']:.1e}   (eta over Newton's potential: {rat:.2f})"); tell(f"kap {kap:g}", m, z)
        if r > 1e-8: BAD.append("residual")
    last = ers[-1]; keys = ("phi", "eta", "lapse", "cold", "slip"); check("Z1_static_limit", all(last[k] < 0.01 and last[k] < ers[0][k] for k in keys), "every difference below 1 per cent in the smallest box and falling with the box: " + ", ".join(f"{k} {ers[0][k]:.1e} -> {last[k]:.1e}" for k in keys))
if PART == "lapse":
    P("\n== H2e: the equation that fixes the lapse is linear in N; with the filter and key in, is its matrix one-signed, and is N > 0?")
    ok = []; m = MK(3, key="off", xi=15.0, uni=(0.25, 0.7)); z = m.rest(con=0.0); z.reshape(NF, -1)[14] = 0; z.reshape(NF, -1)[16] *= 1.4; c, J = m.jac(z); q = z.reshape(NF, -1); e_ = float(q[13][0]); H_, sq_, tr_, p_, _, K_ = m.ham(z); T_ = float((2 / 3 * p_ * K_ + 2 / 3 * K_ ** 2 + m.xi * K_ ** m.pw * q[13] ** 2)[0]); Zn = float((J[4 * m.V:5 * m.V, 12 * m.V:13 * m.V] + 0.5 * torch.diag(c[:m.V])).sum(1)[0]); Zh = -T_ - m.lam + 0.5 * float(q[16][0]) + 0.5 * float(q[18][0]) * math.exp(-e_)
    check("lapse_sign", abs(Zn / Zh - 1) < 1e-9 and abs(float(c[0])) > 1e-3, f"known answer, uniform universe with 40 per cent too much ordinary matter (constraint off by {float(c[0]):+.3f}): zeroth-order term {Zn:.9f}, by hand -T - 2 Lambda + half the density {Zh:.9f}")
    for tag, n, kw, dp in (("5x5, box of horizon size", 5, dict(Xc=0.35), False), ("7x7, box of horizon size", 7, dict(Xc=0.35), False), ("5x5, long filter", 5, dict(Xc=0.35, lo=0.3, hi=1.2), False), ("5x5, kap 20, on shell", 5, dict(kap=20., xi=15., uni=(0.25, 0.7), Xc=2.2e-3, outer=(2e-3, 8e-4, 0.0)), True)):
        res = []
        for key in ("live", "off"):
            m = MK(n, key=key, **kw); z = m.start(amp=0.4) if not dp else m.settle(m.rest(con=0.4, v=0.03), vel=0.3)[0]; V = m.V; zz, h, pi = m.mats(z); sq = torch.sqrt(torch.linalg.det(h)); tr = torch.einsum("aij,aij->a", h, pi); fix = (m.q0 * sq - tr)[:, None, None] * torch.linalg.inv(h) / 3; z1 = zz.clone()
            for q_, (i_, j_) in enumerate(IDX): z1[6 + q_] += fix[:, i_, j_] * (2 if i_ != j_ else 1)
            c, J = m.jac(z1.reshape(-1)); eta = z1[F["eta"]]; A = J[4 * V:5 * V, 12 * V:13 * V]; B = J[0:V, 12 * V:13 * V]; HN = c[:V]; M = A + 0.5 * torch.diag(HN)           # chi + N H_N / 2 : takes the curvature out and leaves an elliptic operator on n = N exp(-eta)
            M = M * torch.exp(eta)[None, :]; ev = np.linalg.eigvals(M.numpy()); src = m.qd * sq; N_ = torch.linalg.solve(M, src) * torch.exp(eta); res.append((ev.real.min(), ev.real.max(), abs(ev.imag).max(), float(N_.min()), float(N_.max())))
        a, b = res; one = a[0] * a[1] > 0; ok.append(one and a[3] * a[4] > 0); P(f"   {tag}: eigenvalues with the filter {a[0]:+.3g} to {a[1]:+.3g} (imaginary part at most {a[2]:.1e}), without {b[0]:+.3g} to {b[1]:+.3g}; solution of one sign: {'yes' if a[3] * a[4] > 0 else 'NO'}")
    check("H2e_lapse", all(ok), "one-signed, so one lapse, and it does not pass through zero")
P(f"checks failed: {BAD}"); open(os.path.join(HERE, f"ttg1_lattice_{PART}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

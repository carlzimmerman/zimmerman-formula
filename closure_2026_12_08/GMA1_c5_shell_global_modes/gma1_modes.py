"""GMA1 modes: C5's linear spectrum across the screened transition shell of a 1 Msun point mass (criteria sections 2-5).

Per (footing, eps, l, N_w, delta, variant) cell:
  H_l  = (1/2) delta^2 int S(K) W_Q(|grad chi|) d^3x  on dchi = f(r) P_l   (kinetic form of xi-dot, mu_K = 0)
  V_l  = int rho~ |grad xi|^2 d^3x,  rho~ = -(1/2) delta W/delta chi at chi = Phi_N (the clock's charge, K Pi)
  L_l  = (1/2) int |grad f P_l|^2 x 2 ... (reference positive form, same angular weight as H at S = 1)
  modes V x = omega^2 (H + delta w0s L) x.
variant: 'C5' (the action), 'K1' (S = 1 everywhere), 'K2' (S = 1 + planted -2 w0 |grad dchi|^2 band in H),
         'MUT' (every S'-proportional term sign-flipped, in H and in rho~).
Checkpoints one JSON per cell in parts/; SIGTERM exits cleanly between cells; a rerun skips finished cells.
Usage: nice -n 15 python3 gma1_modes.py [--only-fast]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, math, signal, time
import numpy as np
import scipy.sparse as sps
import scipy.linalg as sla
from numpy.polynomial import legendre as Lg

HERE = os.path.dirname(os.path.abspath(__file__))
PARTS = os.path.join(HERE, 'parts'); os.makedirs(PARTS, exist_ok=True)
G, MS = 6.6743e-11, 1.98892e30
GM = G * MS
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
TIN = {'canonical': 3.65e-26, 'alt': 2.982e-26}
YR = 3.15576e7
STOP = {'flag': False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__('flag', True))


def nu(y):
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def W_over_a0sq(y):
    q = np.sqrt(y * y + 4 * y)
    return -y * y / 2 + (y + 2) * q / 2 - 2 * np.log((y + 2 + q) / 2)


def step(u):
    """s, s', s'' of the frozen step at u (array), stable logistic form; s = 1 for u <= 0, 0 for u >= 1."""
    u = np.asarray(u, float)
    s = np.where(u <= 0, 1.0, 0.0); s1 = np.zeros_like(u); s2 = np.zeros_like(u)
    m = (u > 0) & (u < 1)
    uu = u[m]
    ph = 1 / (1 - uu) - 1 / uu
    ph1 = 1 / (1 - uu)**2 + 1 / uu**2
    ph2 = 2 / (1 - uu)**3 - 2 / uu**3
    phc = np.clip(ph, -700, 700)
    sv = 1 / (1 + np.exp(phc))
    q = 0.25 / np.cosh(phc / 2)**2            # s (1 - s)
    d1 = -q * ph1
    d2 = -d1 * (1 - 2 * sv) * ph1 - q * ph2
    s[m] = sv; s1[m] = d1; s2[m] = d2
    return s, s1, s2


def geometry(foot, eps):
    Ts = TIN[foot]
    rs = (2 * GM / Ts)**(1 / 3)
    rin = (2 * GM / (Ts * (1 + eps)))**(1 / 3)
    W = rs - rin
    return Ts, rs, rin, W


def background(foot, eps, r, variant):
    """Per-node coefficient data: S, S', S'' (in K), W, W', W'', g, Kbar, w0, rho~ (s^-2)."""
    a0 = A0[foot]; Ts, rs, rin, Wd = geometry(foot, eps)
    g = GM / r**2; y = g / a0; n = nu(y)
    Wv = a0**2 * W_over_a0sq(y)
    W1 = 2 * g * (n - 1)
    # W'' = 2 (d(y nu)/dy - 1); d(y nu)/dy = 1/2 + (y/2 + 1)/sqrt(y^2 + 4y)
    W2 = 2 * (0.5 + (y / 2 + 1) / np.sqrt(y * y + 4 * y) - 1)
    Kb = 2 * GM / r**3
    if variant in ('K1', 'K2'):
        S = np.ones_like(r); S1 = np.zeros_like(r); S2 = np.zeros_like(r)
    else:
        uu = (Kb - Ts) / (eps * Ts)
        s, s1, s2 = step(uu)
        S = s; S1 = s1 / (eps * Ts); S2 = s2 / (eps * Ts)**2
        if variant == 'MUT':
            S1 = -S1
    # rho~ = (1/r^2) d/dr (r^2 S g (nu - 1)) - (1/2) dd M, M = m (delta - 3 rr), m = S' W / 3
    # analytic radial derivatives through d/dr = (dK/dr) d/dK and the y chain
    # use a fine auxiliary differentiation (complex-step free, 4th-order central) on the closed forms
    def Fr(rr):
        gg = GM / rr**2; yv = gg / a0
        if variant in ('K1', 'K2'):
            Sv = np.ones_like(rr); S1v = np.zeros_like(rr)
        else:
            uv = (2 * GM / rr**3 - Ts) / (eps * Ts)
            sv, s1v, _ = step(uv)
            Sv = sv; S1v = s1v / (eps * Ts)
            if variant == 'MUT':
                S1v = -S1v
        A = rr**2 * Sv * gg * (nu(yv) - 1)
        mv = S1v * a0**2 * W_over_a0sq(yv) / 3
        return A, mv
    h = 1e-4 * Wd
    A_m2, m_m2 = Fr(r - 2 * h); A_m1, m_m1 = Fr(r - h); A_0, m_0 = Fr(r); A_p1, m_p1 = Fr(r + h); A_p2, m_p2 = Fr(r + 2 * h)
    dA = (A_m2 - 8 * A_m1 + 8 * A_p1 - A_p2) / (12 * h)
    dm = (m_m2 - 8 * m_m1 + 8 * m_p1 - m_p2) / (12 * h)
    d2m = (-m_m2 + 16 * m_m1 - 30 * m_0 + 16 * m_p1 - m_p2) / (12 * h * h)
    ddM = -2 * d2m - 10 * dm / r - 6 * m_0 / r**2
    rho = dA / r**2 - 0.5 * ddM
    rho_S1 = dA / r**2                                   # the S W' part alone
    w0 = 0.5 * W2                                        # radial S = 1 stiffness per unit |grad|^2 (H/L units)
    return dict(S=S, S1=S1, S2=S2, W=Wv, W1=W1, W2=W2, g=g, K=Kb, w0=w0, rho=rho, rho_S1=rho_S1)


def angular(l, nq=24):
    x, wq = Lg.leggauss(nq)
    c = np.zeros(l + 1); c[l] = 1
    Pv = Lg.legval(x, c)
    dP = Lg.legval(x, Lg.legder(c)) if l >= 1 else np.zeros_like(x)
    d2P = Lg.legval(x, Lg.legder(c, 2)) if l >= 2 else np.zeros_like(x)
    sth = np.sqrt(1 - x * x)
    Pt = -sth * dP                      # dP/dtheta
    Ptt = -x * dP + (1 - x * x) * d2P   # d2P/dtheta2
    cotPt = -x * dP                     # cot(theta) dP/dtheta
    return x, wq, Pv, Pt, Ptt, cotPt


def coeff_matrices(bg, r, l, variant, eps_band=None):
    """C(r) (3x3 per node) such that (1/2) int d2F dOmega... returns Hc[node] with H = pi int r^2 v^T Hc v dr summed
    over angular quadrature, and Lc (reference) with L = 2 pi int r^2 v^T Lc v dr. v = (f, f', f'')."""
    x, wq, Pv, Pt, Ptt, cotPt = angular(l)
    N = len(r)
    Hc = np.zeros((N, 3, 3)); Lc = np.zeros((N, 3, 3)); Vc = np.zeros((N, 3, 3))
    for q in range(len(x)):
        # linear maps (per node) of v = (f, f', f'') to Y, Z components
        z0 = np.zeros(N); one = np.ones(N)
        yrr = np.stack([z0, z0, Pv[q] * one], 1)
        yrt = np.stack([-Pt[q] / r**2, Pt[q] / r, z0], 1)
        ytt = np.stack([Ptt[q] / r**2, Pv[q] / r, z0], 1)
        ypp = np.stack([cotPt[q] / r**2, Pv[q] / r, z0], 1)
        zr = np.stack([z0, Pv[q] * one, z0], 1)
        zt = np.stack([Pt[q] / r, z0, z0], 1)
        kv = (-2 * yrr + ytt + ypp) / 3
        tv = yrr + ytt + ypp
        outer = lambda a, b: a[:, :, None] * b[:, None, :]
        YY = outer(yrr, yrr) + outer(ytt, ytt) + outer(ypp, ypp) + 2 * outer(yrt, yrt)
        YTF = YY - outer(tv, tv) / 3
        Kb = bg['K'][:, None, None]
        d2K = (2 / 3) * YTF / Kb - outer(kv, kv) / Kb
        dWv = bg['W1'][:, None] * zr
        d2W = bg['W2'][:, None, None] * outer(zr, zr) + (bg['W1'] / bg['g'])[:, None, None] * outer(zt, zt)
        S, S1, S2, Wv = (bg[k][:, None, None] for k in ('S', 'S1', 'S2', 'W'))
        C = S2 * Wv * outer(kv, kv) + S1 * Wv * d2K + S1[:, :, :] * (outer(kv, dWv) + outer(dWv, kv)) + S * d2W
        if variant == 'K2':
            band = eps_band[:, None, None]
            C = C - 4 * bg['w0'][:, None, None] * band * (outer(zr, zr) + outer(zt, zt))
        G2 = outer(zr, zr) + outer(zt, zt)
        Hc += wq[q] * C
        Lc += wq[q] * G2
        Vc += wq[q] * bg['rho'][:, None, None] * G2
    return Hc, Lc, Vc


def fd_mats(r):
    """Uniform grid: D1, D2 (second order, one-sided at the ends)."""
    N = len(r); h = r[1] - r[0]
    D1 = sps.lil_matrix((N, N)); D2 = sps.lil_matrix((N, N))
    for i in range(1, N - 1):
        D1[i, i - 1] = -0.5 / h; D1[i, i + 1] = 0.5 / h
        D2[i, i - 1] = 1 / h**2; D2[i, i] = -2 / h**2; D2[i, i + 1] = 1 / h**2
    D1[0, 0] = -1.5 / h; D1[0, 1] = 2 / h; D1[0, 2] = -0.5 / h
    D1[N - 1, N - 1] = 1.5 / h; D1[N - 1, N - 2] = -2 / h; D1[N - 1, N - 3] = 0.5 / h
    D2[0, 0] = 2 / h**2; D2[0, 1] = -5 / h**2; D2[0, 2] = 4 / h**2; D2[0, 3] = -1 / h**2
    D2[N - 1, N - 1] = 2 / h**2; D2[N - 1, N - 2] = -5 / h**2; D2[N - 1, N - 3] = 4 / h**2; D2[N - 1, N - 4] = -1 / h**2
    return sps.identity(N, format='csr'), D1.tocsr(), D2.tocsr()


def assemble(Cnode, r, ops, pref):
    wts = np.full(len(r), r[1] - r[0]); wts[0] *= 0.5; wts[-1] *= 0.5
    M = None
    for i in range(3):
        for j in range(3):
            d = pref * wts * r**2 * Cnode[:, i, j]
            if not np.any(d):
                continue
            term = ops[i].T @ sps.diags(d) @ ops[j]
            M = term if M is None else M + term
    M = (M + M.T) / 2
    return M


def build(foot, eps, l, Nw, variant):
    Ts, rs, rin, Wd = geometry(foot, eps)
    rout = rs + 10 * Wd
    N = int(round(11 * Nw * (rout - rin) / (11 * Wd))) + 1
    r = np.linspace(rin, rout, N)
    bg = background(foot, eps, r, variant)
    band = np.exp(-0.5 * ((r - rs) / (0.5 * Wd))**2) if variant == 'K2' else None
    Hc, Lc, Vc = coeff_matrices(bg, r, l, variant, band)
    ops = fd_mats(r)
    H = assemble(Hc, r, ops, math.pi)
    L = assemble(Lc, r, ops, 2 * math.pi)            # L = int |grad dchi|^2: at S = 1, H/L = w0 radially
    V = assemble(Vc, r, ops, 2 * math.pi)
    keep = np.arange(N - 1)                          # Dirichlet at r_out (decaying); natural at r_in
    H = H.tocsr()[keep][:, keep].toarray(); L = L.tocsr()[keep][:, keep].toarray(); V = V.tocsr()[keep][:, keep].toarray()
    return dict(r=r[keep], H=H, L=L, V=V, bg=bg, rs=rs, rin=rin, W=Wd, Ts=Ts)


def trial_quotient(B, foot, eps, center_u=0.25, sig_w=0.05):
    Ts = B['Ts']
    rc = (2 * GM / (Ts * (1 + eps * center_u)))**(1 / 3)
    f = np.exp(-0.5 * ((B['r'] - rc) / (sig_w * B['W']))**2)
    return float(f @ B['H'] @ f / (f @ B['L'] @ f)), rc


def run_cell(foot, eps, l, Nw, variant, deltas=(1e-6, 1e-8, 1e-10)):
    tag = f"{variant}_{foot}_e{eps}_l{l}_N{Nw}"
    fn = os.path.join(PARTS, tag + '.json')
    if os.path.exists(fn):
        return json.load(open(fn))
    t0 = time.time()
    B = build(foot, eps, l, Nw, variant)
    H, L, V = B['H'], B['L'], B['V']
    w0s = float(0.5 * (2 * (0.5 + (GM / B['rs']**2 / A0[foot] / 2 + 1) /
                             math.sqrt((GM / B['rs']**2 / A0[foot])**2 + 4 * GM / B['rs']**2 / A0[foot]) - 1)))
    RT, rc = trial_quotient(B, foot, eps)
    # trial quotient at u = 0.75 too (information: the S'' > 0 half)
    RT75, _ = trial_quotient(B, foot, eps, center_u=0.75)
    # inertia of H against L (symmetric-definite: L > 0 with the Dirichlet end)
    bvals = sla.eigh(H, L, eigvals_only=True)
    nneg = int(np.sum(bvals < -1e-9 * w0s)); bmin = float(bvals.min())
    nband = int(np.sum((bvals > -1) & (bvals < -1e-9 * w0s)))      # decoupling-limit negative directions (I1)
    # V inertia
    vv = sla.eigh(V, L, eigvals_only=True)
    vneg = int(np.sum(vv < -1e-12 * abs(vv).max()))
    growth = {}
    for dl in deltas:
        Hr = H + dl * w0s * L
        ev = sla.eig(V, Hr, right=False)
        ev = ev[np.isfinite(ev)]
        sq = np.sqrt(ev.astype(complex))
        Gam = float(np.max(np.abs(sq.imag))) if len(sq) else 0.0
        om2_min = float(np.min(ev.real)) if len(ev) else 0.0
        ncomplex = int(np.sum(np.abs(ev.imag) > 1e-8 * np.abs(ev).max()))
        growth[str(dl)] = dict(Gamma_max=Gam, omega2_min_real=om2_min, n_complex=ncomplex,
                               n_growing=int(np.sum(np.abs(sq.imag) > 1e-6 * max(Gam, 1e-300))))
        if STOP['flag']:
            break
    # S = 1 reference frequency at r_s: sqrt(rho~ / w0)
    i_rs = int(np.argmin(np.abs(B['r'] - B['rs'])))
    out = dict(tag=tag, foot=foot, eps=eps, l=l, Nw=Nw, variant=variant, N=len(B['r']),
               r_s=B['rs'], r_in=B['rin'], width=B['W'], w0_rs=w0s, R_T=RT, R_T_u075=RT75, r_trial=rc,
               n_neg_HL=nneg, b_min=bmin, n_band_dec=nband, V_n_neg=vneg,
               rho_rs=float(B['bg']['rho'][i_rs]), rho_S1_rs=float(B['bg']['rho_S1'][i_rs]),
               rho_max_abs=float(np.max(np.abs(B['bg']['rho']))), growth=growth, secs=time.time() - t0)
    if not STOP['flag']:
        json.dump(out, open(fn, 'w'), indent=1)
    return out


def main():
    fast = '--only-fast' in sys.argv
    cells = []
    for variant in ('C5', 'MUT', 'K1', 'K2'):
        for foot in ('canonical', 'alt'):
            for eps in (0.1, 0.3, 1.0, 3.0):
                for l in (0, 1, 2, 3):
                    for Nw in (100, 200):
                        if variant in ('K1', 'K2') and (eps != 0.1 and eps != 3.0):
                            continue
                        if variant in ('K1', 'K2') and Nw == 200 and l != 0:
                            continue
                        cells.append((foot, eps, l, Nw, variant))
    cells.append(('canonical', 0.1, 0, 400, 'C5'))
    if fast:
        cells = [c for c in cells if c[3] == 100]
    for c in cells:
        if STOP['flag']:
            print("SIGTERM: stopping between cells"); return
        o = run_cell(*c, deltas=(1e-6, 1e-8, 1e-10) if c[4] == 'C5' else (1e-8,))
        g = o['growth'].get('1e-08', {})
        print(f"{o['tag']:32s} N {o['N']:5d} R_T {o['R_T']:+.3e} nneg {o['n_neg_HL']:5d} bmin {o['b_min']:+.2e} "
              f"band {o['n_band_dec']:4d} Vneg {o['V_n_neg']:4d} Gam {g.get('Gamma_max', float('nan')):.3e} "
              f"({o['secs']:.0f}s)", flush=True)


if __name__ == '__main__':
    main()

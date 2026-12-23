"""Second hand, FRB1: the whole round galaxy in shells. The held charge as independent oscillators.

usage: sh_shells.py check [PLANTED] | instep | orbit <gal> <footing> [N] [steps] [Lmax]
Q = (4 pi G delta rho_tau) x shell volume.  S_K xi = -Q, S_1 dphi = -(Q + C), Q'' = -S_r [ (S_K^-1 - S_1^-1) Q - S_1^-1 C ].
"""
import sys
import numpy as np
from scipy.linalg import eigh, cholesky, solve_triangular, solve
from scipy.special import sph_harm
from sh_galaxy import Galaxy, G, GYR
from sh_local_functions import Bfun

np.seterr(all='ignore')          # the Mac's matrix library raises empty warnings
PLANTED = 'PLANTED' in sys.argv


class Shells:
    def __init__(self, gal, N=260, rin=0.02, rout=40.0, muK=0.0):
        self.g, self.N = gal, N
        self.lr = np.linspace(np.log(rin * gal.Re), np.log(rout * gal.Re), N)
        self.h = self.lr[1] - self.lr[0]
        self.r = np.exp(self.lr)
        self.rf = np.exp(self.lr[:-1] + self.h / 2)
        self.w = self.r ** 3 * self.h
        x, xf = gal.x(self.r), gal.x(self.rf)
        self.Kr_f = 1 / (1 + xf) ** 2
        self.Kt = 1 / (1 + x)
        self.Kr_out = 1 / (1 + x[-1]) ** 2
        self.Kr_in = 1 / (1 + x[0]) ** 2
        if PLANTED:                                    # the second-derivative term of the clock forgotten
            self.Kr_f = 1 / (1 + xf); self.Kr_out = self.Kt[-1]; self.Kr_in = self.Kt[0]
        self.Q0 = gal.q_e(self.r)
        self.Q0f = gal.q_e(self.rf)
        self.muK = muK

    def S(self, l, Xf, Xt, Xin, Xout, mass=0.0, open_end=True):
        f = self.rf ** 2 * Xf / (self.r[1:] - self.r[:-1])
        d = l * (l + 1) * Xt * self.w / self.r ** 2 + mass * self.w
        d[:-1] += f
        d[1:] += f
        d[0] += l * self.r[0] * Xin
        if open_end:
            d[-1] += (l + 1) * self.r[-1] * Xout
        return np.diag(d) - np.diag(f, 1) - np.diag(f, -1)

    def S1(self, l):
        o = np.ones(self.N)
        return self.S(l, o[1:], o, 1, 1)

    def SK(self, l):
        return self.S(l, self.Kr_f, self.Kt, self.Kr_in, self.Kr_out, self.muK ** 2)

    def Sr(self, l, Qf=None, Qn=None):
        Qf = self.Q0f if Qf is None else Qf
        Qn = self.Q0 if Qn is None else Qn
        return self.S(l, Qf, Qn, Qn[0], 0.0, open_end=False)

    def modes(self, l, clock=True, selfpull=True, Qf=None, Qn=None):
        """omega_n^2 and drive table T[n, node]: p_n'' = -w2 p_n + T[n, node] C_node; charge potential = -T^T p."""
        S1i = np.linalg.inv(self.S1(l))
        L = cholesky(self.Sr(l, Qf, Qn), lower=True)
        C = np.zeros_like(S1i)
        if clock:
            C += np.linalg.inv(self.SK(l))
        if selfpull:
            C -= S1i
        w2, U = eigh(L.T @ (0.5 * (C + C.T)) @ L)
        return w2, U.T @ L.T @ S1i, L @ U

    def node(self, r):
        u = (np.log(r) - self.lr[0]) / self.h
        i = np.clip(np.floor(u).astype(int), 0, self.N - 2)
        return i, u - i


def pairs(L, l0=1):
    return [(l, [m for m in range(0, l + 1) if (l + m) % 2 == 0]) for l in range(l0, L + 1)]


def Y0(l, m):
    return float(np.real(sph_harm(m, l, 0.0, np.pi / 2)))


def instep(sh, r, L, eta=0.05):
    """per l: static (m != 0), in-step and out-of-step part of the pull potential at the cluster, and m = 0 static."""
    Om = float(sh.g.V(r)) / r
    i, f = sh.node(r)
    out = []
    for l, ms in pairs(L):
        w2, T, _ = sh.modes(l)
        D2 = ((1 - f) * T[:, i] + f * T[:, i + 1]) ** 2
        st0 = sum(Y0(l, 0) ** 2 * np.sum(D2 / w2) for m in ms if m == 0)
        st = sum(2 * Y0(l, m) ** 2 * np.sum(D2 / w2) for m in ms if m)
        res = {m: np.sum(D2 / (w2 - (m * Om * (1 + 1j * eta)) ** 2)) / np.sum(D2 / w2) for m in ms if m}
        dyn = sum(2 * Y0(l, m) ** 2 * np.sum(D2 / w2) * res[m] for m in ms if m)
        tq = sum(2 * m * Y0(l, m) ** 2 * np.sum(D2 / w2) * res[m].imag for m in ms if m)
        out.append((l, st, dyn, st0, res, tq))
    return Om, out


def path(gal, ra, rp, norb, nst):
    """orbit between ra and rp in the full pull (circle if equal); returns t, r, phi, radial period."""
    if abs(ra - rp) < 1e-9:
        Om = float(gal.V(ra)) / ra
        T = 2 * np.pi / Om
        t = np.arange(norb * nst + 1) * T / nst
        return t, np.full_like(t, ra), Om * t, T
    lr = np.linspace(np.log(0.5 * rp), np.log(2 * ra), 3000)
    gg = gal.g(np.exp(lr))
    Phi = np.concatenate([[0], np.cumsum(0.5 * (gg[1:] * np.exp(lr[1:]) + gg[:-1] * np.exp(lr[:-1])) * np.diff(lr))])
    P = lambda r: np.interp(np.log(r), lr, Phi)
    J2 = 2 * (P(ra) - P(rp)) / (1 / rp ** 2 - 1 / ra ** 2)
    J = np.sqrt(J2)
    acc = lambda r: J2 / r ** 3 - np.interp(np.log(r), lr, gg)
    # radial period by a fine first integration
    def run(dt, n):
        r, v, ph = ra, 0.0, 0.0
        R, F = [r], [0.0]
        for _ in range(n):
            k1r, k1v, k1p = v, acc(r), J / r ** 2
            r2 = r + dt / 2 * k1r; k2r, k2v, k2p = v + dt / 2 * k1v, acc(r2), J / r2 ** 2
            r3 = r + dt / 2 * k2r; k3r, k3v, k3p = v + dt / 2 * k2v, acc(r3), J / r3 ** 2
            r4 = r + dt * k3r; k4r, k4v, k4p = v + dt * k3v, acc(r4), J / r4 ** 2
            r += dt / 6 * (k1r + 2 * k2r + 2 * k3r + k4r)
            v += dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
            ph += dt / 6 * (k1p + 2 * k2p + 2 * k3p + k4p)
            R.append(r); F.append(ph)
        return np.array(R), np.array(F)
    T0 = 2 * np.pi * ra / float(gal.V(ra))
    R, _ = run(T0 / 800, 1200)
    k = np.argmax(np.diff(np.sign(np.diff(R))) < 0) + 1
    d = np.diff(R)
    T = (k + d[k - 1] / (d[k - 1] - d[k]) - 0.5) * T0 / 800
    R, F = run(T / nst, norb * nst)
    return np.arange(norb * nst + 1) * T / nst, R, F, T


def drive(sh, t, r, ph, ramp, L, clock=True, selfpull=True, l0=1):
    """energy given to the charge (per 4 pi G, times G M^2 units later) against time, per l. Source mass 1/(4 pi G) x 4 pi G = 1."""
    dt = t[1] - t[0]
    amp = np.where(t < ramp, np.sin(0.5 * np.pi * np.minimum(t / max(ramp, 1e-30), 1)) ** 2, 1.0) if ramp > 0 else np.ones_like(t)
    i, f = sh.node(r)
    E = {}
    for l, ms in pairs(L, l0):
        w2, T, _ = sh.modes(l, clock, selfpull)
        m = np.array(ms)
        y = np.array([Y0(l, k) * (np.sqrt(2) if k else 1.0) for k in ms])
        w = np.sqrt(np.abs(w2)); osc = w2 > 1e-12 * np.max(np.abs(w2)) if clock else np.zeros_like(w2, bool)
        # second order splitting: exact free swing, kicks by the drive
        c = np.where(osc, np.cos(w * dt), 1.0); s = np.where(osc, np.sin(w * dt) / np.where(w > 0, w, 1), dt)
        ws = np.where(osc, w * np.sin(w * dt), 0.0)
        p = np.zeros((len(m), sh.N), complex); v = np.zeros_like(p)
        e = np.zeros(len(t))
        TT = T.T
        for j in range(len(t)):
            D = amp[j] * ((1 - f[j]) * TT[i[j]] + f[j] * TT[i[j] + 1])[None, :] * (y * np.exp(-1j * m * ph[j]))[:, None]
            v += 0.5 * dt * D
            e[j] = 0.5 * np.sum(np.abs(v) ** 2) + (0.5 * np.sum(np.abs(p) ** 2 * w2) if clock else 0.0)
            if j == len(t) - 1:
                break
            v += 0.5 * dt * D
            p, v = p * c + v * s, v * c - p * ws
        E[l] = e
    return E


def drive_all(sh, t, r, ph, ramp, L, l0=1, table=None):
    """the same as drive() for the held charge, all l together (a check on it, and faster). Returns {l: energy}."""
    dt = t[1] - t[0]
    amp = np.where(t < ramp, np.sin(0.5 * np.pi * np.minimum(t / max(ramp, 1e-30), 1)) ** 2, 1.0)
    i, f = sh.node(r)
    ls, ms = np.array([(l, m) for l, mm in pairs(L, l0) for m in mm]).T
    mo = table if table is not None else {l: sh.modes(l)[:2] for l in range(l0, L + 1)}
    W2 = np.array([mo[l][0] for l in range(l0, L + 1)])[ls - l0]
    TT = np.array([mo[l][1].T for l in range(l0, L + 1)])          # l, node, mode
    y = np.array([Y0(l, m) * (np.sqrt(2) if m else 1.0) for l, m in zip(ls, ms)])
    w = np.sqrt(W2); c, s = np.cos(w * dt), np.sin(w * dt) / w; ws = w * np.sin(w * dt)
    p = np.zeros(W2.shape, complex); v = np.zeros_like(p)
    e = np.zeros((len(ls), len(t)))
    for j in range(len(t)):
        row = amp[j] * ((1 - f[j]) * TT[:, i[j]] + f[j] * TT[:, i[j] + 1])
        D = row[ls - l0] * (y * np.exp(-1j * ms * ph[j]))[:, None]
        v += 0.5 * dt * D
        e[:, j] = 0.5 * (np.sum(v.real ** 2 + v.imag ** 2, 1) + np.sum((p.real ** 2 + p.imag ** 2) * W2, 1))
        v += 0.5 * dt * D
        p, v = p * c + v * s, v * c - p * ws
    return {l: e[ls == l].sum(0) for l in range(l0, L + 1)}


def check():
    g = Galaxy('A', 'canonical')
    sh = Shells(g)
    print('PLANTED error: K_r set equal to K_t' if PLANTED else 'CHECKS', ' galaxy A canonical, N', sh.N)
    ok = True
    r = 1.9
    print(' curve: V(Re)', round(float(g.V(r)), 3), ' (g^2/(a0+g) - gN)/gN', f'{float(g.g(r)**2/(g.a0+g.g(r))/g.gN(r)-1):.1e}',
          ' mass inside of projected half light norm', round(g.norm, 5))
    # S1: static answer of the charge = the law's own linear equation, solved directly
    worst = 0
    for l in (1, 2, 5, 12):
        w2, T, R = sh.modes(l)
        i, f = sh.node(np.array([r]))
        C = np.zeros(sh.N); C[i[0]] = 1 - f[0]; C[i[0] + 1] = f[0]
        Q = R @ ((T @ C) / w2)
        x_, xf = g.x(sh.r), g.x(sh.rf)                 # the law: div( mu gradphi )=source, mu_t = x/(1+x), mu_r = x(2+x)/(1+x)^2
        Slaw = sh.S(l, xf * (2 + xf) / (1 + xf) ** 2, x_ / (1 + x_), x_[0] * (2 + x_[0]) / (1 + x_[0]) ** 2, x_[-1] * (2 + x_[-1]) / (1 + x_[-1]) ** 2)
        phi = -np.linalg.solve(Slaw, C)
        Qlaw = -sh.S1(l) @ phi - C
        d = np.max(np.abs(np.cumsum(Q - Qlaw))) / np.max(np.abs(np.cumsum(np.abs(Qlaw))))
        worst = max(worst, d)
    print(f' S1 static limit = the law, l 1 2 5 12: worst difference {worst:.1e}', 'PASS' if worst < 1e-6 else 'FAIL'); ok &= worst < 1e-6
    # S2: shift of the stars
    w2, T, R = sh.modes(1)
    eps = 1e-3
    rb = 4 * np.pi * G * (g.rho_b(sh.r * np.exp(eps)) - g.rho_b(sh.r * np.exp(-eps))) / (2 * eps * sh.r)
    re = (g.q_e(sh.r * np.exp(eps)) - g.q_e(sh.r * np.exp(-eps))) / (2 * eps * sh.r)
    Q = R @ ((T @ (rb * sh.w)) / w2)
    k = (sh.r > 0.2 * g.Re) & (sh.r < 5 * g.Re)
    d = np.sqrt(np.sum((Q[k] - (re * sh.w)[k]) ** 2) / np.sum((re * sh.w)[k] ** 2))
    print(f' S2 stars shifted, charge shifts along (l = 1, 0.2 to 5 Re): rms difference {d:.4f}', 'PASS' if d < 0.02 else 'FAIL'); ok &= d < 0.02
    # S3: no push from the clock; uniform ball: omega^2 = -4 pi G rho inside, and -4 pi G rho l/(2l+1) for the surface wave
    # the edge sits half a shell off on a grid, a first-order fault: two grids, extrapolated to zero shell width
    for l in (1, 2, 4):
        surf = []
        for N in (260, 519):
            s3 = Shells(g, N)
            a = s3.rf[np.searchsorted(s3.rf, 3.0)] * 0.9999
            Qn = np.where(s3.r < a, 1.0, 1e-9); Qf = np.where(s3.rf < a, 1.0, 1e-9)
            w2 = s3.modes(l, clock=False, Qf=Qf, Qn=Qn)[0]
            big = w2[w2 < -1e-3]
            surf.append(big[np.argmin(np.abs(big + l / (2 * l + 1)))])
        bulk = np.median(big); lim = 2 * surf[1] - surf[0]
        good = abs(bulk + 1) < 0.02 and abs(lim / (l / (2 * l + 1)) + 1) < 0.02
        print(f' S3 no clock, uniform cold ball, l {l}: bulk {bulk:.4f} (-1), surface {surf[0]:.4f}, {surf[1]:.4f} -> {lim:.4f} ({-l/(2*l+1):.4f})', 'PASS' if good else 'FAIL'); ok &= good
    # the same limit from the action: stiff clock
    st = Shells(g, muK=1e6)
    w2 = st.modes(3)[0]
    w2f = sh.modes(3, clock=False)[0]
    d = np.max(np.abs(w2 - w2f)) / np.max(np.abs(w2f))
    print(f'    stiff clock (mu_K 1e9 per Mpc) against no clock at all, all l = 3 rates: {d:.1e}', 'PASS' if d < 1e-3 else 'FAIL', ' all unstable:', bool(np.all(w2 < 1e-9)))
    ok &= d < 1e-3
    # S4: free cold matter at rest, cluster crossing on a straight line, doubling Lmax adds ln 2
    V, b = 25.0, 0.8 * g.Re
    s = np.linspace(-25, 25, 6001); rr = np.sqrt(s * s + b * b); ph = np.arctan2(s, b)
    E = drive(sh, s / V, rr, ph, 0, 16, clock=False, selfpull=False)
    c8 = sum(E[l][-1] for l in range(1, 9)); c16 = sum(E[l][-1] for l in range(1, 17))
    w = np.interp(s, s, g.q_e(rr))
    unit = np.trapz(w, s) / V ** 2 / (4 * np.pi)       # = 4 pi G^2 M^2 rho /V^2 ds in these units (4 pi G M = 1, energy x 4 pi G)
    print(f' S4 free cold matter, straight line: energy(L16) - energy(L8) over 4 pi G^2 M^2 rho ln2/V: {(c16-c8)/unit/np.log(2):.3f}'
          f'   ln Lambda at L16: {c16/unit:.2f}', 'PASS' if abs((c16 - c8) / unit / np.log(2) - 1) < 0.15 else 'FAIL')
    ok &= abs((c16 - c8) / unit / np.log(2) - 1) < 0.15
    neg = min(sh.modes(l)[0].min() for l in (1, 2, 6))
    print(f' smallest omega^2 of the held charge (l 1 2 6): {neg:.3e}  (no growing swing)', 'PASS' if neg > 0 else 'FAIL'); ok &= neg > 0
    print('ALL PASS' if ok else 'NOT ALL PASS')
    sys.exit(0 if ok else 1)


def table_instep():
    for foot in ('canonical', 'alt'):
        print('FOOTING', foot, '  in-step answer of the charge, whole galaxy, circular orbit, eta 0.05')
        print(' gal r/Re   l=1,m=1  l=2,m=2  l=3,m=3 l=3,m=1  | all l,m not 0, up to L = 4 / 8 / 16 | from l = 2, L = 16 | eta .02 / .1 | share of m = 0 | largest w_n/Om (l 2)')
        for name in ('A', 'C', 'B'):
            g = Galaxy(name, foot)
            sh = Shells(g)
            for f in (0.5, 1.0, 2.0):
                Om, o = instep(sh, f * g.Re, 16)
                R = lambda a, b, oo=o: sum(q[2].real for q in oo if a <= q[0] <= b) / sum(q[1] for q in oo if a <= q[0] <= b)
                e1 = R(1, 16, instep(sh, f * g.Re, 16, 0.02)[1]); e2 = R(1, 16, instep(sh, f * g.Re, 16, 0.1)[1])
                z = sum(q[3] for q in o) / sum(q[3] + q[1] for q in o)
                w2 = sh.modes(2)[0]
                print(f'  {name}  {f:3.1f}   {o[0][4][1].real:7.3f}  {o[1][4][2].real:7.3f}  {o[2][4][3].real:7.3f} {o[2][4][1].real:7.3f}  |  {R(1,4):7.3f} {R(1,8):7.3f} {R(1,16):7.3f}  |  {R(2,16):7.3f}  | {e1:7.3f} {e2:7.3f} |  {z:5.3f}  | {np.sqrt(w2.max())/Om:6.3f}')
        print()
    g = Galaxy('A', 'canonical')
    for tag, sh in (('N 130', Shells(g, 130)), ('grid 0.01 to 80 Re', Shells(g, 340, 0.01, 80.0)), ('mu_K 3.5 per Mpc', Shells(g, muK=0.0035))):
        Om, o = instep(sh, g.Re, 16)
        print(f' A canonical 1 Re, {tag}: up to L 16 {sum(q[2].real for q in o)/sum(q[1] for q in o):7.3f}   l=1 {o[0][4][1].real:7.3f}  l=2,m=2 {o[1][4][2].real:7.3f}')


def halo_power(g, r, ph, t, lnL, Bon=True):
    """mean power lost to a cold halo with random speeds, units as drive()."""
    dt = t[1] - t[0]
    vr = np.gradient(r, dt); vt = r * np.gradient(ph, dt)
    V = np.sqrt(vr ** 2 + vt ** 2)
    rg = np.exp(np.linspace(np.log(r.min() * 0.98), np.log(r.max() * 1.02), 25))
    s = np.interp(r, rg, [float(g.sigma(q)) for q in rg])
    B = Bfun(V / np.sqrt(2) / s) if Bon else 1.0
    return np.mean(g.q_e(r) / (4 * np.pi) * lnL / V * B), V


def orbits(name, foot, N=260, nst=600, L=16, norb=10):
    g = Galaxy(name, foot)
    sh = Shells(g, N)
    fast = 'fast' in sys.argv
    tab = {l: sh.modes(l)[:2] for l in range(1, L + 1)} if fast else None
    print(f'GALAXY {name} {foot}  N {N} steps/orbit {nst} Lmax {L}; power given to the charge over power lost to a cold halo with random speeds (same inner cut, r/{L})')
    print('  r/Re  orbit      orbit 1     2 to 10    1 to 10  (from l=2, 1 to 10)   halo/cold-at-rest formula   t_fric charge 1..10, halo (Gyr, 1e6 Msun, r..bmin of the cluster)')
    for f in (0.5, 1.0, 2.0):
        rc = f * g.Re
        for kind, ra, rp in (('circle', rc, rc), ('3 to 1', 1.5 * rc, 0.5 * rc)):
            t, r, ph, T = path(g, ra, rp, norb + 1, nst)
            E = drive_all(sh, t, r, ph, T, L, table=tab) if fast else drive(sh, t, r, ph, T, L)
            e = sum(E.values()); e2 = sum(E[l] for l in E if l > 1)
            avg = lambda q, a: np.mean(q[max(0, a - nst // 4):a + nst // 4 + 1])
            lnL = np.log(L)
            Ph, V = halo_power(g, r[:-1], ph[:-1], t[:-1], lnL)
            Pc, _ = halo_power(g, r[:-1], ph[:-1], t[:-1], lnL, False)
            p1 = (e[2 * nst] - e[nst]) / T
            p2 = (e[-1] - e[2 * nst]) / (norb - 1) / T
            pa = e[-1] / (norb + 0.5) / T
            pb = e2[-1] / (norb + 0.5) / T
            # time in Gyr: kinetic energy scale V^2 over power; ln Lambda rescaled to the real cluster
            Mc = 1e6; v2 = np.mean(V ** 2)
            real = np.log(np.sqrt(np.mean(r ** 2)) / max(G * Mc / v2, 0.005)) / lnL
            conv = lambda P: v2 * Mc / ((4 * np.pi * G * Mc) ** 2 / (4 * np.pi * G) * max(P, 1e-30) * real) * GYR
            print(f'  {f:3.1f}  {kind}   {p1/Ph:8.3f}   {p2/Ph:8.3f}   {pa/Ph:8.3f}   {pb/Ph:8.3f}            {Ph/Pc:6.3f}                  {conv(pa):8.2f}  {conv(Ph):8.2f}', flush=True)


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'check':
        check()
    elif what == 'instep':
        table_instep()
    elif what == 'orbit':
        a = [int(q) for q in sys.argv[4:] if q.isdigit()]
        orbits(sys.argv[2], sys.argv[3], *a)

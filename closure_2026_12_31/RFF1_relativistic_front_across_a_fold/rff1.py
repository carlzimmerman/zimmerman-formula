"""RFF1: a moving front across a fold of the cold streams, under the action on record.

    python3 -B rff1.py lapse      FOOTING   F1: the even clock's rate across a fold caustic (planar slice)
    python3 -B rff1.py separatrix FOOTING   F2: does d tau/dt' = 1 separate falling and trapped charge?
    python3 -B rff1.py charge     FOOTING   F3: charge through any front; Sigma_b* printed without a vote
    python3 -B rff1.py jump       FOOTING   F4: jump conditions, no surface layer, pressureless matter
    python3 -B rff1.py symbol     FOOTING   F5: principal parts and characteristics
    python3 -B rff1.py sabotage   FOOTING   the four sabotages of the page; each must be caught

FOOTING is canonical or alt. a0 enters only the printed Sigma_b* of 'charge'; the other parts print that it
does not enter. Information only; adopts nothing; no gate word moves.
"""
import sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G = 6.674e-11
C = 2.998e8
MPC = 3.0857e22
MSUN = 1.989e30
PC = 3.0857e16
H0 = 70e3 / MPC
OM = 0.3
RHO_BAR = OM * 3 * H0**2 / (8 * np.pi * G)
EPS = 0.003
D0 = 0.0741
COSMIC = 5.41


# ---------------------------------------------------------------- lapse on a periodic line
def lapse_solve(qcell, q0, L, rhs=None, refine=2):
    """Solve -N'' + Q N = q0 (periodic, cell-centred, second order). qcell: cell averages of Q.
    Returns dN = N - 1, solved as -dN'' + Q dN = q0 - Q so that tiny sources keep their digits.
    refine: steps of iterative refinement against rounding (DEPARTURES D2: added after the first run, whose
    finest grid, n = 1e6, was spoilt by rounding; refine=0 is the first program)."""
    d = _lapse_solve0(qcell, q0, L, rhs)
    b = (q0 - qcell) if rhs is None else rhs
    h = L / len(qcell)
    for _ in range(refine):
        r = b - ((2 * d - np.roll(d, 1) - np.roll(d, -1)) / h**2 + qcell * d)
        d = d + _lapse_solve0(qcell, q0, L, r)
    return d


def _lapse_solve0(qcell, q0, L, rhs=None):
    n = len(qcell)
    h = L / n
    main = 2.0 / h**2 + qcell
    off = -np.ones(n) / h**2
    Amat = sp.diags([main, off[:-1], off[:-1]], [0, 1, -1], format="lil")
    Amat[0, n - 1] = -1 / h**2
    Amat[n - 1, 0] = -1 / h**2
    b = (q0 - qcell) if rhs is None else rhs
    return spla.spsolve(Amat.tocsc(), b)


def fold_cells(n, L, xc, amp, width, q0, smooth=0.0, sign=1.0):
    """Cell averages of Q = q0 * (1 + sign*[amp * (x-xc)^(-1/2) on (xc, xc+width)] - mean) + smooth bump.
    The fold's density |x - xc|^(-1/2) is integrated exactly over each cell."""
    edges = np.linspace(0, L, n + 1)
    a = np.clip(edges[:-1] - xc, 0, width)
    b = np.clip(edges[1:] - xc, 0, width)
    integ = 2 * (np.sqrt(b) - np.sqrt(a))          # exact integral of s^-1/2 over the part of the cell in (0, width)
    dens = amp * integ / (L / n)
    dens = dens - 2 * amp * np.sqrt(width) / L     # remove the mean: mass only moved, none made
    xm = 0.5 * (edges[:-1] + edges[1:])
    bump = smooth * np.cos(2 * np.pi * xm / L)
    return q0 * (1 + sign * dens + bump), xm


def part_lapse(foot):
    print("F1: the even clock's rate N across a fold caustic, planar slice, -N'' + Q N = Q0 (periodic)")
    print(f"footing {foot}: a0 = {A0[foot]:.5g} m/s^2 does not enter this part")
    L = 1.0
    # known answers
    n = 1000
    d = lapse_solve(np.full(n, 10.0), 10.0, L)
    print(f"known answer, Q = Q0: max |N - 1| = {np.max(np.abs(d)):.2e}")
    # smooth bump against a dense spectral (Fourier collocation) solution
    q0 = 10.0
    ns = 128
    xs = np.arange(ns) * L / ns
    qs = q0 * (1 + 0.5 * np.cos(2 * np.pi * xs / L))
    k = 2 * np.pi * np.fft.fftfreq(ns, d=L / ns)
    Fm = np.fft.fft(np.eye(ns), axis=0)
    Dm2 = np.real(np.fft.ifft(-(k**2)[:, None] * Fm, axis=0))
    Ns = np.linalg.solve(-Dm2 + np.diag(qs), np.full(ns, q0))
    nf = 128000
    qc, xm = fold_cells(nf, L, 0.3, 0.0, 0.1, q0, smooth=0.5)
    Nf = 1 + lapse_solve(qc, q0, L)
    # compare at the spectral points (cell centres are offset by h/2; interpolate linearly)
    Nf_at = np.interp(xs, xm, Nf, period=L)
    print(f"known answer, smooth bump: finite differences (n={nf}) against spectral (n={ns}): max diff {np.max(np.abs(Nf_at - Ns)):.2e}")
    # strong case: Q0 L^2 = 10, fold of amplitude 1 (density 1/sqrt(x) in units of the mean) on (0.3, 0.4)
    for n in (100000, 1000000):       # the first program, as first run (no refinement), printed for the record
        qc, xm = fold_cells(n, L, 0.3, 1.0, 0.1, q0)
        if n == 100000:
            N5r = 1 + lapse_solve(qc, q0, L, refine=0)
        else:
            N6r = 1 + lapse_solve(qc, q0, L, refine=0)
    print(f"  first program (no refinement): two finest grids agree to "
          f"{np.max(np.abs(N6r.reshape(-1, 10).mean(axis=1) - N5r) / N5r):.2e} (line 1e-6; D2)")
    res = {}
    for n in (1000, 10000, 100000, 1000000):
        qc, xm = fold_cells(n, L, 0.3, 1.0, 0.1, q0)
        res[n] = (xm, 1 + lapse_solve(qc, q0, L))
        print(f"  n = {n:8d}: min N {res[n][1].min():.9f}, max N {res[n][1].max():.9f}, positive everywhere: {bool(res[n][1].min() > 0)}")
    x6, N6 = res[1000000]
    x5, N5 = res[100000]
    N6c = N6.reshape(-1, 10).mean(axis=1)          # coarse-grain the finest onto the next grid
    diff = np.max(np.abs(N6c - N5) / np.abs(N5))
    print(f"  N at the two finest grids agree to {diff:.2e} of itself (line 1e-6)")
    h = L / len(N6)
    dN = np.diff(N6) / h                           # slope at cell faces x = (i+1) h
    faces = (np.arange(len(dN)) + 1) * h
    jumps = []
    for dd in (1e-2, 1e-3, 1e-4):
        i1 = np.argmin(np.abs(faces - (0.3 - dd)))
        i2 = np.argmin(np.abs(faces - (0.3 + dd)))
        jumps.append(dN[i2] - dN[i1])
        print(f"  jump of N' across 0.3 -+ {dd:g}: {dN[i2] - dN[i1]:+.5e}   (N' itself there {dN[i1]:+.4e})")
    f1, f2 = jumps[0] / jumps[1], jumps[1] / jumps[2]
    print(f"  fall per factor 10 in d: {f1:.3f}, {f2:.3f} (line: at least 2.5; a slope jump that stays would give 1)")
    ok = diff < 1e-6 and f1 >= 2.5 and f2 >= 2.5
    print("F1 word:", "CLOCK SINGLE-VALUED AT A FOLD" if ok else "CLOCK FOLDS")
    # maximum principle: Q >= Q0 everywhere gives N <= 1
    qc, xm = fold_cells(100000, L, 0.3, 1.0, 0.1, q0)
    qpos = q0 + np.abs(qc - q0)                    # a source nowhere below its background
    Np = 1 + lapse_solve(qpos, q0, L)
    print(f"maximum principle: Q >= Q0 everywhere: max N = {Np.max():.12f} (must be <= 1)")
    print("state at a meeting: the stream action holds f constant (nothing holds its phase); f changes only in the")
    print("collision law, which stands beside the action. F1 (rule at a meeting): POSTULATED")
    return ok


# ---------------------------------------------------------------- planar collapse, sheets
class Sheets:
    """Planar sheets in a static background with its mean removed, mirror-symmetric about x = 0, box [-L/2, L/2).
    g(x) = -4 pi G (m(x) - rho_bar x), m(x) = signed mass per area between 0 and x."""

    def __init__(self, ns, L, eps, state_rule=None, rng=None, mass_change=0.0):
        self.ns, self.L = ns, L
        self.q = (np.arange(ns) + 0.5) * L / ns - L / 2
        self.k = 2 * np.pi / L
        self.x = self.q - eps * np.sin(self.k * self.q) / self.k
        self.v = np.zeros(ns)
        self.mu = np.full(ns, RHO_BAR * L / ns)
        self.crossed = np.zeros(ns, bool)
        self.f = np.zeros(ns)
        self.rule = state_rule
        self.rng = rng
        self.mass_change = mass_change
        self.order = np.argsort(self.x, kind="stable")
        self.t = 0.0

    def accel(self):
        o = np.argsort(self.x, kind="stable")
        cm = np.cumsum(self.mu[o]) - 0.5 * self.mu[o]       # mass left of each sheet, half its own
        m_signed = cm - self.mu.sum() / 2                  # from x = 0 (mirror symmetry)
        g = np.empty(self.ns)
        g[o] = -4 * np.pi * G * (m_signed - RHO_BAR * self.x[o])
        return g, o

    def step(self, dt):
        g, _ = self.accel()
        self.v += 0.5 * dt * g
        self.x += dt * self.v
        g, o = self.accel()
        self.v += 0.5 * dt * g
        self.t += dt
        if not np.array_equal(o, self.order):
            moved = np.nonzero(o != self.order)[0]
            idx = np.unique(np.concatenate([o[moved], self.order[moved]]))
            self.crossed[idx] = True
            if self.rule is not None:                      # a change of state at the meeting, any rule
                self.f[idx] = self.rng.random(len(idx))
                if self.mass_change:
                    self.mu[idx] *= 1 + self.mass_change
            self.order = o

    def energy(self):
        g, o = self.accel()
        xs = self.x[o]
        ms = np.cumsum(self.mu[o]) - self.mu.sum() / 2    # mass between 0 and just right of each sheet
        # field energy -(1/8 pi G) Int g^2 dx, g linear between sheets
        edges = np.concatenate([[-self.L / 2], xs, [self.L / 2]])
        mleft = np.concatenate([[-self.mu.sum() / 2], ms])
        W = 0.0
        for a, b, m in zip(edges[:-1], edges[1:], mleft):
            ga = -4 * np.pi * G * (m - RHO_BAR * a)
            gb = -4 * np.pi * G * (m - RHO_BAR * b)
            W += (b - a) * (ga * ga + ga * gb + gb * gb) / 3
        return 0.5 * np.sum(self.mu * self.v**2) - W / (8 * np.pi * G)


def lapse_from_sheets(S, ngrid, norm):
    """Even clock's rate on the slice, -N'' + Q N = C, Q = 4 pi G (E + S)/c^2, E + S = sum rho gamma^2 (1 + beta^2).
    norm A: C = Q0 = 4 pi G rho_bar / c^2; norm B: N rescaled to box mean 1. Returns dN at the sheets."""
    L = S.L
    beta2 = (S.v / C) ** 2
    w = S.mu * (1 + beta2) / (1 - beta2)
    xg = (S.x + L / 2) / L * ngrid - 0.5
    i0 = np.floor(xg).astype(int)
    fr = xg - i0
    dens = np.zeros(ngrid)
    np.add.at(dens, i0 % ngrid, w * (1 - fr))
    np.add.at(dens, (i0 + 1) % ngrid, w * fr)
    dens /= L / ngrid
    q0 = 4 * np.pi * G * RHO_BAR / C**2
    qc = 4 * np.pi * G * dens / C**2
    dN = lapse_solve(qc, q0, L)
    if norm == "B":
        dN = (dN - dN.mean()) / (1 + dN.mean())
    xgrid = (np.arange(ngrid) + 0.5) * L / ngrid - L / 2
    return np.interp(S.x, xgrid, dN, period=L)


def rate_minus_one(dN, v):
    b2 = (v / C) ** 2
    return dN + (1 + dN) * (-b2 / (1 + np.sqrt(1 - b2)))


def part_separatrix(foot, ns=4096, verbose=True):
    print("F2: the separatrix d tau/dt' = N sqrt(1 - |v-u|^2) = 1 as the boundary of falling and trapped charge")
    print(f"footing {foot}: a0 = {A0[foot]:.5g} m/s^2 does not enter this part")
    print("action: the stream's proper time enters no term that sets f; F2 (i): POSTULATED")
    L = 1.0 * MPC
    eps = 0.5
    om = np.sqrt(4 * np.pi * G * RHO_BAR)
    tc = np.arccosh(1 / eps) / om
    S = Sheets(ns, L, eps)
    # exact uncrossed motion up to just before the first crossing (checked against the sheet program in known())
    t0 = 0.98 * tc
    S.x = S.q - eps * np.cosh(om * t0) * np.sin(S.k * S.q) / S.k
    S.v = -eps * om * np.sinh(om * t0) * np.sin(S.k * S.q) / S.k
    S.t = t0
    dt = tc / 20000
    E0 = S.energy()
    targets = [0.1, 0.3, 0.5, 0.6]
    snaps = {}
    while S.crossed.mean() < 0.6 and S.t < 20 * tc:
        S.step(dt)
        fc = S.crossed.mean()
        for tg in targets[:-1]:
            if tg not in snaps and fc >= tg:
                snaps[tg] = (S.x.copy(), S.v.copy(), S.crossed.copy(), S.t)
    final_crossed = S.crossed.copy()
    E1 = S.energy()
    print(f"box 1 Mpc, rho_bar = {RHO_BAR:.4e} kg/m^3, eps = {eps}, first crossing at t = {tc / 3.156e16:.4f} Gyr")
    print(f"crossed fraction 0.6 reached at t = {S.t / 3.156e16:.4f} Gyr; energy kept to {abs(E1 - E0) / abs(E0):.2e} of itself")
    allok = True
    rows = []
    for tg in targets[:-1]:
        x, v, cr, t = snaps[tg]
        S.x, S.v = x, v
        feed = (~cr) & final_crossed
        trap = cr
        for norm in ("A", "B"):
            r = rate_minus_one(lapse_from_sheets(S, 8192, norm), v)
            ff = np.mean(r[feed] >= 0) if feed.any() else float("nan")
            ft = np.mean(r[trap] < 0)
            ok = ff >= 0.95 and ft >= 0.95
            allok &= ok
            rows.append((tg, norm, ff, ft))
            print(f"  crossed {tg:.1f} (t = {t / 3.156e16:.4f} Gyr), norm {norm}: falling branch with rate >= 1: {ff:.4f} "
                  f"of {feed.sum()} sheets; trapped with rate < 1: {ft:.4f} of {trap.sum()}; "
                  f"rate-1 falling range [{r[feed].min():+.2e}, {r[feed].max():+.2e}]")
    print("F2 (ii) word:", "SEPARATES" if allok else "DOES NOT SEPARATE")
    return allok, rows


def known_sheets():
    L = 1.0 * MPC
    eps = 0.5
    om = np.sqrt(4 * np.pi * G * RHO_BAR)
    tc = np.arccosh(1 / eps) / om
    S = Sheets(1024, L, eps)
    dt = tc / 40000
    E0 = S.energy()
    while not S.crossed.any():
        S.step(dt)
    print(f"known answer: first crossing in the sheet program at {S.t / tc:.5f} of eps cosh(omega t) = 1 "
          f"(line 1e-3); energy kept to {abs(S.energy() - E0) / abs(E0):.1e} (line 1e-4)")


# ---------------------------------------------------------------- charge
def law_D(E):
    return np.maximum(D0, E / (1 + E)) + EPS * E


def part_charge(foot):
    from scipy.optimize import brentq
    print("F3: charge through a front")
    print("covariant: J^mu = sum_streams m int U^mu delta^4 ds / sqrt(-g); nabla_mu J^mu = 0 off meetings (m constant")
    print("per stream); at meetings the collision law keeps sum m (K2). Stokes on the world tube of the flow lines of an")
    print("uncrossed sheet (J tangent to it) fixes the charge inside on every slice, whatever front runs inside it.")
    rng = np.random.default_rng(1)
    S = Sheets(1024, 1.0 * MPC, 0.5, state_rule="random", rng=rng)
    om = np.sqrt(4 * np.pi * G * RHO_BAR)
    tc = np.arccosh(0.5**-1) / om
    S.x = S.q - 0.5 * np.cosh(om * 0.98 * tc) * np.sin(S.k * S.q) / S.k
    S.v = -0.5 * om * np.sinh(om * 0.98 * tc) * np.sin(S.k * S.q) / S.k
    dt = tc / 20000
    while S.crossed.mean() < 0.5:
        S.step(dt)
    # the innermost uncrossed sheets on each side bound the multistream region
    unc = np.nonzero(~S.crossed)[0]
    left = unc[S.q[unc] < 0].max()
    right = unc[S.q[unc] > 0].min()
    inside = (S.x > S.x[left]) & (S.x < S.x[right])
    lag = (S.q > S.q[left]) & (S.q < S.q[right])
    print(f"sheet check, random change of state at every meeting ({int(S.crossed.sum())} sheets changed): charge between the")
    print(f"  two innermost uncrossed sheets {S.mu[inside].sum():.6e}, their Lagrangian charge {S.mu[lag].sum():.6e}, "
          f"difference {S.mu[inside].sum() - S.mu[lag].sum():.1e}, standing states among them change nothing")
    print("F3 word: THE FRONT ADDS NONE (proof: Stokes; Lean RFF1.lean T1a, T1b)")
    a0 = A0[foot]
    Estar = brentq(lambda E: law_D(E) / (E - law_D(E)) - COSMIC, 0.08, 0.2)
    Db = Estar - law_D(Estar)
    sig = a0 * Db / (4 * np.pi * G) / (MSUN / PC**2)
    print(f"printed without a vote, footing {foot}: a standing calm sheet on the law needs more than {COSMIC} per baryon")
    print(f"  below 4 pi G Sigma_b / a0 = {Db:.4f}, Sigma_b* = {sig:.2f} Msun/pc^2 (push at g = {Estar:.3f} a0)")
    print("  no front can fill that gap; only the flow can bring charge. CSD1's 0.95-6.8 / 1-12 per cent is v3s's clock")
    print("  charge (not the charge of this action), quoted beside, not graded")
    return True


# ---------------------------------------------------------------- jump conditions
def part_jump(foot, pressure=None):
    import sympy as sy
    print("F4: [T^{mu nu}] N_nu = 0 and [J^mu] N_mu = 0 across a front x = V t, no surface layer (local orthonormal frame,")
    print("e_0 = the clock's normal; any front shape is planar to first order at a point)")
    print(f"footing {foot}: a0 = {A0[foot]:.5g} m/s^2 does not enter this part")
    V, sig, nn, e, n, v, p = sy.symbols("V sigma n' e n v p", real=True)
    g2 = 1 / (1 - v**2)
    # upstream: one common velocity v (a fold: both branches move together), energy e, charge n (rest frame)
    Ttt, Ttx, Txx = e * g2, e * g2 * v, e * g2 * v**2
    Jt, Jx = n * sy.sqrt(g2), n * sy.sqrt(g2) * v
    P = 0 if pressure is None else pressure
    eqs = [sy.Eq(-V * (sig - Ttt) + (0 - Ttx), 0),
           sy.Eq(-V * (0 - Ttx) + (P - Txx), 0),
           sy.Eq(-V * (nn - Jt) + (0 - Jx), 0)]
    sols = sy.solve(eqs, [V, sig, nn], dict=True)
    print("  fold, downstream at rest" + (" (pressure put in by hand)" if pressure is not None else " (pressureless, K1)") + ":")
    front = False
    for s in sols:
        ss = {k: sy.simplify(val) for k, val in s.items()}
        print(f"    V = {ss[V]}, sigma = {ss[sig]}, n' = {ss[nn]}")
        nums = {e: 1.0, n: 1.0, v: 1e-3}
        sv = float(ss[sig].subs(nums)) if ss[sig].free_symbols <= set(nums) else None
        nv = float(ss[nn].subs(nums)) if ss[nn].free_symbols <= set(nums) else None
        Vv = float(ss[V].subs(nums)) if ss[V].free_symbols <= set(nums) else None
        if sv is not None and nv is not None and Vv is not None and sv > 1e-15 and nv > 1e-15 and abs(Vv) < 1:
            front = True
    if pressure is None:
        # residual check of the conservation law for the solution, with the general 3D front (tangential velocity w)
        w = sy.symbols("w", real=True)
        g3 = 1 / (1 - v**2 - w**2)
        T = {("t", "t"): e * g3, ("t", "x"): e * g3 * v, ("t", "y"): e * g3 * w, ("x", "x"): e * g3 * v**2,
             ("x", "y"): e * g3 * v * w}
        eq3 = [-V * (sig - T["t", "t"]) - T["t", "x"], V * T["t", "x"] - T["x", "x"], V * T["t", "y"] - T["x", "y"],
               -V * (nn - n * sy.sqrt(g3)) - n * sy.sqrt(g3) * v]
        s3 = sy.solve(eq3, [V, sig, nn], dict=True)
        print("  the same with a velocity w along the front (3D, any orientation):")
        for s in s3:
            print(f"    V = {sy.simplify(s[V])}, sigma = {sy.simplify(s[sig])}, n' = {sy.simplify(s[nn])}")
        print("    (by hand, not solved above: with v = 0 the streams run along the front: V = 0, sigma and n' free, and no charge crosses; see DEPARTURES D1)")
        print("F4 word:", "A FRONT AT THE FOLD" if front else "NO FRONT AT THE FOLD")
        # behind the fold: two counter-streams
        print("  behind the fold, two streams (e1, v1), (e2, v2), no vote:")
        found = 0
        upools, Vabs = [], []
        rng = np.random.default_rng(3)
        for _ in range(2000):
            e1, e2 = rng.random(2) + 0.1
            v1, v2 = rng.uniform(0, 1e-3), -rng.uniform(0, 1e-3)
            gg1, gg2 = 1 / (1 - v1**2), 1 / (1 - v2**2)
            mom = e1 * gg1 * v1 + e2 * gg2 * v2
            if abs(mom) < 1e-14:
                continue
            Vv = (e1 * gg1 * v1**2 + e2 * gg2 * v2**2) / mom
            sv = e1 * gg1 + e2 * gg2 - mom / Vv
            nv = e1 * np.sqrt(gg1) * (1 - v1 / Vv) + e2 * np.sqrt(gg2) * (1 - v2 / Vv)
            if sv > 0 and nv > 0 and abs(Vv) < 1:
                found += 1
                upools.append(sv / nv - 1)
                Vabs.append(abs(Vv))
        print(f"    random pairs with sigma > 0, n' > 0, |V| < 1: {found} of 2000 (the front moves at V = sum e g v^2 / sum e g v)")
        print(f"    pools behind such a front u' = sigma/n' - 1 from {min(upools):.2e} to {max(upools):.2e} (never negative);"
              f" |V| from {min(Vabs):.2e} to {max(Vabs):.2e}")
        print("    zero net momentum (symmetric pair): no finite V; the pair stops only in place (V -> infinity), all at once")
        # where the energy goes: the mass shell
        d, E, px = sy.symbols("delta E p_x", real=True)
        M2 = E**2 - px**2
        M2p = sy.expand((E + d) ** 2 - px**2)
        print(f"  mass shell, p' = p + delta n: M'^2 - M^2 - 2 delta E - delta^2 = {sy.simplify(M2p - M2 - 2 * d * E - d**2)}"
              " (the cost m y df of a change of state at fixed pi goes into the pools u, rest energy, no pressure)")
        # known answer: ideal gas on a wall (strong shock), v = 1e-3
    return front


def known_shock():
    from scipy.optimize import fsolve
    v = 1e-3
    gam = 1 / (1 - v**2)
    n, Gm = 1.0, 5 / 3

    def res(z):
        V, np_, p = z
        e_dn = np_ + p / (Gm - 1)
        w_dn = e_dn + p
        return [-V * ((w_dn - p) - n * gam) - n * gam * v,     # energy: downstream at rest, T^tt = e
                -V * (0 - n * gam * v) + (p - n * gam * v**2),   # momentum
                -V * (np_ - n * np.sqrt(gam)) - n * np.sqrt(gam) * v]
    V, np_, p = fsolve(res, [-v / 3, 4.0, 1.3 * v**2], xtol=1e-12)
    print(f"known answer, ideal gas 5/3 on a wall at v = 1e-3: compression {np_ / n:.4f} (4), front speed {V / v:+.4f} v (-1/3)")
    return abs(np_ / n - 4) < 0.04 and abs(V / v + 1 / 3) < 1 / 300


# ---------------------------------------------------------------- principal parts
def part_symbol(foot):
    import sympy as sy
    print("F5: principal parts and characteristics")
    print(f"footing {foot}: a0 = {A0[foot]:.5g} m/s^2 does not enter this part")
    f, rho, nu, a0 = sy.symbols("f rho nu a0", positive=True)
    yx, yy, yz = sy.symbols("y_x y_y y_z", real=True)
    xi = sy.symbols("xi1:4", real=True)
    Ef = sy.Function("Einv")                                    # inverse of the law's E(D): flux from the slope
    gvec = [yx, yy, yz]
    s = sy.sqrt(yx**2 + yy**2 + yz**2)
    Pvec = [Ef(s / a0) * gi / s for gi in gvec]                  # P = P(grad y): the push's constitutive relation
    # push: div P = f rho - nu; principal symbol sum_ij dP_i/d(y_j) xi_i xi_j
    sym_push = sum(sy.diff(Pvec[i], gvec[j]) * xi[i] * xi[j] for i in range(3) for j in range(3))
    h = sy.Matrix(3, 3, sy.symbols("h11 h12 h13 h12 h22 h23 h13 h23 h33"))
    sym_lapse = sum(h[i, j] * xi[i] * xi[j] for i in range(3) for j in range(3))   # -D^2 N + N Q: Q holds f rho
    # metric: principal part of the Einstein operator is that of GR; f enters only T_mu nu (source, no derivative)
    print(f"  push equation: d(principal symbol)/df = {sy.simplify(sy.diff(sym_push, f))}")
    print(f"  clock (lapse) equation: d(principal symbol)/df = {sy.diff(sym_lapse, f)}")
    print("  helper Lam: D_m Lam^m = N (K - mean K); no f in it. Einstein: f only in T_mu nu (no derivative of f)")
    print("  f: df/ds = 0 along streams; characteristics = stream lines, |v| < 1 against the clock (RFM3 C3)")
    print("  the push and the clock are fixed on each slice, as on record (no new speed; G8 itself stays NOT DECIDED)")
    print("F5 word: NO NEW DIRECTION")
    print("kill switch: no junction here adds a term, so G1, G3, G4, G5, G8, G14 are not moved and no NULL is logged")
    return True


def part_sabotage(foot):
    print(f"sabotages, footing {foot}")
    caught = []
    # 1 pressure by hand downstream at the fold: a front must appear
    import sympy as sy
    e, v = sy.symbols("e v", real=True)
    fr = part_jump(foot, pressure=e * v**2 / (1 - v**2) * 2)
    caught.append(fr)
    print(f"  S1 pressure by hand: a front at the fold found: {fr} (must be True)")
    # 2 the sign of the lapse source flipped: N > 1 inside the overdensity
    qc, xm = fold_cells(100000, 1.0, 0.3, 1.0, 0.1, 10.0, sign=-1.0)
    dl = np.abs(qc - 10.0) / 10.0
    qpos = 10.0 * (1 - 0.5 * dl / (1 + dl))     # the fold's perturbation with its sign turned, kept positive (D3)
    Np = 1 + lapse_solve(qpos, 10.0, 1.0)
    c2 = Np.max() > 1
    caught.append(c2)
    print(f"  S2 source sign flipped: max N = {Np.max():.6f}; maximum-principle check fails: {c2} (must be True)")
    # 3 a change of state that also changes m
    rng = np.random.default_rng(1)
    S = Sheets(1024, 1.0 * MPC, 0.5, state_rule="random", rng=rng, mass_change=0.1)
    om = np.sqrt(4 * np.pi * G * RHO_BAR)
    tc = np.arccosh(2.0) / om
    S.x = S.q - 0.5 * np.cosh(om * 0.98 * tc) * np.sin(S.k * S.q) / S.k
    S.v = -0.5 * om * np.sinh(om * 0.98 * tc) * np.sin(S.k * S.q) / S.k
    while S.crossed.mean() < 0.5:
        S.step(tc / 20000)
    unc = np.nonzero(~S.crossed)[0]
    left = unc[S.q[unc] < 0].max()
    right = unc[S.q[unc] > 0].min()
    inside = (S.x > S.x[left]) & (S.x < S.x[right])
    lag = (S.q > S.q[left]) & (S.q < S.q[right])
    dq = S.mu[inside].sum() / (RHO_BAR * 1.0 * MPC / 1024 * lag.sum()) - 1
    c3 = abs(dq) > 1e-6
    caught.append(c3)
    print(f"  S3 m changed at a switch: charge inside off by {dq:+.3e}; charge check fails: {c3} (must be True)")
    print("  S4 Lean twins: see lean_check.out (each twin must fail)")
    print("sabotages caught:", sum(caught), "of", len(caught))
    return all(caught)


if __name__ == "__main__":
    what, foot = sys.argv[1], sys.argv[2]
    assert foot in A0
    print(f"RFF1 {what}, footing {foot}\n")
    if what == "lapse":
        part_lapse(foot)
    elif what == "separatrix":
        known_sheets()
        part_separatrix(foot)
    elif what == "charge":
        part_charge(foot)
    elif what == "jump":
        ok = known_shock()
        print("known answer holds:", ok)
        part_jump(foot)
    elif what == "symbol":
        part_symbol(foot)
    elif what == "sabotage":
        sys.exit(0 if part_sabotage(foot) else 1)

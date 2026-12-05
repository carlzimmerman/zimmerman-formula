"""P5T1 -- Pal 5 stage 1: are form B's two Lagrange saddles lopsided against Newton's?  Criteria FROZEN_CRITERIA.md.

D10's solver (imported unedited) with the Milky Way's own radial field as the background (Galactic centre on the axis
at z = -R_GC).  Units: lengths in a = rh_l, accelerations in a0, potentials in a0 * a.
Run:  python3 -I -B p5t1.py            (main; writes p5t1.out / p5t1.json)
      (--mutate is retired as a gate by D3; K7 checks the mirror inside the main run)
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.
"""
import sys, os, math, json, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "doors_push_2026_10_22", "D10_native_Lstar"))
import d10_solver as S  # noqa: E402  (unedited)

MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


# ------------------------------------------------------------------ constants and inputs (D10's, verbatim values)
G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A_H = 3.0 * kpc
GE2_8KPC = 2.0592e-10
FLOOR = {"canonical": 21.68, "alt": 22.85}
LGRID = [None, 30.0, 40.0, 50.0, 70.0, 90.0]           # None = the footing's D10 floor


def g_mw(R_kpc, Mb, a0):
    gN = G * Mb * Msun / (R_kpc * kpc + A_H) ** 2
    return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))


def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0)
    return gN * (8 * kpc + A_H) ** 2 / G / Msun


EBR = {f: {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)} for f, a0 in A0.items()}

# Pal 5 structural row (Baumgardt), read from the file, not typed
TSV = os.path.join(ROOT, "real_research", "data", "globular_clusters", "baumgardt_gc_parameters.tsv")
row = [l.rstrip("\n").split("\t") for l in open(TSV) if l.startswith("Pal 5\t")]
assert len(row) == 1, "Pal 5 row"
row = row[0]


def num(s):
    s = s.split("+-")[0].strip()
    return float(s)


def mass_of(s):  # "1.34 +- 0.24 · 104" -> 1.34e4
    mant = float(s.split("+-")[0]); ex = s.split("·")[1].strip()
    return mant * 10 ** int(ex[2:])


RGC = num(row[4]); M_PAL5 = mass_of(row[7]); RHL = float(row[11]); RT_B = float(row[13])
A_PC = RHL; A_M = A_PC * PC
DN = RGC * kpc / A_M                                     # R_GC in units of a


def y_of(M, a0):
    return G * M * Msun / (A_M ** 2 * a0)


# ------------------------------------------------------------------ the solver with a radial Galactic background
class RadialSolver(S.Solver2D):
    """D10's Solver2D; background = the MW law field, radial from a centre on the axis at z = zc (in a)."""

    def __init__(s, g, y, Lam, vfun, zc):
        super().__init__(g, y, 0.0, Lam)
        s.zc = zc

        def comp(r, t):
            rho, z = r * np.sin(t), r * np.cos(t)
            dz = z - zc; sd = np.sqrt(rho * rho + dz * dz)
            v = vfun(sd)
            ur, uz = rho / sd, dz / sd                    # unit vector away from the Galactic centre
            vr = v * (ur * np.sin(t) + uz * np.cos(t))
            vt = v * (ur * np.cos(t) - uz * np.sin(t))
            return vr, vt
        s.ber, s.bet_r = comp(g.fr_r, g.fr_t)
        vr, vt = comp(g.ft_r, g.ft_t); s.btr, s.btt = vr, vt
        s.bor, s.bot = comp(np.full_like(g.fo_t, g.re[-1]), g.fo_t)


def axis_psi(sv):
    """psi extrapolated to the axis (D6: (9 psi_0 - psi_1) / 8) at theta = 0 (+z, away from the GC) and theta = pi."""
    g = sv.g; ps = sv.U[g.n:].reshape(g.Nr, g.Nt)
    return g.rc, (9 * ps[:, 0] - ps[:, 1]) / 8, (9 * ps[:, -1] - ps[:, -2]) / 8, g.monopole(sv.U[g.n:])


def self_force(sv):
    """D1: Plummer-mass-weighted mean z-gradient of psi (the cluster's extra centre-of-mass acceleration, outward sign)."""
    g = sv.g; psi = sv.U[g.n:]
    dz = (g.Crr @ psi) * np.cos(g.t2d) - (g.Cth @ psi) * np.sin(g.t2d)
    vol = (g.re[1:] ** 3 - g.re[:-1] ** 3) / 3.0; dcos = np.cos(g.te[:-1]) - np.cos(g.te[1:])
    W = (np.repeat((1 + g.rc ** 2) ** -2.5 * vol, g.Nt) * np.tile(dcos, g.Nr))
    return float((W * dz).sum() / W.sum())


SOLVE_FAIL = []


def solved(sv, label):
    """D5: every solve must converge (scaled residual < 1e-10), else the word is NOT EVALUABLE."""
    if not (sv.res < 1e-10):
        SOLVE_FAIL.append(f"{label}: res {sv.res:.1e} it {sv.it}")
    return sv


def galactic_axis(Mb, a0, flat=False):
    """Phi_MW(R_GC + z) - Phi_MW(R_GC) - (1/2) Omega^2 ((R_GC+z)^2 - R_GC^2), in a0 * a; z in a.  flat: log potential."""
    gR = g_mw(RGC, Mb, a0); Om2 = gR / (RGC * kpc)

    def f(z):
        Rz = RGC * kpc + z * A_M
        if flat:
            dphi = gR * RGC * kpc * math.log(Rz / (RGC * kpc))
        else:
            dphi = quad(lambda R: g_mw(R / kpc, Mb, a0), RGC * kpc, Rz, epsrel=1e-12, epsabs=0)[0]
        return (dphi - 0.5 * Om2 * (Rz ** 2 - (RGC * kpc) ** 2)) / (a0 * A_M)
    return f, gR, Om2


def saddles(rc, phi_plus, phi_minus, phi0, gal):
    """phi_plus(r): cluster potential on +z axis (r>0); phi_minus on -z.  GC at -z: L1 on -z, L2 on +z."""
    r = np.geomspace(0.3, 40.0, 4000)
    cp = CubicSpline(np.log(rc), phi_plus); cm = CubicSpline(np.log(rc), phi_minus)
    galp = np.array([gal(x) for x in r]); galm = np.array([gal(-x) for x in r])
    ep = cp(np.log(r)) + galp; em = cm(np.log(r)) + galm
    i2, i1 = int(np.argmax(ep)), int(np.argmax(em))
    for i in (i1, i2):
        assert 0 < i < len(r) - 1, "saddle at the edge of the search range"
    # refine by a parabola in r
    def ref(e, i):
        x = r[i - 1:i + 2]; yv = e[i - 1:i + 2]; c = np.polyfit(x, yv, 2); xm = -c[1] / (2 * c[0])
        return xm, np.polyval(c, xm)
    rL2, eL2 = ref(ep, i2); rL1, eL1 = ref(em, i1)
    d1, d2 = eL1 - phi0, eL2 - phi0
    dbar = 0.5 * (d1 + d2)
    return dict(rL1=rL1, rL2=rL2, d1=d1, d2=d2, Delta=(d2 - d1) / dbar)


def Aof(Delta, eps):
    return math.tanh(Delta / (2 * eps))


EPS = [0.05, 0.1, 0.2]


def newton_case(y, gal):
    rc = np.geomspace(1e-3, 200, 4000)
    ph = S.plummer_phi(rc, y)
    return saddles(rc, ph, ph, -y, gal)


def formb_case(grid, y, Lam, Mb, a0, gal, mutate=False):
    vfun = lambda sd: np.array([g_mw(x * A_PC / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd))
    zc = DN if mutate else -DN
    sv = RadialSolver(grid, y, Lam, vfun, zc); sv.solve(tol=1e-11); solved(sv, f"formB Lam {Lam:.3f} Mb {Mb:.2e}")
    rc, pp, pm, mono = axis_psi(sv)
    F = self_force(sv)
    # D1: remove the linear term F z (the cluster's own extra CoM acceleration), so the frame is the cluster's real one
    php = S.plummer_phi(rc, y) + pp - F * rc; phm = S.plummer_phi(rc, y) + pm + F * rc
    phi0 = -y + mono[0]
    out = saddles(rc, php, phm, phi0, gal)
    out.update(res=sv.res, it=sv.it, F=F)
    return out, sv


# ------------------------------------------------------------------ run
T0 = time.time()
R = dict(lane="P5T1", mutate=MUT, criteria="7a2c010ce6 (origin)", departures="DEPARTURES.md D1-D7", inputs=dict(RGC_kpc=RGC, M=M_PAL5, rhl_pc=RHL,
         rt_baumgardt_pc=RT_B, DN_a=DN), footings={}, checks={})
P("=" * 100)
P("P5T1  Pal 5 stage 1: form B's Lagrange-saddle asymmetry against Newton" + ("   *** MUTATE: GC on the other side in the cluster solve ***" if MUT else ""))
P("=" * 100)
P(f"  Pal 5 (Baumgardt): R_GC {RGC} kpc, M {M_PAL5:.3e} Msun, rh_l {RHL} pc (= a), r_t {RT_B} pc (printed only); R_GC = {DN:.1f} a")

GRID = S.Grid2D(rin=1e-3, rout=200.0, nper=17, Nt=16)
CHK = {}


def check(cid, ok, val, thr, what):
    CHK[cid] = dict(ok=bool(ok), val=val, thr=thr, what=what)
    P(f"  [{cid}] {'PASS' if ok else 'FAIL'}  {val}  (need {thr})  {what}")


# K2: uniform limit
a0 = A0["canonical"]; Mb = EBR["canonical"]["E_mid"]
xe = g_mw(RGC, Mb, a0) / a0; y0 = y_of(M_PAL5, a0)
far = 1e7
svR = RadialSolver(GRID, y0, 1.5, lambda sd: np.full(np.shape(sd), xe), -far); svR.solve(tol=1e-12)
svU = S.Solver2D(GRID, y0, xe, 1.5); svU.solve(tol=1e-12)
ga, gb = svR.U[GRID.n:].reshape(GRID.Nr, GRID.Nt), svU.U[GRID.n:].reshape(GRID.Nr, GRID.Nt)
k2 = 0.0
for rr in (1.0, 3.0):
    i = int(np.argmin(abs(GRID.rc - rr)))
    for j in (0, GRID.Nt - 1):
        fa = (ga[i + 1, j] - ga[i - 1, j]) / (GRID.rc[i + 1] - GRID.rc[i - 1])
        fb = (gb[i + 1, j] - gb[i - 1, j]) / (GRID.rc[i + 1] - GRID.rc[i - 1])
        k2 = max(k2, abs(fa / fb - 1))
check("K2", k2 < 1e-5, f"{k2:.2e}", "< 1e-5", "uniform limit: radial background with the centre at 1e7 a = D10's unedited uniform Solver2D (psi field on the axis at r = a, 3 a)")

solved(svR, "K2 radial far"); solved(svU, "K2 uniform")

# K3 (D4): self-force gate. RadialSolver with the centre at 1e7 a (uniform field): the mass-weighted psi gradient F must be
# below 5 % of F in the real radial field (canonical, E_mid, L* floor), i.e. F comes from the field's gradient.
vfun_mid = lambda sd: np.array([g_mw(x * A_PC / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd))
LamF = FLOOR["canonical"] / A_PC
svFu = RadialSolver(GRID, y0, LamF, lambda sd: np.full(np.shape(sd), xe), -far); svFu.solve(tol=1e-11); solved(svFu, "K3 uniform")
svFr = RadialSolver(GRID, y0, LamF, vfun_mid, -DN); svFr.solve(tol=1e-11); solved(svFr, "K3 radial")
Fu, Fr = self_force(svFu), self_force(svFr)
check("K3", abs(Fu) < 0.05 * abs(Fr) and Fr != 0, f"F uniform {Fu:+.3e}, F radial {Fr:+.3e} (a0)", "|F_u| < 0.05 |F_r|",
      "self-force D1 comes from the background's gradient, not from the grid")

# K6 (D7): the background vector equals finite differences of the Milky Way potential (r < 10 a), so its orientation
# and its gradient are right
ss = np.linspace(DN - 210, DN + 210, 200001); vv = vfun_mid(ss)
Ptab = np.concatenate([[0.0], np.cumsum(0.5 * (vv[1:] + vv[:-1]) * np.diff(ss))])
rho_, z_ = GRID.r2d * np.sin(GRID.t2d), GRID.r2d * np.cos(GRID.t2d)
Pc = np.interp(np.sqrt(rho_ ** 2 + (z_ + DN) ** 2), ss, Ptab)
mr, mt = GRID.fr_r < 10, GRID.ft_r < 10
k6 = max(np.max(abs((GRID.Dr @ Pc)[mr] - svFr.ber[mr])), np.max(abs((GRID.Dt @ Pc)[mt] - svFr.btt[mt]))) / xe
check("K6", k6 < 1e-4, f"{k6:.2e} x_e", "< 1e-4 x_e", "background field = gradient of Phi_MW at r and theta faces inside 10 a")

# K7 (D3, replaces the separate MUTATE run): the solve with the Galactic centre on the other side is the exact mirror
svM = RadialSolver(GRID, y0, LamF, vfun_mid, +DN); svM.solve(tol=1e-11); solved(svM, "K7 mirror")
pa = svFr.U[GRID.n:].reshape(GRID.Nr, GRID.Nt); pb = svM.U[GRID.n:].reshape(GRID.Nr, GRID.Nt)
k7 = float(np.max(abs(pa - pb[:, ::-1])) / np.max(abs(pa))); k7F = abs(self_force(svM) + Fr) / abs(Fr)
check("K7", k7 < 1e-8 and k7F < 1e-6, f"mirror {k7:.2e}, F flip {k7F:.2e}", "< 1e-8, < 1e-6", "mirror identity with the Galactic centre on the other side")

results = {}
for foot, a0 in A0.items():
    P("\n" + "-" * 100); P(f"  footing {foot}  (a0 {a0:.4e})"); P("-" * 100)
    rf = {}
    for ek in ("E_mid", "E_lo", "E_hi"):
        Mb = EBR[foot][ek]; gal, gR, Om2 = galactic_axis(Mb, a0)
        dg = (g_mw(RGC * 1.0001, Mb, a0) - g_mw(RGC * 0.9999, Mb, a0)) / (0.0002 * RGC * kpc)
        P(f"  [{ek}] M_b {Mb:.3e}: x_e = g_MW(R_GC)/a0 {gR / a0:.4f}; Omega^2 {Om2:.3e} s^-2; dg/dR {dg:.3e}")
        for mf in ((1.0, 0.7, 1.3) if ek == "E_mid" else (1.0,)):
            M = M_PAL5 * mf; y = y_of(M, a0)
            N = newton_case(y, gal)
            rJ = (G * M * Msun / (Om2 - dg)) ** (1 / 3) / A_M
            key = f"{ek}_m{mf}"
            row_ = dict(y=y, newton=N, rJ_point_a=rJ, formb={})
            P(f"    mass x{mf}: y {y:.4f}; Newton saddles rL1 {N['rL1']:.3f} a, rL2 {N['rL2']:.3f} a ({N['rL1'] * A_PC:.1f} / {N['rL2'] * A_PC:.1f} pc; point-mass r_J {rJ:.3f} a), "
              f"Delta_N {N['Delta']:+.3e}, A_N(0.1) {Aof(N['Delta'], 0.1):+.4f}")
            if ek == "E_mid" and mf == 1.0:
                galf, _, _ = galactic_axis(Mb, a0, flat=True)
                NF = newton_case(y, galf)
                row_["newton_flat_V4"] = NF
                P(f"      V4 Newton, flat-V_c Galaxy: Delta_N {NF['Delta']:+.3e}, A_N(0.1) {Aof(NF['Delta'], 0.1):+.4f}")
                T3 = (g_mw(RGC * 1.0001, Mb, a0) - 2 * gR + g_mw(RGC * 0.9999, Mb, a0)) / (0.0001 * RGC * kpc) ** 2
                Dest = (1 / 3) * T3 * (rJ * A_M) ** 3 / a0 / A_M / (0.5 * (N["d1"] + N["d2"]))
                row_["newton_third_order_est"] = Dest
            Ls = LGRID if (ek == "E_mid" and mf == 1.0) else [None]
            for Lst in Ls:
                Lpc = FLOOR[foot] if Lst is None else Lst
                B, sv = formb_case(GRID, y, Lpc / A_PC, Mb, a0, gal, mutate=MUT)
                dA = {e: Aof(B["Delta"], e) - Aof(N["Delta"], e) for e in EPS}
                row_["formb"][f"{Lpc:.2f}"] = dict(B, dA=dA)
                P(f"      L* {Lpc:6.2f} pc (Lam {Lpc / A_PC:.3f}): rL1 {B['rL1']:.3f} a rL2 {B['rL2']:.3f} a; depth x{0.5 * (B['d1'] + B['d2']) / (0.5 * (N['d1'] + N['d2'])):.3f} of Newton; "
                  f"Delta_B {B['Delta']:+.3e}; dA(0.05/0.1/0.2) {dA[0.05]:+.4f} / {dA[0.1]:+.4f} / {dA[0.2]:+.4f}  (F {B['F']:+.2e}; res {B['res']:.1e}, it {B['it']})")
            rf[key] = row_
    results[foot] = rf

# K1 Newton limit
a0 = A0["canonical"]; Mb = EBR["canonical"]["E_mid"]; gal, gR, Om2 = galactic_axis(Mb, a0); y = y_of(M_PAL5, a0)
B, sv = formb_case(GRID, y, 1e4, Mb, a0, gal, mutate=MUT)
rc, pp, pm, mono = axis_psi(sv); m4 = rc < 4
k1a = float(np.max(abs(np.concatenate([pp[m4], pm[m4]])) / abs(S.plummer_phi(rc[m4], y)).max()))
k1b = abs(Aof(B["Delta"], 0.1) - Aof(newton_case(y, gal)["Delta"], 0.1))
check("K1", k1a < 1e-4 and k1b < 1e-3, f"|psi|/|Phi_P| {k1a:.2e}, |dA| {k1b:.2e}", "< 1e-4 and < 1e-3", "Newton limit (L* = 1e4 a)")

# K5 (D2) Newton saddles vs the Plummer tidal root y / (1 + r^2)^1.5 = (Omega^2 - dg/dR) a / a0; third-order sign
r0 = results["canonical"]["E_mid_m1.0"]; N = r0["newton"]
gR = g_mw(RGC, Mb, a0); Om2 = gR / (RGC * kpc); dg = (g_mw(RGC * 1.0001, Mb, a0) - g_mw(RGC * 0.9999, Mb, a0)) / (0.0002 * RGC * kpc)
Tt = (Om2 - dg) * A_M / a0; rPl = math.sqrt((r0["y"] / Tt) ** (2 / 3) - 1)
k5a = max(abs(N["rL1"] / rPl - 1), abs(N["rL2"] / rPl - 1))
Dest = r0["newton_third_order_est"]
k5b = (np.sign(Dest) == np.sign(N["Delta"])) and (0.5 < N["Delta"] / Dest < 2.0)
check("K5", k5a < 0.01 and k5b, f"saddle / Plummer root {rPl:.3f} a off by {k5a:.4f}; Delta_N {N['Delta']:+.3e} vs third-order est {Dest:+.3e}",
      "< 0.01; same sign, ratio in [0.5, 2]", "Newton saddles = Plummer tidal root; Newton asymmetry = Galactic third-order term")

# K4 convergence (canonical, E_mid, floor)
fl = f"{FLOOR['canonical']:.2f}"; dA0 = results["canonical"]["E_mid_m1.0"]["formb"][fl]["dA"][0.1]
NA = Aof(results["canonical"]["E_mid_m1.0"]["newton"]["Delta"], 0.1)
k4 = {}
for lab, gr in (("nper24", S.Grid2D(rin=1e-3, rout=200.0, nper=24, Nt=16)), ("Nt32", S.Grid2D(rin=1e-3, rout=200.0, nper=17, Nt=32)),
                ("rout100", S.Grid2D(rin=1e-3, rout=100.0, nper=17, Nt=16))):
    Bk, _ = formb_case(gr, y, FLOOR["canonical"] / A_PC, Mb, a0, gal, mutate=MUT)
    k4[lab] = Aof(Bk["Delta"], 0.1) - NA - dA0
    P(f"   K4 {lab}: dA {Aof(Bk['Delta'], 0.1) - NA:+.4f} (main {dA0:+.4f}), change {k4[lab]:+.4f}")
kmax = max(abs(v) for v in k4.values())
check("K4", kmax < 0.01, f"{kmax:.4f}", "< 0.01", "convergence of dA at the L* floor (canonical, E_mid)")

# ------------------------------------------------------------------ word
P("\n" + "=" * 100)
summ = {}
for foot in A0:
    fb = results[foot]["E_mid_m1.0"]["formb"]
    dAs = {L: v["dA"][0.1] for L, v in fb.items()}
    flo = dAs[f"{FLOOR[foot]:.2f}"]
    mx = max(abs(v) for v in dAs.values())
    marg = [L for L, v in dAs.items() if abs(v) >= 0.035]
    summ[foot] = dict(dA_floor=flo, max_abs=mx, marginal_Ls=marg, dA=dAs)
    P(f"  [{foot}] dA(eps 0.1) by L*: " + ", ".join(f"{L} pc {v:+.4f}" for L, v in dAs.items()) + f"   |dA| at floor {abs(flo):.4f}, max {mx:.4f}")
gates_ok = all(c["ok"] for c in CHK.values()) and not SOLVE_FAIL
P(f"  unconverged solves (D5): {SOLVE_FAIL if SOLVE_FAIL else 'none'}")
if not gates_ok:
    word = "NOT EVALUABLE"
elif all(abs(summ[f]["dA_floor"]) >= 0.10 for f in A0):
    word = "GO"
elif any(summ[f]["marginal_Ls"] for f in A0):
    word = "MARGINAL (|dA| >= 0.035 at L* " + "; ".join(f"{f}: {', '.join(summ[f]['marginal_Ls'])}" for f in A0 if summ[f]["marginal_Ls"]) + ")"
else:
    word = "NO-GO"
sgn = np.sign(summ["canonical"]["dA_floor"])
P(f"  sign: form B makes the {'LEADING (inner, L1)' if sgn > 0 else 'TRAILING (outer, L2)' if sgn < 0 else 'neither'} tail richer than Newton does (at the floor, canonical)")
P(f"  P5T1 WORD{' (MUTATE run: not a word)' if MUT else ''}: {word}")
P("  REST reading only; under CQ2's MOVE reading form B is Newton and dA = 0 by construction.")
P("  kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.")
P("  No line here says the data confirm, support or rule out a theory. No Pal 5 tail data were read.")
P(f"  wall {time.time() - T0:.1f} s")
R.update(solve_fail=SOLVE_FAIL, footings=results, checks=CHK, summary=summ, word=word, wall_s=time.time() - T0)


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return o


open(os.path.join(HERE, f"p5t1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(clean(R), open(os.path.join(HERE, f"p5t1{TAG}.json"), "w"), indent=1)
sys.exit(0 if gates_ok else 1)

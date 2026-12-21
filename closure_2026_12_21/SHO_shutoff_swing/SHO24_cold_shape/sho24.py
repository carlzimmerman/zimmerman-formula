"""SHO24: does the action fix the vertical shape of the cold component around a disc? Information only.
Usage: sho24.py            -> predictions, then the comparison (PASS/FAIL, exit 0 if all controls pass)
       sho24.py MUTATE     -> planted errors; the controls must fail (exit 1)
Footings never pooled. kappa = 1/2 FITTED. Units kpc, Msun, km/s."""
import math, os, sys, time
import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator as RGI
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "../../.."))
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_10/HLZ1_helmholtz_curl_term"))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations"))
import hlz1_core as C
import psr1_field as PF
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
G = C.G; R0 = PF.R0; CONV = 1 / (2 * math.pi * G) / 1e6
T0 = time.time(); FAILS = []


def P(*a): print(*a, flush=True)


def check(ok, msg):
    P(("PASS " if ok else "FAIL ") + msg)
    if not ok: FAILS.append(msg)


# ---------------------------------------------------------------- spheroids rho(m), m^2 = R^2 + z^2/q^2
SN, SW = np.polynomial.legendre.leggauss(160)
SN = 0.5 * (SN + 1); SW = 0.5 * SW


def spheroid(rho, q, R, z):
    """(dPhi/dR, dPhi/dz) of a density stratified on spheroids of axis ratio q. u = q^2 (1/s^2 - 1), s in (0,1)."""
    R = np.atleast_1d(np.asarray(R, float))[..., None]; z = np.atleast_1d(np.asarray(z, float))[..., None]
    qq = 1.0 if MUT else q                     # planted error: the axis ratio is dropped from the kernel
    s = SN ** 2; w = 2 * SN * SW               # cluster nodes at large u
    u = qq * qq * (1 / s ** 2 - 1); du = 2 * qq * qq / s ** 3 * w
    m = np.sqrt(R * R / (1 + u) + z * z / (qq * qq + u)); r = rho(m)
    FR = 2 * math.pi * G * q * R[..., 0] * np.sum(r * du / ((1 + u) ** 2 * np.sqrt(qq * qq + u)), -1)
    Fz = 2 * math.pi * G * q * z[..., 0] * np.sum(r * du / ((1 + u) * (qq * qq + u) ** 1.5), -1)
    return FR, Fz


# ---------------------------------------------------------------- control: homogeneous spheroid, closed form
def homog(q):
    e = math.sqrt(1 - q * q)
    A1 = q / e ** 3 * (math.asin(e) - e * q); A3 = 2 / e ** 2 * (1 - q / e * math.asin(e))
    return A1, A3


P(f"SHO24 {'MUTATE' if MUT else 'normal'}; kappa = 1/2 FITTED; footings never pooled; moves no gate word")
P("\n== controls")
q = 0.5; rh = lambda m: np.where(m < 1e9, 1.0, 0.0)
fR, fz = spheroid(rh, q, 0.3, 0.2); A1, A3 = homog(q)
e1 = abs(fR[0] / (2 * math.pi * G * A1 * 0.3) - 1); e2 = abs(fz[0] / (2 * math.pi * G * A3 * 0.2) - 1)
check(max(e1, e2) < 1e-3, f"K1 homogeneous spheroid q 0.5 against the closed form: {e1:.1e}, {e2:.1e} (< 1e-3)")
pl = lambda m: 3 / (4 * math.pi) * (1 + m * m) ** -2.5
fR, fz = spheroid(pl, 1.0, 1.2, 0.7); r = math.hypot(1.2, .7); t = G * r / (1 + r * r) ** 1.5
check(abs(math.hypot(fR[0], fz[0]) / t - 1) < 1e-3, f"K2 round Plummer pull: {abs(math.hypot(fR[0], fz[0]) / t - 1):.1e} (< 1e-3)")

# ---------------------------------------------------------------- the grid and the baryons
g = C.Grid(dR=0.1, R_u=20.0, dz0=0.01, fmax=3000.0, growth=1.05, z_u=0.0)
RR, ZZ = np.meshgrid(g.Rc, g.zc, indexing="ij"); RAD = np.hypot(RR, ZZ)
hf, sel = PF.select_census(); ROWS = [(l, t) for l, t in sel if t != "mcm"]
RS = np.exp(np.linspace(math.log(0.05), math.log(400), 500))


def ext_solve(Mc, a0):
    """Newton and exact-field potentials."""
    Mt = 2 * Mc.sum()
    pN, (A, lu, TRo, Tzo, _) = C.solve_newton(g, Mc, C.phi_newton_point(Mt))
    p0 = C.solve_qumond(g, Mc, C.phi_newton_point(Mt), C.phi_law_point(Mt, a0), a0)[1]
    mut = {"mu_one": True} if MUT else None    # planted error: the law switched off
    pA, it, ch = C.solve_aqual(g, Mc, C.phi_law_point(Mt, a0), a0, p0, tol=1e-6, region=60, mut=mut)
    lap = (A @ pA.ravel()).reshape(g.nR, g.nz) + g.rhs_dir(TRo, Tzo, g.bvals(C.phi_law_point(Mt, a0)))
    rho_ph = lap / (4 * math.pi * G * g.V) - Mc / g.V
    return pN, pA, rho_ph, (lu, TRo, Tzo), Mt


def at(ph, R, z):
    a, b = C.field_at(g, ph, np.atleast_1d(R), np.atleast_1d(z)); return a, b


def level_q(rho2d, Rq):
    """axis ratio of the level surface through (Rq, 0): height on the axis at the same density / Rq (z > 1 kpc side)."""
    i = np.searchsorted(g.Rc, Rq); d = rho2d[i, 0]
    col = rho2d[1]; k = np.where((g.zc > 0.02 * Rq) & (col < d))[0]
    if not len(k): return np.nan
    j = k[0]; a, b = math.log(max(col[j - 1], 1e-30)), math.log(max(col[j], 1e-30)); f = (a - math.log(d)) / (a - b) if col[j - 1] > d and a > b else 1.0
    return (g.zc[j - 1] + f * (g.zc[j] - g.zc[j - 1])) / Rq


OUT = {}
QG = (0.05, 0.1, 0.2, 0.38, 0.5, 0.7, 0.85, 1.0, 1.05, 1.25, 1.6)
P("\n== A1 the standing clock: the law's own pull around the disc (exact field). Pulls in Msun/pc^2 (K/2piG)")
STORE = {}
for foot in ("canonical", "alt"):
    a0 = C.A0[foot]
    for lab, tag in ROWS:
        rho_b, _ = PF.census_density(tag); Mc = g.cell_mass(rho_b)
        pN, pA, rph, sol, Mt = ext_solve(Mc, a0)
        d = {}
        for z in (1.1, 2.0):
            NR, Nz = at(pN, R0, z); AR, Az = at(pA, R0, z)
            d[z] = dict(KN=Nz[0] * CONV, KA=Az[0] * CONV, eR=(AR - NR)[0], ez=(Az - Nz)[0])
        i0 = np.searchsorted(g.Rc, R0); prof = rph[i0]
        zf = g.zf; S11 = 2 * np.sum(prof * np.clip(np.minimum(zf[1:], 1.1) - zf[:-1], 0, None)) / 1e6
        # half height of the column inside 1.1 kpc
        cum = np.cumsum(prof * g.dz); z50 = np.interp(0.5 * S11 * 1e6 / 2, cum, zf[1:])
        qs = [level_q(rph, x) for x in (R0, 15.0, 30.0)]
        # round reading amounts
        lr = np.array([C.midplane_gR(g, pN, np.maximum(RS, g.Rc[0]))]).ravel()
        vl2 = RS * C.nu(np.abs(lr) / a0) * np.abs(lr)
        gR_, gz_ = g.cell_grad(pN)
        fr, fz_ = [RGI((g.Rc, g.zc), a, bounds_error=False, fill_value=None) for a in (gR_, gz_)]
        muu = (np.arange(200) + .5) / 200
        Menc = np.array([x * x * np.mean(fr((x * np.sqrt(1 - muu ** 2), x * muu)) * np.sqrt(1 - muu ** 2) + fz_((x * np.sqrt(1 - muu ** 2), x * muu)) * muu) / G for x in RS])
        Mcold = np.maximum(RS * vl2 / G - Menc, 0)
        kn = np.geomspace(1.0, 300, 22); Mk = np.maximum.accumulate(np.interp(kn, RS, Mcold)) * (1 + 1e-4 * np.arange(22))
        pc_ = PchipInterpolator(np.log(kn), np.log(np.maximum(Mk, 1e6))); dpc = pc_.derivative()
        Msm = lambda r, c=pc_: np.exp(c(np.log(np.clip(r, 1.0, 300)))); slope = lambda r, c=dpc: c(np.log(np.clip(r, 1.0, 300)))
        if lab == "low": P("   smooth/raw cold mass at 5, 8.1, 20, 50 kpc: " + ", ".join(f"{Msm(x) / np.interp(x, RS, Mcold):.3f}" for x in (5, R0, 20, 50)))
        rs = lambda m, Ms=Msm, sl=slope: Ms(m) * sl(m) / (4 * math.pi * np.clip(m, 1.0, 300) ** 3) * np.where(m > 300, (300 / np.maximum(m, 1)) ** 4, 1.0)
        need = C.nu(abs(C.midplane_gR(g, pN, R0)[0]) / a0) * abs(C.midplane_gR(g, pN, R0)[0]) - abs(C.midplane_gR(g, pN, R0)[0])
        gNp = abs(C.midplane_gR(g, pN, R0)[0]); Mb0 = np.interp(R0, RS, Menc); vl = math.sqrt(R0 * (need + gNp))
        krec = Msm(R0) * G / R0 ** 2; vrec = math.sqrt(R0 * (krec + gNp))
        NR, Nz = at(pN, 16.0, 1.1); AR, Az = at(pA, 16.0, 1.1); e16 = ((Az - Nz) / (AR - NR))[0]
        rr11 = math.hypot(R0, 1.1); Krec = d[1.1]["KN"] + G * Msm(rr11) / rr11 ** 2 * 1.1 / rr11 * CONV
        P(f"   {foot} {lab}: speed at R0: law in the plane {vl:.1f}, record's round amount {vrec:.1f} km/s, exact field {math.sqrt(R0 * C.midplane_gR(g, pA, R0)[0]):.1f}; round K(1.1) with the record's amount {Krec:.1f}")
        STORE[foot, lab] = dict(Krec=Krec, e8=d[1.1]["ez"] / d[1.1]["eR"], e16=e16, pN=pN, Mc=Mc, sol=sol, Mt=Mt, rs=rs, need=need, a0=a0, rho_b=rho_b, KA=d[1.1]["KA"], KN=d[1.1]["KN"], S11=S11, qs=qs)
        P(f" {foot:9s} {lab:8s} K(1.1): baryons {d[1.1]['KN']:.1f}, total {d[1.1]['KA']:.1f}; K(2): {d[2.0]['KN']:.1f}, {d[2.0]['KA']:.1f}"
          f" | extra pull e_z/e_R at 1.1, 2 kpc {d[1.1]['ez'] / d[1.1]['eR']:.2f}, {d[2.0]['ez'] / d[2.0]['eR']:.2f} (round: {1.1 / R0:.2f}, {2 / R0:.2f})"
          f" | extra column(1.1) {S11:.1f}, half of it below {z50:.2f} kpc | level-surface q at 8.1, 15, 30 kpc {qs[0]:.2f}, {qs[1]:.2f}, {qs[2]:.2f}")
ref = {"low": 72.37, "middle1": 70.84, "middle2": 84.32, "high": 84.92}
check(all(abs(STORE["canonical", l]["KA"] / ref[l] - 1) < 0.01 for l in ref if ("canonical", l) in STORE),
      "K3 exact field reproduces HLZ1's four canonical columns to 1 per cent")

# ---------------------------------------------------------------- A3: free q
P("\n== A2/A3 the falling clock: K_z(1.1)/2piG for a cold component of any axis ratio q, amount set by the in-plane law at R0")
FREE = {}
for (foot, lab), s in STORE.items():
    row = []
    for q in QG:
        fR, _ = spheroid(s["rs"], q, R0, 0.0); A = s["need"] / fR[0]
        _, fz = spheroid(s["rs"], q, R0, 1.1)
        zz = np.linspace(0, 1.1, 60); col = 2 * np.trapz(A * s["rs"](np.hypot(R0, zz / q)), zz) / 1e6
        row.append((s["KN"] + A * fz[0] * CONV, col))
    FREE[foot, lab] = row
    P(f" {foot:9s} {lab:8s} " + " ".join(f"q{q:g}:{k:.1f}({c:.1f})" for q, (k, c) in zip(QG, row)) + "   total (cold column alone)")
rk = {"low": 45.06, "middle1": 50.80, "middle2": 62.69, "high": 67.37}
i1 = QG.index(1.0)
check(all(abs(STORE["canonical", l]["Krec"] / rk[l] - 1) < 0.02 for l in rk),
      "K4 q = 1 with the record's amount reproduces RKZ2's round reading (canonical) to 2 per cent")

P("\n== A3 which q can be a steady state: two-integral stress test (sigma^2 >= 0 and <v_phi^2> >= 0 at R 4-20, z 0-6 kpc)")
QMAX = {}
for foot in ("canonical", "alt"):
    for lab in ("low", "high"):
        s = STORE[foot, lab]; gR_, gz_ = g.cell_grad(s["pN"])
        fr, fz_ = [RGI((g.Rc, g.zc), a, bounds_error=False, fill_value=None) for a in (gR_, gz_)]
        ok = []
        for q in (0.05, 0.1, 0.2, 0.5, 0.85, 1.0, 1.1, 1.2, 1.3, 1.45, 1.6, 2.0):
            fR, _ = spheroid(s["rs"], q, R0, 0.0); A = s["need"] / fR[0]
            zz = np.concatenate([[0], np.geomspace(0.02, 150, 160)]); worst = np.inf
            for R in (4., 6., 8., 12., 20.):
                S = {}
                for rr in (R * 0.98, R, R * 1.02):
                    Rv = np.full_like(zz, rr); _, cz = spheroid(s["rs"], q, Rv, zz)
                    den = A * s["rs"](np.hypot(rr, zz / q)); f = den * (A * cz + fz_((Rv, zz)))
                    c = np.concatenate([[0], np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(zz))]); S[rr] = (c[-1] - c, den)
                cR, _ = spheroid(s["rs"], q, np.full_like(zz, R), zz)
                dp = (S[R * 1.02][0] - S[R * .98][0]) / (0.04 * R); p, den = S[R]
                vphi2 = p / den + R * dp / den + R * (A * cR + fr((np.full_like(zz, R), zz)))
                m = zz <= 6; worst = min(worst, np.min(vphi2[m] / (R * (A * cR + fr((np.full_like(zz, R), zz))))[m]))
            ok.append((q, worst))
        adm = [q for q, w in ok if w >= 0]; QMAX[foot, lab] = max(adm)
        P(f" {foot:9s} {lab:5s} min <v_phi^2>/v_c^2 by q: " + " ".join(f"{q:g}:{w:+.2f}" for q, w in ok) + f" -> admitted {min(adm):g} to {max(adm):g}")

# ---------------------------------------------------------------- C1: rho = F(Phi)
P("\n== C1 added premise: distribution depends on energy alone, rho_c = F(Phi); in-plane profile and amount from rule 6")


def iso(s, nit=40):
    lu, TRo, Tzo = s["sol"]; rc = s["rs"](np.maximum(RAD, .5)) * (RAD < 300)
    phi = None; q8 = []
    pl = s["rs"](np.maximum(g.Rc, .5)) * (g.Rc < 300)
    Afac = 1.0
    for it in range(nit):
        M = rc * g.V; Mt = 2 * (M.sum())
        rhs = 4 * math.pi * G * M - g.rhs_dir(TRo, Tzo, g.bvals(C.phi_newton_point(Mt)))
        pc = lu.solve(rhs.ravel()).reshape(g.nR, g.nz)
        gc = C.midplane_gR(g, pc, R0)[0]; Afac = s["need"] / gc
        tot = s["pN"] + Afac * pc
        pm = tot[:, 0]                                         # monotone in R
        new = np.exp(np.interp(tot, pm, np.log(np.maximum(pl, 1e-30)), left=math.log(pl[0]), right=-60))
        new[RAD > 300] = 0; ch = np.max(np.abs(new / np.maximum(rc, 1e-30) - 1)[(RAD < 30) & (RAD > 2)]); rc = new
        if ch < 1e-4: break
    k = s["KN"] + Afac * at(pc, R0, 1.1)[1][0] * CONV
    i0 = np.searchsorted(g.Rc, R0); zf = g.zf
    col = 2 * Afac * np.sum(rc[i0] * np.clip(np.minimum(zf[1:], 1.1) - zf[:-1], 0, None)) / 1e6
    e = [at(pc, x, 1.1)[1][0] / at(pc, x, 1.1)[0][0] for x in (R0, 16.0)]
    ax = tot[0]                                                # potential up the axis; level surfaces of rho_c are equipotentials
    qe = [float(np.interp(np.interp(x, g.Rc, pm), ax, g.zc)) / x for x in (R0, 15., 30.)]
    kk = (g.Rc > 1.5) & (g.Rc < 100); fall = bool(np.all(np.diff(np.log(pl[kk])) < 0))
    return k, col, qe, ch, e, fall


ISO = {}
for (foot, lab), s in STORE.items():
    ISO[foot, lab] = x = iso(s)
    P(f" {foot:9s} {lab:8s} K(1.1) {x[0]:.1f}, cold column {x[1]:.1f}, q at 8.1, 15, 30 kpc {x[2][0]:.2f}, {x[2][1]:.2f}, {x[2][2]:.2f}; e_z/e_R at 1.1 kpc, R 8.1 and 16: {x[4][0]:.3f}, {x[4][1]:.3f} (standing: {s['e8']:.3f}, {s['e16']:.3f}; round {1.1 / R0:.3f}, {1.1 / 16:.3f})  in-plane density falls outward everywhere: {x[5]}; (last change {x[3]:.0e})")

# ---------------------------------------------------------------- B1: own pressure at mu_K = 198 per Mpc
P("\n== B1 mu_K = 198 per Mpc instead of 1e9: static dust with its own pressure, rho_c = mu_K^2 (Phi_e - Phi)/(4 pi G)")
for mk in (198.0, 1e9):
    P(f" length pi/mu_K = {math.pi / (mk / 1000):.3g} kpc at mu_K {mk:g} per Mpc")
mu2 = (198.0 / 1000) ** 2
for foot in ("canonical", "alt"):
    for lab in ("low", "high"):
        s = STORE[foot, lab]; lu, TRo, Tzo = s["sol"]; res = []
        for re in (6., 9., 12., 14.):
            pc = np.zeros_like(s["pN"]); ch = 1
            for it in range(400):
                tot = s["pN"] + pc; pe = np.interp(re, g.Rc, tot[:, 0]); rc = mu2 * np.maximum(pe - tot, 0) / (4 * math.pi * G); rc[RAD > 60] = 0
                M = rc * g.V; rhs = 4 * math.pi * G * M - g.rhs_dir(TRo, Tzo, g.bvals(C.phi_newton_point(2 * M.sum())))
                new = lu.solve(rhs.ravel()).reshape(g.nR, g.nz); ch = np.max(np.abs(new - pc)) / np.max(np.abs(new)); pc = new
                if ch < 1e-6 or not np.isfinite(ch) or ch > 1e3: break
            f8 = C.midplane_gR(g, pc, R0)[0]
            res.append(f"edge {re:g}: q(edge/2) {level_q(rc, re / 2):.2f}, in-plane pull {f8 / s['need']:.2f} of the need, K(1.1) {s['KN'] + at(pc, R0, 1.1)[1][0] * CONV:.1f}{'' if ch < 1e-5 else ' NOT CONVERGED'}")
        P(f" {foot:9s} {lab:5s} law switched off: " + " | ".join(res))

# ---------------------------------------------------------------- A3/E1 orbits: does the final shape remember the start?
P("\n== A3/E1 orbits: a cold cloud falls into disc + round cold component, 8 Gyr; axis ratio inside 5-20 kpc against its start")


def infall(s, q0, eta, n=6000, T=8.0, seed=1):
    rng = np.random.default_rng(seed); u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    m = rng.uniform(15, 60, n)[:, None]; x = u * m * np.array([1, 1, 1.0 if MUT else q0])   # planted error: start shape ignored
    Md, a, b, Mb = 0.8 * s["Mt"], 2.8, 0.35, 0.2 * s["Mt"]
    rt = np.exp(np.linspace(-3, 6, 600)); mt = np.array([G * spheroid(s["rs"], 1.0, y, 0.0)[0][0] / G for y in rt])

    def acc(x):
        R2 = x[:, 0] ** 2 + x[:, 1] ** 2; B = np.sqrt(x[:, 2] ** 2 + b * b); D = (R2 + (a + B) ** 2) ** 1.5
        r = np.sqrt(R2 + x[:, 2] ** 2) + 1e-6; f = np.interp(np.log(r), np.log(rt), mt) / r + G * Mb / (r * (r + .5) ** 2) + G * Md / D
        fz = f - G * Md / D + G * Md * (a + B) / (B * D)
        return -np.stack([x[:, 0] * f, x[:, 1] * f, x[:, 2] * fz], 1)
    r = np.linalg.norm(x, axis=1)[:, None]; t = rng.normal(size=(n, 3)); t -= np.sum(t * x, 1)[:, None] * x / r ** 2
    t /= np.linalg.norm(t, axis=1)[:, None]; v = eta * 200 * t
    dt = 0.001 * 1.02271; ns = int(T / 0.001); ac = acc(x); acc2 = []
    for i in range(ns):
        v += .5 * dt * ac; x += dt * v; ac = acc(x); v += .5 * dt * ac
        if i > ns - 1500 and i % 50 == 0: acc2.append(x.copy())
    X = np.concatenate(acc2); q = 1.0
    for _ in range(60):
        mm = np.sqrt(X[:, 0] ** 2 + X[:, 1] ** 2 + (X[:, 2] / q) ** 2); k = (mm > 5) & (mm < 20)
        q = math.sqrt(2 * np.mean(X[k, 2] ** 2) / np.mean(X[k, 0] ** 2 + X[k, 1] ** 2))
    return q


SIM = {}
s = STORE["canonical", ROWS[-1][0]]
for eta in (0.2, 0.6):
    for q0 in (0.2, 0.5, 1.0, 1.6):
        SIM[eta, q0] = infall(s, q0, eta)
    P(f" canonical {ROWS[-1][0]}, tangential speed {eta * 200:.0f} km/s: " + ", ".join(f"start {q0} -> {SIM[eta, q0]:.2f}" for q0 in (0.2, 0.5, 1.0, 1.6)))
check(all(SIM[e, 1.6] - SIM[e, 0.2] > 0.3 for e in (0.2, 0.6)), "K5 the final axis ratio remembers the starting one (spread > 0.3)")

# ---------------------------------------------------------------- summary, then comparison
P("\n== PREDICTION NUMBERS (before any comparison): K_z(1.1)/2piG and cold column, range over the four baryon rows")
rng_ = lambda v: f"{min(v):.1f}-{max(v):.1f}"
SUM = {}
for foot in ("canonical", "alt"):
    kk = [k for k in STORE if k[0] == foot]
    SUM[foot] = dict(A1=[STORE[k]["KA"] for k in kk], C1=[ISO[k][0] for k in kk], round=[FREE[k][i1][0] for k in kk], thin=[FREE[k][0][0] for k in kk], pro=[FREE[k][-1][0] for k in kk], s38=[FREE[k][QG.index(0.38)][0] for k in kk], s105=[FREE[k][QG.index(1.05)][0] for k in kk])
    P(f" {foot}: A1 standing {rng_(SUM[foot]['A1'])} (cold column {rng_([STORE[k]['S11'] for k in kk])}, q(8.1) {min(STORE[k]['qs'][0] for k in kk):.2f}-{max(STORE[k]['qs'][0] for k in kk):.2f});"
      f" A3 free q: q 0.05 {rng_(SUM[foot]['thin'])}, q 1 {rng_(SUM[foot]['round'])}, q 1.6 {rng_(SUM[foot]['pro'])}; orbit-run span q 0.38 {rng_(SUM[foot]['s38'])}, q 1.05 {rng_(SUM[foot]['s105'])};"
      f" C1 energy-only {rng_(SUM[foot]['C1'])} (cold column {rng_([ISO[k][1] for k in kk])}, q {min(ISO[k][2][0] for k in kk):.2f}-{max(ISO[k][2][0] for k in kk):.2f})")
P("\n== COMPARISON (not blind, moves no gate word): distance of the range from the published values, in their errors")
HAVE = os.path.exists(os.path.join(HERE, "PREDICTION.md"))
if not HAVE: P(" withheld: PREDICTION.md is not written yet")
for foot in ("canonical", "alt") if HAVE else ():
    for nm, v, e in (("66.4 +- 2.2", 66.4, 2.2), ("66.0 +- 4.5", 66.0, 4.5)):
        dist = lambda a: max(min(a) - v, v - max(a), 0) / e
        P(f" {foot:9s} {nm}: A1 {dist(SUM[foot]['A1']):.1f}, round {dist(SUM[foot]['round']):.1f}, C1 {dist(SUM[foot]['C1']):.1f}, A3 whole range {dist(SUM[foot]['thin'] + SUM[foot]['s105']):.1f}")
P(f"\n{'ALL PASS' if not FAILS else str(len(FAILS)) + ' FAIL'}; {time.time() - T0:.0f} s")
sys.exit(1 if FAILS else 0)

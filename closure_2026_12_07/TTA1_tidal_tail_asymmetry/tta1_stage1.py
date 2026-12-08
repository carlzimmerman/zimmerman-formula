"""TTA1 stage 1 -- does the L1/L2 barrier asymmetry switch on across form B's L*?  Criteria FROZEN_CRITERIA.md.

P5T1's machinery is imported unedited: the definitions part of p5t1.py (everything above its '# ---- run' marker) is
executed into a namespace and its module globals (R_GC, the Plummer scale) are set per case.  D10's solver unedited.
Units as P5T1: lengths in the Plummer scale a, accelerations in a0, potentials in a0 * a.
Run:  python3 -I -B tta1_stage1.py            -> tta1_stage1.out / .json
      python3 -I -B tta1_stage1.py --mutate   -> M1: Galactic centre on +z in the U and B solves, labels kept
kappa = 1/2 and 5.41 FITTED; footings never pooled; L* = 25 pc stays ADOPTED; adopts nothing.
"""
import sys, os, math, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
P5 = os.path.join(ROOT, "closure_2026_12_05", "P5T1_pal5_tail_asymmetry_forecast", "p5t1.py")
src = open(P5).read()
cut = src.index("# ------------------------------------------------------------------ run")
NS = {"__file__": P5, "__name__": "p5t1_defs"}
sys.argv_saved = list(sys.argv); MUT = "--mutate" in sys.argv; sys.argv = [sys.argv[0]]
exec(compile(src[:cut], P5, "exec"), NS)          # unedited definitions of P5T1
sys.argv = sys.argv_saved
S = NS["S"]; G, Msun, kpc, PC = NS["G"], NS["Msun"], NS["kpc"], NS["PC"]
A0, FLOOR, g_mw, EBR = NS["A0"], NS["FLOOR"], NS["g_mw"], NS["EBR"]
TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


def set_cluster(Rgc_kpc, a_pc):
    """set P5T1's module globals for a cluster at R_GC with Plummer scale a."""
    NS["RGC"] = Rgc_kpc; NS["A_PC"] = a_pc; NS["A_M"] = a_pc * PC; NS["DN"] = Rgc_kpc * kpc / (a_pc * PC)


def tidal_T(Rgc, Mb, a0):
    gR = g_mw(Rgc, Mb, a0); Om2 = gR / (Rgc * kpc)
    dg = (g_mw(Rgc * 1.0001, Mb, a0) - g_mw(Rgc * 0.9999, Mb, a0)) / (0.0002 * Rgc * kpc)
    return gR, Om2, dg


def grid_for():
    rout = min(200.0, NS["DN"] / 4.0)            # keep the outer boundary well inside R_GC (stated in RESULT)
    return S.Grid2D(rin=1e-3, rout=rout, nper=17, Nt=16), rout


Aof = NS["Aof"]; EPS = [0.05, 0.1, 0.2]
newton_case, formb_case = NS["newton_case"], NS["formb_case"]
R0 = 8.2                                          # solar circle, kpc


def run_cluster(foot, Mb, Rgc, a_pc, y, Lstars, gridpair=None, mut=False, label=""):
    """returns dict: N, U, and B[L*] saddle results for one cluster."""
    a0 = A0[foot]
    set_cluster(Rgc, a_pc)
    gal, gR, Om2 = NS["galactic_axis"](Mb, a0)
    grid, rout = grid_for() if gridpair is None else gridpair
    N = newton_case(y, gal)
    out = dict(N=N, rout_a=rout)
    galU = (lambda z: gal(-z)) if mut else gal      # D2: M1 mirrors the whole U/B problem (psi and Galaxy), labels kept
    U, _ = formb_case(grid, y, 0.0, Mb, a0, galU, mutate=mut); out["U"] = U
    out["B"] = {}
    for Ls in Lstars:
        B, _ = formb_case(grid, y, Ls / a_pc, Mb, a0, galU, mutate=mut); out["B"][f"{Ls:.2f}"] = B
    return out


def A01(d):
    return Aof(d["Delta"], 0.1)


T0 = time.time()
R = dict(lane="TTA1 stage 1", mutate=MUT, criteria="FROZEN_CRITERIA.md (origin c2a0341f16)")
P("=" * 110)
P("TTA1 stage 1: L1/L2 barrier asymmetry, Newton / unscreened law (L* = 0) / form B, solar circle" + ("   *** MUTATE M1 ***" if MUT else ""))
P("=" * 110)
CHK = {}


def check(cid, ok, val, thr, what):
    CHK[cid] = dict(ok=bool(ok), val=val, thr=thr, what=what)
    P(f"  [{cid}] {'PASS' if ok else 'FAIL'}  {val}  (need {thr})  {what}")


# ---------------------------------------------------------------- K2: P5T1 reproduction (its own globals, as loaded)
set_cluster(NS["RGC"], NS["RHL"])
a0c = A0["canonical"]; Mbm = EBR["canonical"]["E_mid"]
gal5, _, _ = NS["galactic_axis"](Mbm, a0c); y5 = NS["y_of"](NS["M_PAL5"], a0c)
N5 = newton_case(y5, gal5)
B5, _ = formb_case(S.Grid2D(rin=1e-3, rout=200.0, nper=17, Nt=16), y5, FLOOR["canonical"] / NS["RHL"], Mbm, a0c, gal5)
dA5 = Aof(B5["Delta"], 0.1) - Aof(N5["Delta"], 0.1)
check("K2", abs(N5["Delta"] - 6.441e-4) < 1e-6 and abs(dA5 - 0.0015) < 5e-5,
      f"Delta_N {N5['Delta']:+.4e}, dA {dA5:+.5f}", "+6.441e-04 +- 1e-6, +0.0015 +- 5e-5", "P5T1's Pal 5 canonical E_mid floor reproduced")

RT = [5, 7, 10, 14, 20, 25, 30, 40, 50, 70, 100, 150]
LS_SWEEP = [0.5, 1, 2, 5, 10, 15, 20, 25, 30, 40, 50]
RES = {}
for foot, a0 in A0.items():
    P("\n" + "-" * 110); P(f"  footing {foot} (a0 {a0:.4e})"); P("-" * 110)
    RES[foot] = {}
    for ek in ("E_hi", "E_mid"):
        Mb = EBR[foot][ek]; gR, Om2, dg = tidal_T(R0, Mb, a0)
        P(f"  [{ek}] M_b {Mb:.3e}: x_e at R0 {gR / a0:.4f}; Omega^2 {Om2:.3e}; dg/dR {dg:.3e}")
        rows = {}
        rts = RT if ek == "E_hi" else [10, 50, 150]   # D12: on E_mid, M is set from r_t on E_mid's own tide
        for rt in rts:
            M = rt ** 3 * (PC ** 3) * (Om2 - dg) / G / Msun
            for af in ((4.0, 3.0, 5.0) if (ek == "E_hi" and rt in (10, 50)) else (4.0,)):
                a_pc = rt / af; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
                Ls = [25.0, FLOOR[foot]]
                if ek == "E_hi" and af == 4.0 and rt in (10, 50):
                    Ls = sorted(set(Ls + LS_SWEEP))
                c = run_cluster(foot, Mb, R0, a_pc, y, Ls, mut=MUT)
                AN, AU = A01(c["N"]), A01(c["U"])
                B25 = A01(c["B"]["25.00"]); BF = A01(c["B"][f"{FLOOR[foot]:.2f}"])
                sw = (B25 - AN) / (AU - AN) if abs(AU - AN) >= 1e-4 else None
                c.update(M=M, a_pc=a_pc, y=y, AN=AN, AU=AU, AB25=B25, ABfloor=BF, s=sw,
                         A_eps={k: {e: Aof(c[k]["Delta"], e) for e in EPS} for k in ("N", "U")},
                         AB25_eps={e: Aof(c["B"]["25.00"]["Delta"], e) for e in EPS})
                rows[f"rt{rt}_a{af:g}"] = c
                P(f"    r_t {rt:5.0f} pc a=r_t/{af:g} M {M:9.3e} y {y:.4f}: rL1/rL2 N {c['N']['rL1']:.3f}/{c['N']['rL2']:.3f} a; "
                  f"Delta N {c['N']['Delta']:+.3e} U {c['U']['Delta']:+.3e} B25 {c['B']['25.00']['Delta']:+.3e}; "
                  f"A(0.1) N {AN:+.5f} U-N {AU - AN:+.5f} B25-N {B25 - AN:+.5f} Bfl-N {BF - AN:+.5f} s {('%.3f' % sw) if sw is not None else '-'}"
                  f"  (F_U {c['U']['F']:+.1e}, rout {c['rout_a']:.0f} a)")
        RES[foot][ek] = rows
    # uniform-field information (K3) at r_t 10 and 100, primary
    Mb = EBR[foot]["E_hi"]; gR, Om2, dg = tidal_T(R0, Mb, a0)
    for rt in (10, 100):
        M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
        set_cluster(R0, a_pc); gal, _, _ = NS["galactic_axis"](Mb, a0)
        grid, rout = grid_for(); xe = gR / a0
        svu = NS["RadialSolver"](grid, y, 0.0, lambda sd: np.full(np.shape(sd), xe), -1e7); svu.solve(tol=1e-11); NS["solved"](svu, "K3 uniform")
        svr = NS["RadialSolver"](grid, y, 0.0, lambda sd: np.array([g_mw(x * a_pc / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd)), -NS["DN"])
        svr.solve(tol=1e-11); NS["solved"](svr, "K3 radial")
        Fu, Fr = NS["self_force"](svu), NS["self_force"](svr)
        rc, pp, pm, mono = NS["axis_psi"](svu)
        php = S.plummer_phi(rc, y) + pp - Fu * rc; phm = S.plummer_phi(rc, y) + pm + Fu * rc
        Du = NS["saddles"](rc, php, phm, -y + mono[0], gal)["Delta"]
        RES[foot][f"K3_rt{rt}"] = dict(F_uniform=Fu, F_radial=Fr, Delta_U_uniform=Du, Delta_U_radial=RES[foot]["E_hi"][f"rt{rt if rt != 100 else 100}_a4"]["U"]["Delta"])
        check(f"K3_{foot}_rt{rt}", abs(Fu) < 0.05 * abs(Fr) and Fr != 0, f"F_u {Fu:+.2e}, F_r {Fr:+.2e}", "|F_u| < 0.05 |F_r|",
              f"self-force from the gradient; info: Delta_U uniform {Du:+.3e} vs radial {RES[foot][f'K3_rt{rt}']['Delta_U_radial']:+.3e}")

# ---------------------------------------------------------------- open clusters at their published r_t; halo globulars
OPEN = {"Hyades": 9.0, "Coma Ber": 6.9, "Praesepe": 10.8, "NGC 752": 9.4}
HALO = ["Pal 5", "NGC 5466", "NGC 288"]
TSV = os.path.join(ROOT, "real_research", "data", "globular_clusters", "baumgardt_gc_parameters.tsv")
CL = {}
for foot, a0 in A0.items():
    CL[foot] = {}
    Mb = EBR[foot]["E_hi"]; gR, Om2, dg = tidal_T(R0, Mb, a0)
    for nm, rt in OPEN.items():
        M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
        c = run_cluster(foot, Mb, R0, a_pc, y, [25.0, FLOOR[foot]], mut=MUT)
        CL[foot][nm] = dict(rt=rt, M=M, AN=A01(c["N"]), AU=A01(c["U"]), AB25=A01(c["B"]["25.00"]), ABfloor=A01(c["B"][f"{FLOOR[foot]:.2f}"]),
                            eps={k: {e: Aof(d["Delta"], e) for e in EPS} for k, d in (("N", c["N"]), ("U", c["U"]), ("B", c["B"]["25.00"]))})
        P(f"  [{foot}] {nm:9s} r_t {rt} pc (M from r_t {M:.0f} Msun): A(0.1) N {CL[foot][nm]['AN']:+.5f} U {CL[foot][nm]['AU']:+.5f} B25 {CL[foot][nm]['AB25']:+.5f}")
    Mbm = EBR[foot]["E_mid"]
    for nm in HALO:
        row = [l.rstrip("\n").split("\t") for l in open(TSV) if l.startswith(nm + "\t")][0]
        Rgc = NS["num"](row[4]); M = NS["mass_of"](row[7]); a_pc = float(row[11]); rtB = float(row[13])
        y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
        c = run_cluster(foot, Mbm, Rgc, a_pc, y, [25.0, FLOOR[foot]], mut=MUT)
        CL[foot][nm] = dict(Rgc=Rgc, M=M, a_pc=a_pc, rt_baumgardt=rtB, rL_N_pc=c["N"]["rL1"] * a_pc, AN=A01(c["N"]), AU=A01(c["U"]),
                            AB25=A01(c["B"]["25.00"]), ABfloor=A01(c["B"][f"{FLOOR[foot]:.2f}"]),
                            eps={k: {e: Aof(d["Delta"], e) for e in EPS} for k, d in (("N", c["N"]), ("U", c["U"]), ("B", c["B"]["25.00"]))})
        P(f"  [{foot}] {nm:9s} R_GC {Rgc} kpc M {M:.3e} a {a_pc} pc (Newton saddle {c['N']['rL1'] * a_pc:.1f} pc; Baumgardt r_t {rtB}): "
          f"A(0.1) N {CL[foot][nm]['AN']:+.5f} U {CL[foot][nm]['AU']:+.5f} B25 {CL[foot][nm]['AB25']:+.5f}")

# ---------------------------------------------------------------- gates K1, K4, K5, K6, K7, K8 (canonical, primary)
foot = "canonical"; a0 = A0[foot]; Mb = EBR[foot]["E_hi"]; gR, Om2, dg = tidal_T(R0, Mb, a0)
k1 = []; k4 = {}
for rt in (10, 100):
    M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
    set_cluster(R0, a_pc); gal, _, _ = NS["galactic_axis"](Mb, a0); grid, rout = grid_for()
    Bb, _ = formb_case(grid, y, 1e4, Mb, a0, gal); k1.append(abs(A01(Bb) - A01(newton_case(y, gal))))
    base = RES[foot]["E_hi"][f"rt{rt}_a4"]; dU0, dB0 = base["AU"] - base["AN"], base["AB25"] - base["AN"]
    for lab, gr in (("nper24", S.Grid2D(rin=1e-3, rout=rout, nper=24, Nt=16)), ("Nt32", S.Grid2D(rin=1e-3, rout=rout, nper=17, Nt=32))):
        c = run_cluster(foot, Mb, R0, a_pc, y, [25.0], gridpair=(gr, rout), mut=MUT)
        k4[f"rt{rt}_{lab}"] = max(abs(A01(c["U"]) - A01(c["N"]) - dU0), abs(A01(c["B"]["25.00"]) - A01(c["N"]) - dB0))
        P(f"   K4 r_t {rt} {lab}: change {k4[f'rt{rt}_{lab}']:.5f}")
ROUT = {}
for rt in (100, 150):   # D5: information, outer boundary DN/8 instead of DN/4
    M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
    set_cluster(R0, a_pc); ro = NS["DN"] / 8.0
    c = run_cluster(foot, Mb, R0, a_pc, y, [25.0], gridpair=(S.Grid2D(rin=1e-3, rout=ro, nper=17, Nt=16), ro), mut=MUT)
    base = RES[foot]["E_hi"][f"rt{rt}_a4"]
    ROUT[rt] = dict(dU=A01(c["U"]) - A01(c["N"]) - (base["AU"] - base["AN"]), dB=A01(c["B"]["25.00"]) - A01(c["N"]) - (base["AB25"] - base["AN"]))
    P(f"   D5 info r_t {rt}: rout DN/8 = {ro:.0f} a changes A_U-A_N by {ROUT[rt]['dU']:+.5f}, A_B-A_N by {ROUT[rt]['dB']:+.5f}")
check("K1", max(k1) < 1e-3, f"{max(k1):.2e}", "< 1e-3", "Newton limit: B at L* = 1e4 a = N (r_t 10, 100 pc)")
check("K4", max(k4.values()) < 0.002, f"{max(k4.values()):.5f}", "< 0.002", "convergence of A_U - A_N and A_B - A_N (nper 24, Nt 32)")
# K5 Newton saddles = Plummer tidal root; third-order sign/ratio
rt = 10; M = rt ** 3 * PC ** 3 * (Om2 - dg) / G / Msun; a_pc = rt / 4; y = G * M * Msun / ((a_pc * PC) ** 2 * a0)
set_cluster(R0, a_pc); gal, _, _ = NS["galactic_axis"](Mb, a0); N = newton_case(y, gal)
Tt = (Om2 - dg) * a_pc * PC / a0; rPl = math.sqrt((y / Tt) ** (2 / 3) - 1)
k5a = max(abs(N["rL1"] / rPl - 1), abs(N["rL2"] / rPl - 1))
T3 = (g_mw(R0 * 1.0001, Mb, a0) - 2 * gR + g_mw(R0 * 0.9999, Mb, a0)) / (0.0001 * R0 * kpc) ** 2
rJ = rt * PC
Dest = (1 / 3) * T3 * rJ ** 3 / a0 / (a_pc * PC) / (0.5 * (N["d1"] + N["d2"]))
k5b = np.sign(Dest) == np.sign(N["Delta"]) and 0.5 < N["Delta"] / Dest < 2.0
check("K5", k5a < 0.01 and k5b, f"off {k5a:.4f}; Delta_N {N['Delta']:+.3e} vs est {Dest:+.3e}", "< 0.01; sign, ratio [0.5, 2]", "Newton saddles and third-order term (r_t 10 pc)")
# K6 background vector (r faces 1e-4; theta faces at the grid's angular truncation)
grid, rout = grid_for(); xe = gR / a0
vfun = lambda sd: np.array([g_mw(x * a_pc / 1e3, Mb, a0) / a0 for x in np.atleast_1d(sd)]).reshape(np.shape(sd))
sv = NS["RadialSolver"](grid, y, 0.0, vfun, -NS["DN"])
DN = NS["DN"]; ss = np.linspace(DN - 210, DN + 210, 200001); vv = vfun(ss)
Ptab = np.concatenate([[0.0], np.cumsum(0.5 * (vv[1:] + vv[:-1]) * np.diff(ss))])
rho_, z_ = grid.r2d * np.sin(grid.t2d), grid.r2d * np.cos(grid.t2d)
Pc = np.interp(np.sqrt(rho_ ** 2 + (z_ + DN) ** 2), ss, Ptab)
mr, mt = grid.fr_r < 10, grid.ft_r < 10
k6r = np.max(abs((grid.Dr @ Pc)[mr] - sv.ber[mr])) / xe; k6t = np.max(abs((grid.Dt @ Pc)[mt] - sv.btt[mt])) / xe
tlim = 2 * (math.pi / grid.Nt) ** 2 / 24
check("K6", k6r < 1e-4 and k6t < tlim, f"r {k6r:.2e}, theta {k6t:.2e} x_e", f"< 1e-4, < {tlim:.2e}", "background vector = grad Phi_MW inside 10 a")
# K7 mirror (U)
sv1 = NS["RadialSolver"](grid, y, 0.0, vfun, -DN); sv1.solve(tol=1e-11); NS["solved"](sv1, "K7 a")
sv2 = NS["RadialSolver"](grid, y, 0.0, vfun, +DN); sv2.solve(tol=1e-11); NS["solved"](sv2, "K7 b")
pa = sv1.U[grid.n:].reshape(grid.Nr, grid.Nt); pb = sv2.U[grid.n:].reshape(grid.Nr, grid.Nt)
k7 = float(np.max(abs(pa - pb[:, ::-1])) / np.max(abs(pa))); F1 = NS["self_force"](sv1); k7F = abs(NS["self_force"](sv2) + F1) / abs(F1)
check("K7", k7 < 1e-8 and k7F < 1e-6, f"{k7:.2e}, {k7F:.2e}", "< 1e-8, < 1e-6", "mirror identity (U, r_t 10 pc)")
check("K8", not NS["SOLVE_FAIL"], f"{len(NS['SOLVE_FAIL'])} unconverged {NS['SOLVE_FAIL'][:3]}", "0", "every solve converged (res < 1e-10)")

# ---------------------------------------------------------------- L* sweep marks (C6's printed numbers only)
C6 = {"canonical": {24: 1.86e-34, 50: 2.05e-35, 90: 3.52e-36}, "alt": {24: 1.58e-34, 50: 1.75e-35, 90: 3.00e-36}}


def q2(foot, L):
    t = C6[foot]; xs = np.log([24, 50, 90]); ys = np.log([t[24], t[50], t[90]])
    if L <= 50:   # power law through 24 and 50 (extrapolated below 24)
        sl = (ys[1] - ys[0]) / (xs[1] - xs[0]); return float(math.exp(ys[0] + sl * (math.log(L) - xs[0])))
    return float(math.exp(np.interp(math.log(L), xs, ys)))


P("\n  C6 Route N Cassini bound: passes for L* >= 0.069 pc (canonical) / 0.063 pc (alt): every swept L* is above it.")
P("\n" + "=" * 110); P("  L* sweep (information; L* = 25 pc stays ADOPTED). A(0.1) B - N at r_t 10 and 50 pc, primary Galaxy, a = r_t/4")
SW = {}
for foot in A0:
    SW[foot] = []
    for L in LS_SWEEP:
        r10 = RES[foot]["E_hi"]["rt10_a4"]; r50 = RES[foot]["E_hi"]["rt50_a4"]
        d10 = A01(r10["B"][f"{L:.2f}"]) - r10["AN"]; d50 = A01(r50["B"][f"{L:.2f}"]) - r50["AN"]
        Q = q2(foot, L); mars = 0.173 * (24 / L) ** 2; sat = 0.035 * (24 / L) ** 2; wb = 8.1e-6 * (24 / L) ** 2
        m = dict(L=L, dB_rt10=d10, dB_rt50=d50, dU_rt10=r10["AU"] - r10["AN"], dU_rt50=r50["AU"] - r50["AN"], Q2=Q,
                 cassini="PASSES" if Q < 9.0e-27 else "FAILS", mars=mars, saturn=sat, planets="PASSES" if (mars < 1 and sat < 1) else "FAILS",
                 wb_gm1=wb, wb="NEWTONIAN KEPT" if wb < 1e-3 else "NOT KEPT", wb_extrap=L < 2)
        SW[foot].append(m)
        P(f"  [{foot}] L* {L:5.1f} pc: B-N r_t10 {d10:+.5f} (U-N {m['dU_rt10']:+.5f}), r_t50 {d50:+.5f} (U-N {m['dU_rt50']:+.5f}) | "
          f"Cassini Q2 {Q:.2e}{' (EXTRAPOLATED)' if L < 24 else ''} {m['cassini']} | Mars {mars:.3f} Saturn {sat:.3f} {m['planets']} | WB gamma-1 {wb:.1e} {m['wb']}{' (EXTRAPOLATED)' if L < 2 else ''}")

# ---------------------------------------------------------------- words
P("\n" + "=" * 110)
gates_ok = all(c["ok"] for c in CHK.values())
WORDS = {}
for foot in A0:
    rows = RES[foot]["E_hi"]
    def split(rts):
        return max(abs(rows[f"rt{r}_a4"]["AU"] - rows[f"rt{r}_a4"]["AB25"]) for r in rts)
    so, sh = split([7, 10, 14]), split([50, 70, 100])
    w_open = "SPLIT VISIBLE" if so >= 0.035 else "NO POWER (STATIC PROXY)"
    w_halo = "SPLIT VISIBLE" if sh >= 0.035 else "NO POWER (STATIC PROXY)"
    dUs = [abs(rows[f"rt{r}_a4"]["AU"] - rows[f"rt{r}_a4"]["AN"]) for r in RT]
    if all(d < 1e-4 for d in dUs):
        w_sw = "NO SWITCH TO SEE"
    else:
        lo = [rows[f"rt{r}_a4"]["s"] for r in RT if r <= 10]; hi = [rows[f"rt{r}_a4"]["s"] for r in RT if r >= 70]
        w_sw = "SWITCH ACROSS L*" if (all(s is not None and 0 <= s <= 0.25 for s in lo) and all(s is not None and s >= 0.75 for s in hi)) else "NO SWITCH"   # D3: s >= 0
        neg = [r for r in RT if rows[f"rt{r}_a4"]["s"] is not None and rows[f"rt{r}_a4"]["s"] < 0]
        if neg: w_sw += f" (s < 0, form B opposite to the law, at r_t {neg} pc)"
    d10 = rows["rt10_a4"]["AU"] - rows["rt10_a4"]["AN"]; b10 = rows["rt10_a4"]["AB25"] - rows["rt10_a4"]["AN"]
    w_sign = "LEADING RICHER" if d10 > 0 else "TRAILING RICHER"
    if not gates_ok:
        w_open = w_halo = w_sw = w_sign = "NOT EVALUABLE"   # D4
    WORDS[foot] = dict(open=w_open, open_split=so, halo=w_halo, halo_split=sh, switch=w_sw, sign=w_sign, dU_rt10=d10, dB_rt10=b10,
                       s_profile={r: rows[f"rt{r}_a4"]["s"] for r in RT})
    P(f"  [{foot}] open class (r_t 7-14): {w_open} (max |A_U - A_B| {so:.5f} vs 0.035) | halo class (50-100): {w_halo} ({sh:.5f}) | "
      f"{w_sw} | SIGN {w_sign} (U-N {d10:+.5f}, B-N {b10:+.5f} at r_t 10)")
    P(f"      s(r_t): " + ", ".join(f"{r}:{('%.2f' % v) if v is not None else '-'}" for r, v in WORDS[foot]["s_profile"].items()))
P(f"  gates: {'all PASS' if gates_ok else 'FAILED: ' + ', '.join(k for k, c in CHK.items() if not c['ok'])}")
P("  REST reading only (CQ2 MOVE: form B = Newton, 0 by construction). kappa = 1/2 and 5.41 FITTED; L* = 25 pc stays ADOPTED; adopts nothing.")
P(f"  wall {time.time() - T0:.1f} s")


def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return o


R.update(checks=CHK, results=RES, clusters=CL, sweep=SW, words=WORDS, gates_ok=gates_ok, solve_fail=NS["SOLVE_FAIL"])
open(os.path.join(HERE, f"tta1_stage1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(clean(R), open(os.path.join(HERE, f"tta1_stage1{TAG}.json"), "w"), indent=1)
if MUT:   # D1: M1 is caught (exit 1) only if the SIGN word flips against the real run on both footings
    real = json.load(open(os.path.join(HERE, "tta1_stage1.json")))["words"]
    flips = {f: (real[f]["sign"], WORDS[f]["sign"]) for f in A0}
    for f, (a, b) in flips.items():
        P(f"  M1 [{f}] SIGN real {a} -> mutated {b}: {'FLIPPED' if a != b else 'NOT FLIPPED'}")
    caught = all(a != b and "NOT EVALUABLE" not in (a, b) for a, b in flips.values())
    P(f"  M1 {'CAUGHT (exit 1)' if caught else 'NOT CAUGHT: the lane fails (exit 0)'}")
    open(os.path.join(HERE, f"tta1_stage1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if caught else 0)
sys.exit(0 if gates_ok else 1)

#!/usr/bin/env python3
"""CTS1 numbers (FROZEN_CRITERIA.md sections 3-4): a clock-time stiffness mu(a) re-graded on the action's own linear
dynamics. Arm J = the record's solver unchanged (single-fluid cold self-coupling 1 - jeans); arm S = the same solver with
the ONE line A[:, 1, 0] = 1.5 * Od / (1 + jeans). jeans = (k / (a mu(a)))^2, mu physical per Mpc, lambda = 2 pi / mu.
    OMP_NUM_THREADS=1 nice -n 15 python3 cts1_grade.py            -> cts1_grade.out / .json
    OMP_NUM_THREADS=1 nice -n 15 python3 cts1_grade.py --mutate   -> cts1_grade_MUTATE.out / .json
Harness: SV5's loaders, read-only (QX3 iter3 background + CLASS, QX7 iter_3 solve_gen, PR4 limber_ratio / best_amp_chi2).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, json, math, difflib, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SV5 = os.path.join(REPO, "closure_2026_11_06", "SV5_growth_mechanism")
QX7 = os.path.join(REPO, "closure_2026_11_06", "QX7_unified_cold_switch", "iter_3_de_fraction_switch", "qx7_iter3.py")
sys.path.insert(0, SV5)
import sv5_common as C

MUT = "--mutate" in sys.argv; TAG = "cts1_grade_MUTATE" if MUT else "cts1_grade"; OUT = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))

N3 = C.load_growth(); solve_gen, g2gen, I2 = N3["solve_gen"], N3["g2gen"], N3["I2"]
MC, H0 = N3["M"], N3["H0"]; h = H0 / 100.0
LINE = float(I2.DCHI2_LINE); DUST = 1e8          # SV5's DUST (sv5_t0_iter3.py), physical per Mpc
T0J = json.load(open(os.path.join(SV5, "sv5_t0.json")))

# ------------------------------------------------------------------ arm S: own copy of solve_gen, ONE line changed
LINE_J = "A[:, 1, 0] = 1.5 * Od * (1 - jeans)"
LINE_S = "A[:, 1, 0] = 1.5 * Od / (1 + jeans)"
SOLVE_S_SRC = '''def solve_gen(kJ):
    lna_t, lnH_t, dlnH_t, H0c, Om_b0, Om_d0, ai, adec, lnz, kgrid, nk = (N3[k] for k in ("lna_t", "lnH_t", "dlnH_t", "H0c", "Om_b0", "Om_d0", "ai", "adec", "lnz", "kgrid", "nk"))
    grid = np.unique(np.concatenate([np.linspace(_m.log(ai), 0.0, 6001), lnz]))
    y = np.zeros((nk, 4)); y[:, 0] = ai; y[:, 1] = ai
    rec = {}; tset = {float(x): i for i, x in enumerate(lnz)}; I4 = np.eye(4)[None, :, :]
    for n in range(len(grid) - 1):
        hh = grid[n + 1] - grid[n]; lna = 0.5 * (grid[n] + grid[n + 1]); a = _m.exp(lna)
        E2 = _m.exp(2 * np.interp(lna, lna_t, lnH_t)) / H0c**2; dl = float(np.interp(lna, lna_t, dlnH_t))
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; on = a > adec
        jeans = (kgrid / (a * kJ(a))) ** 2
        A = np.zeros((nk, 4, 4)); A[:, 0, 1] = 1; A[:, 1, 0] = 1.5 * Od / (1 + jeans); A[:, 1, 1] = -(2 + dl)
        if on:
            A[:, 1, 2] = 1.5 * Ob; A[:, 2, 3] = 1; A[:, 3, 0] = 1.5 * Od; A[:, 3, 2] = 1.5 * Ob; A[:, 3, 3] = -(2 + dl)
        y = np.linalg.solve(I4 - 0.5 * hh * A, ((I4 + 0.5 * hh * A) @ y[:, :, None]))[:, :, 0]
        t = float(grid[n + 1])
        if t in tset: rec[tset[t]] = y.copy()
    zgrid = N3["zgrid"]; dm = np.empty((nk, len(zgrid)))
    for jz in range(len(zgrid)):
        yy = rec[jz]; a = 1 / (1 + zgrid[jz]); E2 = _m.exp(2 * np.interp(_m.log(a), lna_t, lnH_t)) / H0c**2
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; dm[:, jz] = (Od * yy[:, 0] + Ob * yy[:, 2]) / (Od + Ob)
    return dm
'''
S7 = open(QX7).read(); BLK = S7[S7.index("# ---- generalised G2' solver"):S7.index("d_iter3 = g2(")]
SRC_J = BLK[BLK.index("def solve_gen(kJ):"):BLK.index("def g2gen(kJ):")]
def build(src):
    ns = dict(np=np, N3=N3, _m=math); exec(src, ns); return ns["solve_gen"]
SRC_USE = SOLVE_S_SRC.replace(LINE_S, LINE_J) if MUT else SOLVE_S_SRC
solve_S = build(SRC_USE)
def g2S(kJ):   # identical to g2gen's body, with solve_S
    Rr = solve_S(kJ) / N3["ref"]; S = I2.limber_ratio(MC, H0, N3["kgrid"], N3["zgrid"], Rr); c, _ = I2.best_amp_chi2(N3["X0"] * S)
    return float(c - N3["c0"])
ARMS = {"J": (solve_gen, g2gen), "S": (solve_S, g2S)}
SIGA, _ = C.sigma_A_rel(N3); A_REF = I2.best_amp_chi2(N3["X0"])[1]
def amp_shift(solver, kJ):   # reported beside G-H5 (not a gate): the refitted PR4 amplitude against the reference fit
    Rr = solver(kJ) / N3["ref"]; S = I2.limber_ratio(MC, H0, N3["kgrid"], N3["zgrid"], Rr); _, A = I2.best_amp_chi2(N3["X0"] * S)
    return float(A / A_REF - 1)

P(f"CTS1 numbers {'(MUTATE: arm S carries the planted single-fluid factor)' if MUT else ''}. Information only; adopts nothing; "
  "changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
P(f"Harness: SV5 load_growth. Background CLASS h {h:.4f}; dchi2 line I2.DCHI2_LINE = {LINE}; DUST = {DUST:g} per Mpc; "
  f"harness k grid {N3['kgrid'][0]:.0e}-{N3['kgrid'][-1]:g} per Mpc ({N3['nk']}), z grid {N3['zgrid'][0]:.2f}-{N3['zgrid'][-1]:.1f} ({len(N3['zgrid'])})")
dif = [l for l in difflib.unified_diff(SRC_J.rstrip().splitlines(), SRC_USE.rstrip().splitlines(), "solve_gen (QX7 iter_3, arm J)",
                                       "solve_gen (CTS1 copy, arm S)", lineterm="", n=0)]
P("Diff of the two solvers (unified, 0 context):"); [P("  " + l) for l in dif]
nchg = sum(1 for l in dif if (l.startswith("+") or l.startswith("-")) and not l.startswith("+++") and not l.startswith("---"))
P(f"Changed lines: {nchg} ({'one line replaced, as frozen' if nchg == 2 else ('none: arms identical (MUTATE)' if nchg == 0 else 'UNEXPECTED')})")

# ------------------------------------------------------------------ histories mu(a)
def mu_step(lam_L, zs):           # SV5 kJ_from_lam form: dust for z >= zs, 2 pi / lam_L below
    lamf = lambda z: lam_L if z < zs else 0.0
    return lambda a: 2 * np.pi / max(lamf(1 / a - 1), 2 * np.pi / DUST)
def mu_const_below(mu_L, zs):
    return lambda a: (mu_L if (1 / a - 1) < zs else DUST)
lna_t = N3["lna_t"]; H_t = np.exp(N3["lnH_t"])    # CLASS H(a) in 1/Mpc on the harness table
t_t = 1.0 / (2.0 * H_t[0]) + np.concatenate([[0.0], np.cumsum(0.5 * (1 / H_t[1:] + 1 / H_t[:-1]) * np.diff(lna_t))])
def t_of_z(z): return float(np.interp(math.log(1 / (1 + z)), lna_t, t_t))
T05 = t_of_z(0.5)
def mu_pow(mu_h, q):
    return lambda a: min(mu_h * (T05 / float(np.interp(math.log(a), lna_t, t_t))) ** q, DUST)
MU_F = 17.02; LA05, LA2, LA3 = math.log(1 / 1.5), math.log(1 / 3.0), math.log(1 / 4.0)
def mu_floor(mu_h, dust_above_z3=False):
    def f(a):
        la = math.log(a); z = 1 / a - 1
        if dust_above_z3 and z > 3.0: return DUST
        if z >= 2.0: return MU_F
        if z <= 0.5: return mu_h
        w = (la - LA05) / (LA2 - LA05); return math.exp(math.log(mu_h) + w * (math.log(MU_F) - math.log(mu_h)))
    return f

# ------------------------------------------------------------------ T^2 on chosen k and z (harness grids swapped in memory only)
KLIST = [0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 1.0]; KH = 1.0 * h
KS8 = np.geomspace(1e-3, 10.0, 161)
KT = np.unique(np.concatenate([KLIST, [KH], KS8])); IL = [int(np.argmin(abs(KT - k))) for k in KLIST]; IH = int(np.argmin(abs(KT - KH)))
ZT = np.array([0.0, 0.3, 0.5])
def swapped(fn, kJ):
    keep = {k: N3[k] for k in ("kgrid", "nk", "zgrid", "lnz")}
    N3["kgrid"] = KT; N3["nk"] = len(KT); N3["zgrid"] = ZT; N3["lnz"] = np.log(1 / (1 + ZT))
    try: return fn(kJ)
    finally: N3.update(keep)
REF_T = swapped(solve_gen, lambda a: np.inf)       # jeans = 0 exactly: the dust reference
PLIN = np.array([MC.pk_lin(float(k), 0.0) for k in KT]); R8 = 8.0 / h
W8 = (lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3)(KT * R8)
def T2_and_s8(solver, kJ):
    T2 = (swapped(solver, kJ) / REF_T) ** 2
    s8 = math.sqrt(TRAPZ(PLIN * T2[:, 0] * W8 ** 2 * KT ** 3, np.log(KT)) / TRAPZ(PLIN * W8 ** 2 * KT ** 3, np.log(KT)))
    tab = {f"z{z:g}": {f"k{k:g}": float(T2[i, j]) for k, i in zip(KLIST, IL)} for j, z in enumerate(ZT)}
    return dict(T2=tab, T2_kh_z0=float(T2[IH, 0]), T2_kh=[float(x) for x in T2[IH]], sigma8_ratio_est=s8,
                sigma8_loss_est=1 - s8, _T2z0=T2[:, 0])

def grade(kJ, arms=("J", "S")):
    r = {}
    for an in arms:
        sol, g2 = ARMS[an]; d = g2(kJ); t = T2_and_s8(sol, kJ); da = amp_shift(sol, kJ)
        r[an] = dict(dchi2=d, amp_shift=da, amp_pull=da / SIGA, GH5=bool(d <= LINE), GH6_T2=bool(t["T2_kh_z0"] >= 0.835), s8_le_1pct_est=bool(t["sigma8_loss_est"] <= 0.01),
                     **{k: v for k, v in t.items() if not k.startswith("_")})
    return r
def t2row(t): return " ".join(f"{v:.3f}" for v in t["T2"]["z0"].values())

BOUNDS = {"canonical": {"SV5_T0.3": 2 * np.pi / 19.952623149688797, "MK1_KiDS": 1.00},
          "alt": {"SV5_T0.3": 2 * np.pi / 19.952623149688797, "MK1_KiDS": 0.765}}
REPORTED_BOUND = ("C56_KiDS(reported)", 0.063)
RES = dict(lane="CTS1 numbers", mutate=MUT, sigma_A_rel=SIGA, A_ref=A_REF, line=LINE, DUST=DUST, h=h, solver_diff=dif, changed_lines=nchg, bounds=BOUNDS)

if MUT:
    # M1: planted single-fluid factor must reproduce arm J
    hs = {"step lam20 zs0.5": mu_step(20.0, 0.5), "step lam1 zs1.0": mu_step(1.0, 1.0), "E-host SV5": mu_const_below(BOUNDS["canonical"]["SV5_T0.3"], 0.5),
          "E-host MK1 alt": mu_const_below(0.765, 0.5), "pow q4 SV5": mu_pow(BOUNDS["canonical"]["SV5_T0.3"], 4)}
    m1 = {}
    for nm, kJ in hs.items():
        dJ, dS = solve_gen(kJ), solve_S(kJ); cJ, cS = g2gen(kJ), g2S(kJ)
        m1[nm] = dict(max_abs_dm=float(np.max(np.abs(dJ - dS))), dchi2_J=cJ, dchi2_S_planted=cS)
        P(f"M1 [{nm}]: max |dm_J - dm_S(planted)| {m1[nm]['max_abs_dm']:.3e}; dchi2 J {cJ:.6f} / S(planted) {cS:.6f}")
    ok1 = all(v["max_abs_dm"] == 0.0 and v["dchi2_J"] == v["dchi2_S_planted"] for v in m1.values())
    P(f"M1 planted single-fluid factor reproduces arm J exactly: {'PASS' if ok1 else 'FAIL'}")
    # M2: E-host with mu_L -> dust must give dchi2 0 (both arms, true arm S restored)
    solve_S_true = build(SOLVE_S_SRC)
    def g2S_true(kJ):
        Rr = solve_S_true(kJ) / N3["ref"]; S = I2.limber_ratio(MC, H0, N3["kgrid"], N3["zgrid"], Rr); c, _ = I2.best_amp_chi2(N3["X0"] * S)
        return float(c - N3["c0"])
    kd = mu_const_below(DUST, 0.5); m2 = dict(J=g2gen(kd), S=g2S_true(kd))
    ok2 = all(abs(v) < 1e-6 for v in m2.values())
    P(f"M2 E-host with mu_L -> dust: dchi2 J {m2['J']:.3e}, S {m2['S']:.3e} -> {'PASS' if ok2 else 'FAIL'} (|dchi2| < 1e-6)")
    # M3: the true arm S on the same history differs from arm J (the change bites)
    kb = mu_step(20.0, 0.5); m3 = dict(J=g2gen(kb), S=g2S_true(kb))
    P(f"M3 (beside) true arm S vs arm J at lambda 20 Mpc, z_s 0.5: dchi2 J {m3['J']:.2f}, S {m3['S']:.2f} -> {'differs' if abs(m3['J'] - m3['S']) > 1e-3 else 'SAME'}")
    RES.update(M1=m1, M1_pass=ok1, M2=m2, M2_pass=ok2, M3=m3, MUTATE_pass=bool(ok1 and ok2))
    P(f"MUTATE: {'PASS' if (ok1 and ok2) else 'FAIL'}  [{time.time() - T0:.0f} s]")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if (ok1 and ok2) else 1)

# ------------------------------------------------------------------ K0: arm J reproduces SV5 T0.2
k0 = []; worst = 0.0
for ls, row in T0J["T02"].items():
    for zs, ref in row["dchi2"].items():
        d = g2gen(mu_step(float(ls), float(zs))); rel = abs(d - ref) / max(abs(ref), 1e-300); worst = max(worst, rel)
        k0.append(dict(lam=float(ls), zs=float(zs), sv5=ref, armJ=d, rel=rel))
K0 = bool(worst <= 1e-9)
P(f"K0 arm J vs SV5 T0.2 ({len(k0)} cells): max relative difference {worst:.3e} -> {'PASS' if K0 else 'FAIL'}")
RES["K0"] = dict(rows=k0, max_rel=worst, pass_=K0)
if not K0:
    RES["word"] = "NOT EVALUABLE (K0 FAILED)"; P(RES["word"])
    for r in k0: P(f"  lam {r['lam']:g} zs {r['zs']}: SV5 {r['sv5']:.6f} armJ {r['armJ']:.6f} rel {r['rel']:.2e}")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(2)

# ------------------------------------------------------------------ K1: mu = dust
k1 = grade(lambda a: DUST)
ok_k1 = all(abs(k1[a]["dchi2"]) < 1e-6 and abs(k1[a]["T2_kh_z0"] - 1) < 1e-6 and
            all(abs(v - 1) < 1e-6 for zz in k1[a]["T2"].values() for v in zz.values()) for a in k1)
P(f"K1 mu = dust: dchi2 J {k1['J']['dchi2']:.2e} S {k1['S']['dchi2']:.2e}; max |T^2 - 1| J "
  f"{max(abs(v - 1) for zz in k1['J']['T2'].values() for v in zz.values()):.2e} S {max(abs(v - 1) for zz in k1['S']['T2'].values() for v in zz.values()):.2e} -> {'PASS' if ok_k1 else 'FAIL'}")
RES["K1"] = dict(row=k1, pass_=ok_k1)

# ------------------------------------------------------------------ (i) step grid
ZS = [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]; LAMS = [1.0, 3.0, 2 * np.pi, 2 * np.pi / 0.765, 10.0, 20.0, 30.0]
STEP = {}
P("(i) step grid: dust for z >= z_s, mu_L = 2 pi / lambda_L below. dchi2 arm J | arm S; T^2(k = 1 h/Mpc, z 0) J | S")
for lam in LAMS:
    for zs in ZS:
        STEP[f"{lam:.4f}|{zs}"] = dict(lam=lam, mu=2 * np.pi / lam, zs=zs, **grade(mu_step(lam, zs)))
    P(f"  lambda_L {lam:7.3f} Mpc (mu {2 * np.pi / lam:.3f}): " + ", ".join(
        f"z_s {zs}: {STEP[f'{lam:.4f}|{zs}']['J']['dchi2']:.2f}|{STEP[f'{lam:.4f}|{zs}']['S']['dchi2']:.2f} "
        f"T2 {STEP[f'{lam:.4f}|{zs}']['J']['T2_kh_z0']:.3f}|{STEP[f'{lam:.4f}|{zs}']['S']['T2_kh_z0']:.3f}" for zs in ZS))
RES["step"] = STEP

# M-mono on arm S: T^2(k, z 0) non-decreasing as mu_L rises (lambda falls) and as z_s falls
def t2vec(c): return np.array(list(c["S"]["T2"]["z0"].values()) + [c["S"]["T2_kh_z0"]])
viol = []
for zs in ZS:
    for l1, l2 in zip(LAMS, LAMS[1:]):     # lambda rising = mu falling: T^2 must not rise
        lo, hi = sorted([l1, l2]); a_, b_ = t2vec(STEP[f"{lo:.4f}|{zs}"]), t2vec(STEP[f"{hi:.4f}|{zs}"])   # a_: larger mu
        d = float(np.max(b_ - a_))
        if d > 1e-9: viol.append(dict(kind="mu", zs=zs, lam_lo=lo, lam_hi=hi, size=d))
for lam in LAMS:
    for z1, z2 in zip(ZS, ZS[1:]):         # z_s falling: T^2 must not fall
        a_, b_ = t2vec(STEP[f"{lam:.4f}|{z1}"]), t2vec(STEP[f"{lam:.4f}|{z2}"])  # a_: later switch
        d = float(np.max(b_ - a_))
        if d > 1e-9: viol.append(dict(kind="zs", lam=lam, zs_lo=z1, zs_hi=z2, size=d))
MMONO = not viol
P(f"M-mono (arm S, T^2(k, z 0) on k {KLIST} + 1 h/Mpc): {'PASS' if MMONO else 'FAIL'}; violations {len(viol)}" +
  (f", largest {max(v['size'] for v in viol):.2e}" if viol else ""))
for v in viol[:12]: P(f"  {v}")
# beside: dchi2 monotonicity in arm S (amplitude refit can be non-monotone)
dv = []
for zs in ZS:
    for l1, l2 in zip(LAMS, LAMS[1:]):
        d = STEP[f"{l1:.4f}|{zs}"]["S"]["dchi2"] - STEP[f"{l2:.4f}|{zs}"]["S"]["dchi2"]
        if d > 1e-6: dv.append((zs, l1, l2, d))
P(f"  beside: arm S dchi2 non-decreasing in lambda_L at fixed z_s: {'yes' if not dv else f'no, {len(dv)} cases, largest {max(x[3] for x in dv):.2f}'}")
RES["M_mono"] = dict(pass_=MMONO, violations=viol, dchi2_lambda_nonmono=dv)

# ------------------------------------------------------------------ (ii) E-host, (iii) power laws, (iv) forest floor
EH, PW, FF = {}, {}, {}
P("(ii) E-host: dust for z > 0.5 (z >= 0.5 as in the step rule), the host bound below")
allb = {f: dict(BOUNDS[f]) for f in BOUNDS}
for f in allb: allb[f][REPORTED_BOUND[0]] = REPORTED_BOUND[1]
cache = {}
for f, bs in allb.items():
    for bn, mu in bs.items():
        if mu not in cache: cache[mu] = grade(mu_const_below(mu, 0.5))
        EH[f"{f}|{bn}"] = dict(footing=f, bound=bn, mu=mu, lam=2 * np.pi / mu, **cache[mu])
        g = cache[mu]
        P(f"  [{f}] {bn} mu {mu:.4f} (lambda {2 * np.pi / mu:.2f} Mpc): dchi2 J {g['J']['dchi2']:.2f} | S {g['S']['dchi2']:.2f}; "
          f"T^2(1 h/Mpc, z0) J {g['J']['T2_kh_z0']:.3f} | S {g['S']['T2_kh_z0']:.3f}; sigma8 loss est J {100 * g['J']['sigma8_loss_est']:.2f} % | S {100 * g['S']['sigma8_loss_est']:.2f} %")
        P(f"      arm S T^2 z0 k {KLIST}: {t2row(g['S'])}; refitted PR4 amplitude (beside, not a gate) J {100 * g['J']['amp_shift']:+.2f} % | S {100 * g['S']['amp_shift']:+.2f} % (S {g['S']['amp_pull']:+.2f} sigma_A)")
RES["E_host"] = EH
P(f"(iii) power laws in cosmic time: mu = mu_host (t(z 0.5) / t)^q; t from the harness H table; t(z 0.5)/t(z 2) = {T05 / t_of_z(2.0):.4f}")
for mun, mu in sorted({(bn, v) for bs in BOUNDS.values() for bn, v in bs.items()}, key=lambda x: x[1]):
    for q in (3, 4, 6):
        kJ = mu_pow(mu, q); mz2 = kJ(1 / 3.0); g = grade(kJ)
        PW[f"{mu:.4f}|{q}"] = dict(mu_host=mu, q=q, mu_z2=mz2, forest_check=bool(mz2 >= MU_F), **g)
        P(f"  mu_host {mu:.4f} q {q}: mu(z 2) {mz2:.2f} vs 17.02 -> {'ok' if mz2 >= MU_F else 'BELOW'}; dchi2 J {g['J']['dchi2']:.2f} | S {g['S']['dchi2']:.2f}; "
          f"T^2(1 h/Mpc, z0) J {g['J']['T2_kh_z0']:.3f} | S {g['S']['T2_kh_z0']:.3f}; sigma8 loss est S {100 * g['S']['sigma8_loss_est']:.2f} %; amp S {100 * g['S']['amp_shift']:+.2f} %")
RES["power"] = PW
P("(iv) forest floor (reported): mu = 17.02 at z >= 2, log-linear in ln a to mu_host at z 0.5, mu_host below; variant: dust above z 3")
for mu in sorted({v for bs in BOUNDS.values() for v in bs.values()}):
    for var in (False, True):
        g = grade(mu_floor(mu, var)); FF[f"{mu:.4f}|{'dust>z3' if var else 'literal'}"] = dict(mu_host=mu, dust_above_z3=var, **g)
        P(f"  mu_host {mu:.4f} {'dust above z 3' if var else 'literal (17.02 at all z >= 2)'}: dchi2 J {g['J']['dchi2']:.2f} | S {g['S']['dchi2']:.2f}; "
          f"T^2(1 h/Mpc, z0) J {g['J']['T2_kh_z0']:.3f} | S {g['S']['T2_kh_z0']:.3f}")
RES["forest_floor"] = FF

# ------------------------------------------------------------------ words (frozen section 4), per footing
orig = grade(mu_step(20.0, 0.5)); RES["orig_row"] = orig
WORDS = {}
for f in BOUNDS:
    dS = orig["S"]["dchi2"]; ow = "DOES NOT SURVIVE" if dS <= LINE else "SURVIVES"
    def passes(bn):
        g = EH[f"{f}|{bn}"]["S"]; return bool(g["GH5"] and g["GH6_T2"]), g
    bstrict = min(BOUNDS[f], key=lambda k: BOUNDS[f][k]); bweak = max(BOUNDS[f], key=lambda k: BOUNDS[f][k])
    ps, gs = passes(bstrict); pw, gw = passes(bweak)
    if ps and pw: lw = "WINDOW OPEN (linear response)"
    elif ps != pw: lw = "WINDOW OPEN ONLY UNDER THE WEAKER HOST BOUND" if pw else "WINDOW OPEN (linear response) [stricter passes, weaker fails: inconsistent ordering]"
    else:
        gn = []
        if not (gs["GH5"] or gw["GH5"]): gn.append("G-H5")
        if not (gs["GH6_T2"] or gw["GH6_T2"]): gn.append("G-H6 (T^2 part)")
        if not gn: gn.append("G-H5 under one bound, G-H6 under the other")
        lw = f"CLOSED ON THE ACTION'S LINEAR DYNAMICS ({', '.join(gn)})"
    WORDS[f] = dict(original_reason=ow, original_inputs=dict(armS_dchi2=dS, armJ_dchi2=orig["J"]["dchi2"], line=LINE),
                    lane=lw, stricter=bstrict, weaker=bweak,
                    lane_inputs={b: dict(mu=BOUNDS[f][b], dchi2_S=EH[f"{f}|{b}"]["S"]["dchi2"], GH5=EH[f"{f}|{b}"]["S"]["GH5"],
                                         T2_kh_z0_S=EH[f"{f}|{b}"]["S"]["T2_kh_z0"], GH6_T2=EH[f"{f}|{b}"]["S"]["GH6_T2"],
                                         sigma8_loss_est_S=EH[f"{f}|{b}"]["S"]["sigma8_loss_est"]) for b in BOUNDS[f]})
    P(f"WORD [{f}] ORIGINAL REASON: {ow}  (arm S, lambda_s 20 Mpc, z_s 0.5: dchi2 {dS:.2f} vs line {LINE}; arm J {orig['J']['dchi2']:.2f}; "
      f"beside: refitted amplitude S {100 * orig['S']['amp_shift']:+.2f} % = {orig['S']['amp_pull']:+.2f} sigma_A, sigma_A,rel {SIGA:.4f})")
    P(f"WORD [{f}] Lane: {lw}  (stricter {bstrict} mu {BOUNDS[f][bstrict]:.4f}: dchi2 S {gs['dchi2']:.2f} G-H5 {'PASS' if gs['GH5'] else 'FAIL'}, "
      f"T^2 {gs['T2_kh_z0']:.3f} G-H6(T^2) {'PASS' if gs['GH6_T2'] else 'FAIL'}; weaker {bweak} mu {BOUNDS[f][bweak]:.4f}: dchi2 S {gw['dchi2']:.2f} "
      f"G-H5 {'PASS' if gw['GH5'] else 'FAIL'}, T^2 {gw['T2_kh_z0']:.3f} G-H6(T^2) {'PASS' if gw['GH6_T2'] else 'FAIL'}; sigma8 part NOT GRADED)")
RES["words"] = WORDS
P(f"done [{time.time() - T0:.0f} s]")
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

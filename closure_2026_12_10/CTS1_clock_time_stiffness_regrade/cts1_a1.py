#!/usr/bin/env python3
"""CTS1 addendum A1 (FROZEN_CRITERIA_A1.md): the lane's grade repeated on the record's corrected lensing kernel (GL1's
limber_n, weight x (chi / (L + 1/2))^n; n = 4 standing, n = 0 pre-correction), plus the same-epoch rows cited from MK1.
    OMP_NUM_THREADS=1 nice -n 15 python3 cts1_a1.py            -> cts1_a1.out / .json
    OMP_NUM_THREADS=1 nice -n 15 python3 cts1_a1.py --mutate   -> cts1_a1_MUTATE.out / .json
Reuses cts1_grade.py's setup (harness load, arm S copy, histories, T^2) by executing its source up to its bound table,
with output captured; cts1_grade.py and its outputs are not changed. The harness module is not patched.
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, json, math, io, contextlib, difflib, inspect, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "cts1_a1_MUTATE" if MUT else "cts1_a1"; OUT = []; T0 = time.time()
def P(s=""): print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ the first result's setup, executed read-only
GSRC = open(os.path.join(HERE, "cts1_grade.py")).read(); CUT = GSRC.index("BOUNDS = {")
G = {"__file__": os.path.join(HERE, "cts1_grade.py"), "__name__": "cts1_grade_setup"}
argv0, sys.argv = sys.argv, [os.path.join(HERE, "cts1_grade.py")]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(GSRC[:CUT], G["__file__"], "exec"), G)
sys.argv = argv0
N3, I2, MC, H0, C = G["N3"], G["I2"], G["MC"], G["H0"], G["C"]
solve_gen, solve_S, build, SOLVE_S_SRC = G["solve_gen"], G["solve_S"], G["build"], G["SOLVE_S_SRC"]
LINE_J, LINE_S, DUST, LINE = G["LINE_J"], G["LINE_S"], G["DUST"], G["LINE"]
mu_step, mu_const_below, mu_pow, mu_floor, T2_and_s8 = (G[k] for k in ("mu_step", "mu_const_below", "mu_pow", "mu_floor", "T2_and_s8"))
SIGA = G["SIGA"]; FIRST = json.load(open(os.path.join(HERE, "cts1_grade.json")))
LIB, D = I2.LIB, I2.D

# ------------------------------------------------------------------ kernel: GL1's limber_n with n as an argument
def limber_n(M, H0, kgrid, zgrid, R, n):
    """S(L) = C_L^Limber[P R^2] / C_L^Limber[P], P = CLASS linear, weights (chi*-chi)/(chi chi*), (1+z)^2 Omega_m^2 constants cancel."""
    chis = M.angular_distance(1089.0) * (1 + 1089.0)
    chi = np.array([M.angular_distance(z) * (1 + z) for z in zgrid])
    lnk = np.log(kgrid)
    P = np.array([[M.pk_lin(k, z) for z in zgrid] for k in kgrid])
    w = ((chis - chi) / (chi * chis)) ** 2 * (1 + np.asarray(zgrid)) ** 2 / np.array([M.Hubble(z) for z in zgrid])  # dchi = dz/H
    Ls = np.arange(2, I2.LMAX + 1); num = np.zeros(len(Ls)); den = np.zeros(len(Ls))
    for j in range(len(zgrid)):
        kk = (Ls + 0.5) / chi[j]; m = (kk >= kgrid[0]) & (kk <= kgrid[-1])
        Pj = np.interp(np.log(kk[m]), lnk, P[:, j]); Rj = np.interp(np.log(kk[m]), lnk, R[:, j])
        ex = (chi[j] / (Ls[m] + 0.5)) ** n if n else 1.0
        num[m] += w[j] * Pj * Rj**2 / chi[j]**2 * ex; den[m] += w[j] * Pj / chi[j]**2 * ex
    S = np.ones(I2.LMAX + 1); ok = den > 0; S[Ls[ok]] = num[ok] / den[ok]
    zw = np.gradient(np.asarray(zgrid)); return S

def chi2_fixed(X, A):     # best_amp_chi2's residual at a given amplitude
    u = LIB.wsum(D["W"], X) + LIB.wsum(D["M"], X); r = A * u - D["F"] - D["d"]; return float(LIB.qform(r, D["Cinv"]))
X0, C0 = N3["X0"], N3["c0"]
REFDM = solve_gen(lambda a: DUST)
def fitref(n):            # reference fit on kernel n: the dust history (mu = DUST)
    S = limber_n(MC, H0, N3["kgrid"], N3["zgrid"], REFDM / N3["ref"], n); c, A = I2.best_amp_chi2(X0 * S); return float(c), float(A)
A_X0 = float(I2.best_amp_chi2(X0)[1]); REF = {n: fitref(n) for n in (0, 4)}

def lens(solver, kJ, n):
    Rr = solver(kJ) / N3["ref"]; S = limber_n(MC, H0, N3["kgrid"], N3["zgrid"], Rr, n); c, A = I2.best_amp_chi2(X0 * S)
    Aref = REF[n][1]
    return dict(dchi2=float(c - C0), amp_shift=float(A / Aref - 1), amp_pull=float((A / Aref - 1) / SIGA),
                dchi2_norefit=float(chi2_fixed(X0 * S, Aref) - C0))

KN = 0 if MUT else 4      # MUTATE (a): n = 0 planted in place of n = 4
def gradeA(kJ, arms=("J", "S"), t2=True, n=None, solvers=None):
    n = KN if n is None else n; sol = solvers or {"J": solve_gen, "S": solve_S}; r = {}
    for an in arms:
        L = lens(sol[an], kJ, n)
        L.update(GH5c=bool(L["dchi2"] <= LINE), GH5a=bool(abs(L["amp_shift"]) <= 3 * SIGA))
        if t2:
            t = T2_and_s8(sol[an], kJ); L.update(T2_kh_z0=t["T2_kh_z0"], T2_z0=t["T2"]["z0"], GH6=bool(t["T2_kh_z0"] >= 0.835),
                                                sigma8_loss_est=t["sigma8_loss_est"])
        r[an] = L
    return r

P(f"CTS1 A1 {'MUTATE ' if MUT else ''}(kernel n = {KN}{' PLANTED in place of 4' if MUT else ''}). Information only; adopts nothing; "
  "changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
dif = [l for l in difflib.unified_diff(inspect.getsource(I2.limber_ratio).rstrip().splitlines(),
                                       inspect.getsource(limber_n).rstrip().splitlines(), "I2.limber_ratio (harness)", "limber_n (CTS1 A1)", lineterm="", n=0)]
P("Kernel diff (unified, 0 context):"); [P("  " + l) for l in dif]
P(f"G-H5 line {LINE}; sigma_A,rel {SIGA:.4f} (3 sigma_A {3 * SIGA:.4f}); X0 fit amplitude {A_X0:.6f}; reference (dust history) fit: "
  f"n = 0 A {REF[0][1]:.6f} chi2 {REF[0][0]:.4f}; n = 4 A {REF[4][1]:.6f} chi2 {REF[4][0]:.4f}; c0 {C0:.4f}")
RES = dict(lane="CTS1 A1", mutate=MUT, n=KN, kernel_diff=dif, line=LINE, sigma_A_rel=SIGA, A_X0=A_X0,
           ref_fit={str(n): dict(chi2=REF[n][0], A=REF[n][1]) for n in REF})
def save():
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

ZS = [0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]; LAMS = [1.0, 3.0, 2 * np.pi, 2 * np.pi / 0.765, 10.0, 20.0, 30.0]

if MUT:
    # (a) n = 0 planted: G-H5 numbers of the first result on the step grid and E-host rows
    wa = 0.0; wamp = 0.0; na = 0
    for lam in LAMS:
        for zs in ZS:
            g = gradeA(mu_step(lam, zs), t2=False); f = FIRST["step"][f"{lam:.4f}|{zs}"]
            for an in "JS":
                wa = max(wa, abs(g[an]["dchi2"] - f[an]["dchi2"])); wamp = max(wamp, abs(g[an]["amp_shift"] - f[an]["amp_shift"])); na += 1
    for k, v in FIRST["E_host"].items():
        g = gradeA(mu_const_below(v["mu"], 0.5), t2=False)
        for an in "JS": wa = max(wa, abs(g[an]["dchi2"] - v[an]["dchi2"])); wamp = max(wamp, abs(g[an]["amp_shift"] - v[an]["amp_shift"])); na += 1
    # the same comparison with the first result's shifts re-referred to this kernel's reference (A_X0 -> dust-history fit)
    rr = A_X0 / REF[0][1]; wre = 0.0
    for lam in LAMS:
        for zs in ZS:
            g = gradeA(mu_step(lam, zs), t2=False); f = FIRST["step"][f"{lam:.4f}|{zs}"]
            for an in "JS": wre = max(wre, abs(g[an]["amp_shift"] - ((1 + f[an]["amp_shift"]) * rr - 1)))
    P(f"M-a re-referred: A_X0 / A_ref(n = 0) - 1 = {rr - 1:.3e}; largest |amp shift diff| after re-referring {wre:.3e} (step grid)")
    oka = bool(wa == 0.0 and wamp <= 1e-8)
    P(f"M-a n = 0 planted: {na} arm-rows against the first result: largest |dchi2 diff| {wa:.3e} (exact required); largest |amp shift diff| "
      f"{wamp:.3e} (<= 1e-8; the first result's reference was the X0 fit, here the dust history on the same kernel) -> {'PASS' if oka else 'FAIL'}")
    # (b) single-fluid factor planted in arm S on n = 4: must equal arm J on n = 4
    sP = build(SOLVE_S_SRC.replace(LINE_S, LINE_J)); wb = 0.0
    for nm, kJ in {"step 20/0.5": mu_step(20.0, 0.5), "step 1000/3": mu_step(1000.0, 3.0), "E-host 0.3149": mu_const_below(2 * np.pi / 19.952623149688797, 0.5),
                   "E-host 0.912": mu_const_below(0.912, 0.5), "pow 0.759 q4": mu_pow(0.759, 4)}.items():
        gJ = lens(solve_gen, kJ, 4); gP = lens(sP, kJ, 4); d = max(abs(gJ[x] - gP[x]) for x in gJ); wb = max(wb, d)
        P(f"M-b [{nm}] n = 4: arm J dchi2 {gJ['dchi2']:.6f}, planted arm S {gP['dchi2']:.6f}; largest |diff| {d:.2e}")
    okb = wb == 0.0; P(f"M-b single-fluid factor planted in arm S reproduces arm J on n = 4: {'PASS' if okb else 'FAIL'}")
    # (c) E-host with mu_L -> dust on n = 4
    gc = {an: lens(s, mu_const_below(DUST, 0.5), 4) for an, s in (("J", solve_gen), ("S", solve_S))}
    okc = all(abs(v["dchi2"]) < 1e-6 and abs(v["amp_shift"]) < 1e-6 for v in gc.values())
    P(f"M-c E-host mu_L -> dust, n = 4: dchi2 J {gc['J']['dchi2']:.2e} S {gc['S']['dchi2']:.2e}; amp shift J {gc['J']['amp_shift']:.2e} "
      f"S {gc['S']['amp_shift']:.2e} -> {'PASS' if okc else 'FAIL'}")
    RES.update(Ma=dict(re_referred=wre, ref_ratio_minus_1=rr - 1, largest_dchi2=wa, largest_amp=wamp, rows=na, pass_=oka), Mb=dict(largest=wb, pass_=okb), Mc=dict(rows=gc, pass_=okc),
               MUTATE_pass=bool(oka and okb and okc))
    P(f"MUTATE: {'PASS' if (oka and okb and okc) else 'FAIL'}  [{time.time() - T0:.0f} s]"); save(); sys.exit(0 if (oka and okb and okc) else 1)

# ------------------------------------------------------------------ KA-A1a: arm J, n = 4, vs GL3 "new" (48 cells)
GL3 = json.load(open(os.path.join(REPO, "closure_2026_11_07", "GL3_kernel_reread_web", "gl3_compare.json")))["SV5_t0"]["changed"]
T02 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "SV5_growth_mechanism", "sv5_t0.json")))["T02"]
ka = []; wka = 0.0
for ls, row in T02.items():
    for zs in row["dchi2"]:
        ref = GL3[f"/T02/{ls}/dchi2/{zs}"]["new"]; d = lens(solve_gen, mu_step(float(ls), float(zs)), 4)["dchi2"]
        ka.append(dict(lam=float(ls), zs=float(zs), gl3_new=ref, armJ_n4=d, diff=d - ref)); wka = max(wka, abs(d - ref))
KAa = bool(len(ka) == 48 and wka <= 1e-6)
P(f"KA-A1a arm J n = 4 vs GL3 'new' ({len(ka)} cells): largest |diff| {wka:.3e} -> {'PASS' if KAa else 'FAIL'}")
pw = [r for r in ka if r["lam"] == 1000.0 and r["zs"] == 3.0][0]
PWR = bool(pw["armJ_n4"] > LINE)
P(f"Power check: arm J lambda_s 1000 Mpc, z_s 3, n = 4: dchi2 {pw['armJ_n4']:.2f} (GL3 41.98) -> G-H5c {'FAILS (check PASS)' if PWR else 'PASSES (check FAIL)'}")
RES["KA_A1a"] = dict(rows=ka, largest=wka, pass_=KAa); RES["power_check"] = dict(row=pw, pass_=PWR)

# ------------------------------------------------------------------ KA-A1b: both arms, n = 0, vs the first result
wkb = 0.0; nkb = 0
for lam in LAMS:
    for zs in ZS:
        g = gradeA(mu_step(lam, zs), t2=False, n=0); f = FIRST["step"][f"{lam:.4f}|{zs}"]
        for an in "JS": wkb = max(wkb, abs(g[an]["dchi2"] - f[an]["dchi2"])); nkb += 1
for k, v in FIRST["E_host"].items():
    g = gradeA(mu_const_below(v["mu"], 0.5), t2=False, n=0)
    for an in "JS": wkb = max(wkb, abs(g[an]["dchi2"] - v[an]["dchi2"])); nkb += 1
KAb = bool(wkb == 0.0)
P(f"KA-A1b both arms n = 0 vs cts1_grade.json ({nkb} arm-rows: step grid + E-host): largest |diff| {wkb:.3e} -> {'PASS' if KAb else 'FAIL'}")
RES["KA_A1b"] = dict(rows=nkb, largest=wkb, pass_=KAb)
if not (KAa and KAb):
    RES["words"] = "NOT EVALUABLE (KA-A1a or KA-A1b failed)"; P(RES["words"])
    for r in ka: P(f"  lam {r['lam']:g} zs {r['zs']}: GL3 {r['gl3_new']:.6g} armJ {r['armJ_n4']:.6g}")
    save(); sys.exit(2)

# ------------------------------------------------------------------ step grid, n = 4
STEP = {}
P("Step grid, n = 4: dchi2 J | S; refitted amplitude shift (%) J | S")
for lam in LAMS:
    for zs in ZS: STEP[f"{lam:.4f}|{zs}"] = dict(lam=lam, mu=2 * np.pi / lam, zs=zs, **gradeA(mu_step(lam, zs), t2=False))
    P(f"  lambda_L {lam:7.3f}: " + ", ".join(f"z_s {zs}: {STEP[f'{lam:.4f}|{zs}']['J']['dchi2']:.2f}|{STEP[f'{lam:.4f}|{zs}']['S']['dchi2']:.2f} "
                                             f"({100 * STEP[f'{lam:.4f}|{zs}']['J']['amp_shift']:+.2f}|{100 * STEP[f'{lam:.4f}|{zs}']['S']['amp_shift']:+.2f})" for zs in ZS))
mxS = max(STEP.values(), key=lambda c: c["S"]["dchi2"]); mxJ = max(STEP.values(), key=lambda c: c["J"]["dchi2"])
mxA = max(STEP.values(), key=lambda c: abs(c["S"]["amp_shift"]))
P(f"Largest arm-S dchi2 on the grid: {mxS['S']['dchi2']:.3f} (lambda {mxS['lam']:.2f}, z_s {mxS['zs']}); arm J largest {mxJ['J']['dchi2']:.3f} "
  f"(lambda {mxJ['lam']:.2f}, z_s {mxJ['zs']}); largest |arm-S amp shift| {100 * abs(mxA['S']['amp_shift']):.2f} % (lambda {mxA['lam']:.2f}, z_s {mxA['zs']})")
RES["step"] = STEP; RES["step_max"] = dict(S=[mxS["S"]["dchi2"], mxS["lam"], mxS["zs"]], J=[mxJ["J"]["dchi2"], mxJ["lam"], mxJ["zs"]],
                                           S_amp=[mxA["S"]["amp_shift"], mxA["lam"], mxA["zs"]])

# ------------------------------------------------------------------ same-epoch rows (MK1 RESULT.md:51-56, cited)
MK1 = {"canonical": dict(groups=(0.912, 1.514), sparc=7.08, kids=1.00, solar=6.22e3),
       "alt": dict(groups=(0.759, 1.380), sparc=5.62, kids=0.765, solar=6.22e3)}
W = {}
for f, r in MK1.items():
    lo = r["groups"][0]; hi = min(r["groups"][1], r["sparc"], r["kids"], r["solar"]); W[f] = (lo, hi)
    P(f"Late window, capped host set [{f}]: groups [{r['groups'][0]}, {r['groups'][1]}] & SPARC <= {r['sparc']} & KiDS <= {r['kids']} & "
      f"Solar <= {r['solar']:g} -> [{lo}, {hi}] ({'non-empty' if lo <= hi else 'EMPTY'})")
MU_SV5 = 2 * np.pi / 19.952623149688797
UNC = {f: bool(MK1[f]["groups"][0] > MU_SV5) for f in MK1}
P(f"Uncapped host bound mu <= {MU_SV5:.4f} against the groups row's lower edge: canonical {MK1['canonical']['groups'][0]} / alt "
  f"{MK1['alt']['groups'][0]} -> {'no stiffness meets both' if all(UNC.values()) else 'overlap exists'}")
RES["window"] = W; RES["uncapped_empty"] = UNC

# ------------------------------------------------------------------ E-host, power laws, forest floor (n = 4)
HOSTS = {"SV5_T0.3": MU_SV5, "W_canonical_lo": 0.912, "W_canonical_hi": 1.00, "W_alt_lo": 0.759, "W_alt_hi": 0.765, "C56(reported)": 0.063}
EH, PWL, FF = {}, {}, {}
P("E-host (dust for z >= 0.5, mu below), n = 4. Columns: dchi2 J | S; amp shift % J | S (pull S); no-refit dchi2 J | S; T^2(1 h/Mpc, z0) J | S")
for nm, mu in HOSTS.items():
    g = gradeA(mu_const_below(mu, 0.5)); EH[nm] = dict(mu=mu, **g)
    P(f"  {nm:15s} mu {mu:.4f}: {g['J']['dchi2']:.3f} | {g['S']['dchi2']:.3f}; {100 * g['J']['amp_shift']:+.2f} | {100 * g['S']['amp_shift']:+.2f} "
      f"({g['S']['amp_pull']:+.2f} sigma_A); no-refit {g['J']['dchi2_norefit']:.2f} | {g['S']['dchi2_norefit']:.2f}; T^2 {g['J']['T2_kh_z0']:.3f} | {g['S']['T2_kh_z0']:.3f} "
      f"-> S: G-H5c {'PASS' if g['S']['GH5c'] else 'FAIL'}, G-H5a {'PASS' if g['S']['GH5a'] else 'FAIL'}, G-H6 {'PASS' if g['S']['GH6'] else 'FAIL'}")
RES["E_host"] = EH
P(f"Power laws, n = 4: mu = mu_host (t(z 0.5) / t)^q")
for nm, mu in HOSTS.items():
    for q in (3, 4, 6):
        kJ = mu_pow(mu, q); mz2 = kJ(1 / 3.0); g = gradeA(kJ); PWL[f"{nm}|{q}"] = dict(mu_host=mu, q=q, mu_z2=mz2, forest_check=bool(mz2 >= 17.02), **g)
        P(f"  {nm:15s} q {q}: mu(z 2) {mz2:.2f} {'ok' if mz2 >= 17.02 else 'BELOW 17.02'}; dchi2 {g['J']['dchi2']:.3f} | {g['S']['dchi2']:.3f}; amp S {100 * g['S']['amp_shift']:+.2f} %; "
          f"no-refit S {g['S']['dchi2_norefit']:.2f}; T^2 S {g['S']['T2_kh_z0']:.3f} -> S: {'PASS' if g['S']['GH5c'] else 'FAIL'}/{'PASS' if g['S']['GH5a'] else 'FAIL'}/{'PASS' if g['S']['GH6'] else 'FAIL'}")
RES["power"] = PWL
P("Forest floor (reported), n = 4")
for nm, mu in HOSTS.items():
    if nm.startswith("C56"): continue
    for var in (False, True):
        g = gradeA(mu_floor(mu, var)); FF[f"{nm}|{'dust>z3' if var else 'literal'}"] = dict(mu_host=mu, dust_above_z3=var, **g)
        P(f"  {nm:15s} {'dust above z 3' if var else 'literal':14s}: dchi2 {g['J']['dchi2']:.3f} | {g['S']['dchi2']:.3f}; amp S {100 * g['S']['amp_shift']:+.2f} %; "
          f"no-refit S {g['S']['dchi2_norefit']:.2f}; T^2 S {g['S']['T2_kh_z0']:.3f} -> S: {'PASS' if g['S']['GH5c'] else 'FAIL'}/{'PASS' if g['S']['GH5a'] else 'FAIL'}/{'PASS' if g['S']['GH6'] else 'FAIL'}")
RES["forest_floor"] = FF

# ------------------------------------------------------------------ words (frozen A1 section 4)
r11 = gradeA(mu_step(20.0, 0.5)); RES["r11_row"] = r11
ENDS = {"canonical": ("W_canonical_lo", "W_canonical_hi"), "alt": ("W_alt_lo", "W_alt_hi")}
WORDS = {}
for f in ("canonical", "alt"):
    j = r11["J"]; w1 = "STALE ON THE STANDING KERNEL" if j["GH5c"] else "STANDS"
    ends = {e: EH[e]["S"] for e in ENDS[f]}; failed = []
    for gate in ("GH5c", "GH5a", "GH6"):
        if not all(v[gate] for v in ends.values()): failed.append({"GH5c": "G-H5c", "GH5a": "G-H5a", "GH6": "G-H6"}[gate])
    w2 = "OPEN (linear response; X-COP unchanged)" if not failed else f"CLOSED ({', '.join(failed)})"
    w3 = "EMPTY BY ROWS" if UNC[f] else "GRADED AT THE OVERLAP (see rows)"
    WORDS[f] = dict(R11=w1, R11_inputs=dict(armJ_dchi2=j["dchi2"], line=LINE, armJ_T2=j["T2_kh_z0"], armJ_GH6=j["GH6"], armS_dchi2=r11["S"]["dchi2"]),
                    capped=w2, capped_inputs={e: dict(mu=EH[e]["mu"], dchi2=v["dchi2"], amp_shift=v["amp_shift"], amp_pull=v["amp_pull"],
                                                      T2=v["T2_kh_z0"], GH5c=v["GH5c"], GH5a=v["GH5a"], GH6=v["GH6"]) for e, v in ends.items()},
                    uncapped=w3, uncapped_inputs=dict(groups_lo=MK1[f]["groups"][0], bound=MU_SV5))
    P(f"WORD [{f}] SHEET ROW R11: {w1}  (arm J, lambda_s 20 Mpc, z_s 0.5, n = 4: dchi2 {j['dchi2']:.4f} vs {LINE}; beside: arm J T^2 {j['T2_kh_z0']:.3f} "
      f"-> G-H6 {'PASS' if j['GH6'] else 'FAIL'}; arm S dchi2 {r11['S']['dchi2']:.4f})")
    P(f"WORD [{f}] LATE WINDOW, CAPPED HOST SET: {w2}  (" + "; ".join(
        f"mu {EH[e]['mu']:.3f}: dchi2 {v['dchi2']:.4f}, amp {100 * v['amp_shift']:+.2f} % ({v['amp_pull']:+.2f} sigma_A), T^2 {v['T2_kh_z0']:.3f}" for e, v in ends.items()) + ")")
    P(f"WORD [{f}] LATE WINDOW, UNCAPPED HOST BOUND: {w3}  (groups lower edge {MK1[f]['groups'][0]} vs {MU_SV5:.4f})")
RES["words"] = WORDS
P(f"done [{time.time() - T0:.0f} s]"); save()

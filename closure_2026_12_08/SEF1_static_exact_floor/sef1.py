"""SEF1: a floor for the filtered khronon that keeps SFA1's static law exact (criteria 67f4eb12ed, departures 0dea576d1b).
Stage A sympy search of q(P, chi, E) (six coefficients c0 + c1 F^2), powers n = 0, 1, 2; controls KS1-KS4; stage B/C on
the reduced member (D1) with JPK1's rows. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, ell
FITTED. usage: python3 sef1.py [--mutate]   (MUTATE: (S) dropped; own output files)
"""
import os, sys, json, math
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
A2JSON = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.json")
C = 2.99792458e8; V_SUN = 3.7e5; KAU_M = 1.495978707e14; ELL = 6.978305848598663; MP_GEV = 2.435e18
OUT, RES, CTRL = [], {"mutate": MUT}, {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg): CTRL[name] = bool(ok); P(f"  {name}: {'PASS' if ok else 'FAIL'}  {msg}")

Ph, ch, a, m, F2, w, rho, M, s0, s = sp.symbols('Phi chi a m F2 w rho M s0 s')
NM = ['PP', 'PC', 'CC', 'PE', 'CE', 'EE']
U = sp.symbols('u_PP u_PC u_CC u_PE u_CE u_EE'); V = sp.symbols('v_PP v_PC v_CC v_PE v_CE v_EE')
def Q(P_, C_, E_, c):
    return c[0]*P_**2 + 2*c[1]*P_*C_ + c[2]*C_**2 + 2*c[3]*P_*E_ + 2*c[4]*C_*E_ + c[5]*E_**2
def static_phi(c):        # c: coefficients (may depend on F2); returns Phi/rho (k = 1, units 4 pi G = 1)
    Ls = -Ph**2 + (Ph - ch)**2 + m*F2*ch**2 + Q(Ph, ch, Ph - ch - m*F2*ch, c) + 2*rho*Ph
    so = sp.solve([sp.diff(Ls, Ph), sp.diff(Ls, ch)], [Ph, ch], dict=True)
    return sp.simplify(so[0][Ph] / rho) if so else None
def kinetic(c):           # K_kin / k^2 after eliminating Phi and chi
    L = -Ph**2 + (Ph - a - ch)**2 + w*F2*ch**2 + Q(Ph - a, ch, Ph - a - ch - w*F2*ch, c)
    so = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)
    return sp.factor(sp.simplify(L.subs(so[0]) / a**2)) if so else None

P("== Stage A ==")
# --- controls
z = [0]*6
check("KS1", sp.simplify(static_phi(z) - (1 + m*F2)) == 0 and sp.simplify(kinetic(z) - w*F2) == 0,
      "q = 0: Phi = (1 + m F^2) phi_N and K_kin = w F^2 k^2 (SFR1)")
d = sp.Symbol('delta')
kP2 = kinetic([d, 0, 0, 0, 0, 0]); sP2 = static_phi([d, 0, 0, 0, 0, 0])
jpkK = (F2*w*(1 + d) + d) / (1 - d - F2*d*w); jpkS = (1 + m*F2) / (1 - d*(1 + m*F2))
check("KS2", sp.simplify(kP2 - jpkK) == 0 and sp.simplify(sP2 - jpkS) == 0, f"P^2 member: K = {kP2}; Phi/phi_N = {sp.factor(sP2)} (JPK1 A1, A3)")
sE2 = static_phi([0, 0, 0, 0, 0, d]); kE2 = kinetic([0, 0, 0, 0, 0, d])
check("KS3", sp.simplify(sE2 - (1 + m*F2)) == 0, f"E^2 member: Phi/phi_N = {sp.factor(sE2)} (exact); its K = {kE2}, at F = 0: {sp.limit(kE2, F2, 0)}")
RES["E2_member"] = dict(K=str(kE2), K_F0=str(sp.limit(kE2, F2, 0)))
cs = sp.Symbol('c')
sPc = static_phi([d, -cs*d, cs**2*d, 0, 0, 0])
P(f"  (P - c chi)^2 member: Phi/phi_N = {sp.factor(sPc)}; d/dm = 0: {sp.simplify(sp.diff(sPc/(1 + m*F2), m)) == 0}")
# KS4: general symbolic K vs numeric elimination
coef = [U[i] + V[i]*F2 for i in range(6)]
_vars = sp.Matrix([Ph, ch, a])
_Lg = -Ph**2 + (Ph - a - ch)**2 + w*F2*ch**2 + Q(Ph - a, ch, Ph - a - ch - w*F2*ch, coef)
_Hg = sp.hessian(_Lg, _vars) / 2
_A = _Hg[:2, :2]; _b = _Hg[:2, 2]
Kgen = _Hg[2, 2] - (_b.T * _A.adjugate() * _b)[0, 0] / _A.det()     # Schur complement, unsimplified
P("  KS4 symbolic K built (Schur complement of the general quadratic form)")
fK = sp.lambdify(list(U) + list(V) + [F2, w], Kgen, "numpy")
_fL = sp.lambdify([Ph, ch, a] + list(U) + list(V) + [F2, w], _Lg, "math")
rng = np.random.default_rng(11); errs = []
for _ in range(200):
    uv = rng.normal(size=12) * 0.3; f2 = rng.uniform(0, 1); wv = rng.uniform(0.1, 1)
    cc = uv[:6] + uv[6:] * f2
    # numeric: L as quadratic form in (Phi, chi, a); eliminate (Phi, chi)
    Lf = lambda z_: float(_fL(*z_, *uv, f2, wv))                     # numeric quadratic form, polarization
    E3 = np.eye(3); H = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            H[i, j] = (Lf(E3[i] + E3[j]) - Lf(E3[i]) - Lf(E3[j])) / 2
    Kn = H[2, 2] - H[2, :2] @ np.linalg.solve(H[:2, :2], H[:2, 2])
    Ks = float(fK(*uv, f2, wv)); errs.append(abs(Ks - Kn) / max(abs(Kn), 1e-300))
check("KS4", max(errs) <= 1e-10, f"200 random draws, max rel. err {max(errs):.1e}")
RES["controls"] = CTRL

# --- (S) on the F = 0 slice (necessary; (K) depends on this slice only), n = 0
P("  [progress] controls done", ); P("\n(S) on the F = 0 slice, n = 0: Phi/phi_N = s0 (1 + M) identically in M")
def slice_eqs(scale):
    c = [scale*U[i] for i in range(6)]
    Ls = -Ph**2 + (Ph - ch)**2 + M*ch**2 + Q(Ph, ch, Ph - ch - M*ch, c) + 2*rho*Ph
    so = sp.solve([sp.diff(Ls, Ph), sp.diff(Ls, ch)], [Ph, ch], dict=True)[0]
    N_, D_ = sp.fraction(sp.together(so[Ph] / rho))
    gens = (M, s) if scale != 1 else (M,)
    return sp.Poly(sp.expand(N_ - s0*(1 + M)*D_), *gens).coeffs()
branches = [] if MUT else sp.solve(slice_eqs(1), list(U) + [s0], dict=True)
memb = []
for b in branches:
    c = [b.get(U[i], U[i]) for i in range(6)]
    full_ratio = sp.simplify(static_phi(c) / (1 + m*F2))         # v = 0, F2 and m symbolic: the full (S)
    S_full = sp.simplify(sp.diff(full_ratio, m)) == 0 and sp.simplify(sp.diff(full_ratio, F2)) == 0
    Kb = kinetic(c); K0 = sp.factor(sp.simplify(Kb.subs(F2, 0)))
    red = sp.simplify(Kb - (K0 + (1 + K0)*w*F2)) == 0 and sp.simplify(full_ratio - (1 + K0)) == 0
    memb.append(dict(branch={str(k_): str(v_) for k_, v_ in b.items()}, S_full_with_v0=bool(S_full), K=str(Kb), K0=str(K0),
                     reduces_to_K0_plus_1pK0_wF2_and_s0_1pK0=bool(red)))
    P(f"  branch {b}\n    full (S) with v = 0: {S_full}; K/k^2 = {Kb}\n    K0 = {K0}; reduces to K0 + (1+K0) w F^2 with s0 = 1 + K0: {red}")
# a concrete small member: u_PC = 1e-6, r = 1e-6 (x = 1/sqrt(r) - 1), u_PP = 1e-12
ex = None
if not MUT and memb:
    b2 = [b for b in branches if sp.sympify(b[s0]).has(U[0])]     # the tuned branch (s0 depends on u_PP); fixed after run 1 picked the degenerate one
    if b2:
        uPC, rr, uPP = sp.Rational(1, 10**6), sp.Rational(1, 10**6), sp.Rational(1, 10**12)
        xx = 1/sp.sqrt(rr) - 1; uPE = xx*uPP
        sub = {U[0]: uPP, U[1]: uPC, U[3]: uPE}
        c = [sp.nsimplify(b2[0].get(U[i], U[i]).subs(sub)) if i not in (0, 1, 3) else sub[U[i]] for i in range(6)]
        rat = sp.simplify(static_phi(c) / (1 + m*F2)); Kc = sp.simplify(kinetic(c))
        K0c = float(Kc.subs(F2, 0)); Hok = all(float(Kc.subs({F2: f, w: wv})) > 0 for f in np.linspace(0, 1, 101) for wv in (0.3084, 0.3588))
        ex = dict(coeffs={NM[i]: float(c[i]) for i in range(6)}, static_ratio=str(rat), K0=K0c, H_all_F=Hok,
                  S=bool(sp.diff(rat, m) == 0 and sp.diff(rat, F2) == 0), K=K0c > 0)
        P(f"  concrete member {ex['coeffs']}: Phi/(phi_N(1+FmF)) = {rat}; K0 = {K0c:.3e}; K > 0 on F in [0,1] at both w: {Hok}")
RES["stageA_n0"] = dict(branches=memb, example=ex)
n0_pass = (ex is not None and ex["S"] and ex["K"] and ex["H_all_F"]) if not MUT else None

# --- n = 1, 2 (D2): conditions identically in the k-dependent scale s
P("\n(S) on the F = 0 slice, n >= 1: identically in M and in s (D2)")
nres = {}
if not MUT:
    bs = sp.solve(slice_eqs(s), list(U) + [s0], dict=True)
    floor = []
    for b in bs:
        c = [s*b.get(U[i], U[i]) for i in range(6)]
        Kb = kinetic(c); K0 = sp.simplify(Kb.subs(F2, 0))
        floor.append(dict(branch={str(k_): str(v_) for k_, v_ in b.items()}, K0=str(K0), K0_zero=bool(sp.simplify(K0) == 0)))
        P(f"  branch {b}: K0(s) = {K0}")
    any_floor = any(not f["K0_zero"] for f in floor)
    nres = dict(branches=floor, floor_exists=any_floor)
    P(f"  a nonzero unfiltered floor in some branch: {any_floor}  (same algebra for n = 1 and n = 2: s = (k ell_*)^(2n))")
RES["stageA_n_ge_1"] = nres

if MUT:   # (S) dropped: JPK1's P^2 member must pass (K) and (H)
    K0m = sp.limit(kP2, F2, 0)
    Hm = all(float(kP2.subs({d: 1e-6, F2: f, w: wv})) > 0 for f in np.linspace(0, 1, 101) for wv in (0.3084, 0.3588))
    word = "A STATIC-EXACT FLOOR EXISTS" if (sp.simplify(K0m) != 0 and Hm) else "NO STATIC-EXACT FLOOR IN THIS FAMILY"
    RES["word"] = word; RES["mut_K0"] = str(K0m); RES["mut_H"] = Hm
    P(f"MUTATE ((S) dropped): P^2 member K0 = {K0m}, H at delta 1e-6: {Hm} -> {word}  (D3: does not discriminate)")
else:
    if not all(CTRL.values()): word = "NOT EVALUABLE"
    elif n0_pass or nres.get("floor_exists"): word = "A STATIC-EXACT FLOOR EXISTS"
    else: word = "NO STATIC-EXACT FLOOR IN THIS FAMILY"
    RES["word"] = word; RES["n_pass"] = {"0": int(bool(n0_pass)), "1": int(bool(nres.get("floor_exists"))), "2": int(bool(nres.get("floor_exists")))}
    P(f"\nStage A word: {word}; passing by n: {RES['n_pass']}")

# ---------------------------------------------------------------- stage B and C on the reduced member (D1)
if not MUT and word == "A STATIC-EXACT FLOOR EXISTS":
    P("\n== Stage B and C on K/k^2 = K0 + (1 + K0) w F^2, s0 = 1 + K0, kappa = K0/(1 + K0), alpha = 2 kappa ==")
    A2 = json.load(open(A2JSON))["numbers"]
    def band(f): return [x for x in A2 if x["foot"] == f and abs(x["ell_kAU"] - 6.978) < 1e-3][0]
    KAP = np.concatenate([[0.0], 10 ** (-12 + np.arange(45) / 4)])
    LSS = np.concatenate([[0.0], 10 ** (-12 + np.arange(49) / 4)])
    X = 10 ** np.linspace(-3, 6, 1801); K = X / (ELL * KAU_M); Fsq = np.exp(-X ** 2)
    def a2f(al, lp): return math.inf if lp == 0 else al * (al * (1 + 2 * lp) - lp) / ((2 - al) * lp)
    for f in ("canonical", "alt"):
        b = band(f); cells = []
        for kap in KAP:
            K0 = kap / (1 - kap)
            Kk = K0 + (1 + K0) * b["w"] * Fsq                       # > 0 always (H2)
            for l in LSS:
                with np.errstate(all="ignore"):
                    o2 = (b["rho_min"] + l * C ** 2 * K ** 2) / Kk
                neg = -o2[o2 < 0]; G = math.sqrt(neg.max()) if neg.size else 0.0
                gain = G * 2 * b["r_kAU"] * KAU_M / V_SUN
                pos = (o2 > 0) & np.isfinite(o2)
                if not np.any(pos) or not np.all(np.isfinite(o2)): H3, csup = False, None
                else:
                    idx = np.where(pos)[0]; cc = np.clip(np.gradient(o2[idx], K[idx] ** 2) / C ** 2, 0, None)
                    sa = math.sqrt(cc.max()); lo = X[idx] <= 1e5; sl = math.sqrt(cc[lo].max()) if np.any(lo) else 0
                    H3 = bool(np.isfinite(sa) and sl > 0 and sa / sl - 1 < 0.01); csup = sa
                al, lp = 2 * kap, 2 * l
                a2 = a2f(al, lp); gc = (1 - al / 2) / (1 + 1.5 * lp)
                cv2 = l / K0 if K0 > 0 else math.inf
                cells.append(dict(kap=kap, ls=l, gain=gain, H1=gain <= 10, H2=bool(np.all(Kk > 0)), H3=H3, csup=csup, S1=True,
                                  L1=lp <= 6e-4, P1=abs(4 * al) <= 1e-4, P2=abs(a2) <= 4e-7, P2p=abs(a2) <= 1.6e-9,
                                  C1=abs(gc - 1) <= 0.1, cher=cv2 >= 1, alpha1=-4 * al, alpha2=a2, Gc=gc))
        Bc = [x for x in cells if x["H1"] and x["H2"] and x["H3"] and x["S1"] and x["L1"]]
        Al = [x for x in Bc if x["P1"] and x["P2"] and x["C1"]]
        def rg(L_, k_): v = sorted(set(x[k_] for x in L_)); return [v[0], v[-1]] if v else None
        h1 = [x["kap"] for x in cells if x["ls"] == 0 and x["H1"]]
        sc = [min((2*x["kap"])**-0.25*(2*x["ls"])**0.75, (2*x["kap"])**0.75*(2*x["ls"])**-0.25)*MP_GEV for x in Al]
        R = dict(word="A JOINT WINDOW EXISTS" if Al else "NO JOINT WINDOW IN THIS FAMILY", n_cells=len(cells),
                 n_H1=sum(x["H1"] for x in cells), n_B=len(Bc), n_all=len(Al), kappa_H=min(h1) if h1 else None,
                 window=dict(kappa=rg(Al, "kap"), lambda_s=rg(Al, "ls")),
                 pulsar=dict(n=sum(x["P2p"] for x in Al), kappa=rg([x for x in Al if x["P2p"]], "kap")),
                 cherenkov=dict(n=sum(x["cher"] for x in Al), kappa=rg([x for x in Al if x["cher"]], "kap")),
                 strong_coupling_GeV=[min(sc), max(sc)] if sc else None,
                 csup_window=[min(x["csup"] for x in Al), max(x["csup"] for x in Al)] if Al else None)
        RES[f] = R
        P(f"[{f}] {R['word']}: H1 {R['n_H1']}/{R['n_cells']}, stage B {R['n_B']}, all rows {R['n_all']}; kappa_H (lambda_s = 0) "
          f"{R['kappa_H']}; window kappa {R['window']['kappa']}, lambda_s {R['window']['lambda_s']}")
        P(f"    pulsar alpha_2 line: {R['pulsar']}; Cherenkov: {R['cherenkov']}; sup c_chi/c {R['csup_window']}; Lambda_p {R['strong_coupling_GeV']} GeV")

json.dump(RES, open(os.path.join(HERE, f"sef1{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"sef1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

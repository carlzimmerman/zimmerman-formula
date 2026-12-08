"""SEF2: a static-exact floor with the phantom's secant and tangent kept apart (criteria 9b5b3173b2).
Static model: E's value at the secant m, dE/dchi at the tangent theta_c = m + c (w_t - m), w_t = m^2/(2m+1) on the law.
(S2) identically in (F^2, m, c); (K), (H) as SEF1. Controls KT1-KT5. Stage B/C on the reduced member. Information:
smallest bend on SEF1's tuned branch. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, ell
FITTED. usage: python3 sef2.py [--mutate]   (MUTATE: (S2) at c = 0 only; own output files)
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

Ph, ch, a, m, F2, c, w, rho, s0, u = sp.symbols('Phi chi a m F2 c w rho s0 u')
U = sp.symbols('u0:6'); V = sp.symbols('v0:6')       # order: PP, PC, CC, PE, CE, EE
CF = [U[i] + V[i]*F2 for i in range(6)]
WT = m**2 / (2*m + 1)
def static_phi(cf, theta):
    M = m*F2; E = Ph - (1 + M)*ch
    qP = cf[0]*Ph + cf[1]*ch + cf[3]*E; qC = cf[1]*Ph + cf[2]*ch + cf[4]*E; qE = cf[3]*Ph + cf[4]*ch + cf[5]*E
    eqP = -ch + rho + qP + qE                                   # dE/dPhi = 1
    eqC = -(Ph - ch) + M*ch + qC - (1 + theta*F2)*qE            # dE/dchi = -(1 + theta F^2): the tangent
    so = sp.solve([eqP, eqC], [Ph, ch], dict=True)
    return sp.simplify(so[0][Ph] / rho) if so else None
def kinetic(cf):
    Pp = Ph - a; Ed = Pp - ch - w*F2*ch
    L = (-Ph**2 + (Pp - ch)**2 + w*F2*ch**2 + cf[0]*Pp**2 + 2*cf[1]*Pp*ch + cf[2]*ch**2 + 2*cf[3]*Pp*Ed
         + 2*cf[4]*ch*Ed + cf[5]*Ed**2)
    so = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)
    return sp.factor(sp.simplify(L.subs(so[0]) / a**2)) if so else None
TH = m + c*(WT - m)

P("== Controls ==")
yv = [1e-4, 1e-2, 1.0, 100.0]; err5 = []
for y in yv:
    nu = 0.5 + math.sqrt(0.25 + 1/y); mm = nu - 1; wt_num = nu - (1/y)/(2*math.sqrt(0.25 + 1/y)) - 1
    err5.append(abs(wt_num - mm**2/(2*mm + 1)) / wt_num)
check("KT5", max(err5) <= 1e-9, f"w_t = m^2/(2m+1) vs d(y nu)/dy - 1 at y {yv}: max rel. err {max(err5):.1e}")
# KT1: SEF1's tuned branch at secant (theta = m) is exact
uPP, uPC, uPE = sp.symbols('uPP uPC uPE', positive=True)
sef1 = [uPP, uPC, 0, uPE, (uPC*uPE + uPP)/(uPE + 2*uPP), uPE**2/uPP]
r1 = sp.simplify(static_phi(sef1, m) / (1 + m*F2))
check("KT1", sp.simplify(sp.diff(r1, m)) == 0 and sp.simplify(sp.diff(r1, F2)) == 0, f"SEF1 tuned branch with theta = m: ratio {sp.factor(r1)}")
# KT2: SEF1's simplest member 2u chi (P + E) at c = 1 vs sef1_posthoc's ratio (w -> w_t)
r2 = sp.simplify(static_phi([0, u, 0, 0, u, 0], WT) / (1 + m*F2))
wt_ = sp.Symbol('w_t')
post = -(F2*m*u - F2*m + F2*u*wt_ + 2*u - 1) / ((2*u - 1)**2 * (F2*m + 1))     # sef1_posthoc.out, simplest member
check("KT2", sp.simplify(r2 - post.subs(wt_, WT)) == 0,
      f"2u chi (P + E) at c = 1: ratio {sp.factor(r2)}")
d = sp.Symbol('delta')
r3 = sp.simplify(static_phi([0, 0, 0, 0, 0, d], TH) / (1 + m*F2))
check("KT3", sp.simplify(r3 - 1) == 0, f"E^2 member, every c: ratio {r3}")
r4 = sp.factor(static_phi([d, 0, 0, 0, 0, 0], TH))
check("KT4", sp.simplify(r4 - (1 + m*F2)/(1 - d*(1 + m*F2))) == 0, f"P^2 member, every c: Phi/phi_N = {r4} (JPK1 A3)")
RES["controls"] = CTRL

P("\n== Stage A: (S2) identically in (F^2, m" + (", c)" if not MUT else ") at c = 0 (MUTATE)"))
th = sp.Integer(0)*c + (m if MUT else TH)
phi = static_phi(CF, th)
N_, D_ = sp.fraction(sp.together(phi))
gens = (F2, m) if MUT else (F2, m, c)
eqs = sp.Poly(sp.expand(N_ - s0*(1 + m*F2)*D_), *gens).coeffs()
P(f"  {len(eqs)} coefficient equations in 12 coefficients and s0")
unk = list(U) + list(V) + [s0]
branches = []
for sub in ({}, {U[5]: 0}, {U[5]: 0, U[1]: 0}, {U[3]: 0, U[5]: 0}):       # the solver divides by u5, u1: degenerate cases solved apart
    es = [sp.expand(e.subs(sub)) for e in eqs]
    try:
        S = sp.solve(es, [x for x in unk if x not in sub], dict=True)
    except Exception as ex:
        P(f"  solver failed on {sub}: {ex}"); S = None
    if S is None: branches.append(dict(sub=str(sub), error=True)); continue
    for s_ in S:
        s_.update(sub); branches.append(s_)
P(f"  branches (including degenerate sub-cases): {len(branches)}")
members, seen = [], set()
for b in branches:
    if isinstance(b, dict) and b.get("error"): continue
    cf = [sp.sympify(CF[i]).subs(b) for i in range(6)]
    key = str([sp.simplify(x) for x in cf])
    if key in seen: continue
    seen.add(key)
    ratio = sp.simplify(static_phi(cf, th) / (1 + m*F2))
    S_ok = all(sp.simplify(sp.diff(ratio, x)) == 0 for x in (gens))
    K = kinetic(cf)
    if K is None: continue
    K0 = sp.simplify(K.subs(F2, 0))
    red = sp.simplify(K - (K0 + (1 + K0)*w*F2)) == 0 and sp.simplify(ratio - (1 + K0)) == 0
    members.append(dict(coeffs=[str(x) for x in cf], ratio=str(ratio), S2=bool(S_ok), K=str(K), K0=str(K0), reduces=bool(red)))
    P(f"  member q coeffs {[str(x) for x in cf]}\n    ratio {ratio} (S2 identity: {S_ok}); K/k^2 = {K}; K0 = {K0}; reduces to K0 + (1+K0) w F^2, s0 = 1 + K0: {red}")
RES["members"] = members
# concrete member: the simplest, q = 2u P chi (u5 = 0 branch), u = 1e-6
cf = [0, u, 0, 0, 0, 0]
rat = sp.simplify(static_phi(cf, th) / (1 + m*F2)); Kc = kinetic(cf)
uv = sp.Rational(1, 10**6)
K0c = float(Kc.subs({u: uv, F2: 0}))
Hok = all(float(Kc.subs({u: uv, F2: f, w: wv})) > 0 for f in np.linspace(0, 1, 101) for wv in (0.3084, 0.3588))
Sok = all(sp.simplify(sp.diff(rat, x)) == 0 for x in gens)
ex = dict(q="2u P chi (= 2u A . D chi)", ratio=str(rat), K=str(Kc), u=1e-6, K0=K0c, S2=bool(Sok), K_pos=K0c > 0, H=Hok)
P(f"\n  concrete member q = 2u A.Dchi: ratio {rat}, K/k^2 = {Kc}; at u = 1e-6: K0 = {K0c:.4e}; (S2) {Sok}, (K) {K0c > 0}, (H) {Hok}")
RES["example"] = ex
npass = sum(1 for x in members if x["S2"] and x["reduces"] and x["K0"] != "0") + int(Sok and K0c > 0 and Hok)
if not all(CTRL.values()): word = "NOT EVALUABLE"
elif Sok and K0c > 0 and Hok: word = "A STATIC-EXACT FLOOR EXISTS"
else: word = "NO STATIC-EXACT FLOOR IN THIS FAMILY"
RES["word"] = word; RES["n_pass"] = int(bool(Sok and K0c > 0 and Hok))
P(f"  n >= 1: none, inferred from SEF1's c = 0 case (criteria section 3; not recomputed)")
P(f"\nStage A word{' (MUTATE)' if MUT else ''}: {word}")

if not MUT and word == "A STATIC-EXACT FLOOR EXISTS":
    # map at F = 0: kappa = 2u - u^2, K0 = kappa/(1 - kappa), s0 = 1/(1 - u)^2 = 1/(1 - kappa)
    kap = sp.Symbol('kappa')
    chk = sp.simplify(Kc.subs(F2, 0) - (2*u - u**2)/(1 - (2*u - u**2))) == 0 and sp.simplify(rat - 1/(1 - u)**2) == 0
    P(f"  map: kappa = 2u - u^2, K0 = kappa/(1 - kappa), s0 = 1/(1 - u)^2 = 1/(1 - kappa): {chk}")
    RES["map_ok"] = bool(chk)
    P("\n== Stage B and C on K/k^2 = K0 + (1 + K0) w F^2 (kappa grid, JPK1's rows) ==")
    A2 = json.load(open(A2JSON))["numbers"]
    def band(f): return [x for x in A2 if x["foot"] == f and abs(x["ell_kAU"] - 6.978) < 1e-3][0]
    KAP = np.concatenate([[0.0], 10 ** (-12 + np.arange(45) / 4)])
    LSS = np.concatenate([[0.0], 10 ** (-12 + np.arange(49) / 4)])
    X = 10 ** np.linspace(-3, 6, 1801); K = X / (ELL * KAU_M); Fsq = np.exp(-X ** 2)
    def a2f(al, lp): return math.inf if lp == 0 else al * (al * (1 + 2 * lp) - lp) / ((2 - al) * lp)
    for f in ("canonical", "alt"):
        b = band(f); cells = []
        for kp in KAP:
            K0 = kp / (1 - kp); Kk = K0 + (1 + K0) * b["w"] * Fsq
            for l in LSS:
                with np.errstate(all="ignore"):
                    o2 = (b["rho_min"] + l * C ** 2 * K ** 2) / Kk
                neg = -o2[o2 < 0]; G = math.sqrt(neg.max()) if neg.size else 0.0
                gain = G * 2 * b["r_kAU"] * KAU_M / V_SUN
                pos = (o2 > 0) & np.isfinite(o2)
                if not np.any(pos) or not np.all(np.isfinite(o2)): H3 = False
                else:
                    idx = np.where(pos)[0]; cc = np.clip(np.gradient(o2[idx], K[idx] ** 2) / C ** 2, 0, None)
                    sa = math.sqrt(cc.max()); lo = X[idx] <= 1e5; sl = math.sqrt(cc[lo].max()) if np.any(lo) else 0
                    H3 = bool(np.isfinite(sa) and sl > 0 and sa / sl - 1 < 0.01)
                al, lp = 2 * kp, 2 * l; a2 = a2f(al, lp); gc = (1 - al / 2) / (1 + 1.5 * lp)
                cells.append(dict(kap=kp, ls=l, H1=gain <= 10, H2=bool(np.all(Kk > 0)), H3=H3, L1=lp <= 6e-4,
                                  P1=abs(4 * al) <= 1e-4, P2=abs(a2) <= 4e-7, P2p=abs(a2) <= 1.6e-9, C1=abs(gc - 1) <= 0.1,
                                  cher=(l / K0 >= 1) if K0 > 0 else False))
        Bc = [x for x in cells if x["H1"] and x["H2"] and x["H3"] and x["L1"]]
        Al = [x for x in Bc if x["P1"] and x["P2"] and x["C1"]]
        def rg(L_, k_): v = sorted(set(x[k_] for x in L_)); return [v[0], v[-1]] if v else None
        R = dict(word="A JOINT WINDOW EXISTS" if Al else "NO JOINT WINDOW IN THIS FAMILY", n_cells=len(cells), n_B=len(Bc), n_all=len(Al),
                 window=dict(kappa=rg(Al, "kap"), lambda_s=rg(Al, "ls")), pulsar=sum(x["P2p"] for x in Al), cherenkov=sum(x["cher"] for x in Al))
        RES[f] = R
        P(f"[{f}] {R['word']}: stage B {R['n_B']}, all rows {R['n_all']} of {R['n_cells']}; window {R['window']}; pulsar {R['pulsar']}; Cherenkov {R['cherenkov']}")

    # pre-registered information: smallest bend on SEF1's tuned branch (secant-tangent model), numeric 2x2 solve
    P("\n== Information: SEF1's tuned branch under the tangent (not graded) ==")
    ys = np.logspace(-4, 2, 61); cs = np.linspace(0, 1, 11); fs = np.linspace(0, 1, 11)
    def bend(uPPv, uPCv, uPEv):
        uCE = (uPCv * uPEv + uPPv) / (uPEv + 2 * uPPv); uEE = uPEv ** 2 / uPPv
        q = [uPPv, uPCv, 0.0, uPEv, uCE, uEE]; vals = []
        for y in ys:
            nu = 0.5 + math.sqrt(0.25 + 1 / y); mm = nu - 1; wt = mm * mm / (2 * mm + 1)
            for cc_ in cs:
                tt = mm + cc_ * (wt - mm)
                for f2 in fs:
                    Mv = mm * f2
                    # linear 2x2 in (Phi, chi) with rho = 1: rows from eqP, eqC
                    # E = Phi - (1+M) chi; qP, qC, qE linear
                    A_ = np.zeros((2, 2)); bb = np.array([-1.0, 0.0])
                    def lin(coefP, coefC):  # returns (Phi coeff, chi coeff)
                        return np.array([coefP, coefC])
                    Ev = lin(1.0, -(1 + Mv))
                    qPv = lin(q[0], q[1]) + q[3] * Ev; qCv = lin(q[1], q[2]) + q[4] * Ev; qEv = lin(q[3], q[4]) + q[5] * Ev
                    A_[0] = lin(0.0, -1.0) + qPv + qEv
                    A_[1] = lin(-1.0, 1.0 + Mv) + qCv - (1 + tt * f2) * qEv
                    sol = np.linalg.solve(A_, bb); vals.append(sol[0] / (1 + Mv))
        v = np.array(vals); return float((v.max() - v.min()) / abs(np.median(v)))
    info = {}
    for kp in (1e-9, 1e-5):
        K0 = kp / (1 - kp); best = None
        for lr in np.arange(-14, -0.9, 1.0):
            r = 10 ** lr; uPCv = (K0 + r) / (2 * (1 + K0)); x = 1 / math.sqrt(r) - 1
            for uPPv in (1e-12, 1e-8, 1e-4):
                bnd = bend(uPPv, uPCv, x * uPPv)
                if best is None or bnd < best[0]: best = (bnd, r, uPPv)
        info[str(kp)] = dict(min_bend=best[0], r=best[1], uPP=best[2], JPK1_P2_bend_y1e4=kp * 99.5 / (1 - kp * 100.5))
        P(f"  kappa {kp:g}: smallest bend (max-min spread of the ratio over y 1e-4..1e2, c, F^2) {best[0]:.3e} at r {best[1]:.0e}, u_PP {best[2]:.0e}; JPK1's P^2 member at y 1e-4: {info[str(kp)]['JPK1_P2_bend_y1e4']:.3e}")
    RES["info_sef1_branch_bend"] = info

json.dump(RES, open(os.path.join(HERE, f"sef2{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"sef2{TAG}.out"), "w").write("\n".join(OUT) + "\n")

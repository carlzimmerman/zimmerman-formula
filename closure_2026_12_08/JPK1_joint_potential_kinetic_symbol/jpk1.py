"""JPK1: a joint potential-kinetic symbol for the filtered khronon (criteria da33b280a4; fetch record and departures
b6fca26048). Unfiltered delta_alpha a_i a^i and lambda_s K^2 beside SFR1's filtered C5 (GA, ell 6.978 kAU, mu_K = 0).
Stage A sympy, stage B lines, stage C (fetched formulas, beta = 0). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and ell FITTED. Footings never pooled.
usage: python3 jpk1.py [--mutate]    (MUTATE: the added terms filtered like W, own output files)
"""
import os, sys, json, math, hashlib
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
A2JSON = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.json")
GMA1D = os.path.join(REPO, "closure_2026_12_08/GMA1_c5_shell_global_modes/gma1_d1_derive.py")
C = 2.99792458e8; V_SUN = 3.7e5; KAU_M = 1.495978707e14; ELL = 6.978305848598663
MP_GEV = 2.435e18   # reduced Planck mass, GeV (strong-coupling report only)
OUT, RES = [], {"mutate": MUT}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
CTRL = {}
def check(name, ok, msg):
    CTRL[name] = bool(ok); P(f"  {name}: {'PASS' if ok else 'FAIL'}  {msg}")

# ---------------------------------------------------------------- stage A (sympy)
P("== Stage A (sympy) ==")
RES["gma1_d1_sha256"] = sha(GMA1D)
src = open(GMA1D).read()
assert "L = -k**2 * Ph**2 + k**2 * (Ph - a - ch)**2 + w * k**2 * ch**2 + mu**2 * (Ph - a)**2" in src  # GMA1's form, text-checked
k, w, a, Ph, ch, F, m, rho, da, ls, c, rt = sp.symbols('k w a Phi chi F m rho delta_alpha lambda_s c rho_t', real=True)
fa = da * F**2 if MUT else da          # MUTATE: added terms filtered like W
fl = ls * F**2 if MUT else ls
# kinetic: GMA1's L with H -> w F^2 k^2 (SFR1) and mu^2 -> delta_alpha k^2 (D1: delta_alpha |A|^2, A = grad(Phi - xi-dot))
L = -k**2 * Ph**2 + k**2 * (Ph - a - ch)**2 + w * F**2 * k**2 * ch**2 + fa * k**2 * (Ph - a)**2
sol = sp.solve([sp.diff(L, Ph), sp.diff(L, ch)], [Ph, ch], dict=True)[0]
Kkin = sp.factor(sp.simplify(L.subs(sol) / a**2))
P(f"A1 kinetic coefficient of xi-dot^2: K_kin = {Kkin}")
Vpot = rt * k**2 + fl * c**2 * k**4      # A2: rho~ |grad xi|^2 (GMA1/SFR1) + lambda_s K^2, K ~ -Laplacian xi (D1)
P(f"A2 potential symbol of xi: V = {Vpot}")
om2 = sp.simplify(Vpot / Kkin)
P(f"A4 dispersion omega^2 = V / K_kin = {sp.factor(om2)}")
# static sector (xi-dot = 0, xi = 0): SFR1 D1a's static L plus delta_alpha k^2 Phi^2
Ls = -k**2 * Ph**2 + k**2 * (Ph - ch)**2 + m * k**2 * (F * ch)**2 + fa * k**2 * Ph**2 + 2 * rho * Ph
ss = sp.solve([sp.diff(Ls, Ph), sp.diff(Ls, ch)], [Ph, ch], dict=True)[0]
phiN = rho / k**2
ratio = sp.simplify(ss[Ph] / (phiN * (1 + F * m * F)))
P(f"A3 static Phi = {sp.factor(ss[Ph])};  Phi / (phi_N (1 + F m F)) = {ratio}")
const = sp.simplify(sp.diff(ratio, m)) == 0 and sp.simplify(sp.diff(ratio, F)) == 0
P(f"A3 the ratio is a constant (independent of m and F): {const}")
nonconst = sp.simplify(ratio * (1 - fa) - 1)
P(f"A3 non-constant part, ratio x (1 - delta_alpha) - 1 = {sp.factor(nonconst)}")
RES["stageA"] = dict(Kkin=str(Kkin), V=str(Vpot), omega2=str(om2), static_Phi=str(ss[Ph]), ratio=str(ratio),
                     A3_constant=bool(const), nonconst=str(nonconst))

P("Stage A controls")
if not MUT:
    check("KA1", sp.simplify(Kkin.subs({da: 0, ls: 0, F: 1}) - k**2 * w) == 0, "delta_alpha = lambda_s = 0, F = 1: K_kin = k^2 w (GMA1, mu_K = 0)")
    ka2 = sp.simplify(Kkin.subs({da: 0, ls: 0}) - k**2 * w * F**2) == 0 and sp.simplify(om2.subs({da: 0, ls: 0}) - rt / (w * F**2)) == 0
    check("KA2", ka2, "GA filter, no added terms: K_kin = k^2 w F^2, omega^2 = rho~ / (w F^2) (SFR1)")
    alp, lp = sp.symbols('alpha lambda_p', positive=True)
    mine = sp.limit(sp.simplify(om2.subs({rt: 0, F: 1}) / (c**2 * k**2)), w, 0)
    rec = ((2 - alp) / alp) * (lp / (3 * lp + 2))
    r3 = sp.simplify(mine.subs({da: alp / 2, ls: lp / 2}) / rec)
    lim3 = sp.limit(sp.limit(r3, lp, 0), alp, 0)
    check("KA3", lim3 == 1, f"rho~ = 0, F = 1, w -> 0: c_chi^2 = {mine}; under alpha = 2 delta_alpha, lambda' = 2 lambda_s, "
          f"ratio to the record's c_s^2 = {r3} -> {lim3} at small alpha, lambda'")
    G4 = sp.simplify(ss[Ph].subs(m, 0) / phiN)
    check("KA4", sp.simplify(G4 - 1 / (1 - alp / 2 * 1).subs(alp, 2 * da)) == 0,
          f"m = 0: Phi / phi_N = {G4} = 1/(1 - alpha/2) with alpha = 2 delta_alpha (ROUTE3)")
    # stage C transcription cross-check: Blas-Sanctuary eq. 46 vs Jacobson eq. 25 at beta = 0
    bs = alp * (-lp + alp * (1 + 2 * lp)) / ((2 - alp) * lp)
    jac = -2 * alp + 3 * alp * (3 * lp + alp) / ((2 - alp) * 3 * lp)
    bps = alp * (alp - lp) / (2 * lp)
    eqBJ = sp.simplify(bs - jac) == 0
    smallBPS = sp.simplify(sp.limit((bs - bps) / alp, alp, 0)) == 0   # agree to first order in alpha
    check("KC", eqBJ and smallBPS, f"alpha_2: Blas-Sanctuary eq. 46 == Jacobson eq. 25 exactly: {eqBJ}; == BPS 5.34 at first order: {smallBPS}")
else:
    P("  (MUTATE run: controls not re-run; they belong to the main run)")
RES["controls"] = CTRL

# ---------------------------------------------------------------- stage B and C grid
P("\n== Stage B and C grid ==")
A2 = json.load(open(A2JSON))["numbers"]
def band(f):
    e = [x for x in A2 if x["foot"] == f and abs(x["ell_kAU"] - 6.978) < 1e-3]; assert len(e) == 1; return e[0]
DAS = np.concatenate([[0.0], 10 ** (-12 + np.arange(45) / 4)])      # 1e-12 .. 1e-1
LSS = np.concatenate([[0.0], 10 ** (-12 + np.arange(49) / 4)])      # 1e-12 .. 1
X = 10 ** np.linspace(-3, 6, 9 * 200 + 1)                            # k ell
LM = ELL * KAU_M
K = X / LM
F2 = np.exp(-X ** 2)

def alpha2(alp, lp):
    if lp == 0: return math.inf
    return alp * (alp * (1 + 2 * lp) - lp) / ((2 - alp) * lp)

def cell(b, d, l):
    w, rt = b["w"], b["rho_min"]
    fd = d * F2 if MUT else d * np.ones_like(X)
    fl_ = l * F2 if MUT else l * np.ones_like(X)
    with np.errstate(all="ignore"):
        lw = np.log(w * (1 + fd)) - X ** 2                    # log(F^2 w (1 + delta_alpha))
        lS = np.logaddexp(lw, np.log(fd))                     # log(F^2 w (1 + delta_alpha) + delta_alpha); log 0 = -inf
        D = 1 - fd - F2 * fd * w
        Kk = np.exp(lS) / D                                  # K_kin / k^2
        o2 = (rt + fl_ * C ** 2 * K ** 2) * D * np.exp(-lS)
    neg = -o2[o2 < 0]
    Gm = math.sqrt(neg.max()) if neg.size else 0.0
    gain = Gm * 2 * b["r_kAU"] * KAU_M / V_SUN
    H1 = bool(np.isfinite(gain) and gain <= 10)
    H2 = bool(np.all(D > 0))
    pos = (o2 > 0) & np.isfinite(o2)
    if (not np.any(pos)) or np.any(~np.isfinite(o2)):
        H3, csup, grow = False, (math.inf if np.any(~np.isfinite(o2)) else None), None
    else:
        idx = np.where(pos)[0]
        k2 = K[idx] ** 2; cc = np.gradient(o2[idx], k2) / C ** 2
        cc = np.where(cc > 0, cc, 0)
        sup_all = math.sqrt(cc.max()); lo = X[idx] <= 1e5
        sup_lo = math.sqrt(cc[lo].max()) if np.any(lo) else 0.0
        grow = sup_all / sup_lo - 1 if sup_lo > 0 else math.inf
        H3 = bool(np.isfinite(sup_all) and grow < 0.01); csup = sup_all
    S1s = (d == 0)       # D3: A3 exact only at delta_alpha = 0 (sympy above)
    alp, lp = 2 * d, 2 * l
    L1 = bool(lp <= 6e-4)
    a1 = -4 * alp; a2 = alpha2(alp, lp); gc = (1 - alp / 2) / (1 + 1.5 * lp)
    P1 = abs(a1) <= 1e-4; P2 = abs(a2) <= 4e-7; P2p = abs(a2) <= 1.6e-9; C1 = abs(gc - 1) <= 0.1
    cvac2 = l * (1 - d) / d if d > 0 else math.inf
    crec2 = ((2 - alp) / alp) * (lp / (3 * lp + 2)) if alp > 0 else math.inf
    # A3's non-constant part at m = nu - 1 for y = 1e-4 (post hoc information)
    mm = 0.5 + math.sqrt(0.25 + 1e4) - 1
    nc = abs(d * mm / (1 - d * (1 + mm))) if d > 0 else 0.0
    if MUT: nc = math.nan
    return dict(da=d, ls=l, gain=gain, H1=H1, H2=H2, H3=H3, csup=csup, csup_growth=grow, S1=bool(S1s), L1=L1,
                alpha1=a1, alpha2=a2, Gc_GN=gc, P1=bool(P1), P2=bool(P2), P2_pulsar=bool(P2p), C1=bool(C1),
                cvac_over_c=math.sqrt(cvac2) if np.isfinite(cvac2) else math.inf,
                crec_over_c=math.sqrt(crec2) if np.isfinite(crec2) else math.inf, C2_cherenkov_ok=bool(cvac2 >= 1),
                A3_nonconst_y1em4=nc, bg_term_over_rho=6 * d)

def rng(cells, key):
    v = sorted(set(c[key] for c in cells)); return [v[0], v[-1]] if v else None

for f in ("canonical", "alt"):
    b = band(f)
    cells = [cell(b, d, l) for d in DAS for l in LSS]
    B_strict = [x for x in cells if x["H1"] and x["H2"] and x["H3"] and x["S1"] and x["L1"]]
    all_strict = [x for x in B_strict if x["P1"] and x["P2"] and x["C1"]]
    B_ph = [x for x in cells if x["H1"] and x["H2"] and x["H3"] and x["L1"]]           # post hoc: S1 dropped
    all_ph = [x for x in B_ph if x["P1"] and x["P2"] and x["C1"]]
    all_ph_puls = [x for x in all_ph if x["P2_pulsar"]]
    all_ph_cher = [x for x in all_ph if x["C2_cherenkov_ok"]]
    h1_l0 = [x["da"] for x in cells if x["ls"] == 0 and x["H1"]]
    da_H = min(h1_l0) if h1_l0 else None
    if not all(CTRL.values()) and not MUT: word = "NOT EVALUABLE"
    elif all_strict: word = "A JOINT WINDOW EXISTS"
    else: word = "NO JOINT WINDOW IN THIS FAMILY"
    word_ph = "A JOINT WINDOW EXISTS" if all_ph else "NO JOINT WINDOW IN THIS FAMILY"
    n_h1 = sum(x["H1"] for x in cells)
    # strong coupling at the post-hoc window's cells: Lambda_p / M_P = min(a^-1/4 l^3/4, a^3/4 l^-1/4)
    def lam_p(x):
        al, lpp = 2 * x["da"], 2 * x["ls"]
        return min(al ** -0.25 * lpp ** 0.75, al ** 0.75 * lpp ** -0.25) * MP_GEV
    sc = [lam_p(x) for x in all_ph] if all_ph else []
    R = dict(band=b, n_cells=len(cells), n_H1=n_h1, n_B_strict=len(B_strict), n_all_strict=len(all_strict), word=word,
             n_B_posthoc=len(B_ph), n_all_posthoc=len(all_ph), word_posthoc=word_ph, delta_alpha_H=da_H,
             window_posthoc=dict(delta_alpha=rng(all_ph, "da"), lambda_s=rng(all_ph, "ls")),
             window_posthoc_pulsar=dict(delta_alpha=rng(all_ph_puls, "da"), lambda_s=rng(all_ph_puls, "ls"), n=len(all_ph_puls)),
             window_posthoc_cherenkov=dict(delta_alpha=rng(all_ph_cher, "da"), lambda_s=rng(all_ph_cher, "ls"), n=len(all_ph_cher)),
             stageB_posthoc=dict(delta_alpha=rng(B_ph, "da"), lambda_s=rng(B_ph, "ls")),
             max_A3_nonconst_in_window=max((x["A3_nonconst_y1em4"] for x in all_ph), default=None),
             strong_coupling_GeV=[min(sc), max(sc)] if sc else None,
             why_strict_B_empty=dict(S1_cells=sum(x["S1"] for x in cells),
                                     S1_and_H3=sum(x["S1"] and x["H3"] for x in cells)))
    # rows by cell for reference (subset): lambda_s = 0 column and the diagonal
    R["col_ls0"] = [{k_: x[k_] for k_ in ("da", "gain", "H1", "H3", "csup")} for x in cells if x["ls"] == 0]
    R["diag"] = [{k_: x[k_] for k_ in ("da", "ls", "gain", "H1", "H2", "H3", "csup", "alpha1", "alpha2", "Gc_GN",
                                       "cvac_over_c", "crec_over_c", "A3_nonconst_y1em4")} for x in cells if x["da"] == x["ls"] and x["da"] > 0]
    RES[f] = R
    P(f"[{f}] w {b['w']:.4f}, rho~_min {b['rho_min']:.3e} s^-2, r_band {b['r_kAU']:.2f} kAU; {len(cells)} cells, H1 passes in {n_h1}")
    P(f"   frozen word: {word}  (stage B strict cells {len(B_strict)}; S1 holds in {R['why_strict_B_empty']['S1_cells']} cells, "
      f"with H3 in {R['why_strict_B_empty']['S1_and_H3']})")
    P(f"   delta_alpha_H (lambda_s = 0): {da_H}")
    P(f"   POST HOC (S1 dropped): {word_ph}; stage B cells {len(B_ph)}, all rows {len(all_ph)}; window delta_alpha "
      f"{R['window_posthoc']['delta_alpha']}, lambda_s {R['window_posthoc']['lambda_s']}")
    P(f"      with the pulsar alpha_2 line 1.6e-9: {R['window_posthoc_pulsar']}")
    P(f"      with Cherenkov c_chi >= c: {R['window_posthoc_cherenkov']}")
    P(f"      max A3 non-constant part (m at y = 1e-4) in that window: {R['max_A3_nonconst_in_window']}")
    P(f"      strong-coupling Lambda_p over the window: {R['strong_coupling_GeV']} GeV")

if MUT:
    allfail = all(not any(x["H1"] for x in [cell(band(f), d, l) for d in DAS[1:] for l in LSS[1:]]) for f in ("canonical", "alt"))
    RES["mutant_H1_fails_everywhere"] = allfail
    RES["mutant_bites"] = allfail and all(RES[f]["word"] == "NO JOINT WINDOW IN THIS FAMILY" and RES[f]["word_posthoc"] == "NO JOINT WINDOW IN THIS FAMILY" for f in ("canonical", "alt"))
    P(f"MUTATE: H1 fails in every cell with delta_alpha, lambda_s > 0: {allfail}; bites: {RES['mutant_bites']}")

json.dump(RES, open(os.path.join(HERE, f"jpk1{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"jpk1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

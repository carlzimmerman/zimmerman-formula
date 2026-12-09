"""MSP1: the planets' lines for a Sun moving at v through the khronon frame, on SEF2's cross-term floor window
(criteria 3380cc9484). Frozen-Fourier estimate: per mode Phi(k, omega) = Phi(k, 0)(1 + R), R = kappa_F omega^2 /
(omega_chi^2 - omega^2); filtered phantom spectrum S_v minus its F = 0 (khronometric) part; principal-value mu moments
in closed form; tidal multipliers M_zz, M_perp; moving planet ratio = FSY1 K1 static ratio x max(|M_zz|, |M_perp|).
Rows MP1 (planets <= 1), MP2 (F = 0 khronon not outrun). Controls KM1-KM5. Information only; adopts nothing; changes
no gate word. kappa = 1/2, 5.41, ell FITTED.   usage: python3 -I -B msp1.py [--mutate]   (MUTATE: S_v x 10)
"""
import os, sys, json, math
import numpy as np
import sympy as sp
from scipy import integrate, special

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; PLANT = 10.0 if MUT else 1.0
A2JSON = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.json")
C = 2.99792458e8; KAU_M = 1.495978707e14; ELL = 6.978305848598663
STATIC = {"canonical": dict(Earth=0.0570, Mars=0.5340, Saturn=0.6811), "alt": dict(Earth=0.0697, Mars=0.6521, Saturn=0.8317)}
OUT, RES, CTRL = [], {"mutate": MUT}, {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg): CTRL[name] = bool(ok); P(f"  {name}: {'PASS' if ok else 'FAIL'}  {msg}")

# ---------- principal-value mu moments, J_n(t) = PV int_{-1}^{1} mu^{2n} t / (1 - t mu^2) dmu,  t = 1/s ----------
# (= PV int mu^{2n}/(s - mu^2)); written in t = k^2 v^2 K / V so that v = 0 or a stiff clock gives t = 0 exactly.
def I_moments(t):
    t = np.asarray(t, dtype=float); I2 = np.zeros_like(t); I4 = np.zeros_like(t)
    sm = np.abs(t) < 0.05                       # series: int mu^{2n}/(s - mu^2) = sum_j t^{j+1} 2/(2n + 2j + 1)
    ts = t[sm]; a2 = np.zeros_like(ts); a4 = np.zeros_like(ts); tp = ts.copy()
    for j in range(40):
        a2 += tp * 2 / (2 * j + 3); a4 += tp * 2 / (2 * j + 5); tp = tp * ts
    I2[sm] = a2; I4[sm] = a4
    bg = ~sm; s = 1 / t[bg]; I0 = np.empty_like(s)
    pos = s > 0; rs = np.sqrt(np.abs(s))
    with np.errstate(divide="ignore", invalid="ignore"):
        I0[pos] = np.log(np.abs((rs[pos] + 1) / (rs[pos] - 1))) / rs[pos]
        I0[~pos] = -2 / rs[~pos] * np.arctan(1 / rs[~pos])
    i2 = -2 + s * I0; i4 = -2 / 3 + s * i2
    I2[bg] = i2; I4[bg] = i4
    return I2, I4

def pv_numeric(s, n, eps=1e-7):
    f = lambda x: x ** (2 * n) / (s - x * x)
    if s <= 0 or s >= 1:
        return 2 * integrate.quad(f, 0, 1, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    r = math.sqrt(s)
    a = integrate.quad(f, 0, r - eps, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    b = integrate.quad(f, r + eps, 1, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    return 2 * (a + b)

X = np.logspace(-3, math.log10(30), 40001); LNX = np.log(X)
def radial(y): return integrate.simpson(y * X, x=LNX)      # int y dX on the log grid

def multipliers(kap, ls, cr, rho, v, plant=1.0):
    """M_zz, M_perp for one cell. cr: the phantom's response coefficient; rho: the band's rho~ (s^-2); v (m/s)."""
    k = X / (ELL * KAU_M); F2 = np.exp(-X ** 2)
    kF = (cr * F2 + kap) / (1 + cr * F2); KF = kF / (1 - kF)
    K0 = kap / (1 - kap)
    Vp = rho + ls * C ** 2 * k ** 2
    tF = k ** 2 * v ** 2 * KF / Vp; t0 = k ** 2 * v ** 2 * K0 / Vp
    I2F, I4F = I_moments(tF); I20, I40 = I_moments(t0)
    s0 = (2 / 3) * (1 / (1 - kF) - 1 / (1 - kap))      # grouped so v = 0 (I = 0) gives s0 term by term (D1)
    zz_v = s0 + kF * I4F / (1 - kF) - kap * I40 / (1 - kap)
    pp_v = s0 + kF * (I2F - I4F) / 2 / (1 - kF) - kap * (I20 - I40) / 2 / (1 - kap)
    w2 = X ** 2                                  # k^2 dk tidal weight (phi_N ~ 1/k^2 times k_i k_j times d^3k)
    T0 = radial(w2 * s0)
    return plant * radial(w2 * zz_v) / T0, plant * radial(w2 * pp_v) / T0

# ---------- SEF2's window, regenerated with SEF2's own stage B/C code ----------
A2 = json.load(open(A2JSON))["numbers"]
def band(f): return [x for x in A2 if x["foot"] == f and abs(x["ell_kAU"] - 6.978) < 1e-3][0]
def sef2_window(f):
    V_SUN = 3.7e5
    KAP = np.concatenate([[0.0], 10 ** (-12 + np.arange(45) / 4)])
    LSS = np.concatenate([[0.0], 10 ** (-12 + np.arange(49) / 4)])
    Xs = 10 ** np.linspace(-3, 6, 1801); K = Xs / (ELL * KAU_M); Fsq = np.exp(-Xs ** 2)
    def a2f(al, lp): return math.inf if lp == 0 else al * (al * (1 + 2 * lp) - lp) / ((2 - al) * lp)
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
                sa = math.sqrt(cc.max()); lo = Xs[idx] <= 1e5; sl = math.sqrt(cc[lo].max()) if np.any(lo) else 0
                H3 = bool(np.isfinite(sa) and sl > 0 and sa / sl - 1 < 0.01)
            al, lp = 2 * kp, 2 * l; a2 = a2f(al, lp); gc = (1 - al / 2) / (1 + 1.5 * lp)
            ok = gain <= 10 and bool(np.all(Kk > 0)) and H3 and lp <= 6e-4 and abs(4 * al) <= 1e-4 and abs(a2) <= 4e-7 and abs(gc - 1) <= 0.1
            if ok: cells.append((float(kp), float(l)))
    return cells

P("== Controls ==")
# KM2: full elimination of (Phi, chi, xi) with the member's L (complex fields, a = -i omega xi)
Ph, Phb, ch, chb, xi, xib = sp.symbols('Phi Phib chi chib xi xib')
u, cr, F2s, om, Vs, rh = sp.symbols('u c F2 omega V rho', positive=True)
a_, ab_ = -sp.I * om * xi, sp.I * om * xib
Pp, Ppb = Ph - a_, Phb - ab_
L = (-Ph * Phb + (Pp - ch) * (Ppb - chb) + cr * F2s * ch * chb + u * (Ppb * ch + Pp * chb) - Vs * xi * xib + rh * Phb + rh * Ph)
sol = sp.solve([sp.diff(L, Phb), sp.diff(L, chb), sp.diff(L, xib)], [Ph, ch, xi], dict=True)[0]
phi_w = sp.simplify(sol[Ph]); phi_0 = sp.simplify(phi_w.subs(om, 0))
kap_s = 2 * u - u ** 2; kF_s = (cr * F2s + kap_s) / (1 + cr * F2s); KF_s = kF_s / (1 - kF_s)
R_s = kF_s * om ** 2 / (Vs / KF_s - om ** 2)
ok2 = sp.simplify(phi_0 - rh / (1 - kF_s)) == 0 and sp.simplify(phi_w / phi_0 - (1 + R_s)) == 0
check("KM2", ok2, f"sympy elimination: Phi(k,0) = rho/(1 - kappa_F), Phi(k,w)/Phi(k,0) = 1 + R with kappa_F = (cF^2 + kappa)/(1 + cF^2), kappa = 2u - u^2")
# KM3: closed-form PV moments vs numeric symmetric-excision PV, 20 random s, both signs
rng = np.random.default_rng(20261208)
ss = np.concatenate([rng.uniform(0.05, 0.95, 6), rng.uniform(1.1, 6, 4), -rng.uniform(0.05, 6, 8), [25.0, -40.0]])
err3 = 0.0
for s in ss:
    I2, I4 = I_moments(np.array([1 / s])); n2, n4 = pv_numeric(s, 1), pv_numeric(s, 2)
    err3 = max(err3, abs(I2[0] - n2) / max(1, abs(n2)), abs(I4[0] - n4) / max(1, abs(n4)))
check("KM3", err3 <= 1e-6, f"PV mu^2, mu^4 moments at 20 s in (-6, 40), both signs: max err {err3:.1e}")
# KM4: radial quadrature on the Gaussian X^2 exp(-X^2) over [1e-3, 30]
def gauss_int(b): return math.sqrt(math.pi) / 4 * special.erf(b) - b / 2 * math.exp(-b * b)
an = gauss_int(30.0) - gauss_int(1e-3); nu_ = radial(X ** 2 * np.exp(-X ** 2))
check("KM4", abs(nu_ - an) / an <= 1e-8, f"Gaussian test: {nu_:.12e} vs {an:.12e} (rel {abs(nu_ - an) / an:.1e})")
# KM1 and KM5 on every window cell of both footings
WIN = {f: sef2_window(f) for f in ("canonical", "alt")}
P(f"  window reproduced: canonical {len(WIN['canonical'])}, alt {len(WIN['alt'])} cells (SEF2: 660 each)")
km1 = km5 = 0.0
for f in WIN:
    b = band(f)
    for kp, l in WIN[f]:
        z, p_ = multipliers(kp, l, b["w"], b["rho_min"], 0.0); km1 = max(km1, abs(z - 1), abs(p_ - 1))   # controls unplanted (D2)
    for kp in sorted(set(x[0] for x in WIN[f])):
        z, p_ = multipliers(kp, 1e3, b["w"], b["rho_min"], 3.7e5); km5 = max(km5, abs(z - 1), abs(p_ - 1))
check("KM1", km1 == 0.0, f"v = 0: max |M - 1| = {km1:.1e} over every window cell")
check("KM5", km5 <= 1e-6, f"lambda_s = 1e3, v = 370 km/s: max |M - 1| = {km5:.1e}")
RES["controls"] = CTRL
RES["window_counts"] = {f: len(WIN[f]) for f in WIN}

def grade(f, cr, v):
    b = band(f); st = STATIC[f]; rows = []
    for kp, l in WIN[f]:
        z, p_ = multipliers(kp, l, cr, b["rho_min"], v, PLANT); Mx = max(abs(z), abs(p_))
        K0 = kp / (1 - kp); cinf = math.inf if K0 == 0 else C * math.sqrt(l / K0)
        kF1 = (cr + kp) / (1 + cr); cband = C * math.sqrt(l * (1 - kF1) / kF1)
        mp1 = all(st[p] * Mx <= 1 for p in st); mp2 = cinf >= v
        rows.append(dict(kap=kp, ls=l, Mzz=z, Mperp=p_, M=Mx, MP1=mp1, MP2=mp2, ok=mp1 and mp2, cband=cband))
    return rows
def summary(rows, v):
    ok = [r for r in rows if r["ok"]]; n = len(rows)
    word = ("MOVING-SUN PLANET LINES MET" if len(ok) == n else "MOVING-SUN PLANET LINES FAILED" if not ok else "MOVING-SUN PLANET LINES MET IN PART")
    rg = lambda L_, k_: [min(x[k_] for x in L_), max(x[k_] for x in L_)] if L_ else None
    Ms = [r["M"] for r in rows]; Mz = [r["Mzz"] for r in rows]; Mp = [r["Mperp"] for r in rows]
    return dict(word=word, n_pass=len(ok), n=n, MP1_fail=sum(not r["MP1"] for r in rows), MP2_fail=sum(not r["MP2"] for r in rows),
                kappa=rg(ok, "kap"), lambda_s=rg(ok, "ls"), M_range=[min(Ms), max(Ms)], Mzz_range=[min(Mz), max(Mz)],
                Mperp_range=[min(Mp), max(Mp)], share_outrun=sum(r["cband"] < v for r in rows) / n,
                share_outrun_600=sum(r["cband"] < 6e5 for r in rows) / n)

if not all(CTRL.values()):
    for f in ("canonical", "alt"): RES[f] = dict(word="NOT EVALUABLE")
    P("A control failed: NOT EVALUABLE")
else:
    P("\n== Graded reading: c = w (band tangent), v = 370 km/s ==")
    for f in ("canonical", "alt"):
        b = band(f); rows = grade(f, b["w"], 3.7e5); S = summary(rows, 3.7e5)
        RES[f] = S; RES[f + "_cells"] = rows
        P(f"[{f}] {S['word']}: {S['n_pass']} of {S['n']} pass (MP1 fails {S['MP1_fail']}, MP2 fails {S['MP2_fail']}); "
          f"surviving kappa {S['kappa']}, lambda_s {S['lambda_s']}")
        P(f"    M_zz {S['Mzz_range'][0]:.4f} .. {S['Mzz_range'][1]:.4f}; M_perp {S['Mperp_range'][0]:.4f} .. {S['Mperp_range'][1]:.4f}; "
          f"Saturn moving {STATIC[f]['Saturn'] * S['M_range'][1]:.3f} at worst")
        P(f"    information: share with v > c_chi_band {S['share_outrun']:.3f}; at 600 km/s {S['share_outrun_600']:.3f}")
        # where the Sun outruns the band khronon, what happens to the phantom tide
        sup = [r for r in rows if r["cband"] < 3.7e5]; sub = [r for r in rows if r["cband"] >= 3.7e5]
        for nm, L_ in (("outrun", sup), ("not outrun", sub)):
            if L_: P(f"    {nm} cells {len(L_)}: M {min(r['M'] for r in L_):.4f} .. {max(r['M'] for r in L_):.4f}; "
                     f"M_zz {min(r['Mzz'] for r in L_):.4f} .. {max(r['Mzz'] for r in L_):.4f}")
    if not MUT:
        P("\n== Information (not graded): c = m_e in {0.5, 1}; v = 300, 450 km/s at c = w ==")
        INFO = {}
        for f in ("canonical", "alt"):
            b = band(f)
            for lab, cr_, v in (("c0.5_v370", 0.5, 3.7e5), ("c1_v370", 1.0, 3.7e5), ("w_v300", b["w"], 3.0e5), ("w_v450", b["w"], 4.5e5)):
                S = summary(grade(f, cr_, v), v); INFO[f"{f}_{lab}"] = S
                P(f"  [{f} {lab}] {S['word']}: {S['n_pass']}/{S['n']}; M {S['M_range'][0]:.4f} .. {S['M_range'][1]:.4f}; "
                  f"MP2 fails {S['MP2_fail']}; outrun share {S['share_outrun']:.3f}")
        RES["info"] = INFO
        # grid check (information): halve the radial grid on a few cells
        P("\n== Information: radial-grid halving on the worst cell per footing ==")
        for f in ("canonical", "alt"):
            r = max(RES[f + "_cells"], key=lambda q: q["M"]); b = band(f)
            Xh = X[::2]; Xs_, LNs = X, LNX
            globals()["X"], globals()["LNX"] = Xh, np.log(Xh)
            z2, p2 = multipliers(r["kap"], r["ls"], b["w"], b["rho_min"], 3.7e5)
            globals()["X"], globals()["LNX"] = Xs_, LNs
            P(f"  [{f}] kappa {r['kap']:.2e}, lambda_s {r['ls']:.2e}: M_zz {r['Mzz']:.6f} -> {z2:.6f}; M_perp {r['Mperp']:.6f} -> {p2:.6f}")

for f in ("canonical", "alt"):
    RES.pop(f + "_cells", None) if MUT else None
json.dump(RES, open(os.path.join(HERE, f"msp1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"msp1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

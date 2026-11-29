"""RAD1 Part 0(b) energetics (FROZEN_CRITERIA.md section 3, 0(b); AMENDMENTS A1): the held law at rest against an
isotropic dispersion-supported (hot) sphere of the same profile. Run units G = a0 = M_b = 1 (v_f = 1, r_M = 1, K = 4 pi).
Deep limit by sympy (residuals 0); per-cell numbers on the Plummer law (b = 0.3), z = 0, k = 2, 3, log M_b 9.4, 10.45.
Reads RRG1's rrg1_budget.json and ACT2's act2_numbers.json read-only.
Usage: nice -n 19 python3 -I -B rad1_part0.py OUT.json > rad1_part0.out
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
import numpy as np, sympy as sp
from scipy.integrate import quad

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = sys.argv[1]
res = {"lane": "RAD1", "part": "0(b)", "criteria_sha256": open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]}

# ---- deep isothermal limit (sympy)
r, v, G, R = sp.symbols("r v G R", positive=True)
s = v**2 / r * 1                         # held field g_h = v^2/r (deep law, a0 s = sqrt(a0 G M_b)/r), here in a0 = 1 units s = g_h
e_W = s**2 / (8 * sp.pi * G)             # (a0^2/K) w(s) -> g_h^2/(2K) at small s
n = v**2 / (4 * sp.pi * G * r**2)        # held charge density from div g_h = 4 pi G n
EW = sp.integrate(e_W * 4 * sp.pi * r**2, (r, 0, R)); M = sp.integrate(n * 4 * sp.pi * r**2, (r, 0, R))
r1 = sp.simplify(EW / M - v**2 / 2); P(f"deep: E_W/M_held - v^2/2 residual {r1}")
gtot = v**2 / r
rhosig2 = sp.integrate(n * gtot, (r, sp.Symbol("rr", positive=True), sp.oo)).subs(sp.Symbol("rr", positive=True), r)
sig2 = sp.simplify(rhosig2 / n); r2 = sp.simplify(sig2 - v**2 / 2); P(f"deep: Jeans sigma^2 - v^2/2 residual {r2}")
KE = sp.Rational(3, 2) * sig2
r3 = sp.simplify(KE - 3 * v**2 / 4); P(f"deep: KE per unit charge - 3 v^2/4 residual {r3}")
P(f"deep: (E_W - KE) per unit charge = {sp.simplify(v**2/2 - KE)}; ratio KE/E_W = {sp.simplify(KE/(v**2/2))}")
tail = sp.integrate((v**2 * R / r**2)**2 / (8 * sp.pi * G) * 4 * sp.pi * r**2, (r, R, sp.oo))   # field of the enclosed charge beyond R
r4 = sp.simplify(tail - EW); P(f"deep: tail energy beyond R - E_W(<R) residual {r4} (the tail doubles E_W)")
w_ = sp.Symbol("s"); wexp = sp.series(-w_ - sp.log(1 - w_), w_, 0, 4).removeO()
r5 = sp.simplify(wexp - (w_**2 / 2 + w_**3 / 3)); P(f"deep: w(s) = s^2/2 + s^3/3 + O(s^4) residual {r5}")
res["deep"] = dict(EW_per_charge="v_f^2/2", KE_per_charge="3 v_f^2/4", diff="-v_f^2/4", ratio=1.5,
                   residuals=[str(r1), str(r2), str(r3), str(r4), str(r5)], ok=bool(all(q == 0 for q in (r1, r2, r3, r4, r5))))

# ---- per-cell numbers (Plummer law)
B = 0.3
def Mb(x): return x**3 / (x * x + B * B) ** 1.5
def slaw(y): return (-y + math.sqrt(y * y + 4 * y)) / 2
def Qlaw(x): return x * x * slaw(Mb(x) / x**2)
def w(sv): return -sv - math.log1p(-sv)
def Qp(x):
    h = 1e-6 * x; return (Qlaw(x + h) - Qlaw(x - h)) / (2 * h)
qd = lambda f, a, b: quad(f, a, b, limit=500, epsabs=1e-13, epsrel=1e-10)[0]
def nden(x): return Qp(x) / (4 * math.pi * x * x)
def gt(x): return (Mb(x) + Qlaw(x)) / x**2
XINF = 1e5
def rhosig2(x, edge=None):
    top = XINF if edge is None else edge
    if x >= top: return 0.0
    val = qd(lambda q: nden(q) * gt(q), x, min(top, 1e3)) + (qd(lambda q: nden(q) * gt(q), 1e3, top) if top > 1e3 else 0.0)
    if edge is None: val += 1 / (8 * math.pi * top**2)                 # deep-law remainder beyond XINF: Int 1/(4 pi r^3)
    return val
rrg = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
act2 = json.load(open(os.path.join(REPO, "closure_2026_11_21", "ACT2_candidate_action_term", "act2_numbers.json")))["cells"]
cells = []
for fo in ("canonical", "alt"):
    for lM in (9.4, 10.45):
        for k in (2, 3):
            row = rrg[f"{fo}|z0.0|k{k}|{lM:g}"]; xk = row["x_k"]
            Qk = Qlaw(xk)
            EW = qd(lambda q: w(slaw(Mb(q) / q**2)) * q * q, 1e-6, xk)
            EWt = qd(lambda q: w(min(Qk / q**2, 0.999999)) * q * q, xk, 50 * xk) + Qk**2 / (2 * 50 * xk)
            grid = np.geomspace(1e-3, xk, 160)
            ps = np.array([rhosig2(x) for x in grid]); pt = np.array([rhosig2(x, edge=xk) for x in grid])
            KE = 1.5 * float(np.trapz(ps * 4 * np.pi * grid**2, grid)); KEt = 1.5 * float(np.trapz(pt * 4 * np.pi * grid**2, grid))
            sk = Qk / xk**2
            a = [c for c in act2 if c["footing"] == fo and abs(c["logMb"] - lM) < 1e-9 and c["k"] == k and abs(c["z"]) < 1e-9]
            Wsw = a[0]["L2"].get("W_sw") if a else None
            o = dict(footing=fo, logMb=lM, k=k, x_k=xk, Q_k=Qk, s_k=sk, E_W=EW, E_W_tail=EWt, KE_iso=KE, KE_trunc=KEt,
                     EW_per_charge=EW / Qk, KE_per_charge=KE / Qk, R_G=KE / EW, R_R1=KE / (EW + EWt), R_R2=KEt / EW,
                     ACT2_Wsw_L2=Wsw, Wsw_over_EW=(Wsw / EW if Wsw else None),
                     sigma2_at_xk=rhosig2(xk) / nden(xk))
            cells.append(o)
            P(f"[{fo}] log M_b {lM} k {k}: x_k {xk:.2f} Q_k {Qk:.2f} | E_W {EW:.3f} (per charge {EW/Qk:.3f}) tail {EWt:.3f} | "
              f"KE_iso {KE:.3f} (per charge {KE/Qk:.3f}; sigma^2(x_k) {o['sigma2_at_xk']:.3f}) truncated {KEt:.3f} | "
              f"R_G {o['R_G']:.3f} R1 {o['R_R1']:.3f} R2 {o['R_R2']:.3f} | ACT2 W_sw(L2) {Wsw if Wsw is None else round(Wsw, 3)} -> W_sw/E_W {o['Wsw_over_EW'] if Wsw is None else round(o['Wsw_over_EW'], 3)}")
res["cells"] = cells
def word(vals):
    if all(x >= 1.05 for x in vals): return "DOWNHILL"
    if all(x <= 0.95 for x in vals): return "UPHILL"
    return "LEVEL"
res["words"] = {}
for fo in ("canonical", "alt"):
    cs = [c for c in cells if c["footing"] == fo]
    wd = {rd: word([c[key] for c in cs]) for rd, key in (("G", "R_G"), ("R1_tail", "R_R1"), ("R2_truncated", "R_R2"))}
    rng = {rd: [min(c[key] for c in cs), max(c[key] for c in cs)] for rd, key in (("G", "R_G"), ("R1_tail", "R_R1"), ("R2_truncated", "R_R2"))}
    res["words"][fo] = dict(words=wd, ranges=rng,
                            SHK1_consistent_G=bool(1.28 <= rng["G"][0] and rng["G"][1] <= 2.69) if True else None,
                            SHK1_overlap_G=bool(rng["G"][1] >= 1.28 and rng["G"][0] <= 2.69),
                            SHK1_overlap_R1=bool(rng["R1_tail"][1] >= 0.63 and rng["R1_tail"][0] <= 1.29))
    P(f"[{fo}] WORDS: G (no tail) {wd['G']} (R {rng['G'][0]:.3f}-{rng['G'][1]:.3f}); R1 (tail) {wd['R1_tail']} ({rng['R1_tail'][0]:.3f}-{rng['R1_tail'][1]:.3f}); "
      f"R2 (truncated) {wd['R2_truncated']} ({rng['R2_truncated'][0]:.3f}-{rng['R2_truncated'][1]:.3f}); SHK1 overlap G {res['words'][fo]['SHK1_overlap_G']} R1 {res['words'][fo]['SHK1_overlap_R1']}")
# dropped terms (sized): dust K N^2/(2 mu_out^2) per unit charge = 1/(2 (mu_out r)^2) v_f^2 on an isothermal profile; held mu_in^2 h^2/(2K)
MPC = 3.0856775814913673e22; KPC = MPC / 1e3
for mu, lab in ((8.89e6 / MPC, "dust mu_out"), (1.0 / MPC, "held mu_in (ceiling 1 per Mpc)")):
    for Rk in (40 * KPC, 70 * KPC):
        P(f"dropped term ({lab}) at r = {Rk/KPC:.0f} kpc: per unit charge / v_f^2 ~ {1 / (2 * (mu * Rk)**2) if 'dust' in lab else (mu * Rk)**2 / 2:.2e}")
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUT, "w"), indent=1)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

"""SLT1 addendum A1 (criteria SLT1_A1_CRITERIA.md, committed alone first): flattened cores on the general jet, the
window below 1e2 cm^-3, and the 1D effective-EOS end state.
    python3 -I -B slt1_a1.py            -> slt1_a1.json, slt1_a1.out
    python3 -I -B slt1_a1.py --mutate   -> slt1_a1_MUTATE.json, slt1_a1_MUTATE.out   (S_T -> -S_T)
kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing."""
import os, sys, json, math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
GQ = os.path.join(HERE, "..", "GQS1_gqumond_screen_matter_stability")
MUT = "--mutate" in sys.argv
argv = list(sys.argv); sys.argv = ["gqs1.py"]
L = {"__file__": os.path.join(GQ, "gqs1.py"), "__name__": "gqs1_lib"}
exec(open(os.path.join(GQ, "gqs1.py")).read().split('if MODE in ("main", "mutate"):')[0], L)
sys.argv = argv
G, MH, PC, YR, A0, GEXT, T_HOST, C23, W_Q, KB = (L[k] for k in ("G", "MH", "PC", "YR", "A0", "GEXT", "T_HOST", "C23", "W_Q", "KB"))
OUT = []; CHK = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(nm, ok, m): CHK[nm] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {nm}: {m}")
NN, TST = 0.7, 4.22e-26
K = 10 / (0.1 * PC)
def cs(T, mu=2.33): return math.sqrt(KB * T / (mu * MH))
def S12(T, n=NN, Tst=TST):
    x = T / Tst; u = x ** n
    S1 = -n * x ** (n - 1) / (Tst * (1 + u) ** 2)
    S2 = (n * (1 - n) * x ** (n - 2) / (1 + u) ** 2 + 2 * n * n * x ** (2 * n - 2) / (1 + u) ** 3) / Tst ** 2
    return (-S1 if MUT else S1), S2
def c2_of_H(lams, W, Th=T_HOST):
    lams = np.asarray(lams, float); HH = float(np.sum(lams ** 2)); TF = math.sqrt(C23 * HH); tr = float(lams.sum())
    S1, S2 = S12(TF + Th); qs = lams ** 2 / HH
    qmax = float(qs.max()); qmin = 0.0 if (lams.min() <= 0 <= lams.max()) else float(qs.min())
    best = max(tr * (W / 3) * (q * S2 + (1 - q) * S1 / TF) for q in (qmax, qmin))
    return best, qmax
def rho_of(nH2): return nH2 * 1e6 * 2.8 * MH
def tff(rho): return math.sqrt(3 * math.pi / (32 * G * rho))
def tg(c2, a2): return 1 / (K * math.sqrt(c2 - a2)) / YR if c2 > a2 else math.inf
# ---- oblate uniform: BT closed form and quadrature
def A_closed(p):
    if p >= 1: return 2 / 3, 2 / 3, 2 / 3
    e = math.sqrt(1 - p * p); A1 = (math.sqrt(1 - e * e) / e ** 2) * (math.asin(e) / e - math.sqrt(1 - e * e))
    return A1, A1, 2 - 2 * A1
def A_quad(p):
    a = (1.0, 1.0, p); D = lambda u: math.sqrt((1 + u) * (1 + u) * (p * p + u))
    return tuple(a[0] * a[1] * a[2] * quad(lambda u: 1 / ((ai * ai + u) * D(u)), 0, np.inf, limit=400, epsrel=1e-11)[0] for ai in a)
# ---- concentrated oblate homoeoid core: rho = rho_c/(1+m^2), m <= 3, a = (1, 1, p)
MCUT2 = 9.0
def H_conc(x, p, rhoc, prof="conc", prolate=False):
    a2 = np.array([1.0, p * p, p * p]) if prolate else np.array([1.0, 1.0, p * p]); x = np.asarray(x, float)
    if prof == "conc": rf = lambda m2: rhoc / (1 + m2) if m2 <= MCUT2 else 0.0; drf = lambda m2: -rhoc / (1 + m2) ** 2 if m2 <= MCUT2 else 0.0
    else: rf = lambda m2: rhoc if m2 <= 1 else 0.0; drf = lambda m2: 0.0
    pref = math.pi * G * (p * p if prolate else p)
    def integrand(u, i, j):
        au = a2 + u; D = math.sqrt(au.prod()); m2 = float(np.sum(x * x / au))
        v = rf(m2) * (2.0 / au[i] if i == j else 0.0) + drf(m2) * 4 * x[i] * x[j] / (au[i] * au[j])
        return v / D
    H = np.zeros((3, 3))
    for i in range(3):
        for j in range(i, 3):
            if i != j and (x[i] == 0 or x[j] == 0): continue
            H[i, j] = H[j, i] = pref * quad(integrand, 0, np.inf, args=(i, j), limit=400, epsabs=0, epsrel=1e-11)[0]
    return H
def core_max(p, nmean, W, prof="conc", ngrid=13, prolate=False):
    mean_fac = (3 - math.atan(3)) * 3 / 27; rhoc = rho_of(nmean) / mean_fac
    best = (-np.inf, None)
    for R in np.linspace(0, 2.9, ngrid):
        for zz in np.linspace(0, 2.9, ngrid):
            if R * R + zz * zz >= MCUT2 * 0.98: continue
            x = (R, zz * p, 0.0) if prolate else (R, 0.0, zz * p); H = H_conc(x, p, rhoc, prolate=prolate); lam = np.linalg.eigvalsh(H)
            c2, q = c2_of_H(lam, W); m2 = R * R + zz * zz
            if c2 > best[0]: best = (c2, dict(R=R, z_over_p=zz, q=q, nH2_local=rhoc / (1 + m2) / (2.8 * MH) * 1e-6))
    return best, rhoc
RES = {"mode": "mutate" if MUT else "main"}
P(f"SLT1 A1 ({RES['mode']}): n {NN}, T* {TST:g}, g0 {GEXT:g}, k = 10/(0.1 pc)")
if not MUT:
    P("== Controls ==")
    s = json.load(open(os.path.join(HERE, "slt1.json")))
    e = 0.0
    for f in A0:
        rho0 = TST / (4 * math.pi * G); c2, _ = c2_of_H([4 * math.pi * G * rho0, 0, 0], W_Q(GEXT, A0[f]))
        e = max(e, abs(math.sqrt(c2) / 1e3 / s[f]["adopted"]["cstar_kms"] - 1))
    check("K1", e < 1e-10, f"general N at q = 1 reproduces SLT1's sheet c*: max rel {e:.1e}")
    eA = max(abs(a - b) for p in (0.3, 0.5, 0.8) for a, b in zip(A_closed(p), A_quad(p)))
    H1 = H_conc((0.3, 0.0, 0.2), 1.0, 1e-17, prof="unif"); es = np.max(np.abs(H1 / (4 * math.pi * G * 1e-17 / 3) - np.eye(3)))
    et = 0.0
    for x in ((0.5, 0, 0.3), (1.5, 0, 0.6), (0.2, 0, 1.0)):
        p = 0.5; Hc = H_conc(x, p, 1e-17); m2 = x[0] ** 2 + (x[2] / p) ** 2; et = max(et, abs(np.trace(Hc) / (4 * math.pi * G * 1e-17 / (1 + m2)) - 1))
    check("K2", eA < 1e-6 and es < 1e-6 and et < 1e-5, f"A_i quad vs BT closed {eA:.1e}; uniform sphere H vs (4piG rho/3) I {es:.1e}; tr H = 4 pi G rho on the concentrated core {et:.1e}")
    eq = 0.0
    for tau in (1e-3, 0.1, 1, 10):
        S1, S2 = S12(tau * TST, Tst=TST); TF = tau * TST; qn = (-S1 / TF) / (S2 - S1 / TF); u = tau ** NN
        eq = max(eq, abs(qn * (2 - NN + 2 * NN * u / (1 + u)) - 1))
    check("K3", eq < 1e-12, f"q* = 1/(2 - n + 2 n u/(1+u)) (T_host = 0): max rel {eq:.1e}; q* at tau 1e-3, 1, 10: "
          + ", ".join(f"{1 / (2 - NN + 2 * NN * t ** NN / (1 + t ** NN)):.3f}" for t in (1e-3, 1, 10)))
W = {f: W_Q(GEXT, A0[f]) for f in A0}
# (i) cores
P("\n== (i) flattened cores at n_H2 1e4 ==")
RES["uniform"] = {}
for f in A0:
    for p in (0.3, 0.4, 0.5, 0.6, 0.8, 1.0):
        A = A_closed(p); rho = rho_of(1e4); lam = [2 * math.pi * G * rho * a for a in A]
        c2, q = c2_of_H(lam, W[f]); ss = math.sqrt(max(c2 - cs(10) ** 2, 0)) / 1e3
        RES["uniform"][f"{f}|{p}"] = dict(q=q, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, sigma_stab_10K=ss, tg_yr_s0=tg(c2, cs(10) ** 2))
        P(f"  U {f} p {p}: q {q:.3f}, c* {math.copysign(math.sqrt(abs(c2)), c2) / 1e3:+.4f} km/s, sigma_stab(10 K) {ss:.3f}")
RES["conc"] = {}
for f in A0:
    for p in (0.4, 0.5, 0.6, 1.0):
        for nm in (1e4, 2e4, 4e4):
            (c2, at), rhoc = core_max(p, nm, W[f])
            ss = math.sqrt(max(c2 - cs(10) ** 2, 0)) / 1e3
            RES["conc"][f"{f}|{p}|{nm:g}"] = dict(c2max=c2, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, at=at, sigma_stab_10K=ss, nH2_centre=rhoc / (2.8 * MH) * 1e-6)
            P(f"  C {f} p {p} mean n {nm:g} (centre {rhoc / (2.8 * MH) * 1e-6:.3g}): max c* {math.copysign(math.sqrt(abs(c2)), c2) / 1e3:+.4f} km/s at R {at['R']:.2f} z/p {at['z_over_p']:.2f} (q {at['q']:.2f}, local n {at['nH2_local']:.3g}); sigma_stab(10 K) {ss:.3f}")
# (ii) floor
P("\n== (ii) sheet below 1e2: floor ==")
rho_floor = T_HOST / (math.sqrt(C23) * 4 * math.pi * G); RES["floor_nH2"] = rho_floor / (2.8 * MH) * 1e-6
P(f"  T_F = T_host at rho {rho_floor:.3e} kg/m^3 = n_H2 {RES['floor_nH2']:.3g} cm^-3 (n_H {rho_floor / (1.4 * MH) * 1e-6:.3g})")
RES["low"] = {}
for f in A0:
    rows = []
    for nn in [10 ** (-1 + 0.25 * i) for i in range(21)]:
        rho = rho_of(nn); c2, _ = c2_of_H([4 * math.pi * G * rho, 0, 0], W[f])
        r = dict(nH2=nn, nH=rho / (1.4 * MH) * 1e-6, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, tff_yr=tff(rho) / YR)
        for T in (10, 20, 50, 100):
            for mu in (2.33, 1.27):
                r[f"sstab_{T}K_mu{mu}"] = math.sqrt(max(c2 - cs(T, mu) ** 2, 0)) / 1e3
        r["tg_10K_s0"] = tg(c2, cs(10) ** 2); rows.append(r)
    RES["low"][f] = rows
    P(f"  {f}: n_H2   n_H     c*     sstab(10K,mol) sstab(50K,atom) sstab(100K,atom)  t_g(10K)  t_ff")
    for r in rows[::2]:
        P(f"    {r['nH2']:8.3g} {r['nH']:8.3g} {r['cstar_kms']:.3f}  {r['sstab_10K_mu2.33']:.3f}  {r['sstab_50K_mu1.27']:.3f}  {r['sstab_100K_mu1.27']:.3f}  {r['tg_10K_s0']:.3g}  {r['tff_yr']:.3g}")
    pk = max(rows, key=lambda r: r["cstar_kms"]); P(f"  peak c* {pk['cstar_kms']:.3f} km/s at n_H2 {pk['nH2']:.3g}")
    RES["low"][f + "_peak"] = pk
# (iii) EOS
P("\n== (iii) effective EOS on the 1D sheet (10 K, mu 2.33) ==")
RES["eos"] = {}
for f in A0:
    for lab, qfac in (("sheet", None), ("uniform p 0.5", 0.5)):
        def c2r(rho):
            if qfac is None: return c2_of_H([4 * math.pi * G * rho, 0, 0], W[f])[0]
            A = A_closed(qfac); return c2_of_H([2 * math.pi * G * rho * a for a in A], W[f])[0]
        lr = np.linspace(math.log(rho_of(1e-40)), math.log(rho_of(1e12)), 60001); rr = np.exp(lr)
        dP = np.array([cs(10) ** 2 - c2r(r) for r in rr])
        Pc = np.concatenate([[0], np.cumsum(0.5 * (dP[1:] * rr[1:] + dP[:-1] * rr[:-1]) * np.diff(lr))])   # dP = dP/drho * rho dlnrho
        Mu = np.concatenate([[0], np.cumsum(0.5 * (dP[1:] + dP[:-1]) * np.diff(lr))])                       # dmu = dP/rho = dP/drho dlnrho
        sg = np.sign(dP); idx = np.where(np.diff(sg) != 0)[0]
        sp_n = [float(rr[i] / (2.8 * MH) * 1e-6) for i in idx]
        bounded = bool(dP[-1] > 0 and dP[0] > 0)
        row = dict(spinodal_nH2=sp_n, bounded=bounded)
        if len(idx) >= 2:
            i1, i2 = idx[0], idx[-1]
            Pf = lambda lnr: np.interp(lnr, lr, Pc); Mf = lambda lnr: np.interp(lnr, lr, Mu)
            def partner(l1):   # high-density root with equal P on the upper stable branch
                g = lambda l2: Pf(l2) - Pf(l1)
                return brentq(g, lr[i2], lr[-1]) if g(lr[i2]) * g(lr[-1]) < 0 else None
            def F(l1):
                l2 = partner(l1); return None if l2 is None else Mf(l2) - Mf(l1)
            grid1 = np.linspace(lr[0], lr[i1], 2000); vals = [(l, F(l)) for l in grid1]; vals = [(l, v) for l, v in vals if v is not None]
            sol = None
            for (la, va), (lb, vb) in zip(vals[:-1], vals[1:]):
                if va * vb < 0: sol = brentq(lambda l: F(l), la, lb); break
            if sol is not None:
                l2 = partner(sol); row.update(n1_nH2=float(math.exp(sol) / (2.8 * MH) * 1e-6), n2_nH2=float(math.exp(l2) / (2.8 * MH) * 1e-6))
        if len(idx) >= 2:
            dmu = float(-(Mu[idx[-1]] - Mu[idx[0]])); row["mu_deficit_kms2"] = dmu / 1e6; row["exp_dmu_over_cs2"] = dmu / cs(10) ** 2
        RES["eos"][f"{f}|{lab}"] = row
        P(f"  {f} {lab}: spinodal n_H2 {[f'{v:.3g}' for v in sp_n]}; P_eff turns up again at high density: {bounded}; Maxwell n1 {row.get('n1_nH2', float('nan')):.3g}, n2 {row.get('n2_nH2', float('nan')):.3g}; mu deficit across the window {row.get('mu_deficit_kms2', float('nan')):.3f} (km/s)^2 = {row.get('exp_dmu_over_cs2', float('nan')):.1f} c_s^2")
P(f"\n  info: T*/(4 pi G) = n_H2 {TST / (4 * math.pi * G) / (2.8 * MH) * 1e-6:.4g} cm^-3")
if MUT:
    a = json.load(open(os.path.join(HERE, "slt1_a1.json")))
    d = abs(RES["uniform"]["canonical|0.5"]["cstar_kms"] - a["uniform"]["canonical|0.5"]["cstar_kms"])
    check("MUTATE", d > 1e-3, f"S_T flipped changes the p 0.5 uniform core c* by {d:.4f} km/s")
RES["checks"] = CHK
tag = "_MUTATE" if MUT else ""
json.dump(RES, open(os.path.join(HERE, f"slt1_a1{tag}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"slt1_a1{tag}.out"), "w").write("\n".join(OUT) + "\n")

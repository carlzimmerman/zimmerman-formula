"""MSB1: is the filtered phantom's BOOST kept for moving wide binaries and galaxies on SEF2's cross-term floor window
(criteria 2130c52cfe)? Frozen-Fourier as MSP1; orientation-averaged B(r) = int dk k j1(kr) Sbar_v / int dk k j1(kr)
Sbar_0, Sbar = mu average (closed form 1 + kappa_F I2/2), F = 0 khronometric part subtracted. Rows BB (binaries,
370 km/s, 5-30 kAU) and BG (galaxies, 600 km/s, 1-30 kpc), |B - 1| <= 0.10. Controls KB1-KB5. Information only;
adopts nothing; changes no gate word. kappa = 1/2, 5.41, ell FITTED.
usage: python3 -I -B msb1.py [--mutate]   (MUTATE: S_v x 10; own output files)
"""
import os, sys, json, math
import numpy as np
from scipy import integrate, special

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; PLANT = 10.0 if MUT else 1.0
A2JSON = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.json")
MSP1JSON = os.path.join(REPO, "closure_2026_12_08/MSP1_moving_sun_planets/msp1.json")
C = 2.99792458e8; KAU_M = 1.495978707e14; ELL = 6.978305848598663; LM = ELL * KAU_M
KPC_KAU = 206264.806247                               # kAU per kpc (D3: was 206.26, i.e. pc)
R_BIN = [5.0, 10.0, 20.0, 30.0]                       # kAU
R_GAL = [1.0, 3.0, 10.0, 30.0]                        # kpc
RHO_BIN = [r / ELL for r in R_BIN]; RHO_GAL = [r * KPC_KAU / ELL for r in R_GAL]
OUT, RES, CTRL = [], {"mutate": MUT}, {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg): CTRL[name] = bool(ok); P(f"  {name}: {'PASS' if ok else 'FAIL'}  {msg}")

# ---------- PV moments in t = 1/s (MSP1's) ----------
def I_moments(t):
    t = np.asarray(t, dtype=float); I2 = np.zeros_like(t); I4 = np.zeros_like(t)
    sm = np.abs(t) < 0.05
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

def pv_numeric(f, s, eps=1e-7):
    if s <= 0 or s >= 1:
        return 2 * integrate.quad(f, 0, 1, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
    r = math.sqrt(s)
    return 2 * (integrate.quad(f, 0, r - eps, epsabs=1e-13, epsrel=1e-12, limit=400)[0]
                + integrate.quad(f, r + eps, 1, epsabs=1e-13, epsrel=1e-12, limit=400)[0])

# ---------- radial quadrature (D2): Filon on a dense log grid in k ell from 1e-9 to 8 ----------
# int f(X) K(X) dX with K = X j1(X rho) (or X j2'(X rho)): below x = X rho = 1 the kernel does not oscillate and the
# trapezoid rule on the log grid is used; above it K = A(X) sin(X rho) + B(X) cos(X rho), and f A, f B are interpolated
# piecewise-linearly with the oscillation integrated exactly (Filon). Nodal weights are precomputed per radius.
def make_grid(fine=1):
    return np.logspace(-9, math.log10(8), 400000 * fine + 1)
def filon_exp(x, rho):
    """nodal weights E_j with sum_j g_j E_j = int g e^{i rho x} dx for g piecewise linear on x."""
    a, b = x[:-1], x[1:]; h = b - a; th = rho * h; u = np.exp(1j * rho * a)
    J0 = np.empty_like(u); J1h = np.empty_like(u)                 # J0 = int e^{i rho x}, J1h = int (x - a)/h e^{i rho x}
    sm = th < 1e-2; t = 1j * th[sm]
    J0[sm] = u[sm] * h[sm] * (1 + t / 2 + t ** 2 / 6 + t ** 3 / 24 + t ** 4 / 120)
    J1h[sm] = u[sm] * h[sm] * (1 / 2 + t / 3 + t ** 2 / 8 + t ** 3 / 30 + t ** 4 / 144)
    bg = ~sm; D = np.exp(1j * th[bg]) - 1
    J0[bg] = u[bg] * D / (1j * rho)
    J1h[bg] = u[bg] * (np.exp(1j * th[bg]) / (1j * rho) + D / (rho ** 2 * h[bg]))
    W = np.zeros(len(x), dtype=complex); W[:-1] += J0 - J1h; W[1:] += J1h
    return W
def kernel_weights(X, rho, l2=False):
    x = X * rho; m = int(np.searchsorted(X, 1.0 / rho))
    m = min(max(m, 1), len(X) - 2)
    W = np.zeros(len(X))
    xl = X[:m + 1]; xx = xl * rho
    if not l2: K = xl * special.spherical_jn(1, xx)
    else: K = xl * special.spherical_jn(2, xx, derivative=True)
    hl = np.diff(xl); tw = np.zeros(m + 1); tw[:-1] += hl / 2; tw[1:] += hl / 2
    W[:m + 1] += tw * K
    xu = X[m:]; xr = xu * rho; E = filon_exp(xu, rho)
    if not l2: A = 1 / (xu * rho ** 2); B = -np.ones_like(xu) / rho
    else: A = xu * (4 / xr ** 2 - 9 / xr ** 4); B = xu * (9 / xr ** 3 - 1 / xr)
    W[m:] += A * E.imag + B * E.real
    return W
def kernels(X, rhos, l2=False): return [kernel_weights(X, r, l2) for r in rhos]

def spectra(X, kap, ls, cr, rho, v, plant=1.0):
    """Sbar_0, Sbar_v, Sbar2_v on grid X (k ell)."""
    k = X / LM; F2 = np.exp(-X ** 2)
    kF = (cr * F2 + kap) / (1 + cr * F2); KF = kF / (1 - kF); K0 = kap / (1 - kap)
    Vp = rho + ls * C ** 2 * k ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        tF = np.where(v == 0, 0.0, k ** 2 * v ** 2 * KF / Vp); t0 = np.where(v == 0, 0.0, k ** 2 * v ** 2 * K0 / Vp)
    I2F, I4F = I_moments(tF); I20, I40 = I_moments(t0)
    S0 = cr * F2 / ((1 + cr * F2) * (1 - kF))                        # = 1/(1 - kappa_F) - 1/(1 - kappa)
    Sv = S0 + kF * I2F / 2 / (1 - kF) - kap * I20 / 2 / (1 - kap)
    S2 = kF * (3 * I4F - I2F) / 4 / (1 - kF) - kap * (3 * I40 - I20) / 4 / (1 - kap)
    return S0, plant * Sv, plant * S2

GRID = make_grid(1)
KB = kernels(GRID, RHO_BIN); KG = kernels(GRID, RHO_GAL)
KB2_ = kernels(GRID, RHO_BIN, l2=True); KG2_ = kernels(GRID, RHO_GAL, l2=True)

def boosts(kap, ls, cr, rho, v, rhos_kern, kern2=None, grid=GRID, plant=1.0):
    S0, Sv, S2 = spectra(grid, kap, ls, cr, rho, v, plant)
    B, Bpar, Bperp = [], [], []
    for i, W in enumerate(rhos_kern):
        g0 = S0 @ W; gv = Sv @ W
        B.append(gv / g0)
        if kern2 is not None:
            q = S2 @ kern2[i]
            Bpar.append((gv + 5 * q) / g0); Bperp.append((gv - 2.5 * q) / g0)
    return B, Bpar, Bperp

# ---------- SEF2's window (SEF2's stage B/C code, as in MSP1) ----------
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
# KB2: j1 quadrature on S = exp(-X^2) vs (pi/(2 rho^2)) erf(rho/2) - (sqrt(pi)/(2 rho)) exp(-rho^2/4)
err2 = 0.0; rr = [0.5 / ELL, 5 / ELL, 30 / ELL, KPC_KAU / ELL, 30 * KPC_KAU / ELL]
for rho in rr:
    W, = kernels(GRID, [rho]); num = np.exp(-GRID ** 2) @ W
    an = math.pi / (2 * rho ** 2) * math.erf(rho / 2) - math.sqrt(math.pi) / (2 * rho) * math.exp(-rho ** 2 / 4)
    err2 = max(err2, abs(num - an) / abs(an))
check("KB2", err2 <= 1e-6, f"j1 quadrature on exp(-(k ell)^2) at r = 0.5, 5, 30 kAU, 1, 30 kpc: max rel err {err2:.1e}")
# KB3: mu average 1 + kappa_F I2/2 vs numeric PV of (1/2) int (1 + R) dmu
rng = np.random.default_rng(20261208)
ss = np.concatenate([rng.uniform(0.05, 0.95, 6), rng.uniform(1.1, 6, 4), -rng.uniform(0.05, 6, 8), [25.0, -40.0]])
err3 = 0.0; kFt = 0.24
for s in ss:
    I2, _ = I_moments(np.array([1 / s])); cf = 1 + kFt * I2[0] / 2
    nm = 0.5 * pv_numeric(lambda x: 1 + kFt * x * x / (s - x * x), s)
    err3 = max(err3, abs(cf - nm) / max(1, abs(nm)))
check("KB3", err3 <= 1e-6, f"mu average at 20 s in (-6, 40), both signs: max err {err3:.1e}")
WIN = {f: sef2_window(f) for f in ("canonical", "alt")}
P(f"  window reproduced: canonical {len(WIN['canonical'])}, alt {len(WIN['alt'])} cells (SEF2: 660 each)")
# KB1, KB4
kb1 = kb4 = 0.0
for f in WIN:
    b = band(f)
    for kp, l in WIN[f]:
        for kern in (KB, KG):
            B, _, _ = boosts(kp, l, b["w"], b["rho_min"], 0.0, kern); kb1 = max(kb1, max(abs(x - 1) for x in B))
    for kp in sorted(set(x[0] for x in WIN[f])):
        for kern, v in ((KB, 3.7e5), (KG, 6e5)):
            B, _, _ = boosts(kp, 1e3, b["w"], b["rho_min"], v, kern); kb4 = max(kb4, max(abs(x - 1) for x in B))
check("KB1", kb1 == 0.0, f"v = 0: max |B - 1| = {kb1:.1e} over every window cell, both radius sets")
check("KB4", kb4 <= 1e-6, f"lambda_s = 1e3 at 370 / 600 km/s: max |B - 1| = {kb4:.1e}")
# KB5: MSP1's M_zz from this machinery (k^2 weight, MSP1's grid) on first, middle, last cells
M1 = json.load(open(MSP1JSON)); XM = np.logspace(-3, math.log10(30), 40001)
def mzz(kap, ls, cr, rho, v):
    k = XM / LM; F2 = np.exp(-XM ** 2); kF = (cr * F2 + kap) / (1 + cr * F2); KF = kF / (1 - kF); K0 = kap / (1 - kap)
    Vp = rho + ls * C ** 2 * k ** 2
    I2F, I4F = I_moments(k ** 2 * v ** 2 * KF / Vp); I20, I40 = I_moments(k ** 2 * v ** 2 * K0 / Vp)
    s0 = (2 / 3) * cr * F2 / ((1 + cr * F2) * (1 - kF))
    zz = s0 + kF * I4F / (1 - kF) - kap * I40 / (1 - kap)
    R_ = lambda y: integrate.simpson(y * XM ** 3, x=np.log(XM))
    return R_(zz) / R_(s0)
err5 = 0.0
for f in WIN:
    b = band(f); cells = M1[f + "_cells"]
    for i in (0, len(cells) // 2, len(cells) - 1):
        c_ = cells[i]; err5 = max(err5, abs(mzz(c_["kap"], c_["ls"], b["w"], b["rho_min"], 3.7e5) - c_["Mzz"]))
check("KB5", err5 <= 1e-4, f"MSP1's M_zz reproduced on 3 cells per footing: max |diff| {err5:.1e}")
RES["controls"] = CTRL; RES["window_counts"] = {f: len(WIN[f]) for f in WIN}

def grade(f, cr, vb, vg, plant=1.0):
    b = band(f); rows = []
    for kp, l in WIN[f]:
        Bb, Bbp, Bbt = boosts(kp, l, cr, b["rho_min"], vb, KB, KB2_, plant=plant)
        Bg, Bgp, Bgt = boosts(kp, l, cr, b["rho_min"], vg, KG, KG2_, plant=plant)
        bb = all(abs(x - 1) <= 0.10 for x in Bb); bgok = all(abs(x - 1) <= 0.10 for x in Bg)
        rows.append(dict(kap=kp, ls=l, B_bin=Bb, B_gal=Bg, Bpar_bin=Bbp, Bperp_bin=Bbt, Bpar_gal=Bgp, Bperp_gal=Bgt,
                         BB=bb, BG=bgok, ok=bb and bgok))
    return rows
def summary(rows):
    ok = [r for r in rows if r["ok"]]; n = len(rows)
    word = ("BOOST KEPT FOR MOVING SYSTEMS" if len(ok) == n else "BOOST LOST FOR MOVING SYSTEMS" if not ok else "BOOST KEPT IN PART")
    rg = lambda L_, k_: [min(x[k_] for x in L_), max(x[k_] for x in L_)] if L_ else None
    return dict(word=word, n_pass=len(ok), n=n, BB_pass=sum(r["BB"] for r in rows), BG_pass=sum(r["BG"] for r in rows),
                kappa=rg(ok, "kap"), lambda_s=rg(ok, "ls"), ls_pass=sorted(set(r["ls"] for r in ok)))

if not all(CTRL.values()):
    for f in ("canonical", "alt"): RES[f] = dict(word="NOT EVALUABLE")
    P("A control failed: NOT EVALUABLE")
else:
    P("\n== Graded reading: c = w; binaries 370 km/s at 5, 10, 20, 30 kAU; galaxies 600 km/s at 1, 3, 10, 30 kpc ==")
    msp = json.load(open(MSP1JSON))
    for f in ("canonical", "alt"):
        b = band(f); rows = grade(f, b["w"], 3.7e5, 6e5, PLANT); S = summary(rows)
        RES[f] = S; RES[f + "_cells"] = rows
        P(f"[{f}] {S['word']}: {S['n_pass']} of {S['n']} pass (BB {S['BB_pass']}, BG {S['BG_pass']}); "
          f"surviving kappa {S['kappa']}, lambda_s {S['lambda_s']}")
        if not MUT:
            mok = {(c_["kap"], c_["ls"]): c_["ok"] for c_ in msp[f + "_cells"]}
            joint = sum(1 for r in rows if r["ok"] and mok[(r["kap"], r["ls"])]); S["joint_with_MSP1"] = joint
            P(f"    joint with MSP1's planet rows: {joint} of 660")
        byl = {}
        for r in rows: byl.setdefault(r["ls"], r)
        P("    lambda_s   B_bin (5, 10, 20, 30 kAU)            B_gal (1, 3, 10, 30 kpc)           [one kappa per lambda_s]")
        for l in sorted(byl):
            r = byl[l]
            P(f"    {l:8.2e}  " + " ".join(f"{x:7.4f}" for x in r["B_bin"]) + "   " + " ".join(f"{x:7.4f}" for x in r["B_gal"]))
        spread = max(max(abs(a - c_) for a, c_ in zip(r["B_bin"] + r["B_gal"], byl[r["ls"]]["B_bin"] + byl[r["ls"]]["B_gal"])) for r in rows)
        P(f"    max spread of B across kappa at fixed lambda_s: {spread:.2e}")
    if not MUT:
        P("\n== Information (not graded) ==")
        INFO = {}
        for f in ("canonical", "alt"):
            b = band(f)
            for lab, cr_, vb, vg in (("c0.5", 0.5, 3.7e5, 6e5), ("c1", 1.0, 3.7e5, 6e5), ("bin300_gal300", b["w"], 3e5, 3e5),
                                     ("gal1000", b["w"], 3.7e5, 1e6)):
                S = summary(grade(f, cr_, vb, vg)); INFO[f"{f}_{lab}"] = S
                P(f"  [{f} {lab}] {S['word']}: {S['n_pass']}/{S['n']} (BB {S['BB_pass']}, BG {S['BG_pass']}); lambda_s pass {S['lambda_s']}")
            rows = RES[f + "_cells"]
            dp = max(max(abs(a - c_) for a, c_ in zip(r["Bpar_bin"] + r["Bpar_gal"], r["B_bin"] + r["B_gal"])) for r in rows)
            dt = max(max(abs(a - c_) for a, c_ in zip(r["Bperp_bin"] + r["Bperp_gal"], r["B_bin"] + r["B_gal"])) for r in rows)
            P(f"  [{f}] along / across v: max |B_par - B| {dp:.3f}, max |B_perp - B| {dt:.3f}")
        RES["info"] = INFO
        P("\n== Information: k grid doubled on 4 cells per footing ==")
        G2 = make_grid(2); KB_2 = kernels(G2, RHO_BIN); KG_2 = kernels(G2, RHO_GAL)
        for f in ("canonical", "alt"):
            b = band(f); rows = RES[f + "_cells"]; mx = 0.0
            for r in (rows[0], rows[len(rows) // 3], rows[2 * len(rows) // 3], rows[-1]):
                Bb, _, _ = boosts(r["kap"], r["ls"], b["w"], b["rho_min"], 3.7e5, KB_2, grid=G2)
                Bg, _, _ = boosts(r["kap"], r["ls"], b["w"], b["rho_min"], 6e5, KG_2, grid=G2)
                mx = max(mx, max(abs(a - c_) for a, c_ in zip(Bb + Bg, r["B_bin"] + r["B_gal"])))
            P(f"  [{f}] max |B change| {mx:.2e}")

if MUT:
    for f in ("canonical", "alt"): RES.pop(f + "_cells", None)
json.dump(RES, open(os.path.join(HERE, f"msb1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"msb1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA1 numbers in SI (numpy / scipy). Criteria: CRITERIA.md (frozen, 8b3e535243). Both footings, never pooled.
Writes pa1_numbers.out / pa1_numbers.json. Exit 0 iff every known answer passes and every twin bites.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
Run from this folder: nice -n 19 python3 pa1_numbers.py
"""
import json, math, os, sys, csv
import numpy as np
from scipy.integrate import quad

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G = 6.67430e-11; c = 2.99792458e8; GMsun = 1.32712440018e20; PC = 3.0857e16; AU = 1.495978707e11; MSUN = 1.98892e30
OUT, RES, OK = [], {"banner": "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."}, [True]
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def chk(name, cond, val=""):
    P(f"{name}: {'PASS' if cond else 'FAIL'} {val}"); RES.setdefault("checks", {})[name] = dict(ok=bool(cond), val=str(val)); OK[0] &= bool(cond)

glaw = lambda gN, a0: 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))
aph = lambda gN, a0, e: 0.5 * (e * gN + np.sqrt((e * gN) ** 2 + 4 * a0 * gN))
EPS_CAS = None

P("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.")
P("PA1 numbers (SI). Candidate C unless said. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.\n")

# ---------------- G2a: the Cassini line on eps5 (footing-free)
line_g = 2.3e-5
EPS_CAS = line_g / (2 - line_g)                           # 2e/(1+e) = line
P(f"[G2a] |gamma - 1| = 2 eps5/(1 + eps5) < {line_g:g}  ->  eps5 < {EPS_CAS:.5e}")
RES["eps5_cassini_max"] = EPS_CAS

for foot, a0 in FOOT.items():
    R = RES.setdefault(foot, {})
    P(f"\n=== {foot}  a0 = {a0:.4e} m/s^2")
    # ---------------- G1b: the law identity
    yy = np.logspace(-3, 2, 2001); gN = yy * a0
    for tag, e in (("eps5=0", 0.0), ("eps5=Cassini edge", EPS_CAS), ("MT1b eps5=1", 1.0)):
        off = np.log10((gN + aph(gN, a0, e)) / glaw(gN, a0))
        i = int(np.argmax(np.abs(off)))
        P(f"[G1b] {tag:18s} max |log10(g_C/g_law)| = {abs(off[i]):.4f} dex at y = {yy[i]:.3g}; at y=0.01/0.1/1/10/100: "
          + " ".join(f"{np.interp(np.log10(v), np.log10(yy), off):+.4f}" for v in (0.01, 0.1, 1, 10, 100)))
        R[f"G1b_{tag}"] = dict(maxabs=float(abs(off[i])), y_at=float(yy[i]))
    chk(f"KA1n[{foot}] eps5 = 1 phonon force alone is the law (a_ph = g_law) to 1e-12",
        np.max(np.abs(aph(gN, a0, 1.0) / glaw(gN, a0) - 1)) < 1e-12)
    chk(f"MT1b[{foot}] eps5 = 1 with Newton added: offset > eps5 = 0 offset (bites)",
        R["G1b_MT1b eps5=1"]["maxabs"] > R["G1b_eps5=0"]["maxabs"])
    R["G1b_word"] = "FAILS" if R["G1b_eps5=0"]["maxabs"] > 0.01 else "CLEARS"

    # ---------------- G4: what beta a_* must be
    for tag, e in (("Cassini edge", EPS_CAS), ("MICROSCOPE (N) brief line", 1e-15 / 8.19e-4)):
        P(f"[G4] eps5 = {e:.3e} ({tag}): beta a_* = a0/eps5 = {a0 / e:.4e} m/s^2; the copy's scale a' = a0/eps5^2 = {a0 / e**2:.3e} m/s^2")
        R[f"G4_beta_astar_{tag}"] = a0 / e
    rho_de = 4 * a0 ** 2 / (G * c ** 2)
    ka4 = 0.5 * c * math.sqrt(G * rho_de)
    chk(f"KA4[{foot}] (1/2) c sqrt(G rho_DE) returns a0 (rho_DE = {rho_de:.4e} kg/m^3)", abs(ka4 / a0 - 1) < 1e-12, f"{ka4:.6e}")
    chk(f"MT4[{foot}] kappa = 1 misses by 2 (bites)", abs(c * math.sqrt(G * rho_de) / a0 - 2) < 1e-12)
    R["rho_DE"] = rho_de

    # ---------------- G2b: MICROSCOPE, reading N
    db = 8.19e-4
    for tag, e in (("Cassini edge", EPS_CAS),):
        eta = db * e
        P(f"[G2b] reading N (rho_b = baryon rest mass): eta = Delta b x eps5 = {eta:.3e} at eps5 {e:.3e}: x{eta / 1e-15:.2e} the brief's 1e-15, x{eta / 7.0e-15:.2e} R541A's 7.0e-15")
        R["G2b_eta_at_cassini_edge"] = eta
    R["G2b_eps5_max_N"] = {"1e-15": 1e-15 / db, "7.0e-15": 7.0e-15 / db}
    P(f"[G2b] reading N needs eps5 <= {1e-15 / db:.3e} (brief line) / {7.0e-15 / db:.3e} (R541A line); reading M: eta = 0 classically")

    # ---------------- G2c: planets (hedgehog) and Cassini Q2 of the copy, with the choice beta^2 = eps5 (L' = L*)
    gNe = 6.913e-11                                      # C6P's E0 external Newtonian field
    def I2(x):
        f = lambda cc: 0.5 * (3 * cc * cc - 1) * math.sqrt(x * (1 + x + cc * cc) / (1 + x * (1 - cc * cc)))
        return -(5 * math.pi / math.sqrt(2)) * quad(f, -1, 1, epsabs=0, epsrel=1e-13, limit=200)[0]
    Alaw = lambda yv: (math.sqrt(1 + 4 / yv) - 1) / 2
    xe = gNe * (1 + Alaw(gNe / a0)) / a0
    I2v = I2(xe)
    ref = {"canonical": -2.48804624691086, "alt": -2.23464615938709}[foot]
    chk(f"KA5[{foot}] C6P's I2 at E0 reproduced", abs(I2v / ref - 1) < 1e-9, f"{I2v:.12f} vs {ref}")
    Q2 = lambda L, I: -(2 * GMsun / (5 * math.pi * L ** 3)) * I
    if foot == "alt":
        chk("KA5b[alt] C6P's Q2 at 24 pc, E0, reproduced (9.2968e-35)", abs(Q2(24 * PC, I2v) / 9.2968471650855990453e-35 - 1) < 1e-6, f"{Q2(24 * PC, I2v):.6e}")
    R["G2c"] = {}
    for e in (EPS_CAS, 1e-15 / db):
        a_p = a0 / e ** 2
        xe_p = gNe * (1 + Alaw(gNe / a_p)) / a_p
        for Lpc in (24, 50, 90):
            L = Lpc * PC
            q2 = e * Q2(L, I2(xe_p))
            hh = e * GMsun / L ** 2                     # a_res = eps5 GM/L*^2 (beta^2 = eps5)
            R["G2c"][f"eps{e:.2e}_L{Lpc}"] = dict(Q2=q2, Q2_over_Hees=q2 / 9.0e-27, hedgehog=hh, over_Mars=hh / 1.4e-15)
            P(f"[G2c] eps5 {e:.2e}, L* = L' = {Lpc} pc: Q2 = {q2:.3e} s^-2 ({q2 / 9.0e-27:.2e} of Hees 9.0e-27, {q2 / 5.2e-27:.2e} of Park); "
              f"planet residual eps5 GM/L^2 = {hh:.3e} m/s^2 ({hh / 1.4e-15:.2e} of Mars 1.4e-15)")
    # MT2: no screen -> the copy's unscreened phonon force at the planets, a_ph - eps5 g_N ~ sqrt(a0 g_N)
    for nm, rau, bound in (("Earth", 1.0, 8.7e-15), ("Mars", 1.524, 1.4e-15), ("Saturn", 9.58, 7.0e-15)):
        gp = GMsun / (rau * AU) ** 2
        un = aph(gp, a0, EPS_CAS) - EPS_CAS * gp
        R.setdefault("MT2", {})[nm] = un / bound
        P(f"[MT2] no screen: {nm} phonon anomaly {un:.3e} m/s^2 = x{un / bound:.2e} its bound")
    chk(f"MT2[{foot}] no screen exceeds every planet bound by > 1e6 (bites)", min(R["MT2"].values()) > 1e6)

    # ---------------- G5a: deep overlap, KiDS vs SPARC
    H9 = {"canonical": (1.270, 0.207), "alt": (1.161, 0.189)}[foot]
    best = -1
    for yv in (0.003, 0.01, 0.03, 0.1):
        g_N = yv * a0; gl = glaw(g_N, a0); ap = aph(g_N, a0, 0.0)
        b = (10 ** 0.10 * gl - ap) / gl
        P(f"[G5a] y = {yv:<5}: dynamics <= 10^0.10 x law -> lens/law <= {b:.4f}; (g_N/law = {g_N / gl:.4f}; if dynamics = law, lens/law = {max((gl - ap) / gl, 0):.4f})")
        best = max(best, b)
    nsig = (H9[0] - best) / H9[1]
    R["G5a"] = dict(bound=best, H9=H9, sigma_below=nsig, word="FAILS" if nsig > 2 else "CLEARS")
    P(f"[G5a] largest bound {best:.4f} vs KiDS H9 {H9[0]} +- {H9[1]}: {nsig:.2f} sigma below -> {R['G5a']['word']}")
    # MT5: photons also see a_ph -> ratio 1
    chk(f"MT5[{foot}] photons see a_ph: lens/dyn = 1, G5a word flips (bites)", (H9[0] - 10 ** 0.10) / H9[1] < 2)

    # ---------------- G5b: Euclid strong lenses (EUC1 per-lens CSV)
    ys = []
    with open(os.path.join(REPO, "closure_2026_11_12", "EUC1_eclipse_saturation_ceiling", "euc1_per_lens.csv")) as fh:
        for row in csv.DictReader(fh):
            Sig = float(row["Sigma_star_mean_Msun_pc2"]) * MSUN / PC ** 2
            ys.append(math.pi * G * Sig / a0)
    ys = np.array(ys); q16, q50, q84 = np.percentile(ys, [16, 50, 84])
    dd = lambda yv: math.log10(1 + aph(yv * a0, a0, 0.0) / glaw(yv * a0, a0))
    R["G5b"] = dict(N=len(ys), y16=q16, y50=q50, y84=q84, D16=dd(q84), D50=dd(q50), D84=dd(q16))
    w5 = "FAILS" if dd(q50) > 0.25 else ("NOT EVALUABLE" if dd(q50) > 0.15 else "CLEARS ON PAPER")
    R["G5b"]["word"] = w5
    P(f"[G5b] Euclid N = {len(ys)}: y_E 16/50/84 % = {q16:.3f} / {q50:.3f} / {q84:.3f}; Delta_dyn = log10(1 + a_ph/g_law) = "
      f"{dd(q50):.4f} at the median [{dd(q84):.4f}, {dd(q16):.4f}]; M_lens/M_dyn = {10 ** -dd(q50):.4f} -> {w5}")

    # ---------------- G3 numbers: the W1 wall restated as a core length 2 pi / mu
    for mu_mpc, tag in ((198, "cold by z 3400"), (8.89e6, "BBN"), (1.00 if foot == "canonical" else 0.77, "KiDS wells max"),
                        (7.08 if foot == "canonical" else 5.62, "SPARC wells max")):
        P(f"[G3b] mu = {mu_mpc:g} /Mpc ({tag}): Jeans length 2 pi/mu = {2 * math.pi / mu_mpc * 1e3:.4g} kpc")

RES["all_ok"] = OK[0]
P(f"\nALL {'PASS' if OK[0] else 'FAIL'}")
open(os.path.join(HERE, "pa1_numbers.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "pa1_numbers.json"), "w"), indent=1, default=float)
sys.exit(0 if OK[0] else 1)

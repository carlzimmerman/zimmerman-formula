#!/usr/bin/env python3
# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA16: can a dark medium that stays collisionless with baryons (X -> gamma gamma) glow brightly enough for the
naked eye at the strongest published coupling bound? Criteria PA16_CRITERIA.md (c7a7e0aafb); inputs PA16_INPUTS.md.
--mutate: Gamma with 8 pi in place of 64 pi; K1 must FAIL. Adopts nothing."""
import sys, json, math
import numpy as np

MUT = "--mutate" in sys.argv
TAG = "pa16_MUTATE" if MUT else "pa16"
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

HBAR = 6.582119569e-16      # eV s
HC_NM = 1239.84198          # eV nm
KPC_CM = 3.0857e21
AGE = 4.35e17               # s
DEN = 8 * math.pi if MUT else 64 * math.pi

def tau(g_GeV, m):          # g in GeV^-1, m in eV
    g = g_GeV * 1e-9        # eV^-1
    return HBAR / (g * g * m ** 3 / DEN)

# --- inputs (PA16_INPUTS.md)
B1a = [(3.3, 6e-13), (3.5, 5e-13), (4.0, 3.5e-13), (4.5, 3e-13), (5.0, 3e-13), (5.27, 3e-13)]
NOTCH = (4.12, 4.27)
B1b = [(4.5, 7.17e-3), (5.0, 9.00e-3), (6.0, 5.72e-3), (6.5, 4.60e-3)]   # xi, Grin Table I
B3 = 0.47e-10
def grin_g(m, xi): return 1.395e-10 * xi * m * math.sqrt((m / 130.0) / 0.12)
def loginterp(pts, x):
    xs = np.array([p[0] for p in pts]); ys = np.log(np.array([p[1] for p in pts]))
    return float(np.exp(np.interp(x, xs, ys)))
def g_bound(m):
    cands = [B3]
    if 3.3 <= m <= 5.27 and not (NOTCH[0] <= m <= NOTCH[1]): cands.append(loginterp(B1a, m))
    if 4.5 <= m <= 6.5:
        cands.append(loginterp([(mm, grin_g(mm, xi)) for mm, xi in B1b], m))
    elif m > 6.5:   # 6.5-6.52: Grin covers to 7.7 eV; nearest tabulated value
        cands.append(grin_g(6.5, 4.60e-3))
    elif 5.27 < m < 4.5: pass
    if 5.27 < m < 5.30 and not any(c < B3 for c in cands[1:]):
        cands.append(max(loginterp(B1a, 5.27), grin_g(5.0, 9.0e-3)))
    return min(cands)

RHO = (0.4, 0.6)            # GeV/cm^3
R0 = 8.2                    # kpc
E1 = 3.8e-6 / 1.4           # cd/m^2, generous scotopic reading
SKY = 10.8e4 * 10 ** (-0.4 * 22.0)
C_E2 = 7.633e-3 * SKY ** -0.25 - 7.174e-3
E2 = C_E2 * SKY
VL = [(380, 5.89e-4), (400, 9.29e-3), (420, 0.0966), (450, 0.455), (480, 0.793), (507, 1.0), (530, 0.811),
      (550, 0.481), (580, 0.1212), (600, 0.03315), (650, 6.77e-4), (700, 1.78e-5), (750, 7.6e-7)]
def Vp(lam):
    lam = min(max(lam, 380), 750); return loginterp(VL, lam)

def column(profile, direction, rho0, n=200000):
    """integral of rho ds (GeV/cm^2) from the Sun to galactocentric radius 200 kpc."""
    smax = 200.0 - R0 if direction == "anticentre" else math.sqrt(200.0 ** 2 - R0 ** 2)
    s = np.linspace(0, smax, n + 1)
    r = R0 + s if direction == "anticentre" else np.sqrt(R0 ** 2 + s ** 2)
    if profile == "iso":
        rc = 5.0; rho = rho0 * (rc ** 2 + R0 ** 2) / (rc ** 2 + r ** 2)
    else:
        rs = 20.0; f = lambda x: 1.0 / ((x / rs) * (1 + x / rs) ** 2); rho = rho0 * f(r) / f(R0)
    return float(np.trapz(rho, s)) * KPC_CM, smax

def luminance(col_GeVcm2, m, t):
    """scotopic luminance (cd/m^2) of the decay line from a column (GeV/cm^2), lifetime t (s)."""
    Ncol = col_GeVcm2 * 1e9 / m * 1e4              # particles per m^2
    I = 2.0 / (4 * math.pi) * Ncol / t             # photons s^-1 m^-2 sr^-1
    Eg = m / 2 * 1.602176634e-19                   # J
    lam = HC_NM / (m / 2)
    return 1700.0 * Vp(lam) * I * Eg, lam

def main():
    J = {"mutate": MUT}
    # K1
    t_ref = 1.0 / (7.56e-26)                       # m = 1 eV, g = 1e-10 (Porras-Bedmar Eq. 3)
    K1 = abs(tau(1e-10, 1.0) / t_ref - 1); J["K1"] = K1
    P(f"K1 lifetime: tau(g 1e-10, m 1 eV) = {tau(1e-10, 1.0):.4e} s vs 1/7.56e-26 = {t_ref:.4e} s: rel {K1:.2e} (line 0.01) -> {'PASS' if K1 <= 0.01 else 'FAIL'}")
    if MUT:
        json.dump(J, open(f"{TAG}.json", "w"), indent=1); open(f"{TAG}.out", "w").write("\n".join(out) + "\n")
        sys.exit(0 if K1 <= 0.01 else 1)
    K2 = abs(SKY / 1.71e-4 - 1); J["K2"] = K2
    P(f"K2 sky: 22.0 mag/arcsec^2 = {SKY:.4e} cd/m^2 vs 1.71e-4: rel {K2:.2e} (line 0.01) -> {'PASS' if K2 <= 0.01 else 'FAIL'}")
    # K3 closed forms (isothermal)
    rc = 5.0; a2 = rc ** 2 + R0 ** 2
    col_p, smax_p = column("iso", "pole", 1.0); col_a, smax_a = column("iso", "anticentre", 1.0)
    cf_p = a2 / math.sqrt(a2) * math.atan(smax_p / math.sqrt(a2)) * KPC_CM
    cf_a = a2 / rc * (math.atan((R0 + smax_a) / rc) - math.atan(R0 / rc)) * KPC_CM
    K3 = max(abs(col_p / cf_p - 1), abs(col_a / cf_a - 1)); J["K3"] = K3
    P(f"K3 isothermal columns vs closed form: pole {col_p / cf_p - 1:+.2e}, anticentre {col_a / cf_a - 1:+.2e} (line 1e-3) -> {'PASS' if K3 <= 1e-3 else 'FAIL'}")
    P("K4 bounds as read (PA16_INPUTS.md): B1a Todarello+2023 Fig. 2 Combined:", B1a, "; notch", NOTCH,
      "; B1b Grin+2007 Table I xi:", B1b, "; B3 Dolan+2022 abstract", B3)
    P(f"Eye: E1 = 3.8e-6 / 1.4 = {E1:.3e} cd/m^2;  E2 = C {C_E2:.4f} x sky {SKY:.3e} = {E2:.3e} cd/m^2")
    # grid
    ms = np.linspace(3.30, 6.52, 50); rows = []
    cols = {}
    for prof in ("iso", "nfw"):
        for d in ("anticentre", "pole"):
            for rho0 in RHO:
                cols[(prof, d, rho0)] = column(prof, d, rho0)[0]
    best = (0, None)
    for m in ms:
        g = g_bound(m); t = tau(g, m)
        for key, col in cols.items():
            L, lam = luminance(col, m, t)
            R1, R2 = L / E1, L / E2
            rows.append({"m": float(m), "g": g, "tau": t, "lam_nm": lam, "profile": key[0], "dir": key[1], "rho0": key[2],
                         "col_GeVcm2": col, "L": L, "R_E1": R1, "R_E2": R2})
            if R1 > best[0]: best = (R1, rows[-1])
    J["rows"] = rows
    P("\nColumns (GeV/cm^2), rho0 0.4 / 0.6:")
    for prof in ("iso", "nfw"):
        for d in ("anticentre", "pole"):
            P(f"  {prof:3s} {d:10s} {cols[(prof, d, 0.4)]:.3e} / {cols[(prof, d, 0.6)]:.3e}")
    P("\nPer mass (highest-R column: " + f"{best[1]['profile']} {best[1]['dir']} rho0 {best[1]['rho0']}" + "):")
    bk = (best[1]["profile"], best[1]["dir"], best[1]["rho0"])
    for r in rows:
        if (r["profile"], r["dir"], r["rho0"]) == bk and (abs(r["m"] - 3.30) < 1e-9 or int(round((r["m"] - 3.30) / (3.22 / 49))) % 7 == 0 or abs(r["m"] - 6.52) < 1e-9):
            P(f"  m {r['m']:.3f} eV  lambda {r['lam_nm']:.0f} nm  g {r['g']:.2e}  tau {r['tau']:.2e} s  L {r['L']:.2e} cd/m^2  R(E1) {r['R_E1']:.2e}  R(E2) {r['R_E2']:.2e}")
    maxR1 = best[0]; maxR2 = max(r["R_E2"] for r in rows)
    b = best[1]
    tau_eye = b["tau"] * maxR1
    if maxR2 >= 1: word = "VISIBLE IN THE BAND"
    elif maxR1 >= 1: word = "VISIBLE ONLY AT THE ABSOLUTE THRESHOLD"
    else: word = f"NOT VISIBLE, SHORT BY A FACTOR F = {1 / maxR1:.3g}"
    surv = "SURVIVES" if tau_eye > AGE else "DOES NOT SURVIVE"
    ok = K1 <= 0.01 and K2 <= 0.01 and K3 <= 1e-3
    if not ok: word = "GRADER FAILED"
    J.update({"max_R_E1": maxR1, "max_R_E2": maxR2, "best": b, "tau_eye": tau_eye, "word": word, "survives": surv})
    P(f"\nmax R(E1) = {maxR1:.3e} at m {b['m']:.3f} eV ({b['lam_nm']:.0f} nm), {b['profile']} {b['dir']} rho0 {b['rho0']}; max R(E2) = {maxR2:.3e}")
    P(f"tau_eye (R(E1) = 1 on that column) = {tau_eye:.3e} s vs bound's tau {b['tau']:.3e} s and age {AGE:.2e} s -> {surv}")
    P(f"WORD: {word}; {surv}")
    # information: local columns, centre direction (post-freeze, info), annihilation ceiling
    P("\nInformation:")
    for Lm, lab in ((1e5, "1 km"), (100.0, "1 m")):
        col = 0.6 * Lm
        Lb, _ = luminance(col, b["m"], b["tau"]); te = b["tau"] * Lb / E1
        P(f"  local {lab} column (rho 0.6): R(E1) at the bound {Lb / E1:.2e}; lifetime needed for R = 1: {te:.2e} s ({te / 3.156e7:.2e} yr)")
    for rho0 in RHO:   # towards the Galactic centre (NOT frozen; information only), isothermal
        s = np.linspace(0, 200 + R0, 400001); r = np.abs(R0 - s)
        rho = rho0 * (rc ** 2 + R0 ** 2) / (rc ** 2 + r ** 2); col = float(np.trapz(rho, s)) * KPC_CM
        Lc, _ = luminance(col, b["m"], b["tau"])
        P(f"  [post-freeze info] Galactic-centre sightline, iso, rho0 {rho0}: column {col:.3e} GeV/cm^2, R(E1) {Lc / E1:.2e}")
    m = 4.0; v = 1e-3; hc_cm = 1.97327e-5
    sv = 16 * math.pi / (m ** 2 * v) * hc_cm ** 2 * 2.998e10
    n = 0.6e9 / m
    P(f"  annihilation at the s-wave unitarity ceiling (m 4 eV, v 1e-3 c): sigma v <= {sv:.2e} cm^3/s; a medium at n = {n:.1e} /cm^3 would annihilate in ~{1 / (n * sv):.1e} s: the ceiling gives no usable limit")
    json.dump(J, open(f"{TAG}.json", "w"), indent=1, default=float)
    open(f"{TAG}.out", "w").write("\n".join(out) + "\n")

if __name__ == "__main__":
    main()

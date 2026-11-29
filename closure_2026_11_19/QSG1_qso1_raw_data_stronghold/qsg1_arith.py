"""QSG1 arithmetic: Salpeter growth, cosmic time, seed requirements, NFW enclosed mass (A1).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Inputs: the QSO1 mass readings in RESULT.md (page-read, PROVISIONAL). No fit. SI units throughout.
Run: python3 qsg1_arith.py  (writes qsg1_arith.json next to this file)
"""
import json, math, os

# SI constants (CODATA 2018)
SIGMA_T = 6.6524587321e-29   # m^2
C = 2.99792458e8             # m/s
G = 6.67430e-11              # m^3 kg^-1 s^-2
M_P = 1.67262192369e-27      # kg
MSUN = 1.98847e30            # kg
MPC = 3.0856775814913673e22  # m
PC = MPC / 1e6
MYR = 3.15576e13             # s (Julian)

# Eddington (Salpeter) time
t_edd_s = SIGMA_T * C / (4 * math.pi * G * M_P)
t_edd = t_edd_s / MYR

def t_grow(eps=0.1, lam=1.0, duty=1.0):
    return t_edd * eps / (1 - eps) / (lam * duty)

# Planck 2018 flat background; radiation omega_r h^2 = 4.18e-5 (the record's EB1 value)
H0_KMS = 67.4
h = H0_KMS / 100
OM = 0.315
OR = 4.18e-5 / h**2
OL = 1 - OM - OR
H0 = H0_KMS * 1e3 / MPC  # s^-1

def E(z):
    return math.sqrt(OM * (1 + z)**3 + OR * (1 + z)**4 + OL)

def age_myr(z, n=20000):
    # t(z) = int_0^{a} da / (a H(a)); substitute a = x^2 for accuracy near 0
    a_end = 1 / (1 + z)
    xs_end = math.sqrt(a_end)
    tot = 0.0
    for i in range(n):
        x0 = xs_end * i / n
        x1 = xs_end * (i + 1) / n
        for x, w in ((x0, 1 / 6), ((x0 + x1) / 2, 4 / 6), (x1, 1 / 6)):
            a = x * x
            if a == 0:
                f = 0.0  # radiation era: da/(aH) ~ a da / sqrt(OR) -> 0 at a=0 with da = 2x dx
            else:
                zz = 1 / a - 1
                f = 2 * x / (a * H0 * E(zz))
            tot += w * f * (x1 - x0)
    return tot / MYR

Z_QSO1 = 7.0451
T_QSO1 = age_myr(Z_QSO1)

def z_of_age(t_target):
    lo, hi = 0.0, 3000.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if age_myr(mid, n=4000) > t_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

mass_rows = {
    "7.7 dynamical MOKA3D central (2508.21748 Nature)": 7.7,
    "7.4 dynamical MOKA3D minus 1 sigma": 7.4,
    "7.0 record refit: M sin^2 i 6.84 at measured PSF / sin^2(52 deg) = 7.05": 7.05,
    "6.6 published 1-D point-mass lower limit 6.75 minus 0.15": 6.6,
    "6.0 illustrative only: ~2 dex below 7.7 (electron-scattering statement; no number printed)": 6.0,
}
z_seeds = [30, 25, 20, 15, 10]
m_seeds = [1e2, 1e4, 1e5, 1e6]
cases = {"eps0.1_duty1": t_grow(0.1, 1, 1.0), "eps0.1_duty0.5": t_grow(0.1, 1, 0.5)}

out = {
    "header": "kappa = 1/2 FITTED; not theory closed. Adopts nothing.",
    "t_Edd_Myr_SI": t_edd,
    "t_grow_Myr": cases,
    "background": {"H0": H0_KMS, "Om": OM, "Or": OR, "OL": OL},
    "t_QSO1_Myr": T_QSO1,
    "z_QSO1": Z_QSO1,
    "age_at_zseed_Myr": {str(z): age_myr(z) for z in z_seeds},
    "seed_mass_needed": {},
    "latest_seed_z": {},
    "efolds_from_zseed": {},
}
for label, lm in mass_rows.items():
    M = 10**lm
    out["seed_mass_needed"][label] = {}
    out["latest_seed_z"][label] = {}
    for cname, tg in cases.items():
        row = {}
        for zs in z_seeds:
            dt = T_QSO1 - age_myr(zs)
            row[str(zs)] = M * math.exp(-dt / tg)
        out["seed_mass_needed"][label][cname] = row
        row2 = {}
        for ms in m_seeds:
            need = tg * math.log(M / ms)
            t_seed = T_QSO1 - need
            row2["%.0e" % ms] = ("NO (needs t_seed %.0f Myr < 0)" % t_seed) if t_seed <= 0 else round(z_of_age(t_seed), 2)
        out["latest_seed_z"][label][cname] = row2
for cname, tg in cases.items():
    out["efolds_from_zseed"][cname] = {str(zs): (T_QSO1 - age_myr(zs)) / tg for zs in z_seeds}

# A1: NFW enclosed mass at z = 7.04 (Bryan-Norman overdensity w.r.t. critical)
z = 7.04
Ez = E(z)
Hz = H0 * Ez
rho_c = 3 * Hz**2 / (8 * math.pi * G)  # kg/m^3
Omz = OM * (1 + z)**3 / Ez**2
x = Omz - 1
Delta = 18 * math.pi**2 + 82 * x - 39 * x**2

def nfw_enc(Mh_sun, c, r_pc):
    Mh = Mh_sun * MSUN
    Rv = (3 * Mh / (4 * math.pi * Delta * rho_c))**(1 / 3)
    rs = Rv / c
    m = lambda y: math.log(1 + y) - y / (1 + y)
    return Mh_sun * m(r_pc * PC / rs) / m(c), Rv / PC

nfw = {"Delta_c": Delta, "Omega_m(z)": Omz, "rows": []}
for lMh in (9.5, 10.0, 10.5, 11.0):
    for c in (3, 5, 8):
        enc = {}
        for r in (100, 150, 200, 300, 900):
            m, Rv = nfw_enc(10**lMh, c, r)
            enc[str(r)] = m
        nfw["rows"].append({"log_Mhalo": lMh, "c": c, "Rvir_pc": Rv,
                            "M_enc_Msun": enc,
                            "M_enc200_over_MBH_5e7": enc["200"] / 5e7})
out["A1_nfw_z7.04"] = nfw

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "qsg1_arith.json"), "w") as f:
    json.dump(out, f, indent=1)

print("t_Edd (SI) = %.2f Myr; t_g(eps 0.1, duty 1) = %.2f Myr; duty 0.5 = %.2f Myr" % (t_edd, cases["eps0.1_duty1"], cases["eps0.1_duty0.5"]))
print("t(z=7.0451) = %.1f Myr (Planck18 flat; record B2 gave 771)" % T_QSO1)
for zs in z_seeds:
    print("  t(z=%d) = %.1f Myr; e-folds to z 7.05: duty1 %.2f, duty0.5 %.2f" % (zs, age_myr(zs), out["efolds_from_zseed"]["eps0.1_duty1"][str(zs)], out["efolds_from_zseed"]["eps0.1_duty0.5"][str(zs)]))
for label in mass_rows:
    print(label)
    for cname in cases:
        s = out["seed_mass_needed"][label][cname]
        print("   %s seed needed at z_seed 30/25/20/15/10: %s" % (cname, " / ".join("%.2g" % s[str(zz)] for zz in z_seeds)))
        print("   %s latest seed z for 1e2/1e4/1e5/1e6: %s" % (cname, out["latest_seed_z"][label][cname]))
print("NFW z 7.04: Delta_c = %.1f" % Delta)
for r in nfw["rows"]:
    e = r["M_enc_Msun"]
    print("  logMh %.1f c %d Rvir %.0f pc: M(<100,150,200,300,900 pc) = %s ; M200/MBH = %.3f" % (
        r["log_Mhalo"], r["c"], r["Rvir_pc"], ", ".join("%.2e" % e[k] for k in ("100", "150", "200", "300", "900")), r["M_enc200_over_MBH_5e7"]))

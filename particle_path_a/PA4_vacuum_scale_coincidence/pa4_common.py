# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA4 shared constants and unit conversions (SI and natural units, hbar = c = 1, energies in eV).
Inputs pinned in CRITERIA.md. kappa = 1/2 and 5.41 FITTED. Footings never pooled."""
import json, math, os

BANNER = ("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). "
          "Nothing here is the framework's theory.")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
FEET = ("canonical", "alt")

# ---- SI constants (CODATA 2018 exact / recommended; c, G, Mpc as the record's vnt1.py:7)
C = 299792458.0; G = 6.67430e-11; MPC = 3.0856775814913673e22; KPC = MPC / 1e3; PC = MPC / 1e6
HBAR = 1.054571817e-34; EV = 1.602176634e-19; KB = 1.380649e-23
HBARC_EVM = 1.973269804e-7          # eV m (CODATA), route 1
MSUN = 1.98847e30                   # kg (IAU nominal mass parameter / G)
ZETA32 = 2.612375348685488
AU = 1.495978707e11

# ---- the record's inputs (EQN1_facts.json, pin 5aec09fa8e)
FACTS = json.load(open(os.path.join(REPO, "closure_2026_12_06", "EQN1_one_postulate_and_the_32pi_DRAFT", "EQN1_facts.json")))
H0 = 67400.0 / MPC
OMEGA = {"canonical": 0.6847, "alt": 1.0}
RHO_CRIT = 3 * H0 ** 2 / (8 * math.pi * G)
RHO = {f: OMEGA[f] * RHO_CRIT for f in FEET}            # kg/m^3, the footing's density
KAPPA = 0.5
A0_RECORD = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
QX28 = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX28_superfluid_two_phase", "qx28.json")))
KMIN = {f: QX28["per_foot"][f]["K_min"] for f in FEET}  # (km/s)^2 kpc^6 Msun^-2
R_SHARE = 5.562
VSTAR = {"canonical": 668.5, "alt": 807.9}               # km/s, HOLD1 LEDGER.md line 17 (CJ1)
LSTAR_PC = 25.0                                          # RTS1 FORM_B_RELATIVISTIC_THEORY.md lines 20, 59
JLINE_MPC = 0.646                                        # PA2 / QX28 G6a line, 0.42/h at h 0.65
PA2_LAMJ = {"canonical": {10: 4.31, 100: 1.1e3, 1089: 4.21e5}, "alt": {10: 3.42, 100: 874.0, 1089: 3.34e5}}
QX28_RTF_1E11 = {"canonical": 142.0, "alt": 131.0}       # kpc, qx28.out lines 15, 23
PA2_WIN = {"canonical": dict(G3=(5.252, 5.556), G5=(0.0092, 3.423), diag=2.02),
           "alt": dict(G3=(5.356, 5.762), G5=(0.0186, 3.423), diag=2.69)}

# ---- conversions
def J_m3_to_eV4(u, route=1):
    """energy density J/m^3 -> eV^4. route 1: CODATA hbar c in eV m; route 2: hbar c built from hbar and c in SI."""
    hc = HBARC_EVM if route == 1 else HBAR * C / EV
    return u / EV * hc ** 3
def kg_to_eV(mkg): return mkg * C ** 2 / EV
def eVinv_to_m(x): return x * HBARC_EVM
MPL_RED_EV = math.sqrt(HBAR * C / (8 * math.pi * G)) * C ** 2 / EV   # reduced Planck mass, eV
MPL_EV = math.sqrt(HBAR * C / G) * C ** 2 / EV                       # unreduced
def acc_nat_to_SI(a_eV): return a_eV * EV / HBAR * C                 # eV (= 1/time) -> m/s^2
MSUN_KPC3 = MSUN / KPC ** 3                                          # Msun/kpc^3 -> kg/m^3
def K_to_SI(K): return K * 1e6 * KPC ** 6 / MSUN ** 2                # (km/s)^2 kpc^6 Msun^-2 -> m^8 kg^-2 s^-2
def K_to_nat(K):
    """P = K rho^3 with rho mass density. Natural: P[eV^4] = K_nat rho_nat^3, rho_nat = rho c^2 in eV^4."""
    conv = HBARC_EVM ** 3 / EV                                       # J/m^3 -> eV^4
    return K_to_SI(K) / (C ** 6 * conv ** 2)                         # eV^-8
def rho_to_nat(rho_kg_m3): return J_m3_to_eV4(rho_kg_m3 * C ** 2)

def dump(name, obj):
    obj = dict(banner=BANNER, **obj)
    json.dump(obj, open(os.path.join(HERE, name), "w"), indent=1, default=float)

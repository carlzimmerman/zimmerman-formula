#!/usr/bin/env python3
"""TIDAL_REGRADE common: constants, the two screen shapes, and the pins.

The template: A4 of SYNTH2 keeps the adopted tidal template
    S_pow(T) = 1 / (1 + (T/T*)^n),  n = 0.7, T* fitted (TSS1 addendum 1's point T* = 10^(-203/8)).
The compact-support edge: the one-parameter shape change of SYNTH2 section 4,
    S_exp(T) = exp(-(T/T*)^n),
so that S*(T/T*)^n = x^n exp(-x^n) -> 0 instead of -> 1.  Nothing else changes.

kappa = 1/2 and 5.41 FITTED; n and T* FITTED.  Footings never pooled.  No network.
"""
import os, sys, json, math

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LANE = os.path.relpath(HERE, REPO)

G, MSUN, AU, PC, CL = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOT = ("canonical", "alt")
HEES, PARK = 9.0e-27, 5.2e-27
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
G15 = {"canonical": (1.1375, 0.0629), "alt": (1.1575, 0.0572)}
T_HOST = 9.078628914060305e-30
N = 0.7                                  # A4's adopted exponent
TS_A4 = 10 ** (-203 / 8)                 # 4.216965034285822e-26 s^-2, TSS1 addendum 1 / RGT1's point

PINS = {
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py": "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py": "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json": "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out": "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
    "closure_2026_12_08/P4R1_pal4_robustness/p4r1.json": "93e73682a4d87df7eaf936a6c2c4f2b875ee3e807f40e4bb1ab4e8d15778f7af",
}


def sha(p):
    import hashlib
    return hashlib.sha256(open(os.path.join(REPO, p), "rb").read()).hexdigest()


def check_pins(verbose=True):
    bad = []
    for p, h in PINS.items():
        got = sha(p)
        if got != h:
            bad.append(p)
        if verbose:
            print(f"pin {p}: {got[:16]}... {'OK' if got == h else 'MISMATCH'}")
    if bad:
        sys.exit(f"pinned inputs changed: {bad}; stop")
    return {p: sha(p) for p in PINS}


def S_pow(tau, n=N):
    """1 / (1 + tau^n); tau = T / T*."""
    tau = abs(tau)
    if tau == 0.0:
        return 1.0
    lt = n * math.log(tau)
    if lt > 700:
        return math.exp(-lt)
    return 1.0 / (1.0 + math.exp(lt))


def S_exp(tau, n=N):
    """exp(-tau^n): SYNTH2's compact-support edge."""
    tau = abs(tau)
    if tau == 0.0:
        return 1.0
    lt = n * math.log(tau)
    if lt > 700:
        return 0.0
    return math.exp(-math.exp(lt))


def dSdT_pow(T, Tstar, n=N):
    """dS/dT for 1/(1+(T/T*)^n), s^2."""
    u = (T / Tstar) ** n
    return -n * u / T / (1.0 + u) ** 2


def dSdT_exp(T, Tstar, n=N):
    """dS/dT for exp(-(T/T*)^n), s^2."""
    u = (T / Tstar) ** n
    return -n * u * math.exp(-u) / T


def T_1au():
    """The Sun's Newtonian tide at 1 AU, 2 G Msun / r^3, s^-2 (the T_host term is 9.08e-30, 15 dex below)."""
    return 2 * G * MSUN / AU ** 3


def T_tide(r_m):
    """2 G Msun / r^3 + T_host for a radius in metres."""
    return 2 * G * MSUN / r_m ** 3 + T_HOST


def load_json(rel):
    return json.load(open(os.path.join(REPO, rel)))


def dump(path, obj):
    tmp = path + ".tmp"
    json.dump(obj, open(tmp, "w"), indent=1, default=float)
    os.replace(tmp, path)

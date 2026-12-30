"""Shared constants, footings, and smoke-test harness for hy_41_flash_push doors.

Information only; adopts nothing; moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt are never pooled.
Cold dark energy is a gravitating field component, never a particle.
"""
import json
import math
import os
import sys
import time

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUTDIR = os.path.join(os.path.dirname(__file__), "..", "runs")
os.makedirs(OUTDIR, exist_ok=True)

C = 299792458.0
G = 6.67430e-11
H0 = 67400.0 / 3.0856775814913673e22          # s^-1, H0 = 67.4 km/s/Mpc
MPC = 3.0856775814913673e22
KPC = MPC / 1000.0
MSUN = 1.98847e30
OMEGA_L = 0.6847

# Two footings, from a0-prefactor-audits.md; never pooled.
FOOTINGS = {
    "canonical": {
        "a0": 9.360324825e-11,                 # m/s^2; rho = rho_Lambda
        "H_Lambda": H0 * math.sqrt(OMEGA_L),
        "rho": 5.842446e-27,                   # kg/m^3
    },
    "alt": {
        "a0": 1.131203541e-10,                 # m/s^2; rho = rho_crit, H0 = 67.4
        "H_Lambda": H0,
        "rho": 8.532855e-27,                   # kg/m^3
    },
}
Z = math.sqrt(32.0 * math.pi / 3.0)           # 5.78881 ; l0 = Z * L_dS at kappa=1/2
KAPPA = 0.5
COLD_SHARE = 5.41

# Recorded action / meeting parameters (FTC2 section 5 & 10), all FITTED or by hand.
D0_H_OVER_H0 = 0.0741
EPS = 0.003
K_MEET = 500.0                                # cm^2/g at 200 km/s
Q_TOUCH = 0.15
W_BREAK = 900.0                               # km/s


def a0_kpc(foot="canonical"):
    """a0 in (km/s)^2 / kpc, the unit used by EVP1's library."""
    return FOOTINGS[foot]["a0"] * KPC / 1e6


def gk():
    """4 pi G in kpc (km/s)^2 / Msun."""
    return 4.30091e-6


def write_run(name, payload):
    path = os.path.join(OUTDIR, name + ".json")
    with open(path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    return path


def header(title, door, smoke):
    print("=" * 78)
    print(f"{door} | {title} | {'SMOKE' if smoke else 'FULL'}")
    print("Information only; kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted.")
    print("=" * 78)


def elapsed(t0):
    return round(time.time() - t0, 3)

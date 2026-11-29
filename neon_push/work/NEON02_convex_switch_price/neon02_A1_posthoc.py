#!/usr/bin/env python3
"""NEON02 amendment A1 (POST HOC, AMENDMENTS.md): the zero-point shift h_s is one constant of the post-switch dust
function, so it must cover the deepest system that has to be inert, not each cell's own depth. Recomputes Part 2's
price with one global h_s. Usage: python3 -I -B neon02_A1_posthoc.py OUT.json > OUT.out
Reads (read-only): CKC1 ckc1.json, MDF1 mdf1_numbers.json. Same constants and baryon model as neon02.py.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, math
from scipy.integrate import quad

OUT = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
G = 6.6743e-11; MSUN = 1.98892e30; PC = 3.0856775814913673e16; KPC = 1e3 * PC
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
VSTAR = {"canonical": 668.5e3, "alt": 807.9e3}       # v*(0), 01_THEORY.md table (rule 6's slow branch ends there)
B = 0.3
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

def depth(fo, lM, Rk):
    a0 = FOOT[fo]; M = 10**lM * MSUN; rM = math.sqrt(G * M / a0)
    def g(r):
        gN = G * M * r / (r * r + (B * rM) ** 2) ** 1.5
        return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))
    return quad(g, 0.0, Rk, limit=800, epsabs=0, epsrel=1e-11)[0]

ck = json.load(open(os.path.join(REPO, "closure_2026_11_28", "CKC1_count_key_carrier", "ckc1.json")))["U1"]
mdf = json.load(open(os.path.join(REPO, "closure_2026_11_22", "MDF1_mass_defect_payment", "mdf1_numbers.json")))["cells"]
P("NEON02 A1 POST HOC: one global zero-point shift h_s per footing")
cells = []
for key, cell in ck.items():
    fo, lM, k = key.split("|"); lM = float(lM); k = int(k)
    vf = (G * 10**lM * MSUN * FOOT[fo]) ** 0.25
    D0 = depth(fo, lM, cell["R_k_kpc"] * KPC)
    cells.append(dict(footing=fo, logMb=lM, k=k, vf=vf, D0=D0, KEmax_vf2=cell["KEmax_vf2"], c_in_vf2=cell["c_in_vf2"]))
# the record's most massive slow cell (MDF1: log M_b 11.5, z 0, k 2 and 3)
extra = {}
for fo in FOOT:
    ds = []
    for m in mdf:
        if m["footing"] == fo and abs(m["logMb"] - 11.5) < 1e-9 and m["z"] == 0.0:
            ds.append(depth(fo, 11.5, m["R_k_kpc"] * KPC))
            vf115 = m["vf_kms"] * 1e3
    extra[fo] = dict(D0_115=max(ds), vf115=vf115, ratio115=max(ds) / vf115**2)
grade = {}
for fo in FOOT:
    cs = [c for c in cells if c["footing"] == fo]
    hs_opts = {
        "G1: deepest of CKC1's 16 cells": max(c["D0"] for c in cs),
        "G2: the record's deepest slow cell (log M_b 11.5)": extra[fo]["D0_115"],
        "G3: a system at v*(0), same depth / v_f^2 as the 11.5 cell": extra[fo]["ratio115"] * VSTAR[fo] ** 2,
    }
    grade[fo] = {}
    for name, hs in hs_opts.items():
        rat = [hs / c["vf"] ** 2 / c["KEmax_vf2"] for c in cs]
        und = [c["c_in_vf2"] / (hs / c["vf"] ** 2) for c in cs]
        npay = sum(r <= 1 for r in rat)
        word = "ZERO-POINT SWITCH PAYABLE" if npay >= 1 else "ZERO-POINT SWITCH SHORT"
        grade[fo][name] = dict(h_s_J_per_kg=hs, price_over_KEmax=(min(rat), max(rat)), payable=npay,
                               U1_over_price=(min(und), max(und)), word_by_frozen_lines=word)
        P(f"[{fo}] {name}: h_s c^2 = {hs:.3e} J/kg = ({math.sqrt(hs)/1e3:.0f} km/s)^2 | price / KE_max "
          f"{min(rat):.2f}-{max(rat):.2f} | payable {npay}/8 | U1 / price {min(und):.2f}-{max(und):.2f} | {word}")
json.dump(dict(lane="NEON02-A1", post_hoc=True, cells=cells, extra=extra, grade=grade, log=LOG),
          open(OUT, "w"), indent=1)

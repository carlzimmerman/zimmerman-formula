"""L189Z1 independent check (second path), written from FROZEN_CRITERIA.md only.

Differences from l189z1.py on purpose: the disc's enclosed mass by numerical quadrature of the exponential surface density
(not the closed form); the NFW reference rebuilt from the stored (X, r_s, r_ta, R_3) alone, with its own m_nfw and its
own normalisation at r_ta; the observer's a0 found by root-finding the law (brentq on a0), not by the closed-form
inversion; the DESI envelope re-read from the CSV with its own interpolation; the corners re-derived from the ledger's
printed formulae. Reads only XJ1's per-mass layout numbers that l189z1.json stored. SI throughout.
Pass: every target corner and grid cell, every case, within 1e-3 dex of the main run. Also grades twin T1.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
"""
import os, json, math, csv
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 6.6743e-11; MSUN = 1.98892e30; KPC = 3.0856775814913673e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
R = json.load(open(os.path.join(HERE, "l189z1.json"))); RT = json.load(open(os.path.join(HERE, "l189z1_T1.json")))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)

rows = list(csv.DictReader(open(os.path.join(REPO, "sonnet55_push", "puzzle_32pi", "p13c_desi_dr2_chains_a0z.csv"))))
FITS = ("DESI+CMB+Pantheon+", "DESI+CMB+Union3", "DESI+CMB+DESY5")
def env(z, which):
    zs = sorted({float(r["z"]) for r in rows if r["fit"] in FITS})
    def at(zz):
        sel = [r for r in rows if r["fit"] in FITS and abs(float(r["z"]) - zz) < 1e-9]
        if which == "lo": return min(float(r["q16"]) for r in sel)
        if which == "hi": return max(float(r["q84"]) for r in sel)
        return sorted(float(r["q50"]) for r in sel)[1]
    for a, b in zip(zs, zs[1:]):
        if a <= z <= b: return at(a) + (at(b) - at(a)) * (z - a) / (b - a)
    raise ValueError(z)
def ratio(case, z): return 1.0 if case == "Lambda" else env(z, {"DESI-mid": "mid", "DESI-hi": "hi", "DESI-lo": "lo"}[case])

def Menc(r, Mb, re):
    Rd = re / 1.678; S0 = Mb * MSUN / (2 * math.pi * Rd * Rd)
    return quad(lambda x: 2 * math.pi * x * S0 * math.exp(-x / Rd), 0, r, limit=200)[0]
def law(gN, a0): return gN / 2 + math.sqrt(gN * gN / 4 + a0 * gN)
def mnfw(y): return math.log(1 + y) - y / (1 + y)
def CRef(r, L):
    rs, rta = L["rs_kpc"] * KPC, L["rta_kpc"] * KPC
    return L["X"] * mnfw(min(r, rta) / rs) / mnfw(rta / rs)
def g_formB(r, Mb, re, a0z, L):
    R3 = L["R3_kpc"] * KPC; X = L["X"]
    def mlaw(rr):
        gN = G * Menc(rr, Mb, re) / rr ** 2; return (law(gN, a0z) - gN) * rr * rr / (G * Mb * MSUN)
    if r <= R3: m = mlaw(r)
    else:
        m3 = mlaw(R3); C3 = CRef(R3, L); t = max(0.0, (X - min(m3, X)) / (X - C3)) if X > C3 else 0.0
        m = m3 + t * (CRef(r, L) - C3)
    return G * Menc(r, Mb, re) / r ** 2 + G * Mb * MSUN * m / r ** 2
def a0_observed(g, gb):
    return brentq(lambda a: law(gb, a) - g, 1e-16, 1e-6, xtol=1e-30, rtol=1e-14)

worst = 0.0; n = 0
def cmp(stored, ft, Mb, re_kpc, r_kpc, z, case, L):
    global worst, n
    r, re = r_kpc * KPC, re_kpc * KPC; gb = G * Menc(r, Mb, re) / r ** 2
    g = g_formB(r, Mb, re, A0[ft] * ratio(case, z), L)
    D = math.log10(a0_observed(g, gb) / A0[ft]); dv = 0.5 * math.log10(g / law(gb, A0[ft]))
    d = max(abs(D - stored["Delta"]), abs(dv - stored["dlogV"])); worst = max(worst, d); n += 1
    return D

P("L189Z1 independent check (second path)")
for nm, blocks in R["targets"].items():
    for key, rws in blocks.items():
        zlab, ft = key.split("|");
        for w in rws:
            z = {"2.07": 2.07, "2.5": 2.5}.get(zlab)
            if z is None:
                z = {"OLAS M0717-02064": 2.07, "OLAS M1149-00683": 1.68, "SL2S 0217": 1.844, "A1689B11": 2.54}[nm]
            for cs in ("Lambda", "DESI-mid", "DESI-hi", "DESI-lo"):
                cmp(w[cs], ft, w["Mb"], w["re_kpc"], w["r_kpc"], z, cs, w[cs])
P(f"  target corners: {n} comparisons, worst |difference| {worst:.2e} dex")
n0 = n
for key, cells in R["grid"].items():
    zs, ft = key.split("|")
    for ck, v in cells.items():
        lMb, r = ck.split("|")
        for cs in ("Lambda", "DESI-mid", "DESI-hi"):
            cmp(v[cs], ft, 10 ** float(lMb), float(r) / 2.5, float(r), float(zs), cs, v[cs])
P(f"  grid cells: {n - n0} comparisons; overall worst |difference| {worst:.2e} dex -> {'PASS' if worst <= 1e-3 else 'FAIL'} (1e-3)")

# known answers re-derived here
P(f"  DESI envelope at z = 2: {math.log10(env(2.0, 'lo')):+.4f} to {math.log10(env(2.0, 'hi')):+.4f} (draft: -0.099 to -0.029)")
H = lambda z: math.sqrt(0.315 * (1 + z) ** 3 + 0.685)
P(f"  log E(2.5) = {math.log10(H(2.5)):+.4f}")

# twin T1: R_fold in place of R_3
inw = ("OLAS M0717-02064", "A1689B11")
mv_t = max(abs(a["Lambda"]["Delta"] - b["Lambda"]["Delta"]) for nm in inw for k in R["targets"][nm]
           for a, b in zip(R["targets"][nm][k], RT["targets"][nm][k]))
mv_g = max(abs(R["grid"][k][c][cs]["Delta"] - RT["grid"][k][c][cs]["Delta"]) for k in R["grid"] for c in R["grid"][k] for cs in ("Lambda",))
P(f"  twin T1 (R_fold for R_3): largest move of an in-window target Delta {mv_t:.2e} dex "
  f"-> {'BITES' if mv_t > 0.005 else 'DOES NOT BITE on the targets: at these targets the layout cannot be told from the law'}; "
  f"largest move in the grid {mv_g:.3f} dex -> {'BITES on the grid' if mv_g > 0.005 else 'does not bite'}")
P("kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.")
json.dump(dict(worst_dex=worst, n=n, pass_=worst <= 1e-3, T1_target_move=mv_t, T1_grid_move=mv_g), open(os.path.join(HERE, "l189z1_check.json"), "w"), indent=1)
open(os.path.join(HERE, "l189z1_check.out"), "w").write("\n".join(OUT) + "\n")

# Independent recomputation of EIM1's rows from its frozen inputs (own code; does not import eim1.py or qx18.py).
import sys, math, csv
import numpy as np
REPO = sys.argv[1]
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
hum = [l.rstrip("\n").split("\t") for l in open(REPO + "/real_research/data/humphrey2006_ellipticals.tsv") if not l.startswith("#")]
hum = [dict(zip(hum[0], r)) for r in hum[1:]]
inp = [l for l in open(REPO + "/closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade/eim1_inputs.csv") if not l.startswith("#")]
inp = {r["name"]: r for r in csv.DictReader(inp)}
RHO_UNIT = 1e-24 * 1e3 * KPC**3 / MS      # 1e-24 g/cm^3 in Msun/kpc^3  (g/cm^3 = 1e3 kg/m^3)

def alpha_fn(row, kind):
    aG = float(row["alphaG"])
    if kind == "K": return lambda r: 1.0
    if kind == "G": return lambda r: aG
    gk = row["grad_kind"]
    if gk == "none": return (lambda r: 1.0) if aG == 1.0 else (lambda r: aG)   # handled below for 0.4 Re case
    conv = float(row["grad_kpcH_per_unit"])
    if gk == "points":
        pts = [tuple(map(float, p.split(":"))) for p in row["grad_param"].split(";")]
        x = np.array([p[0] * conv for p in pts]); y = np.array([p[1] for p in pts])
        return lambda r: float(np.interp(r, x, y))
    if gk == "loglin":
        kv = dict(p.split("=") for p in row["grad_param"].split(";")); a, b, rmax = float(kv["a"]), float(kv["b"]), float(kv["rmax"])
        return lambda r: 10 ** (a * min(r / conv, rmax) + b)
    raise ValueError(gk)

def mgas(row, r_kpc_H, DH):
    beta, rc, rho0, DA = (float(row[k]) for k in ("gas_beta", "gas_rc_kpc", "gas_rho0_1e-24gcc", "gas_DA_Mpc"))
    s = DH / DA; rs = r_kpc_H / s
    x = np.linspace(0, rs, 20001); f = (1 + (x / rc) ** 2) ** (-1.5 * beta) * x ** 2
    return 4 * math.pi * rho0 * RHO_UNIT * np.trapz(f, x) * s ** 2.5

def rows(a0, kind, gasfac=0.0, salp=False):
    per, pts = [], []
    for d in hum:
        LK = float(d["LK_1e11"]) * 1e11; Re = float(d["Re_kpc"]); Mv = float(d["Mvir_1e12"]) * 1e12
        Rv = float(d["Rvir_kpc"]); c = float(d["c"]); a = Re / 1.8153; rs = Rv / c
        Mfit = float(d["ups_fit"]) * LK; Mh = Mv - Mfit; mc = math.log(1 + c) - c / (1 + c)
        uk = float(d["ups_krou"]); us = float(d["ups_salp"]); row = inp[d["name"]]
        af = alpha_fn(row, kind)
        if kind == "C" and row["grad_kind"] == "none" and float(row["alphaG"]) != 1.0:
            aG = float(row["alphaG"]); af = lambda r, aG=aG, Re=Re: aG if r <= 0.4 * Re else 1.0
        ds = []
        for m in (2.0, 4.0, 8.0):
            r = m * Re
            x = np.linspace(0, r, 40001); F = x ** 2 / (x + a) ** 2
            al = np.array([af(xx) for xx in 0.5 * (x[1:] + x[:-1])])
            frac = float(np.sum(al * np.diff(F)))                       # int alpha dF
            Ms = (us if salp else uk) * LK * (F[-1] if salp else frac)
            Mb = Ms + gasfac * mgas(row, r, float(d["D_Mpc"]))
            Mobs = Mh * (math.log(1 + r / rs) - (r / rs) / (1 + r / rs)) / mc + Mfit * r ** 2 / (r + a) ** 2
            rm = r * KPC; gN = G * Mb * MS / rm ** 2
            Mlaw = (0.5 * gN + math.sqrt(0.25 * gN ** 2 + a0 * gN)) * rm ** 2 / G / MS
            ds.append(math.log10(Mobs / Mlaw))
        per.append(np.mean(ds)); pts.append(ds)
    pts = np.array(pts)
    return float(np.mean(per)), pts.mean(axis=0), float(np.std(per, ddof=1) / math.sqrt(7)), per

for f, a0 in A0.items():
    print(f"[{f}]")
    for name, kw in (("Kroupa", dict(kind="K")), ("Salpeter", dict(kind="K", salp=True)), ("G", dict(kind="G")), ("C", dict(kind="C")),
                     ("Kroupa+gas", dict(kind="K", gasfac=1)), ("G+gas", dict(kind="G", gasfac=1)), ("C+gas", dict(kind="C", gasfac=1)),
                     ("G+gas/10", dict(kind="G", gasfac=0.1)), ("C+gas/10", dict(kind="C", gasfac=0.1)),
                     ("G-gas (twin)", dict(kind="G", gasfac=-1))):
        D, pr, e, per = rows(a0, **kw)
        print(f"  {name:13s} D {D:+.4f}  at 2/4/8 Re {pr[0]:+.3f} {pr[1]:+.3f} {pr[2]:+.3f}  growth {pr[2]-pr[0]:+.3f}  err(g-g) {e:.3f}")
    D, pr, e, per = rows(a0, kind="C")
    print("  per galaxy row C:", ", ".join(f"{d['name'][3:]} {p:+.2f}" for d, p in zip(hum, per)))
print("gas inside 8 Re [1e10 Msun]:", ", ".join(f"{d['name'][3:]} {mgas(inp[d['name']], 8*float(d['Re_kpc']), float(d['D_Mpc']))/1e10:.1f}" for d in hum))
print("gas/M*(Kroupa) inside 8 Re:", ", ".join(f"{d['name'][3:]} {mgas(inp[d['name']], 8*float(d['Re_kpc']), float(d['D_Mpc']))/(float(d['ups_krou'])*float(d['LK_1e11'])*1e11*(8*1.8153)**2/(8*1.8153+1)**2):.2f}" for d in hum))
# NGC 4472 electron density at 1 kpc if rho0 is as read (1e-24 g/cm^3)
r4472 = inp["NGC4472"]; rho = float(r4472["gas_rho0_1e-24gcc"]) * 1e-24 * (1 + (1 / float(r4472["gas_rc_kpc"])) ** 2) ** (-1.5 * float(r4472["gas_beta"]))
print(f"NGC 4472 n_e at 1 kpc as read: {rho/(1.17*1.6726e-24):.2f} cm^-3")

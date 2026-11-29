"""BHL1 scratch: a0 law residual vs central black-hole mass. Criteria sha256 efdf3ba3cb..."""
import sys, os, json, math
import numpy as np
from astropy.io import fits
from scipy.stats import spearmanr

REPO, BHFITS, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
ROT = os.path.join(REPO, "research_closure_2026_11_12/euclid_desi_phase2/target_scan/inputs/rotmod")
POS = os.path.join(REPO, "real_research/data/sparc_lelli2016_table1_pos.tsv")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KPC = 3.0857e19
C = 2.99792458e8

sp = {}
for line in open(POS):
    if line.startswith("#") or not line.strip() or line.startswith("_") or line.startswith("deg") or line.startswith("--"):
        continue
    f = line.rstrip("\n").split("\t")
    try:
        sp[f[2].strip()] = dict(ra=float(f[0]), dec=float(f[1]), D=float(f[4]), inc=float(f[5]), L=float(f[6]),
                                MHI=float(f[8]), Vflat=float(f[9]), Q=int(f[10]), simbad=f[11].strip())
    except ValueError:
        pass
assert len(sp) == 175, len(sp)

def law(gN, a0):
    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))

def resid(name, a0):
    d = np.loadtxt(os.path.join(ROT, name + "_rotmod.dat"))
    R, Vo, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 3], d[:, 4], d[:, 5]
    vbar2 = 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb) + Vg * np.abs(Vg)
    m = (R > 0) & (vbar2 > 0) & (Vo > 0)
    gobs = (Vo[m] * 1e3) ** 2 / (R[m] * KPC)
    gN = vbar2[m] * 1e6 / (R[m] * KPC)
    return float(np.median(np.log10(gobs) - np.log10(law(gN, a0))))

cut = [n for n, s in sp.items() if s["Q"] <= 2 and s["inc"] >= 30]
k1 = {f: float(np.median([resid(n, a) for n in cut])) for f, a in A0.items()}

bh = fits.open(BHFITS)[1].data
names = list(sp)
ra = np.array([sp[n]["ra"] for n in names]); de = np.array([sp[n]["dec"] for n in names])
matches = []
for r in bh:
    if r["RA"] < -1000:
        continue
    dra = (ra - r["RA"]) * np.cos(np.radians(r["DEC"]))
    sep = np.hypot(dra, de - r["DEC"]) * 3600
    i = int(np.argmin(sep))
    if sep[i] < 60:
        n = names[i]; s = sp[n]
        mbh = r["MBH"] + math.log10(s["D"] / r["DDIST"]) if r["DDIST"] > 0 else r["MBH"]
        matches.append(dict(sparc=n, bh=r["NAME"].strip(), het=r["HETNAME"].strip(), sep=float(sep[i]),
                            logMBH=float(mbh), upper=bool(r["UPPERLIMIT"] > 0), method=r["TYPE"].strip(),
                            Q=s["Q"], inc=s["inc"], D=s["D"], DBH=float(r["DDIST"])))
k2 = not any(m["bh"] == "MW" for m in matches)

rows = []
for m in matches:
    s = sp[m["sparc"]]
    Mb = 1e9 * (0.5 * s["L"] + 1.33 * s["MHI"])
    m["logMb"] = math.log10(Mb)
    m["Vflat"] = s["Vflat"]
    m["used"] = s["Q"] <= 2 and s["inc"] >= 30
    for f, a in A0.items():
        m["R_" + f] = resid(m["sparc"], a)
    if s["Vflat"] > 0:
        need = Mb * (s["Vflat"] * 1e3) ** 2
        m["E27"] = 0.1 * 10 ** m["logMBH"] * C ** 2 / (27.27 * need)
        m["E10"] = 0.1 * 10 ** m["logMBH"] * C ** 2 / (10.04 * need)
    rows.append(m)

meas = [m for m in rows if m["used"] and not m["upper"]]
res = dict(criteria_sha256="efdf3ba3cb2b5c7edeb1b1592abc84ad61c5a6dc8d765d936bf61134e4c04c4b",
           K1_median_R_all_cut=k1, K1_pass=all(abs(v) < 0.1 for v in k1.values()), K2_pass=k2,
           n_matched=len(rows), n_measured_used=len(meas), rows=rows, tests={})
rng = np.random.default_rng(1)
for f in A0:
    Rv = np.array([m["R_" + f] for m in meas])
    x1 = np.array([m["logMBH"] - m["logMb"] for m in meas]); x2 = np.array([m["logMBH"] for m in meas])
    t = {}
    if len(meas) >= 3:
        r1, p1 = spearmanr(x1, Rv); r2, p2 = spearmanr(x2, Rv)
        sh = [abs(spearmanr(rng.permutation(x1), Rv)[0]) for _ in range(1000)]
        t = dict(T1_rho=float(r1), T1_p=float(p1), T2_rho=float(r2), T2_p=float(p2), K3_mean_abs_rho_shuffled=float(np.mean(sh)))
    res["tests"][f] = t
n = len(meas)
if n < 8:
    word = "NO POWER"
else:
    T = res["tests"]
    if all(T[f]["T1_rho"] > 0 and T[f]["T1_p"] < 0.05 for f in A0): word = "BLACK HOLES SHOW"
    elif all(T[f]["T1_rho"] < 0 and T[f]["T1_p"] < 0.05 for f in A0): word = "OPPOSITE SIGN"
    elif all(T[f]["T1_p"] >= 0.05 for f in A0): word = "NO BLACK-HOLE SIGNAL"
    else: word = "MIXED"
res["word_T1"] = word
withE = [m for m in rows if "E27" in m]
res["frac_E27_ge_1"] = (sum(m["E27"] >= 1 for m in withE), len(withE))
cannot = [m["sparc"] for m in rows if m["upper"] and "E27" in m and m["E27"] < 0.1 and abs(m["R_canonical"]) < 0.1 and abs(m["R_alt"]) < 0.1]
res["cannot_pay_galaxies"] = cannot
res["word_energy"] = "BLACK HOLES CANNOT PAY" if cannot else "NOT DECIDED BY UPPER LIMITS"
json.dump(res, open(OUT, "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=1))
print("%-10s %-10s %5s %6s %5s %3s %4s %6s %6s %7s %9s" % ("sparc", "bh", "sep", "logMBH", "upper", "Q", "inc", "Rcan", "Ralt", "logMb", "E27"))
for m in rows:
    print("%-10s %-10s %5.1f %6.2f %5s %3d %4.0f %6.3f %6.3f %7.2f %9.3g" % (m["sparc"], m["bh"], m["sep"], m["logMBH"], m["upper"], m["Q"], m["inc"], m["R_canonical"], m["R_alt"], m["logMb"], m.get("E27", float("nan"))))

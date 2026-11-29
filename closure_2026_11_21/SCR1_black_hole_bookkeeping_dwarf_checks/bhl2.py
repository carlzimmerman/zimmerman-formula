"""BHL2 scratch: central-hole energy limits on SPARC galaxies with black-hole upper limits. Criteria sha256 0419a8b5..."""
import sys, os, re, json, math
import numpy as np
from astropy.io import fits

REPO, BHFITS, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
ROT = os.path.join(REPO, "research_closure_2026_11_12/euclid_desi_phase2/target_scan/inputs/rotmod")
POS = os.path.join(REPO, "real_research/data/sparc_lelli2016_table1_pos.tsv")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KPC, C = 3.0857e19, 2.99792458e8

def norm(s):
    s = s.strip().upper().replace(" ", "")
    m = re.match(r"^(NGC|UGC|IC|DDO|ESO|UGCA|PGC)0*(\d.*)$", s)
    return m.group(1) + m.group(2) if m else s

sp = {}
for line in open(POS):
    f = line.rstrip("\n").split("\t")
    if len(f) > 10 and f[0].strip()[:1].isdigit():
        sp[f[2].strip()] = dict(ra=float(f[0]), dec=float(f[1]), D=float(f[4]), inc=float(f[5]), L=float(f[6]),
                                MHI=float(f[8]), Vflat=float(f[9]), Q=int(f[10]))
assert len(sp) == 175
bynorm = {norm(n): n for n in sp}

def resid(name, a0):
    d = np.loadtxt(os.path.join(ROT, name + "_rotmod.dat"))
    R, Vo, Vg, Vd, Vb = d[:, 0], d[:, 1], d[:, 3], d[:, 4], d[:, 5]
    vb2 = 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb) + Vg * np.abs(Vg)
    m = (R > 0) & (vb2 > 0) & (Vo > 0)
    go = (Vo[m] * 1e3) ** 2 / (R[m] * KPC); gN = vb2[m] * 1e6 / (R[m] * KPC)
    gl = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
    return float(np.median(np.log10(go) - np.log10(gl))), int(m.sum())

names = list(sp); ra = np.array([sp[n]["ra"] for n in names]); de = np.array([sp[n]["dec"] for n in names])
rows = []
for r in fits.open(BHFITS)[1].data:
    if r["UPPERLIMIT"] <= 0:
        continue
    hit = bynorm.get(norm(r["NAME"])) or bynorm.get(norm(r["HETNAME"]))
    if not hit and r["RA"] > -1000:
        sep = np.hypot((ra - r["RA"]) * np.cos(np.radians(r["DEC"])), de - r["DEC"]) * 3600
        i = int(np.argmin(sep)); hit = names[i] if sep[i] < 60 else None
    if not hit:
        continue
    s = sp[hit]; dsc = math.log10(s["D"] / r["DDIST"])
    firm = float(r["MBH"] + r["DMBH"]) + dsc; best = float(r["MBH"]) + dsc
    Mb = 1e9 * (0.5 * s["L"] + 1.33 * s["MHI"])
    V = s["Vflat"]; vsrc = "Vflat"
    if V <= 0:  # deviation from criteria (no Vflat in SPARC): outermost observed velocity, disclosed
        V = float(np.loadtxt(os.path.join(ROT, hit + "_rotmod.dat"))[-1, 1]); vsrc = "outermost Vobs"
    need = Mb * (V * 1e3) ** 2
    row = dict(sparc=hit, bh=r["NAME"].strip(), ref=r["REF"].strip(), Q=s["Q"], inc=s["inc"], Vflat=s["Vflat"], V_used=None,
               logMb=math.log10(Mb), logM_firm=firm, logM_best=best)
    row["V_used"], row["V_source"] = V, vsrc
    for f, a in A0.items():
        row["R_" + f], row["npts"] = resid(hit, a)
    for tag, lm in (("firm", firm), ("best", best)):
        for cost in (10.04, 27.27):
            row["E_%s_%g" % (tag, cost)] = 0.1 * 10 ** lm * C ** 2 / (cost * need)
        row["logM_needed_10.04"] = math.log10(10.04 * need / (0.1 * C ** 2))
    row["follows"] = all(abs(row["R_" + f]) < 0.1 for f in A0)
    rows.append(row)

fol = [x for x in rows if x["follows"]]
if not fol: word = "NO TEST"
elif any(x["E_firm_10.04"] < 1 for x in fol): word = "CENTRAL HOLE CANNOT PAY"
else: word = "CENTRAL HOLE CAN PAY ON PAPER"
sec = "best limits: cannot pay in " + ", ".join(x["sparc"] for x in fol if x["E_best_10.04"] < 1)
res = dict(criteria_sha256="0419a8b520788f1ddabf7ba4714de6faa3105e9d8bb630a24fb3debe522457f7", word=word, secondary=sec, rows=rows)
json.dump(res, open(OUT, "w"), indent=1)
print(word); print(sec)
print("%-8s %-9s %2s %4s %5s %6s %6s %6s %6s %6s %6s %8s %8s" % ("sparc", "ref", "Q", "inc", "Vf", "logMb", "Rcan", "Ralt", "firm", "best", "need", "Efirm10", "Ebest10"))
for x in rows:
    print("%-8s %-9s %2d %4.0f %5.1f %6.2f %6.3f %6.3f %6.2f %6.2f %6.2f %8.3g %8.3g" % (x["sparc"], x["ref"][:9], x["Q"], x["inc"], x["V_used"], x["logMb"], x["R_canonical"], x["R_alt"], x["logM_firm"], x["logM_best"], x["logM_needed_10.04"], x["E_firm_10.04"], x["E_best_10.04"]))

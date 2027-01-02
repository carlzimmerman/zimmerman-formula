"""FMZ1: the places of the samples (FROZEN_CRITERIA.md). Writes fmz1_places.csv.

S15 from HRC1's inputs, S143 from HBM4's package. Places: A.csv's own (optical); else the ALFALFA catalogue on disk
(real_research/data/alfalfa_a100_positions.tsv) by AGC number; else the place in the name (SDSS J..., AHC J...).
Optical radius (arcsec) where the inputs give one: A.csv ah_arcsec; C.csv Re_kpc at D_Mpc; S15 R_d_kpc * 1.68 at D_Mpc.
"""
import os, re, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
def sexa(s, f):
    out = []
    for x in s:
        p = x.split(); sg = -1 if p[0].startswith("-") else 1; v = abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600; out.append(sg * v * f)
    return np.array(out)
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT, "real_research/data/alfalfa_a100_positions.tsv")) if not l.startswith("#") and l.strip()][3:]
a100 = pd.DataFrame([r[:4] for r in rows], columns=["AGC", "ra_s", "de_s", "Vhel"]); a100["AGC"] = a100.AGC.str.strip().str.lstrip("0")
a100["ra"], a100["dec"] = sexa(a100.ra_s, 15.), sexa(a100.de_s, 1.); a100["Vhel"] = pd.to_numeric(a100.Vhel, errors="coerce"); a100 = a100.set_index("AGC")
def from_name(n):
    m = re.search(r"J(\d\d)(\d\d)(\d\d(?:\.\d+)?)([+-])(\d\d)(\d\d)(\d\d(?:\.\d+)?)", n.replace(" ", ""))
    h, mi, s, sg, d, dm, ds = m.groups(); return 15 * (int(h) + int(mi) / 60 + float(s) / 3600), (1 if sg == "+" else -1) * (int(d) + int(dm) / 60 + float(ds) / 3600)
ARC = 180 / np.pi * 3600
out = []
H = pd.read_csv(os.path.join(ROOT, "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv"), comment="#")
for _, r in H.iterrows():
    n = r.galaxy; agc = re.sub(r"^(AGC|UGC)\s*", "", n) if re.match(r"^(AGC|UGC)", n) else None
    if agc and agc in a100.index: ra, de, how, cz = a100.loc[agc, "ra"], a100.loc[agc, "dec"], "a100", a100.loc[agc, "Vhel"]
    else: (ra, de), how, cz = from_name(n), "name", np.nan
    out.append(dict(name=n, sample="S15", ra=ra, dec=de, how=how, cz=cz, lgMs=r.logMstar, D=r.D_Mpc, Ropt=1.68 * r.R_d_kpc / (r.D_Mpc * 1e3) * ARC if r.R_d_kpc == r.R_d_kpc else np.nan))
A = pd.read_csv(os.path.join(ROOT, "_external_data/hbm4/package/A.csv")); C = pd.read_csv(os.path.join(ROOT, "_external_data/hbm4/package/C.csv"))
import sys; sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "HBM4_second_program")); import load as hbm4
# the loader's own star masses (it reads the spectra too; only Ms and D are used here)
L = hbm4.load()
s15 = {o["name"].replace(" ", "") for o in out}
for s, T in (("A", A), ("C", C)):
    g = L[s]
    for i, r in T.reset_index(drop=True).iterrows():
        n = r.id; k = n.replace("AGC", "")
        if s == "A": ra, de, how, Ropt = r.ra, r.dec, "A.csv", r.ah_arcsec
        else:
            ra, de, how = (a100.loc[k, "ra"], a100.loc[k, "dec"], "a100") if k in a100.index else (np.nan, np.nan, "none")
            Ropt = r.Re_kpc / (r.D_Mpc * 1e3) * ARC
        dup = ("AGC" + k) in s15 or ("AGC " + k).replace(" ", "") in s15
        out.append(dict(name="AGC " + k, sample="S143" + ("(also S15)" if dup else ""), ra=ra, dec=de, how=how, cz=r.cz, lgMs=np.log10(g["Ms"][i]), D=g["D"][i], Ropt=Ropt))
P = pd.DataFrame(out); P.to_csv(os.path.join(HERE, "fmz1_places.csv"), index=False, float_format="%.6g")
print(P.groupby(["sample", "how"]).size()); print("pool (distinct):", (~P["sample"].str.contains("also")).sum())

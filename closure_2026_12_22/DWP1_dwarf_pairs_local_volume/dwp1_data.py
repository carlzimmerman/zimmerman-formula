#!/usr/bin/env python3
"""DWP1 data: splits the transcribed Table 1 of arXiv:2612.15057 into data/links.tsv (no speeds) and data/speeds.tsv (speeds only).
Usage: python3 -B dwp1_data.py <table1.tsv> [<paper text, for the check of the transcription>]. Prints no speed."""
import sys, os, re, csv, math; import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "data"); UN = os.path.join(HERE, "..", "MFG1_many_faint_galaxies", "data", "ungc.tsv")
def ang(p):
    s = -1 if "-" in p else 1; a, b = re.split("[+-]", p); f = lambda x: float(x[:2]) + float(x[2:4]) / 60 + float(x[4:]) / 3600
    return 15 * f(a), s * f(b)
def unit(ra, de): ra, de = np.radians(ra), np.radians(de); return np.array([math.cos(de) * math.cos(ra), math.cos(de) * math.sin(ra), math.sin(de)])
def sep(u, w): return 2 * math.asin(min(1, np.linalg.norm(u - w) / 2))
rows = [l.rstrip("\n").split("\t") for l in open(UN) if l.strip() and not l.startswith("#")]; h = rows[0]; U = []
for r in rows[3:]:
    d = dict(zip(h, r)); x = [float(v) for v in d["RAJ2000"].split()]; y = d["DEJ2000"].split(); s = -1 if y[0].startswith("-") else 1
    U.append((unit(15 * (x[0] + x[1] / 60 + x[2] / 3600), s * (abs(float(y[0])) + float(y[1]) / 60 + float(y[2]) / 3600)), d))
T = {t["name"]: t for t in csv.DictReader(open(sys.argv[1]), delimiter="\t")}
for t in T.values():
    t["u"] = unit(*ang(t["pos"])); t["L"] = 10 ** float(t["logLK"]); t["Dm"] = float(t["D"])
    m, d = min(((sep(t["u"], u), d) for u, d in U), key=lambda q: q[0]); g = d["MHI"].strip() if math.degrees(m) * 60 < 1 else ""
    t["MHI"] = 10 ** float(g) * (t["Dm"] / float(d["Dist"])) ** 2 if g else None
med = float(np.median([t["MHI"] / t["L"] for t in T.values() if t["MHI"]])); n = sum(t["MHI"] is not None for t in T.values())
print(f"{len(T)} galaxies, {n} with a gas mass; median M_HI / L_K {med:.3f}")
for t in T.values(): t["b"] = 0.6 * t["L"] + 1.33 * (t["MHI"] if t["MHI"] else med * t["L"])
# apex of the Sun toward the Local Group's centre (Karachentsev and Makarov 1996), l 93, b -4, 316 km/s -> equatorial J2000
R = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
l, b = math.radians(93), math.radians(-4); apex = R.T @ np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]) * 316.0
LK = [t for t in T.values() if t["primary"] != "-"]; F = open(os.path.join(D, "links.tsv"), "w"); V = open(os.path.join(D, "speeds.tsv"), "w")
F.write("companion\tprimary\tRp_kpc\tangle_rad\tb1\tb2\tL1\tL2\tdD_kpc\tsig_dD_kpc\terr_dV\tdV_frame\n"); V.write("companion\tprimary\tdV_helio\n"); RP = []
SIG = {"TRGB": 0.10, "SBF": 0.20}
for c in LK:
    p = T[c["primary"]]; a = sep(c["u"], p["u"]); Rp = 1e3 * p["Dm"] * a; ok = c["method"] in SIG and p["method"] in SIG
    dD = 1e3 * (c["Dm"] - p["Dm"]) if ok else float("nan"); sD = 1e3 * 0.4605 * math.hypot(SIG[c["method"]] * c["Dm"], SIG[p["method"]] * p["Dm"]) if ok else float("nan")
    e = math.sqrt(float(c["eV"]) ** 2 + float(p["eV"]) ** 2 + (100 * a) ** 2); RP.append(Rp)
    F.write(f"{c['name']}\t{p['name']}\t{Rp:.2f}\t{a:.5f}\t{p['b']:.4e}\t{c['b']:.4e}\t{p['L']:.4e}\t{c['L']:.4e}\t{dD:.1f}\t{sD:.1f}\t{e:.2f}\t{apex @ (c['u'] - p['u']):.2f}\n")
    V.write(f"{c['name']}\t{p['name']}\t{float(c['V']) - float(p['V']):.1f}\n")
F.close(); V.close(); print(f"{len(LK)} links; {sum(np.array(RP) > 100)} beyond 100 kpc; links with two good distances {sum(c['method'] in SIG and T[c['primary']]['method'] in SIG for c in LK)}")
if len(sys.argv) > 2:      # transcription: the paper's own R_p and dV columns against ours, counts only
    t = re.sub(r"[\u2009\u200a\u200b\xa0]", " ", open(sys.argv[2]).read()); i = t.find("Table 1: Candidate"); t = t[i:t.find("Notes. Superscripts", i)].replace("−", "-")
    Q = [(float(a.replace(" ", "")), float(s + v), float(e)) for a, s, v, e in re.findall(r"(\d+ ?\.\d) ([+-]) ?(\d+) ± ?(\d+\.\d)", t)]
    dv = [float(c["V"]) - float(T[c["primary"]]["V"]) for c in LK]; er = [math.hypot(float(c["eV"]), float(T[c["primary"]]["eV"])) for c in LK]
    print(f"check: the paper prints {len(Q)} links; distances agree {sum(abs(q[0] - r) < 0.02 * r + 0.15 for q, r in zip(Q, RP))}, speed differences agree {sum(abs(q[1] - v) < 1.01 for q, v in zip(Q, dv))}, errors agree {sum(abs(q[2] - x) < 0.06 for q, x in zip(Q, er))}")

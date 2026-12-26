"""SMD1: the older small discs, read from their papers' tables; one line per disc, last measured ring only. No speed is printed.
S  WHISP dwarfs (Swaters+2009 table 2; hydrogen flux from Swaters+2002 table A.2)      L  LITTLE THINGS (Oh+2015 tables 1 and 2)
K  LVHIS (Kirby+2012 tables 1 to 4; curves as filed in PROBES II)      T  Trachternach+2009 (tables 3 and 4; curves as filed in PROBES II)      A  Apertif dwarfs (Siljeg+2024 tables 2, 3 and 4)
python3 -B smd1_tables.py -> _external_data/smd1/old_discs.csv (speeds) and prints counts      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import os, re, csv, math, glob
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(H, "..", ".."); X = os.path.join(REPO, "_external_data", "smd1"); TB = os.path.join(X, "tables"); PR = os.path.join(X, "probes2", "files", "probes2_files", "RotationCurves"); num = lambda s: float(re.sub(r"[^\d.\-]", "", s.replace("−", "-").replace("–", "-")) or "nan"); O = []
def key(n): return re.sub(r"^(UGCA?|NGC|IC|DDO|ESO)0*", r"\1", re.sub(r"[ _\-?]", "", n.upper()))
SAME = {"UGC4274": "NGC2537", "UGC4305": "DDO50", "UGC7278": "NGC4214", "UGC7524": "NGC4395", "UGC5721": "NGC3274", "UGC8490": "NGC5204", "UGC3711": "NGC2337", "UGC3851": "NGC2366", "UGC7559": "DDO126", "UGC7577": "DDO125", "UGC8837": "DDO185", "UGC7866": "IC3687", "UGC7323": "NGC4242", "UGC7261": "NGC4204", "UGC5414": "NGC3104", "UGC4325": "NGC2552", "UGC8320": "DDO168", "UGC9211": "DDO189", "UGC5918": "DDO87", "NGC4789A": "DDO154", "UGC3966": "DDO46", "UGC3974": "DDO47", "UGC7971": "DDO150"}
RG = np.load(os.path.join(REPO, "_external_data", "rgo1_rings.npz"), allow_pickle=True); USED = {key(str(n)) for n in RG["name"]}; USED |= {key(v) for k, v in SAME.items() if k in USED} | {k for k, v in SAME.items() if key(v) in USED}
def add(s, n, D, eD, inc, ei, ms, es, mhi, Rd, r, V, eV, q=1, note=""):
    k = key(n); k = key(SAME.get(k, k)); 
    if k in USED: return
    if any(o["key"] == k for o in O): return
    O.append(dict(set=s, name=n, key=k, D=D, eD=eD, inc=inc, ei=ei, log_ms=ms, e_ms=es, log_mg=math.log10(1.33 * mhi), Rd=Rd, r=r, V=V, eV=eV, note=note))
def size(ms, mg): m = math.log10(10 ** ms + 10 ** mg); return 10 ** (.424 + .310 * (m - 10.3) + .135 * (mg - ms))      # DGT1's line, where no disc length is listed
# L
R1 = {l[:8].strip(): l for l in open(os.path.join(REPO, "..", "_external_data", "little_things_oh2015", "table1.dat"))}
for l in open(os.path.join(REPO, "..", "_external_data", "little_things_oh2015", "table2.dat")):
    n = l[:8].strip(); a = R1[n]; f = lambda i, j: float(l[i - 1:j].strip() or "nan"); g, sk, ss = f(140, 145), f(147, 151), f(153, 157); st = ss if ss > 0 else sk
    if not (st > 0 and g > 0): continue
    ms, mh = 7 + math.log10(st), 1e7 * g / 1.4; add("L", n, float(a[32:36]), .1, float(a[59:63]), max(float(a[64:68]), 5.), ms, .3, mh, size(ms, math.log10(1.33 * mh)), f(10, 13), f(20, 24), 3.)
# S: starlight in R put on SPARC's 3.6 micron scale with the dwarfs in both
fl = {}
for l in open(os.path.join(TB, "sw02a.txt"), errors="ignore"):
    m = re.match(r"\s+(\d{3,5})\s+(-?\d+)\s+(\d+|–)\s+(\d+|–)\s+([\d.]+)\s+([\d.]+)\s+", l)
    if m: fl[int(m[1])] = float(m[5])
sw = {}
for l in open(os.path.join(TB, "0901.4222.txt"), errors="ignore").read().split("\n")[360:470]:
    m = re.match(r"\s*(\d{3,5})\s+([\d.]+)\s+(-[\d.]+)\s+(\S+)\s+([\d.]+)\s+([\d.]+)\s+(\d)\s+(\d+)\s+(\d+)\s+(-?\d+)\s+(.*)", l)
    if not m: continue
    t = m[11].split(); i = next((j for j, x in enumerate(t) if re.match(r"^\d+\.\d\d?$", x) and j >= 1), None)
    if i is not None: sw[int(m[1])] = dict(D=float(m[2]), MR=float(m[3]), h=float(m[5]), q=int(m[7]), i=float(m[8]), V=float(t[i - 1]), r=float(t[i]))
sp = {}
for j, n in enumerate(RG["name"]):
    n = str(n)
    if RG["src"][j] == 0 and n.startswith("UGC") and int(re.sub(r"\D", "", n)) in sw: sp[int(re.sub(r"\D", "", n))] = float(RG["ms"][j])
import sys; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "GSH1_gas_share_of_equal_discs")); import gsh1; M = gsh1.P.meta()
c = np.array([(-.4 * sw[u]["MR"] - 2 * math.log10(sw[u]["D"]), ms - 2 * math.log10(M[[n for n in M if key(n) == "UGC%d" % u][0]]["D"]), u) for u, ms in sp.items()]); off = float(np.median(c[:, 1] - c[:, 0])); sc = float(1.4826 * np.median(abs(c[:, 1] - c[:, 0] - off)))
for u, w in sorted(sw.items()):
    if w["q"] > 2 or not 30 <= w["i"] <= 85 or w["r"] < 2 * w["h"] or u not in fl: continue
    add("S", "UGC%d" % u, w["D"], .2, w["i"], 5., off - .4 * w["MR"], max(sc, .1), 2.36e5 * w["D"] ** 2 * fl[u], w["h"], w["r"], w["V"], 4., note="q%d" % w["q"])
# K: H light, 0.61 suns per H sun (0.5 at 3.6 microns); no H magnitude, not used
T = open(os.path.join(TB, "ki12.txt"), errors="ignore").read().split("\n"); k1, k2 = {}, {}
for l in T[254:302]:
    m = re.match(r"\s*(\S+)\s+\d\dh.*?s\s+-\S+\s+([\d.]+)\s+\S+\s+\d+\S\s+(\d+)\S\s+([\d.]+)\S\s+([\d.]+) ± [\d.]+\s+([\d.]+)\s", l)
    if m: k1[key(m[1].replace("?", ""))] = (float(m[2]), float(m[3]), float(m[5]), float(m[6]))
    m = re.match(r"\s*(\S+?)∗?\s+HIPASS \S+\s+([\d.]+) ±", l)
    if m: k2[key(m[1].replace("?", ""))] = float(m[2])
def curve(tag, src):
    p = [a for a in glob.glob(os.path.join(PR, "RC_*")) if key(os.path.basename(a)[3:].split("_")[0]) == tag and src in a]; r = [[float(x) for x in q[:4]] for q in list(csv.reader(open(p[0])))[1:]]; return r
def last(tag, src, D):
    r = max(curve(tag, src), key=lambda q: q[1]); return r[1] * D * 1e3 / 206264.8, r[2], max(r[3] if r[3] == r[3] else 0, 3.)
for n, (D, i, mH, E) in k1.items():
    try: r, V, eV = last(n, "2012MNRAS.420.2924K", D)
    except IndexError: continue
    ms = math.log10(.61) + .4 * (3.32 - (mH - .53 * E)) + 2 * math.log10(D * 1e5); add("K", n, D, .07, i, 8., ms, .15, 2.36e5 * D * D * k2[n], size(ms, math.log10(1.33 * 2.36e5 * D * D * k2[n])), r, V, eV)
# T
t3, t4 = {}, {}
for l in open(os.path.join(TB, "tr09.txt"), errors="ignore").read().split("\n")[254:275]:
    m = re.match(r"\s*(D\d+-\d+)∗?\s+\d\d \d\d \S+\s+\+\d\d \d\d \d\d\s+(\d+)\s+([\d.]+)\S*\s+−([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+.*?(\d+)a? ± (\d+)", l)
    if m: t3[m[1]] = (float(m[3]), float(m[6]), float(m[7]), float(m[8]))
for l in open(os.path.join(TB, "tr09.txt"), errors="ignore").read().split("\n")[490:512]:
    m = re.match(r"\s*(D\d+-\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+) ± [\d.]+\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", l)
    if m: t4[m[1]] = .5 * (float(m[6]) + float(m[7]))
for n, (D, mh, i, ei) in t3.items():
    try: r, V, eV = last("LSB" + key(n), "2009A&A...505..577T", D)
    except IndexError: continue
    ms = 8 + math.log10(t4[n]); add("T", n, D, .1, i, max(ei, 4.), ms, .3, 1e7 * mh, size(ms, math.log10(1.33e7 * mh)), r, V, eV)
# A
t = open(os.path.join(TB, "h_2409.18825v2.html"), errors="ignore").read(); tb = re.findall(r"<figure[^>]*ltx_table.*?</figure>", t, re.S); cl = lambda c: re.sub(r"\s+", " ", re.sub(r"<annotation.*?</annotation>|<[^>]+>", " ", c, flags=re.S)).strip(); rows = lambda i: [[cl(c) for c in re.findall(r"<t[dh].*?</t[dh]>", x, re.S)] for x in re.findall(r"<tr.*?</tr>", tb[i], re.S)][2:]; g1 = lambda s: float(re.findall(r"-?[\d.]+", s.replace("−", "-"))[0]) if re.findall(r"-?[\d.]+", s) else float("nan"); a2 = {r[0]: r for r in rows(1)}; a4 = {r[0]: r for r in rows(3) if len(r) > 9}; nA = 0
for r in rows(2):
    if len(r) < 14 or r[0] not in a2 or not re.search(r"\d", r[13]): continue
    b = a2[r[0]]; i, ei = g1(r[2]), (re.findall(r"[\d.]+", r[2]) + ["8", "8"])[1]; D, mh, ms = g1(b[3]), g1(b[7]), g1(b[8]); Re = g1(a4[r[0]][9]) if r[0] in a4 else float("nan"); nA += 1
    if "AHC" + b[1].strip().replace(" ", "") in {str(n) for n in RG["name"]}: continue
    v = re.findall(r"[\d.]+", r[13]); add("A", b[1].strip().replace(" ", ""), D, .15, i, max(float(ei), 4.), ms, .15, 10 ** mh, Re / 1.678 if Re > 0 else size(ms, mh + .124), g1(r[8]), float(v[0]), max(float(v[1]) if len(v) > 1 else 5., 3.), note="rings %s" % r[7])
if __name__ == "__main__":
    w = csv.DictWriter(open(os.path.join(X, "old_discs.csv"), "w"), list(O[0])); w.writeheader(); w.writerows(O); print("starlight in R on SPARC's scale: offset %.3f, scatter %.3f, %d discs" % (off, sc, len(c)))
    print("Swaters read", len(sw), "flux", len(fl), "; Kirby", len(k1), len(k2), "; Trachternach", len(t3), len(t4), "; Siljeg with a model", nA)
    for s in "SLKTA":
        q = [o for o in O if o["set"] == s]; print(s, len(q), "discs:", ", ".join("%s (%.2f, %+.2f, i%.0f, %.1f kpc)" % (o["name"], math.log10(10 ** o["log_ms"] + 10 ** o["log_mg"]), o["log_mg"] - o["log_ms"], o["inc"], o["r"]) for o in q))

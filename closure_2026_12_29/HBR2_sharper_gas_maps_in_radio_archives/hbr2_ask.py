"""HBR2: are there sharper gas maps of the 143 gas-rich ultra-diffuse galaxies than those on disk? Lists and catalogue rows only; no map is fetched.
Written before any archive answered a question about these galaxies:
- SHARP ENOUGH = 6 beams or more across the gas disc (UGC 8055, the one galaxy HBR1 could read a tilt from, has 6 to 10; TLT1 found 2 to 3 too few).
- Gas disc = the size that goes with the gas mass (Wang et al. 2016: log D_kpc = 0.506 log M_HI - 3.293), at the galaxy's distance (sample A: cz / 70).
- A search, not a test: no rules for a word, no word.
Run: python3 -B hbr2_ask.py sizes | books | apertif | ned
"""
import csv, io, math, os, re, sys, importlib.util as iu, urllib.parse, urllib.request
H = os.path.dirname(os.path.abspath(__file__)); P = H + "/../.."; Z = P + "/closure_2026_12_18/ZUD1_zhou_udg_independent_sample/zud1_table.py"
s = iu.spec_from_file_location("z", Z); m = iu.module_from_spec(s); s.loader.exec_module(m); T = {str(r["ID"]): r for r in m.load()}; G = {}
for r in csv.DictReader(open(P + "/_external_data/hbm4/package/A.csv")): d = float(r["cz"]) / 70.; G["A " + r["id"]] = dict(ra=float(r["ra"]), dec=float(r["dec"]), cz=float(r["cz"]), D=d, lm=math.log10(2.356e5 * d * d * float(r["S"])))
for r in csv.DictReader(open(P + "/_external_data/hbm4/package/C.csv")): z = T[r["id"][3:]]; G["C " + r["id"]] = dict(ra=float(z["RAoc"]), dec=float(z["DEoc"]), cz=float(r["cz"]), D=float(r["D_Mpc"]), lm=float(r["logMHI"]))
for g in G.values(): g["size"] = 10 ** (.506 * g["lm"] - 3.293) / (g["D"] * 1e3) * 206265.; g["beam"] = g["size"] / 6.
SEEN = "8055 219533 229110 238764 248937 248945 334315 748738 749251 749290 748816 223246".split()  # HBR1's twelve
def ask(u, q, t=180): d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q)).encode(); return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request(u + "/sync", data=d, headers={"User-Agent": "python-urllib"}), timeout=t).read().decode("utf8", "replace"))))
def sep(a, d, b, e): a, d, b, e = map(math.radians, (a, d, b, e)); return math.degrees(math.acos(max(-1, min(1, math.sin(d) * math.sin(e) + math.cos(d) * math.cos(e) * math.cos(a - b)))))
def sizes():
    S = sorted(G.items(), key=lambda x: -x[1]["size"]); b = [g["beam"] for _, g in S]; print("galaxies", len(G)); print("gas disc across, arcsec: largest %.0f, middle %.0f, smallest %.0f" % (S[0][1]["size"], S[len(S) // 2][1]["size"], S[-1][1]["size"]))
    for lim, what in ((16., "VLA C, as on disk (15 to 18)"), (12., "MeerKAT, about 8 to 12"), (6., "VLA B or GMRT, about 5 to 6"), (3., "GMRT full, 2 to 3")): print("6 beams across with a beam of %4.1f arcsec (%s): %d of %d" % (lim, what, sum(x >= lim for x in b), len(b)))
    print("south of +30 deg (MeerKAT can reach):", sum(g["dec"] < 30 for g in G.values())); print("\nthe twenty largest on the sky: name, across (arcsec), beam for 6 across, dec, distance (Mpc), already seen in a map")
    for k, g in S[:20]: print("%-14s %5.0f %5.1f %+6.1f %6.1f %s" % (k, g["size"], g["beam"], g["dec"], g["D"], "seen" * (k.split("AGC")[1] in SEEN)))
KEY = re.compile(r"VLA|Very Large Array|GMRT|Giant Met|MeerKAT|WSRT|Westerbork|interferomet|resolved|rotation curve|kinemati|synthesis|ASKAP|WALLABY|Apertif|H ?I (map|imag|distribution|morpholog)|dark matter (content|halo)|FAST Core|mass model", re.I)
def books():
    ids = {k: "AGC " + k.split("AGC")[1] for k in G}; q = "SELECT i.id, r.bibcode, r.title FROM ident AS i JOIN has_ref AS h ON h.oidref = i.oidref JOIN ref AS r ON r.oidbib = h.oidbibref WHERE i.id IN (%s)" % ",".join("'%s'" % v for v in ids.values())
    for u in ("https://simbad.cds.unistra.fr/simbad/sim-tap", "https://simbad.harvard.edu/simbad/sim-tap", "https://simbad.u-strasbg.fr/simbad/sim-tap"):
        try: R = ask(u, q); assert R and "bibcode" in R[0]; print("answered:", u); break
        except Exception as e: print("no answer:", u, str(e)[:60]); R = None
    if R is None: return print("SIMBAD not reachable: the papers were not listed galaxy by galaxy")
    by = {}; [by.setdefault(x["bibcode"], [x["title"], set()])[1].add(x["id"]) for x in R]; print("galaxies SIMBAD knows by these names: %d of %d; papers %d" % (len({x["id"] for x in R}), len(G), len(by)))
    for b, (t, o) in sorted(by.items()):
        if KEY.search(t or ""): print(b, "|", (t or "")[:110], "|", len(o), "of ours:", " ".join(sorted(x[4:] for x in o))[:90])
def apertif():
    for t in ("apertif_dr1", "apertif_dr2"):
        R = ask("https://vo.astron.nl/tap", "SELECT centeralpha, centerdelta, obsid, bandpasslo, bandpasshi FROM %s.spectral_cubes" % t); hit = {}
        for k, v in G.items():
            lam = .21106 * (1 + v["cz"] / 299792.458); h = [(sep(v["ra"], v["dec"], float(x["centeralpha"]), float(x["centerdelta"])), x["obsid"]) for x in R if abs(float(x["centerdelta"]) - v["dec"]) < .5 and float(x["bandpasslo"]) <= lam <= float(x["bandpasshi"])]; h = [x for x in h if x[0] < .5]
            if h: hit[k] = (len({x[1] for x in h}), round(min(h)[0], 2))
        print(t, "cubes", len(R), "galaxies within 0.5 deg of a cube's centre:", len(hit), sorted(hit.items()))
def ned():
    """NED's list of papers for each galaxy, by name; titles kept only if they speak of a map or of how the gas moves."""
    import time, warnings; warnings.simplefilter("ignore"); from astroquery.ipac.ned import Ned; Ned.TIMEOUT = 60; by = {}; known = 0; lost = []
    for k in G:
        n = "AGC " + k.split("AGC")[1]
        try: R = Ned.get_table(n, table="references"); known += 1
        except Exception as e: lost.append(n + ": " + type(e).__name__); time.sleep(.5); continue
        c = [x for x in R.colnames if "itle" in x] or R.colnames[-1:]; b = [x for x in R.colnames if "efcode" in x] or R.colnames[:1]
        for row in R: by.setdefault(str(row[b[0]]), [str(row[c[0]]), set()])[1].add(n[4:])
        time.sleep(.5)
    print("galaxies NED lists papers for: %d of %d; papers %d; not found or no papers: %d" % (known, len(G), len(by), len(lost))); print("first of the lost:", lost[:4])
    print("in the 143:", {x: any(k.endswith("AGC" + x) for k in G) for x in ("242019", "114905", "122966", "113949")})
    print("papers that name 1 to 8 of ours, since 2015 (NED gives no titles here): code, how many, which")
    for b, (t, o) in sorted(by.items()):
        if len(o) <= 8 and b[:4] >= "2015": print(b, len(o), " ".join(sorted(o))[:110])
if __name__ == "__main__": dict(sizes=sizes, books=books, apertif=apertif, ned=ned)[sys.argv[1]]()

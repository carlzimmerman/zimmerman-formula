#!/usr/bin/env python3
"""WIN2: the published companions (262 and 98) against four lists that are not on VizieR. Own code; every id as text.

  Zavada & Piska 2021 (arXiv:2104.04231), trinaries and quaternaries from Gaia DR2, |b| > 25 deg: ids and positions
  Zavada & Piska 2020 (AJ 159, 33), all 80,560 pairs from Gaia DR2: ids and positions
  their merged list of unambiguous DR2 pairs, ids only (it leaves out pairs on which its source lists disagree, see win2_merged_gap.py); mask digits 1 = Zavada & Piska 2021, 3 = SUPERWIDE, 4 = Zavada & Piska 2020, 5 = Jimenez-Esteban+2019, 6 = Sapozhnikov+2020
  Nagarajan & El-Badry 2024 (10.5281/zenodo.12791391), wide pairs around stars with DR3 acceleration or orbit solutions: ids and positions
  python3 -I win2_more.py FOLDER            FOLDER holds zavada_multi/tq.zip, zavada_2020/Catalogue3D-Zavada-ver03-binaries.zip, zavada_merged/merged.csv, nagarajan/*.fits
  python3 -I win2_more.py FOLDER --shift60  control: positions moved by 60", last digit of every id altered; must find nothing
  python3 -I win2_more.py FOLDER --dr4-only control: DR4 ids alone, no positions
Writes win2_more_hits.csv (normal run) and win2_more*.out. Information only; adopts nothing.
"""
import csv, hashlib, io, math, os, sys, zipfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18"); D = sys.argv[1]; SH, ONLY = "--shift60" in sys.argv, "--dr4-only" in sys.argv
LISTS = (("262 list", os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv")), ("98 list", os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")))
rd = lambda p: csv.DictReader(open(p, newline="", encoding="utf-8")); bad = lambda i: i[:-1] + str((int(i[-1]) + 5) % 10) if SH else i
sys.path.insert(0, HERE); from win2_catalogues import own_ids
full, near = {}, {}; own = {} if ONLY else own_ids(list(rd(os.path.join(HERE, "win2_id_chain.csv"))))
for r in rd(os.path.join(HERE, "win2_id_chain.csv")):
    full.setdefault(r["dr4_source_id"], {r["dr4_source_id"]}).update([] if ONLY else [i for i in (r["dr3_source_id"], r["dr2_source_id"]) if i])
C, byid, cell = [], {}, {}
for tag, p in LISTS:
    for r in rd(p):
        x = dict(tag=tag, id=r["third_sid"], name=r.get("name", ""), G=float(r["G"]), hosts=(r["sid_A"], r["sid_B"]), p={}); C.append(x); ra, dec = float(r["ra"]), float(r["dec"])
        for ep in (2015.5, 2016.0):
            q = (ra + float(r["pmra"]) * (ep - 2017.5) / 3.6e6 / math.cos(math.radians(dec)), dec + float(r["pmdec"]) * (ep - 2017.5) / 3.6e6 + (1 / 60 if SH else 0)); x["p"][ep] = q; cell.setdefault((ep, int(math.floor(q[1] * 60))), []).append(x)
        for i in full[x["id"]]: byid.setdefault(bad(i), []).append(x)
dist = lambda a, q: math.hypot(((a[0] - q[0] + 180) % 360 - 180) * math.cos(math.radians(q[1])), a[1] - q[1]) * 3600


def fits_rows(path, want):   # a plain binary table: header cards, then rows of fixed length, big-endian
    b = open(path, "rb").read(); i = b.index(b"XTENSION"); h = {}; j = i
    while True:
        c = b[j:j + 80].decode("latin1"); j += 80
        if c[:8].strip() == "END": break
        if c[8:10] == "= ": h[c[:8].strip()] = c[10:].split("/")[0].strip().strip("'").strip()
    j = i + ((j - i + 2879) // 2880) * 2880; kind = dict(K=">i8", D=">f8", E=">f4", I=">i2", J=">i4", L="S1", B="u1"); dt = []
    for k in range(1, int(h["TFIELDS"]) + 1):
        f = h[f"TFORM{k}"]; n, c = int(f[:-1] or 1), f[-1]; dt.append((h[f"TTYPE{k}"], f"S{n}") if c == "A" else (h[f"TTYPE{k}"], kind[c]) if n == 1 else (h[f"TTYPE{k}"], kind[c], (n,)))
    dt = np.dtype(dt); assert dt.itemsize == int(h["NAXIS1"]), (dt.itemsize, h["NAXIS1"]); t = np.frombuffer(b, dtype=dt, count=int(h["NAXIS2"]), offset=j); return {k: t[k] for k in want}


FULL = "zavada_2020/Catalogue3D-Zavada-ver03-binaries.zip"


def systems():   # yields file, row, epoch, note, [(id, ra, dec, G), ...]
    z = zipfile.ZipFile(os.path.join(D, "zavada_multi", "tq.zip"))
    for kind in ("trinaries", "quaternaries"):
        g = {}
        for r in csv.DictReader(io.StringIO(z.read(f"Catalogue2D-Zavada-ver01-{kind}.csv").decode())): g.setdefault(r["#GroupID"].strip(), []).append((r["source_id"].strip(), float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])))
        for k, m in g.items(): yield kind, k, 2015.5, f"{kind[:-3]}y candidate", m
    g = {}
    for r in csv.DictReader(io.TextIOWrapper(zipfile.ZipFile(os.path.join(D, FULL)).open("Catalogue3D-Zavada-ver03-binaries.csv"), encoding="utf-8", newline="")): g.setdefault(r["#GroupID"].strip(), []).append((r["source_id"].strip(), float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])))
    assert len(g) == 80560 and all(len(m) == 2 for m in g.values()), len(g)   # the number of pairs in the paper
    for k, m in g.items(): yield "pairs 2020", k, 2015.5, "pair candidate", m
    for r in csv.reader(open(os.path.join(D, "zavada_merged", "merged.csv"))):
        if not r[0].startswith("#"): yield "merged pairs", r[0], None, "mask " + r[1], [(r[2].strip(), None, None, None), (r[3].strip(), None, None, None)]
    for f in ("acceleration", "orbital"):
        t = fits_rows(os.path.join(D, "nagarajan", f + ".fits"), ("source_id1", "source_id2", "ra1", "ra2", "dec1", "dec2", "phot_g_mean_mag1", "phot_g_mean_mag2", "R_chance_align"))
        for i in range(len(t["ra1"])): yield f, i, 2016.0, f"R={t['R_chance_align'][i]:.3g}", [(str(int(t["source_id" + k][i])), float(t["ra" + k][i]), float(t["dec" + k][i]), float(t["phot_g_mean_mag" + k][i])) for k in "12"]


LABEL = {"pairs 2020": "Zavada & Piska 2020", "trinaries": "Zavada & Piska 2021", "quaternaries": "Zavada & Piska 2021", "acceleration": "Nagarajan & El-Badry 2024", "orbital": "Nagarajan & El-Badry 2024"}; MASK = {"1": "Zavada & Piska 2021", "3": "SUPERWIDE", "4": "Zavada & Piska 2020", "5": "Jimenez-Esteban et al. 2019", "6": "Sapozhnikov et al. 2020"}
out, count, digits = [], {}, {}
for f, k, ep, note, m in systems():
    count[f] = count.get(f, 0) + 1
    if f == "merged pairs":
        for d in note[5:]: digits[d] = digits.get(d, 0) + 1
    for j, (i, ra, dec, G) in enumerate(m):
        if not i.isdigit(): sys.exit(f"{f} {k}: an id is not a whole number: {i!r}")
        a = byid.get(i, []); b = []
        if ep and not ONLY:
            for c in (-1, 0, 1):
                for x in cell.get((ep, int(math.floor(dec * 60)) + c), []):
                    if abs(dec - x["p"][ep][1]) < 3e-4 and dist((ra, dec), x["p"][ep]) <= 1.0: b.append(x)
        for x in {id(y): y for y in a + b}.values():
            dG = None if G is None else abs(G - x["G"]); d = None if ep is None else dist((ra, dec), x["p"][ep]); others = [q[0] for n, q in enumerate(m) if n != j]; host = any(o in own.get(h, (h,)) for o in others for h in x["hosts"])
            lab = LABEL.get(f) or " + ".join(MASK[c] for c in note[5:] if c != "0")
            out.append(dict(list=x["tag"], name=x["name"], dr4_source_id=x["id"], catalogue=lab, table=f, recno=k, matched_id=i, by_id="yes" if x in a else "no", by_position="" if d is None else "yes" if d <= 1.0 else "no", offset_arcsec="" if d is None else f"{d:.3f}", dG="" if dG is None else f"{dG:.3f}",
                            same_star="yes" if (dG is None or dG <= 0.5) and (d <= 1.0 if d is not None else i in {bad(q) for q in own.get(x["id"], {x["id"]})}) else "no", partner_ids=" ".join(others), extra=note, partner="our host" if host else "another star"))
out.sort(key=lambda o: (o["list"], o["dr4_source_id"], o["table"], str(o["recno"]))); mode = "_SHIFT60" if SH else "_DR4ONLY" if ONLY else ""
L = [f"{len(C)} companions; {'positions moved by 60 arcsec and ids altered (must find nothing)' if SH else 'DR4 ids alone, no positions' if ONLY else 'full id chains, and positions where the list has them'}"]
for f in ("zavada_multi/tq.zip", FULL, "zavada_merged/merged.csv", "nagarajan/acceleration.fits", "nagarajan/orbital.fits"): L.append(f"{f}: sha256 {hashlib.sha256(open(os.path.join(D, f), 'rb').read()).hexdigest()[:16]}")
L.append("systems read: " + ", ".join(f"{k} {v}" for k, v in count.items()) + "; merged pairs by source digit: " + ", ".join(f"{MASK[d]} {digits[d]}" for d in sorted(digits) if d != "0"))
for tag, _ in LISTS:
    for f in count:
        g = [o for o in out if o["list"] == tag and o["table"] == f and o["same_star"] == "yes"]; u = lambda q: len({o["dr4_source_id"] for o in g if q(o)})
        if g: L.append(f"{tag}: {u(lambda o: 1)} in {f} (by id {u(lambda o: o['by_id'] == 'yes')}, by position {u(lambda o: o['by_position'] == 'yes')}; with our host {u(lambda o: o['partner'] == 'our host')})")
    L.append(f"{tag}: {len({o['dr4_source_id'] for o in out if o['list'] == tag and o['same_star'] == 'yes'})} in any of these lists")
L.append(f"rows by id or position that are not the same star: {sum(o['same_star'] == 'no' for o in out)}")
if not mode:
    with open(os.path.join(HERE, "win2_more_hits.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
print("\n".join(L)); open(os.path.join(HERE, f"win2_more{mode}.out"), "w").write("\n".join(L) + "\n")

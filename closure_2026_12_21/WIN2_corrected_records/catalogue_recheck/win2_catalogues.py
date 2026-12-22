#!/usr/bin/env python3
"""WIN2: were the published companions (262 in 10.5281/zenodo.25397900, 98 in 10.5281/zenodo.25400156) already in a published list of pairs?

The published check compared Gaia DR4 ids with catalogues that carry older ids, and used only two of SUPERWIDE's four star tables. Here every
companion C is looked up in all tables below (VizieR, Harvard mirror), twice:
  id path        every DR4, DR3 and DR2 id of C's chain (win2_id_chain.csv, ids as text) against every id column;
  position path  C's DR4 position moved to the catalogue's epoch, 1.0"; no ids. Large tables are asked with 10" cones around C and its hosts.
A row counts if one of its stars is C: within 1.0", G within 0.5 mag, and not nearer to a host star. A row found by id whose table gives no
position counts if G agrees. Every list sent to the server ends with a star that is known to be in the table; an answer without it stops the run.
  python3 -B win2_catalogues.py             writes win2_catalogue_hits.csv and win2_catalogues.out
  python3 -B win2_catalogues.py --dr4-only  control: DR4 ids alone, no positions, SUPERWIDE tables 4 and 5 only (the published check's blind spot)
  python3 -B win2_catalogues.py --shift60   control: positions moved by 60", last digit of every id altered; must find nothing
Queries only. Information only; adopts nothing.
"""
import concurrent.futures as cf, csv, math, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18")
LISTS = (("262 list", os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv")), ("98 list", os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")))
V = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"; DR4ONLY, SHIFT = "--dr4-only" in sys.argv, "--shift60" in sys.argv
SW = "SUPERWIDE, Hartman & Lepine 2020"; UV = " (unvetted pairs)"
S = lambda *a: [tuple(x.split()) for x in a]   # "id ra dec G" per star; "-" = the table does not give it
T = {  # name: (table, epoch, printed name, stars, further id columns {star: column}, extra column, big table?)
    "tian": ("J/ApJS/246/4/catalog", 2015.5, "Tian et al. 2020", S("Gaia RA_ICRS DE_ICRS Gmag", "Gaia2 RA2deg DE2deg Gmag2"), {}, "Sep", 1),
    "er18": ("J/MNRAS/480/4884/tablee1", 2015.5, "El-Badry & Rix 2018", S("ID1 RA_ICRS DE_ICRS Gmag", "ID2 RA2deg DE2deg Gmag2"), {}, "sAU", 1),
    "er21": ("J/MNRAS/506/2269/catalog", 2016.0, "El-Badry et al. 2021", S("Source1 RA_ICRS DE_ICRS Gmag1", "Source2 RA2deg DE2deg Gmag2"), {0: "dr2Source1", 1: "dr2Source2"}, "R", 1),
    "superwide4": ("J/ApJS/247/66/table4", 2015.5, SW, S("Gaia RA_ICRS DE_ICRS Gmag"), {}, "", 1),
    "superwide5": ("J/ApJS/247/66/table5", 2015.5, SW, S("Gaia RA_ICRS DE_ICRS Gmag"), {}, "", 1),
    "superwide7": ("J/ApJS/247/66/table7", 2015.5, SW + UV, S("Gaia RA_ICRS DE_ICRS Gmag"), {}, "", 1),
    "superwide8": ("J/ApJS/247/66/table8", 2015.5, SW + UV, S("Gaia RA_ICRS DE_ICRS Gmag"), {}, "", 1),
    "kervella2": ("J/A+A/657/A7/tablea2", 2016.0, "Kervella et al. 2022", S("EDR3-Source RA_ICRS DE_ICRS Gmag", "EDR3-Parent - - -"), {}, "T Bnd TotSc Sep", 1),
    "kervella3": ("J/A+A/657/A7/tablea3", 2016.0, "Kervella et al. 2022", S("EDR3-Source RA_ICRS DE_ICRS Gmag", "EDR3-Parent - - -"), {}, "T Bnd TotSc Sep", 1),
    "moschella1": ("J/MNRAS/514/1071/primary", 2015.5, "Moschella et al. 2022", S("GaiaDR2-1 _RA _DE G1mag", "GaiaDR2-2 - - G2mag"), {}, "", 0),
    "moschella2": ("J/MNRAS/514/1071/second", 2015.5, "Moschella et al. 2022", S("GaiaDR2-1 _RA _DE G1mag", "GaiaDR2-2 - - G2mag"), {}, "", 0),
    "jimenez": ("J/AJ/157/78/table2", 2015.5, "Jimenez-Esteban et al. 2019", S("GaiaDR2 RAGdeg DEGdeg Gmag"), {}, "GroupID GroupSize", 0),
    "andrews": ("J/MNRAS/472/675/table2", 2015.0, "Andrews et al. 2017", S("Gaia-ID1 RAdeg1 DEdeg1 -", "Gaia-ID2 RAdeg2 DEdeg2 -"), {}, "P(powerlaw)", 0),
    "oh": ("J/AJ/153/257/table1a", 2015.0, "Oh et al. 2017", S("Gaia RAJ2000 DEJ2000 Gmag"), {}, "Group Size", 0),
    "nessi1": ("J/AJ/170/91/table1", 2016.0, "NESSI, Hartman et al. 2025", S("GaiaDR3 RAICRS DEICRS Gmag"), {}, "", 0),
    "nessi2": ("J/AJ/170/91/table2", 2016.0, "NESSI, Hartman et al. 2025", S("GaiaDR3-1 - - -", "GaiaDR3-2 - - -"), {}, "", 0),
    "nessi4": ("J/AJ/170/91/table4", 2016.0, "NESSI, Hartman et al. 2025", S("GaiaDR3-1 - - -", "GaiaDR3-2 - - -", "GaiaDR3-3 - - -", "GaiaDR3-4 - - -"), {}, "", 0),
    "gcns": ("J/A+A/649/A6/table3", 2016.0, "Gaia nearby-star catalogue, multiples", S("SourceID1 - - -", "SourceID2 - - -"), {}, "bound", 0),
    "heintz": ("J/ApJ/934/148/tablea1", 2016.0, "Heintz et al. 2022", S("GaiaPrim RA_ICRS DE_ICRS Gmag", "GaiaSec RASdeg DESdeg GmagS"), {}, "", 0),
    "msc": ("J/ApJS/235/6/catalog", 2000.0, "Multiple Star Catalog, Tokovinin (Dec 2023)", S("- RAJ2000 DEJ2000 -"), {}, "ID m_ID Sep", 0),
    "gp1": ("J/A+A/670/A102/tableb1", 2000.0, "Gonzalez-Payo et al. 2023", S("- _RAJ2000 _DEJ2000 Gmag"), {}, "Name", 0),
    "gp2": ("J/A+A/670/A102/tableb2", 2000.0, "Gonzalez-Payo et al. 2023", S("- _RAJ2000 _DEJ2000 Gmag"), {}, "WDS Star", 0),
    "gp4": ("J/A+A/670/A102/tableb4", 2000.0, "Gonzalez-Payo et al. 2023", S("- _RAJ2000 _DEJ2000 Gmag"), {}, "Star", 0),
    "slw2": ("J/AJ/150/57/table3", 2004.0, "SLoWPoKES-II, Dhital et al. 2015", S("- RAJ2000 DEJ2000 -", "- RA2deg DE2deg -"), {}, "Sep", 1),
    "slw1": ("J/AJ/139/2566/table3", 2004.0, "SLoWPoKES, Dhital et al. 2010", S("- RAJ2000 DEJ2000 -", "- RA2deg DE2deg -"), {}, "SLW", 0),
    "gambles": ("J/AJ/153/259/binaries", 2015.0, "GAMBLES, Oelkers et al. 2017", S("- RA1 DE1 -", "- RA2 DE2 -"), {}, "GAMBLES", 0),
    "deacon": ("J/ApJ/792/119/table2", 2000.0, "Deacon et al. 2014", S("- RAJ2000 DEJ2000 -"), {}, "ID", 0),
    "tokovinin22": ("J/ApJ/926/1/table1", 2000.0, "Tokovinin 2022", S("Gaia _RA _DE Gmag"), {}, "N", 0),
    "medan": ("J/AJ/166/218/table1", 2016.0, "Medan & Lepine 2023", S("Source1 RAICRS DEICRS Gmag1", "Source2 - - Gmag2"), {}, "AngSep C Bin t2", 1),
    "ccdm": ("I/274/ccdm", 2000.0, "CCDM, Dommanget & Nys 2002", S("- _RAJ2000 _DEJ2000 -"), {}, "CCDM Comp rho Vmag", 1),
    "mug19": ("J/MNRAS/490/5088/table4", 2015.5, "Mugrauer 2019", S("- RA_ICRS DE_ICRS -"), {}, "Name", 0),
    "mug20": ("J/AN/341/996/table3", 2015.5, "Mugrauer & Michel 2020", S("- RA_ICRS DE_ICRS -"), {}, "Name", 0),
    "mug21": ("J/AN/342/840/table3", 2015.5, "Mugrauer & Michel 2021", S("- RA_ICRS DE_ICRS -"), {}, "Name", 0),
}
RADIUS = {"msc": 3.0, "gp1": 3.0, "gp2": 3.0, "gp4": 3.0, "slw2": 2.0, "slw1": 2.0, "gambles": 3.0, "deacon": 3.0, "ccdm": 5.0}   # positions of mixed origin; SLoWPoKES: SDSS images of about 2004
GROUP = {"jimenez": "GroupID", "oh": "Group", "msc": "ID", "tokovinin22": "N", "ccdm": "CCDM"}   # these tables list members of a system, not pairs
TWIN = {"superwide4": ("superwide5", "J/ApJS/247/66/table6"), "superwide5": ("superwide4", "J/ApJS/247/66/table6"), "superwide7": ("superwide8", "J/ApJS/247/66/table9"), "superwide8": ("superwide7", "J/ApJS/247/66/table9")}
if DR4ONLY: T = {k: v for k, v in T.items() if k not in ("superwide7", "superwide8") + tuple(RADIUS)}


def rd(p): return list(csv.DictReader(open(p, newline="", encoding="utf-8")))
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return math.nan
def at(r, c):   # a position column in degrees, also from sexagesimal text ("hh mm ss.s" for right ascension)
    x = r.get(c, "") if c != "-" else ""; p = x.replace("+", "").split()
    return fl(x) if len(p) < 3 else (-1 if x.strip().startswith("-") else 1) * (abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600) * (15 if c.startswith("RA") else 1)
def sep(a, b, c, d):  # arcsec
    if any(math.isnan(x) for x in (a, b, c, d)): return math.nan
    return math.hypot(((a - c + 180) % 360 - 180) * math.cos(math.radians((b + d) / 2)), b - d) * 3600
bad = lambda i: i[:-1] + str((int(i[-1]) + 5) % 10) if SHIFT else i


def post(table, cols, lines, need=None):
    """One query; rows as text. `need` (column, value) must come back, or the answer was cut and the run stops."""
    body = "\n".join([f"-source={table}", "-out=" + ",".join(cols), "-out.max=unlimited"] + lines) + "\n"; why = ""
    for k in range(4):
        r = subprocess.run(["curl", "-s", "-m", "55", "--data-binary", "@-", V], input=body, capture_output=True, text=True)
        out, on, head = [], False, None
        for x in r.stdout.split("\n"):
            if not x.strip() or x.startswith("#"): continue
            c = x.split("\t")
            if c[0].strip() == cols[0]: head, on = [y.strip() for y in c], False; continue
            if x.startswith("---"): on = True; continue
            if on and head: out.append(dict(zip(head, (y.strip() for y in c))))
        if r.returncode == 0 and "#RESOURCE" in r.stdout and "****" not in r.stdout and (need is None or any(o.get(need[0]) == need[1] for o in out)): return out
        why = f"{len(out)} rows, control star {'missing' if out else 'and all rows missing'}"; time.sleep(3 * (k + 1))
    raise SystemExit(f"NO COMPLETE ANSWER from {table}: {why}")


def scan(name, ids, cones):
    table, ep, label, stars, also, extra, big = T[name]
    cols = ["recno"] + [c for s in stars for c in s if c != "-"] + list(also.values()) + extra.split(); found = {}
    if not big:   # the whole table (needed columns only); the row count must equal the server's
        rows = post(table, cols, []); m = re.search(r"nrows=(\d+)", subprocess.run(["curl", "-s", "-m", "55", "-G", V, "--data-urlencode", "-source=" + table, "--data-urlencode", "-meta.all"], capture_output=True, text=True).stdout)
        if not m or len(rows) != int(m.group(1)): raise SystemExit(f"{table}: {len(rows)} rows received, server says {m and m.group(1)}")
        return name, {r["recno"]: (r, {"id", "position"}) for r in rows}, len(rows)
    idc = [s[0] for s in stars if s[0] != "-"] + list(also.values())
    ctl = post(table, ["recno", "_RAJ2000", "_DEJ2000"] + idc, ["recno=2,3,4,5,6,7,8,9"]); ctl = next(c for c in ctl if all(c.get(x) for x in idc))
    for c in idc:
        for i in range(0, len(ids), 180):
            for r in post(table, cols, [f"{c}=" + ",".join(ids[i:i + 180] + [ctl[c]])], ("recno", ctl["recno"])):
                if r["recno"] != ctl["recno"]: found.setdefault(r["recno"], (r, set()))[1].add("id")
    for i in range(0, 0 if DR4ONLY else len(cones), 140):
        lst = [f"{a:010.6f} {d:+010.6f}" for a, d in cones[i:i + 140]] + [f"{float(ctl['_RAJ2000']):010.6f} {float(ctl['_DEJ2000']):+010.6f}"]
        for r in post(table, cols, ["-c.rs=10", "-c=<<====L"] + lst + ["====L"], ("recno", ctl["recno"])):
            if r["recno"] != ctl["recno"]: found.setdefault(r["recno"], (r, set()))[1].add("position")
    return name, found, -1


def own_ids(R):   # DR4 id -> the ids that are that star itself: at each step of the chain the nearest neighbour, or any within 0.5"
    near3, near2, own = {}, {}, {}
    for r in R:
        if r["dr3_source_id"]: k = r["dr4_source_id"]; near3[k] = min(near3.get(k, 1e9), fl(r["d43_mas"]))
        if r["dr2_source_id"]: k = (r["dr4_source_id"], r["dr3_source_id"]); near2[k] = min(near2.get(k, 1e9), fl(r["d32_mas"]))
    for r in R:
        s = own.setdefault(r["dr4_source_id"], {r["dr4_source_id"]})
        if not r["dr3_source_id"] or fl(r["d43_mas"]) > max(500, near3[r["dr4_source_id"]]): continue
        s.add(r["dr3_source_id"])
        if r["dr2_source_id"] and fl(r["d32_mas"]) <= max(500, near2[(r["dr4_source_id"], r["dr3_source_id"])]): s.add(r["dr2_source_id"])
    return own


def main():
    t0 = time.time(); chain, full, near, C = {}, {}, {}, []
    for r in rd(os.path.join(HERE, "win2_id_chain.csv")):
        s, f = chain.setdefault(r["dr4_source_id"], {bad(r["dr4_source_id"]): "DR4"}), full.setdefault(r["dr4_source_id"], {r["dr4_source_id"]})
        for k, w in (("dr3_source_id", "DR3"), ("dr2_source_id", "DR2")):
            if r[k]: f.add(r[k]); DR4ONLY or s.setdefault(bad(r[k]), w)
        if r["dr3_source_id"] and fl(r["d43_mas"]) < fl(near.get(r["dr4_source_id"], ("", "1e9"))[1]): near[r["dr4_source_id"]] = (r["dr3_source_id"], r["d43_mas"])
    own = own_ids(rd(os.path.join(HERE, "win2_id_chain.csv")))
    d3 = {r["dr3_source_id"]: r for r in rd(os.path.join(HERE, "win2_gaia_dr3_values.csv"))}
    for tag, p in LISTS:
        for r in rd(p):
            x = dict(tag=tag, id=r["third_sid"], name=r.get("name", ""), ra=fl(r["ra"]), dec=fl(r["dec"]), pa=fl(r["pmra"]), pd=fl(r["pmdec"]), G=fl(r["G"]), hosts=[r["sid_A"], r["sid_B"]], hp=[], th=fl(r["th_min"]))
            mine = near.get(x["id"], ("",))[0]
            for h in {r["sid_A"], r["sid_B"]}:   # the host stars' DR3 positions (nearest DR3 source, unless that is the companion itself)
                i = near.get(h, ("",))[0]
                if i and i != mine and i in d3 and not math.isnan(fl(d3[i]["ra"])): x["hp"].append(tuple(fl(d3[i][k]) if d3[i][k] else 0.0 for k in ("ra", "dec", "pmra", "pmdec")))
            C.append(x)
    move = lambda ra, dec, pa, pd, a, b: (ra + pa * (b - a) / 3.6e6 / math.cos(math.radians(dec)), dec + pd * (b - a) / 3.6e6 + (60 / 3600 if SHIFT else 0))
    ids = sorted({i for x in C for i in chain[x["id"]]}); cones = []
    for x in C:
        for ra, dec, pa, pd, ep in [(x["ra"], x["dec"], x["pa"], x["pd"], 2017.5)] + [h + (2016.0,) for h in x["hp"]]:
            p = move(ra, dec, pa, pd, ep, 2000.0)
            if not any(sep(*p, *q) < 1 for q in cones[-6:]): cones.append(p)
    with cf.ThreadPoolExecutor(4) as ex: res = list(ex.map(lambda n: scan(n, ids, cones), T))
    byid = {}
    for x in C:
        for i in chain[x["id"]]: byid.setdefault(i, []).append(x)
    out = []
    for n, found, whole in res:
        table, ep, label, stars, also, extra, big = T[n]; rad = RADIUS.get(n, 1.0); P = [(x, move(x["ra"], x["dec"], x["pa"], x["pd"], 2017.5, ep)) for x in C]; P.sort(key=lambda q: q[1][1]); D = [q[1][1] for q in P]
        import bisect
        for rec, (r, how) in found.items():
            for k, s in enumerate(stars):
                rid = r.get(s[0], "") if s[0] != "-" else ""; rid2 = r.get(also.get(k, "-"), ""); ra, dec, G = at(r, s[1]), at(r, s[2]), fl(r.get(s[3], "")); cand = {}
                for i in {rid, rid2} - {""}:
                    for x in byid.get(i, []): cand[x["id"]] = (x, True)
                if not math.isnan(dec) and not DR4ONLY:
                    for q in P[bisect.bisect_left(D, dec - 9e-4):bisect.bisect_right(D, dec + 9e-4)]:
                        if sep(ra, dec, *q[1]) <= rad: cand.setdefault(q[0]["id"], (q[0], False))
                for x, idhit in cand.values():
                    d = sep(ra, dec, *move(x["ra"], x["dec"], x["pa"], x["pd"], 2017.5, ep)); dh = min([sep(ra, dec, *move(*h, 2016.0, ep)) for h in x["hp"]] or [math.nan]); dG = abs(G - x["G"])
                    good = (math.isnan(d) or (d <= rad and not dh < d)) and (math.isnan(dG) or dG <= 0.5)
                    others = [(r.get(t[0], ""), at(r, t[1]), at(r, t[2])) for j, t in enumerate(stars) if j != k]
                    if n.startswith("kervella") and r["EDR3-Source"] == r["EDR3-Parent"]: others = []   # a survey target's own row, no partner in it
                    if n.startswith("kervella") and k == 1 and not others: continue
                    if n in GROUP: others += [(q.get(stars[0][0], ""), at(q, stars[0][1]), at(q, stars[0][2])) for m, (q, _) in found.items() if m != rec and r.get(GROUP[n]) and q.get(GROUP[n]) == r[GROUP[n]]]
                    out.append(dict(list=x["tag"], name=x["name"], dr4_source_id=x["id"], catalogue=label, table=table, recno=rec, matched_id=rid, by_id="yes" if idhit else "no", by_position="yes" if d <= rad else "no", offset_arcsec="" if math.isnan(d) else f"{d:.3f}",
                                    dG="" if math.isnan(dG) else f"{dG:.3f}", same_star="yes" if good else "no", partner_ids="", extra="; ".join(f"{c}={r.get(c, '')}" for c in extra.split()), _n=n, _x=x, _r=r, _p=(ra, dec), _o=others))
    for n, (tw, tp) in TWIN.items():   # SUPERWIDE keeps the two stars of a pair, and the pair, in three tables with the same row number
        mine = [o for o in out if o["_n"] == n]; rec = sorted({int(o["recno"]) for o in mine})
        if not rec: continue
        R = ",".join(map(str, rec)); a = {r["recno"]: r for r in post(T[tw][0], ["recno", "Gaia", "RA_ICRS", "DE_ICRS"], ["recno=" + R])}; b = {r["recno"]: r for r in post(tp, ["recno", "ASep", "First"] + (["Second"] if tp.endswith("6") else []), ["recno=" + R])}
        if len(a) != len(rec) or len(b) != len(rec): raise SystemExit(f"SUPERWIDE twin tables of {n}: {len(a)} and {len(b)} rows for {len(rec)}")
        for o in mine:
            q, s = a[o["recno"]], b[o["recno"]]; th = sep(*o["_p"], fl(q["RA_ICRS"]), fl(q["DE_ICRS"]))
            if abs(th - fl(s["ASep"])) > 0.15 + 0.002 * th: raise SystemExit(f"SUPERWIDE rows do not line up: {n} {o['recno']} {th:.2f} {s['ASep']}")
            o["_o"] = [(q["Gaia"], fl(q["RA_ICRS"]), fl(q["DE_ICRS"]))]; o["extra"] = f"sep={s['ASep']}; first-pass probability={s['First']} %" + (f"; second-pass={s['Second']} %" if "Second" in s else "")
    for o in out:   # is the listed partner our host pair? by its id, or by its position (3" of host star A or B, or 0.4 of the separation if that is less; an unresolved host pair has one blended position)
        x = o["_x"]; ep = T[o["_n"]][1]; o["partner_ids"] = " ".join(sorted({q[0] for q in o["_o"] if q[0]})[:6])
        d = min([sep(q[1], q[2], *move(*h, 2016.0, ep)) for q in o["_o"] for h in x["hp"] if not math.isnan(q[1])] or [math.nan]); idh = any(q[0] in own.get(h, ()) for q in o["_o"] for h in x["hosts"] if q[0])
        o["partner_to_host_arcsec"] = "" if math.isnan(d) else f"{d:.2f}"; o["partner"] = "our host" if idh or d <= min(3.0, 0.4 * x["th"]) else "another star" if any(q[0] or not math.isnan(q[1]) for q in o["_o"]) else "none (listed alone)"
    out.sort(key=lambda o: (o["list"], o["dr4_source_id"], o["table"], int(o["recno"]))); mode = "DR4 ids only, SUPERWIDE tables 4 and 5 only (the published check's blind spot)" if DR4ONLY else "shifted positions and altered ids (must find nothing)" if SHIFT else "full id chains and positions"
    L = [f"{len(C)} companions, {len(ids)} ids, {len(cones)} cones, {len(T)} tables; {mode}; {time.strftime('%Y-%m-%d')}"]
    for tag, _ in LISTS:
        g = [o for o in out if o["list"] == tag and o["same_star"] == "yes"]
        for lab in dict.fromkeys(v[2] for v in T.values()):
            u = lambda k: len({o["dr4_source_id"] for o in g if o["catalogue"] == lab and k(o)}); a = u(lambda o: 1)
            if a: L.append(f"{tag}: {a:3d} in {lab} (by id {u(lambda o: o['by_id'] == 'yes')}, by position {u(lambda o: o['by_position'] == 'yes')}; with our host {u(lambda o: o['partner'] == 'our host')})")
        L.append(f"{tag}: {len({o['dr4_source_id'] for o in g})} in any of these tables")
    known = {r["dr4_source_id"] for r in rd(os.path.join(HERE, "..", "..", "WIN1_wins_and_publishing", "win1_duplicates_14.csv"))}; hit = {o["dr4_source_id"] for o in out if o["same_star"] == "yes"}
    L.append(f"the 14 repeats of lane WIN1: found again {len(known & hit)}" + (f"; not found {sorted(known - hit)}" if known - hit else "")); L.append(f"rows by id or position that are not the same star: {sum(o['same_star'] == 'no' for o in out)}")
    tail = "_DR4ONLY" if DR4ONLY else "_SHIFT60" if SHIFT else ""
    if not tail:
        with open(os.path.join(HERE, "win2_catalogue_hits.csv"), "w", newline="") as f: w = csv.DictWriter(f, [c for c in out[0] if c[0] != "_"], extrasaction="ignore"); w.writeheader(); w.writerows(out)
    print("\n".join(L)); open(os.path.join(HERE, f"win2_catalogues{tail}.out"), "w").write("\n".join(L) + "\n"); print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__": main()

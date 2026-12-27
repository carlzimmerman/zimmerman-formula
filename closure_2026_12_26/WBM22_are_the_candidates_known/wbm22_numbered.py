"""WBM22 step 5: tables that carry Gaia numbers. Columns of numbers are read whole and matched here (up to a million rows: nothing is sent); larger tables, or long ones that do not answer, are asked for the 338 numbers.
argv: list | get (resumable, one call at a time) | match. Star tables stay in _external_data/wbm22. Information only; adopts nothing; no gate word moves."""
from wbm22_lib import *
N = OUT / "numbered"; N.mkdir(exist_ok=True); CAP = 50000; BIG = 1000000
EXTRA = {"I/357/%s" % t: ["Source"] for t in ("tboasb1c", "tbooc", "tbosb1", "tbosb2", "tboeb", "tbootsc", "tbootsv", "tboastroc", "acc7", "acc9", "acceleration", "nonlinear", "vimfl")}
EXTRA.update({"I/358/veb": ["Source"], "J/MNRAS/506/2269/catalog": ["Source1", "Source2"]})


def tables():
    """tables with a column that is a star's Gaia number (UCD meta.id), from the column lists of step 1"""
    T = {k: list(v) for k, v in EXTRA.items()}
    for f in sorted((OUT / "columns").glob("columns_*.txt")):
        n = None
        for l in f.read_text().split("\n"):
            if l.startswith("#Name"): n = l.split(":", 1)[1].strip()
            elif n and l.startswith("#Column") and "meta.id" in l:
                m = re.match(r"#Column\t(\S+)\t\(\s*[AIa](\d+)[^)]*\)\s*(.*)", l)
                if m and 17 <= int(m[2]) <= 40 and re.search(r"gaia|E?DR[23]\b|source", m[1] + " " + m[3], re.I) and "olution" not in m[3] and m[1] not in T.setdefault(n, []): T[n].append(m[1])
    return {k: v for k, v in T.items() if v}


def digits(s): return (re.findall(r"\d{8,19}", s or "") or [""])[-1]


def whole(n, cols, cap, wait):
    """the number columns of a table and VizieR's place for each row (equinox and, where motions are given, epoch 2000), whole; None if no mirror answers. No rows at all is no answer either: it is what VizieR says for a table name that does not exist"""
    for t in range(3):
        r = rows(curl(URLS[t % 2], ["-source=" + n, "-out=" + ",".join(cols + ["_RAJ2000", "_DEJ2000"]), "-out.max=%d" % cap], wait))
        if r: return r


def pieces(n, cols, cap, wait=200):
    """a long table in pieces of 50,000 rows by VizieR's own row number; None if a piece does not come after three tries, so that no half table counts as whole"""
    R = []
    for lo in range(1, cap, CAP):
        for t in range(3):
            x = curl(URLS[t % 2], ["-source=" + n, "-out=" + ",".join(cols + ["_RAJ2000", "_DEJ2000"]), "-out.max=%d" % CAP, "recno=%d..%d" % (lo, lo + CAP - 1)], wait); r = rows(x)
            if r or (r == [] and lo > 1): break
        if r is None: return None
        R += r
        if len(r) < CAP: return R
    return R


def done(f):
    """a file counts as done when the table was read whole, places asked for too, or every batch asked by number came back"""
    if not f.exists(): return False
    o = json.loads(f.read_text()); return "ra" in o and o["rows"] > 0 and (o["whole"] or all(a[1] == 0 for a in o["asked"].values()))


def get(T, ids):
    """third version, 26 December: places are read with the numbers, because half of our stars changed their number between DR3 and DR4 (wbm22_old_numbers.py); long tables are read whole too (up to BIG rows) and asked by number only if that fails; a table without rows is OPEN"""
    for n, cols in T.items():
        f = N / (n.replace("/", "_") + ".json")
        if done(f): continue
        r = whole(n, cols, CAP, 200)
        if r is None: print("OPEN", n, flush=True); continue
        q = pieces(n, cols, BIG) if len(r) >= CAP else None; r = q or r
        o = dict(table=n, cols=cols, rows=len(r), whole=len(r) < (BIG if q else CAP), numbers={c: [digits(x.get(c)) for x in r] for c in cols}, ra=[x.get("_RAJ2000") or "" for x in r], dec=[x.get("_DEJ2000") or "" for x in r], asked=None)
        if not o["whole"]: o["asked"] = {c: ask(n, c, ids, size=60) for c in cols}
        f.write_text(json.dumps(o)); print("%-34s rows %7d with a place %7d %s" % (n, len(r), sum(map(bool, o["ra"])), "" if o["whole"] else "asked by number: " + str({c: (len(a[0]), "OPEN" if a[1] else "complete") for c, a in o["asked"].items()})), flush=True)
    print("finished; still open:", [n for n in T if not done(N / (n.replace("/", "_") + ".json"))])


def known_numbers():
    """every number a star of ours has had: DR4's own; DR3's and DR2's by place from the DR3 list on this computer; and the DR4 number itself where VizieR shows the same star under it in DR3 or DR2"""
    return {str(i): {str(i)} | {x for x in old.get(str(i), []) if x not in ("0", "-1", "-9999")} for old in [json.load(open(OUT / "old_numbers.json"))] for i in stars()["id"]}


def near(ra, dec, pmra, pmdec, p, r=3.0):
    """pairs (star, row) closer than r arcsec, with the star at its place in 2000.0 or in 2016.0 (tables without motions give the place of their own epoch)"""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = np.cos(np.radians(dec)); H = {}
    for dt in (-17.5, -1.5):
        i, j, d, _ = p.search_around_sky(SkyCoord(ra + dt * pmra / 3.6e6 / c, np.clip(dec + dt * pmdec / 3.6e6, -90, 90), unit="deg"), r * u.arcsec)
        for a, b, x in zip(i.tolist(), j.tolist(), d.arcsec.tolist()): H[(a, b)] = min(x, H.get((a, b), 9))
    return H


def match():
    """prints, for each table, how many of the 338 are in it by number and by place; writes numbered_hits.json: table -> star -> how, row, distance"""
    from astropy.coordinates import SkyCoord
    C = stars(); K = known_numbers(); back = {n: i for i, s in K.items() for n in s}; ix = {str(i): k for k, i in enumerate(C["id"])}; z = np.load(REPO / "_external_data/wbm20/graded_stars.npz"); clean = set(map(str, z["id"][z["grade"] == 0].tolist())); H, far, tot = {}, 0, np.zeros(5); rng = np.random.default_rng(22); F = lambda k: np.nan_to_num(C[k].astype(float))
    for f in sorted(N.glob("*.json")):
        o = json.loads(f.read_text())
        if not done(f): print("OPEN", o["table"]); continue
        h = {}; g = np.array([bool(a and d) for a, d in zip(o["ra"], o["dec"])], bool); w = np.flatnonzero(g); p = SkyCoord(np.array(o["ra"])[g].astype(float), np.array(o["dec"])[g].astype(float), unit="deg") if g.any() else None
        for c, v in o["numbers"].items():
            for k, x in enumerate(v):
                if x in back: h.setdefault(back[x], {})[k] = "number"
        byn = set(h); byp = set(); ch = 0
        if p is not None:
            for (a, b), x in near(F("ra"), F("dec"), F("pmra"), F("pmdec"), p).items(): i = str(C["id"][a]); byp.add(i); e = h.setdefault(i, {}); k = int(w[b]); e[k] = "both %.2f" % x if k in e else "place %.2f" % x
            for _ in range(5): r, q = rng.uniform(1, 5, len(ix)) / 60, rng.uniform(0, 2 * np.pi, len(ix)); ch += len({a for a, b in near(F("ra") + r * np.cos(q) / np.cos(np.radians(F("dec"))), np.clip(F("dec") + r * np.sin(q), -89.9, 89.9), F("pmra"), F("pmdec"), p)}) / 5
        cl = len(clean & set().union(*[set(v) for v in o["numbers"].values()])); zz = [x for v in o["numbers"].values() for x in v if x]; rnd = np.mean([x.endswith("00") for x in zz]) if zz else 0
        if h or cl: print("%-34s rows %7d places %7d | of the 338: by number %3d, by place %3d, either %3d, chance %.2f | clean stars %5d of %d%s" % (o["table"], o["rows"], g.sum(), len(byn), len(byp), len(h), ch, cl, len(clean), " | NUMBERS ROUNDED? %.0f %% end in 00" % (100 * rnd) if rnd > .1 else ""))
        if h: H[o["table"]] = h
    json.dump(H, open(OUT / "numbered_hits.json", "w"), indent=1); print("stars of the 338 in at least one table:", len(set().union(*map(set, H.values())) if H else set()))


if __name__ == "__main__":
    T = tables(); ids = [str(i) for i in stars()["id"]]; print("tables", len(T), "in", len({k.rsplit("/", 1)[0] for k in T}), "catalogues", flush=True)
    if sys.argv[1] == "get": get(T, ids)
    if sys.argv[1] == "match": match()

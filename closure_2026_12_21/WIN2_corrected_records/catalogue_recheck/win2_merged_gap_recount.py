#!/usr/bin/env python3
"""WIN2: which pairs of Zavada & Piska 2020 does their merged list leave out? A second count by another route, in SQL and with nothing taken from win2_merged_gap.py.

A pair of 2020 that is missing in the merged list has a KNOWN rival if SUPERWIDE, Jimenez-Esteban et al. 2019 or the triples and quadruples of 2021 give one of its
two stars a partner outside the pair. Otherwise it can only have a rival in a list that was read in part: the pairs of 2021 (galactic latitude above 25 deg) or
Sapozhnikov et al. 2020 (parallax above 10 mas). The galactic latitude is computed here from the coordinates and not taken from the list.

  python3 -I win2_merged_gap_recount.py FOLDER            the folder of win2_more.py, as for win2_merged_gap.py
  python3 -I win2_merged_gap_recount.py FOLDER --shift    control: every identifier of the rival lists altered in its last digit; hardly a rival may be left
Writes win2_merged_gap_recount.out or win2_merged_gap_recount_SHIFT.out. Information only; changes no status and adopts nothing.
"""
import csv, io, itertools, math, os, sqlite3, sys, zipfile
D, SHIFT = sys.argv[1], "--shift" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); out = []; say = lambda s: (print(s), out.append(s))
db = sqlite3.connect(":memory:"); q = lambda s: db.execute(s).fetchone()[0]
db.executescript("create table z(a text, b text, high int, near int); create table m(a text, b text, src text); create table r(list text, s text, t text);")
order = lambda x, y: (x, y) if x < y else (y, x); alter = lambda i: i[:-1] + str((int(i[-1]) + 1) % 10) if SHIFT else i
NGP = [math.cos(math.radians(27.12825)) * math.cos(math.radians(192.85948)), math.cos(math.radians(27.12825)) * math.sin(math.radians(192.85948)), math.sin(math.radians(27.12825))]


def high(r):   # galactic latitude above 25 deg on either side, from the direction of the galactic pole
    a, d = math.radians(float(r["ra"])), math.radians(float(r["dec"])); return abs(NGP[0] * math.cos(d) * math.cos(a) + NGP[1] * math.cos(d) * math.sin(a) + NGP[2] * math.sin(d)) > math.sin(math.radians(25))


def vizier(path, *cols):
    with open(path, encoding="utf-8", errors="replace") as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    k = [[h.strip() for h in rows[0]].index(c) for c in cols]; return [[r[i].strip() for i in k] for r in rows[3:]]


def members(rows):   # (group, star) rows to every ordered couple of stars in one group
    g = {}
    for k, s in rows: g.setdefault(k, set()).add(s)
    return [c for v in g.values() for c in itertools.permutations(sorted(v), 2)]


with zipfile.ZipFile(os.path.join(D, "zavada_2020", "Catalogue3D-Zavada-ver03-binaries.zip")) as z, z.open("Catalogue3D-Zavada-ver03-binaries.csv") as fh:
    R = sorted(csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", newline="")), key=lambda r: r["#GroupID"])
for _, v in itertools.groupby(R, key=lambda r: r["#GroupID"]):
    v = list(v); assert len(v) == 2; db.execute("insert into z values(?,?,?,?)", order(*(r["source_id"].strip() for r in v)) + (int(any(map(high, v))), int(any(float(r["parallax"]) > 10 for r in v))))
with open(os.path.join(D, "zavada_merged", "merged.csv"), encoding="utf-8") as fh: db.executemany("insert into m values(?,?,?)", (order(r[2].strip(), r[3].strip()) + (r[1],) for r in csv.reader(fh) if not r[0].startswith("#")))
a, b = (dict(vizier(os.path.join(D, x, "table.tsv"), "recno", "Gaia")) for x in ("superwide4", "superwide5")); rival = {"SUPERWIDE": [c for i in a if a[i] and b.get(i) for c in ((a[i], b[i]), (b[i], a[i]))]}
rival["Jimenez-Esteban et al. 2019"] = members(vizier(os.path.join(D, "jimenez19", "table.tsv"), "GroupID", "GaiaDR2")); n21 = "triples and quadruples of 2021"; rival[n21] = []
with zipfile.ZipFile(os.path.join(D, "zavada_multi", "tq.zip")) as z:
    for kind in ("trinaries", "quaternaries"): rival[n21] += members([(r["#GroupID"], r["source_id"].strip()) for r in csv.DictReader(io.StringIO(z.read(f"Catalogue2D-Zavada-ver01-{kind}.csv").decode()))])
for n, c in rival.items(): db.executemany("insert into r values(?,?,?)", ((n, alter(x), alter(y)) for x, y in c))
db.executescript("""create index i1 on m(a, b); create index i2 on r(s);
create table g as select z.*, exists(select 1 from m where m.a = z.a and m.b = z.b and instr(m.src, '4') > 0) kept from z;
create table w as select g.*, exists(select 1 from r where r.s in (g.a, g.b) and r.t not in (g.a, g.b)) known from g where not kept;""")
n, k = q("select count(*) from w"), q("select count(*) from w where known"); free = q("select count(*) from w where not known and (high or near)"); keep, field = q("select count(*) from g where kept"), q("select count(*) from g where kept and (high or near)")
say(f"pairs of 2020: {q('select count(*) from z')}; in the merged list {keep}; left out {n}; with a known rival {k}; without {n - k}, of which in the range of a list read in part {free}; pairs kept: in that range {field} of {keep}, {100 * field / keep:.1f} %" + (" (identifiers of the rival lists altered)" if SHIFT else ""))
say("Information only: no star changes its status; adopts nothing")
with open(os.path.join(HERE, "win2_merged_gap_recount" + ("_SHIFT" if SHIFT else "") + ".out"), "w", encoding="utf-8") as fh: fh.write("\n".join(out) + "\n")

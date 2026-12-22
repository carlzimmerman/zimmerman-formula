#!/usr/bin/env python3
"""WBC18 addendum C: eight more tables of pairs (rules in ADDENDUM_C_EIGHT_MORE_TABLES.md). Small queries only.

Uses the matching code of wbc18_catalogues.py. The server's answers are kept in OUT_DIR, outside the repository.
Usage: python3 -I wbc18_eight.py OUT_DIR ask small | slw2 | medan [--shift60]      python3 -I wbc18_eight.py OUT_DIR compare
"""
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wbc18_catalogues as W  # noqa: E402
from wbc18_common import AGENT, HERE, RULER, VIZIER, angsep, curl, move, num, read_csv, write_csv  # noqa: E402

PAIR = "RAJ2000 DEJ2000 RA2deg DE2deg "
T = {  # table, printed name, epoch, radius in arcsec, columns
    "slw1": ("J/AJ/139/2566/table3", "SLoWPoKES, Dhital+2010", 2004.0, 3.0, PAIR + "SLW Delta"),
    "slw2": ("J/AJ/150/57/table3", "SLoWPoKES-II, Dhital+2015", 2004.0, 3.0, PAIR + "SLW Sep Prob"),
    "gambles": ("J/AJ/153/259/binaries", "GAMBLES, Oelkers+2017", 2015.0, 3.0, "RA1 DE1 RA2 DE2 GAMBLES Separc"),
    "deacon": ("J/ApJ/792/119/table2", "Deacon+2014", 2000.0, 3.0, "RAJ2000 DEJ2000 ID WDS"),
    "medan": ("J/AJ/166/218/table1", "Medan & Lepine 2023", 2016.0, 1.0, "Source1 Source2 RAICRS DEICRS Gmag1 Gmag2 AngSep C"),
    "mug19": ("J/MNRAS/490/5088/table4", "Mugrauer 2019", 2015.5, 1.0, "RA_ICRS DE_ICRS Name Sep"),
    "mug20": ("J/AN/341/996/table3", "Mugrauer & Michel 2020", 2015.5, 1.0, "RA_ICRS DE_ICRS Name Sep"),
    "mug21": ("J/AN/342/840/table3", "Mugrauer & Michel 2021", 2016.0, 1.0, "RA_ICRS DE_ICRS Name Sep")}
LARGE, ALONE = ("slw2", "medan"), ("deacon", "mug19", "mug20", "mug21")  # ALONE: the primary is not in the table
KNOWN = {"5152057848465273344": "slw2", "2441224471487855616": "medan", "332191397950945408": "medan", "5554511986503656576": "medan", "5879884071619410304": "medan"}
NAN, CONE = math.nan, 30


def query(name, lines, need="", extra=()):
    """Rows of one query as text dicts. `need` is the recno that must come back, or the answer was cut. Stops the run after four failures."""
    cols = ["recno", *T[name][4].split(), *extra]
    body = "\n".join(["-source=" + T[name][0], "-out=" + ",".join(cols), "-out.max=unlimited", *lines]) + "\n"
    for a in range(4):
        r = subprocess.run(["curl", "-s", "-A", AGENT, "-m", "100", "--data-binary", "@-", VIZIER], input=body, capture_output=True, text=True, errors="replace")
        rows, head, on = [], [], False
        for x in r.stdout.split("\n"):
            c = [y.strip() for y in x.split("\t")]
            if not x.strip() or x.startswith("#"):
                continue
            if c[0] == "recno":
                head, on = c, False
            elif RULER.match(x):
                on = True
            elif on and len(c) == len(head):
                rows.append(dict(zip(head, c)))
        if r.returncode == 0 and "#RESOURCE" in r.stdout and "****" not in r.stdout and (not need or any(x["recno"] == need for x in rows)):
            return rows
        time.sleep(5 * (a + 1))
    sys.exit(f"{name}: no complete answer")


def targets(shift=False):
    return [t for t in W.load_targets(shift=shift) if t["sets"] & {"cand185", "list262", "list98"}]


def ask(outd, what, shift):
    outd.mkdir(parents=True, exist_ok=True)
    if what == "small":
        for name in (n for n in T if n not in LARGE):
            rows = query(name, [])
            m = re.search(r"nrows=(\d+)", curl(["-G", VIZIER, "--data-urlencode", "-source=" + T[name][0], "--data-urlencode", "-meta.all"]))
            if not m or int(m[1]) != len(rows):
                sys.exit(f"{name}: {len(rows)} rows, server says {m and m[1]}")
            (outd / f"{name}.json").write_text(json.dumps(rows))
            print(name, len(rows), "rows, as many as the server has", flush=True)
        return 0
    K = next(r for r in query(what, ["recno=2,3,4,5,6,7,8,9"], extra=("_RAJ2000", "_DEJ2000")) if r["_RAJ2000"])  # the star that must come back
    S, got, n = targets(shift), {}, 0
    P = [move(*t["pos"][0], 2000.0) for t in S]
    for i in range(0, len(P), 140):
        at = [f"{a:010.6f} {d:+010.6f}" for a, d in P[i:i + 140] + [(num(K["_RAJ2000"]), num(K["_DEJ2000"]))]]
        got.update({r["recno"]: r for r in query(what, [f"-c.rs={CONE}", "-c=<<====L", *at, "====L"], K["recno"])})
        n += 1
        time.sleep(1)
    if what == "medan" and not shift:
        ids = sorted({x for t in S for x in t["ids"]})
        for col in ("Source1", "Source2"):
            for i in range(0, len(ids), 180):
                got.update({r["recno"]: r for r in query(what, [f"{col}=" + ",".join(ids[i:i + 180] + [K[col]])], K["recno"])})
                n += 1
                time.sleep(1)
    got.pop(K["recno"])
    (outd / f"{what}{'_SHIFT60' if shift else ''}.json").write_text(json.dumps(list(got.values())))
    print(what, "shifted" if shift else "", len(S), "stars asked in", n, "queries, the known star came back every time;", len(got), "rows near them", flush=True)
    return 0


def reader(outd, shift):
    deg = lambda s, hours: W.sexa(s, hours) if " " in s else num(s)  # noqa: E731

    def components(_, name):
        for r in json.loads((outd / f"{name}{'_SHIFT60' if shift and name in LARGE else ''}.json").read_text()):
            if name in ("slw1", "slw2", "gambles"):
                k = ("RA1", "DE1", "RA2", "DE2") if name == "gambles" else PAIR.split()
                yield r["recno"], [((), deg(r[k[j]], True), deg(r[k[j + 1]], False), NAN) for j in (0, 2)], \
                    f"sep {r.get('Sep') or r.get('Delta') or r.get('Separc')} arcsec" + (f", chance alignment {r['Prob']}" if name == "slw2" else "")
            elif name == "medan":
                yield r["recno"], [((r["Source1"],), num(r["RAICRS"]), num(r["DEICRS"]), num(r["Gmag1"])), ((r["Source2"],), NAN, NAN, num(r["Gmag2"]))], f"sep {r['AngSep']} arcsec, factor {float(r['C']):.2g}"
            else:
                a, d = T[name][4].split()[:2]
                yield r["recno"], [((), deg(r[a], True), deg(r[d], False), NAN)], "companion " + (r.get("Name") or r.get("ID", ""))
    return components


def compare(outd):
    W.EXTRA = W.EXTRA | {n: v[1] for n, v in T.items()}
    W.meta = lambda n: T[n][2:4]
    cols = ["third_sid", "sets", "catalogue", "table", "row", "component", "id_path", "matched_id", "id_release", "position_path", "offset_arcsec", "dG", "same_star", "counts", "partners", "note"]
    res = {}
    for shift in (False, True):
        W.components, S, res[shift] = reader(outd, shift), targets(shift), []
        for name in T:
            n, rows = W.scan(None, name, S)
            for r in rows:
                r["counts"] = "yes" if r["same_star"] == "yes" and (name in ALONE or "host" in r["partners"]) else "no"
            if not shift:
                c = {k: (len({r["third_sid"] for r in rows if r["counts"] == "yes" and k in r["sets"].split(";")}), len({r["third_sid"] for r in rows if k in r["sets"].split(";")})) for k in ("cand185", "list262", "list98")}
                print(f"{name}: {n} rows; stars that count / listed at all: {c}")
            res[shift] += rows
    H, Z = res[False], [r for r in res[True] if r["position_path"] == "yes" and r["counts"] == "yes"]
    write_csv(HERE / "WBC18_catalogue_hits_addendum_C.csv", [r for r in H if "cand185" in r["sets"].split(";")], cols)
    write_csv(HERE / "WBC18_published_side_check_addendum_C.csv", [r for r in H if {"list262", "list98"} & set(r["sets"].split(";"))], cols)
    miss = [s for s, n in KNOWN.items() if not any(r["third_sid"] == s and r["table"] == n and r["counts"] == "yes" and "host" in r["partners"] for r in H)]
    print("PASS" if not miss else "FAIL", f"{len(KNOWN) - len(miss)} of {len(KNOWN)} known answers found again with our own host", miss)
    print("PASS" if not Z else "FAIL", f"positions shifted by 60 arcsec: {len(Z)} counted hits", [(r["third_sid"], r["table"]) for r in Z])
    back = []  # added after the run, information only: a host star of ours in a table without primaries; the named primary could then be C
    for name in ALONE:
        rows = [(note, c[0][1], c[0][2]) for _, c, note in reader(outd, False)(None, name)]
        for t in targets():
            for p in (move(*q, T[name][2]) for q in t["pos"][1:] if q):
                back += [(t["sid"], name, note) for note, a, d in rows if abs(d - p[1]) < 0.002 and angsep(*p, a, d) <= 3.0]
    print("our host stars listed as the companion of another named star:", back or "none")
    ok = {r["third_sid"] for r in read_csv(HERE / "WBC18_verdicts.csv") if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")}
    for r in H:
        if "cand185" in r["sets"].split(";"):
            print("  ", r["third_sid"], "PASSING" if r["third_sid"] in ok else "already out", r["table"], r["counts"], r["partners"], r["note"], r["offset_arcsec"])
    return len(miss) + len(Z)


if __name__ == "__main__":
    out, mode = Path(sys.argv[1]), sys.argv[2]
    sys.exit(compare(out) if mode == "compare" else ask(out, sys.argv[3], "--shift60" in sys.argv))

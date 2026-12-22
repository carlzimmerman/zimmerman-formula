#!/usr/bin/env python3
"""WBC18 step 3: the Washington Double Star catalogue by host, separation and angle (WBC14 check 1, same thresholds).

Two additions that can only remove stars: C as the WDS primary with the host as the secondary, and C within 5" of any WDS
component position (first or last measure) that is nearer to C than to A or B.

Usage: python3 -I wbc18_wds.py CATS_DIR CACHE_DIR     writes WBC18_wds.csv and WBC18_wds_control.csv
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_catalogues import sexa, tsv  # noqa: E402
from wbc18_common import B262, B98, HERE, WIN1, angsep, move, num, read_csv, write_csv  # noqa: E402

R2D = math.degrees


def pa(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    x = r2 - r1
    return R2D(math.atan2(math.sin(x) * math.cos(d2), math.cos(d1) * math.sin(d2) - math.sin(d1) * math.cos(d2) * math.cos(x))) % 360


def offset(ra, dec, sep, ang):
    s, p, d = math.radians(sep / 3600), math.radians(ang), math.radians(dec)
    d2 = math.asin(math.sin(d) * math.cos(s) + math.cos(d) * math.sin(s) * math.cos(p))
    return ra + R2D(math.atan2(math.sin(p) * math.sin(s) * math.cos(d), math.cos(s) - math.sin(d) * math.sin(d2))), R2D(d2)


def load_wds(cats):
    W, coarse = [], 0
    for r in tsv(cats / "wds/table.tsv"):
        if not r["RAJ2000"] or not r["DEJ2000"]:
            coarse += 1
            continue
        r["ra"], r["dec"] = sexa(r["RAJ2000"], True), sexa(r["DEJ2000"], False)
        W.append(r)
    W.sort(key=lambda r: r["dec"])
    return W, coarse


def agree(sep, ang, th, p):
    return sep == sep and ang == ang and abs(sep - th) <= max(1.0, 0.15 * th) and abs((ang - p + 180) % 360 - 180) <= 15


def check(t, W, decs, bisect):
    A, B, C = (move(*p, 2000.0) if p else None for p in (t["A"], t["B"], t["C"]))
    th = {k: (angsep(*x, *C), pa(*x, *C)) for k, x in (("A", A), ("B", B)) if x}
    host, rev, pos, near = [], [], [], []
    lo, hi = bisect(decs, C[1] - 0.2), bisect(decs, C[1] + 0.2)
    for e in W[lo:hi]:
        if abs((e["ra"] - C[0] + 180) % 360 - 180) * math.cos(math.radians(C[1])) > 0.2:
            continue
        lab = f"{e['WDS']} {e['Disc']} {e['Comp']}".strip() + f" sep {e['sep2']} pa {e['pa2']}"
        d = {k: angsep(*x, e["ra"], e["dec"]) for k, x in (("A", A), ("B", B), ("C", C)) if x}
        X = min((k for k in ("A", "B") if k in d), key=lambda k: d[k])
        if d[X] <= 60:
            near.append(lab)
            if agree(num(e["sep2"]), num(e["pa2"]), *th[X]):
                host.append(f"{lab} = {X}C {th[X][0]:.2f}\" {th[X][1]:.0f} deg")
        if d["C"] <= 60 and d["C"] < d[X]:
            for k in th:
                if agree(num(e["sep2"]), num(e["pa2"]), th[k][0], (th[k][1] + 180) % 360):
                    rev.append(f"{lab} = C{k}")
        spots = [("primary", (e["ra"], e["dec"]))]
        for a, b in (("sep1", "pa1"), ("sep2", "pa2")):
            s, p = num(e[a]), num(e[b])
            if s == s and p == p and s > 0:
                spots.append(("secondary", offset(e["ra"], e["dec"], s, p)))
        for w, q in spots:
            c = angsep(*C, *q)
            if c <= 5 and c < min(angsep(*x, *q) for x in (A, B) if x):
                pos.append(f"{lab}: C at the {w} position ({c:.1f}\")")
    return dict(th_AC=f"{th['A'][0]:.3f}" if A else "", th_BC=f"{th['B'][0]:.3f}" if B else "", wds_near_host=len(near),
                match_host="; ".join(dict.fromkeys(host)), match_reversed="; ".join(dict.fromkeys(rev)),
                match_position="; ".join(dict.fromkeys(pos)), CATALOGUED_WDS="yes" if host or rev or pos else "no",
                published_rule="yes" if host else "no", wds_entries_near_host="; ".join(near))


def main():
    from bisect import bisect_left
    W, coarse = load_wds(Path(sys.argv[1]))
    decs = [r["dec"] for r in W]
    print(len(W), "WDS entries with a precise position;", coarse, "without one (not used, as in WBC14)")
    P = lambda V, s: tuple(num(V[s][k]) for k in ("ra", "dec", "pmra", "pmdec")) if s in V else None  # noqa: E731
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    rows = []
    for r in read_csv(WIN1 / "win1_candidates_185.csv"):
        t = dict(A=P(V, r["sid_A"]), B=P(V, r["sid_B"]), C=P(V, r["third_sid"]))
        rows.append(dict(third_sid=r["third_sid"]) | check(t, W, decs, bisect_left))
    write_csv(HERE / "WBC18_wds.csv", rows)
    print("candidates", len(rows), "catalogued in the WDS", sum(r["CATALOGUED_WDS"] == "yes" for r in rows),
          "by the published rule alone", sum(r["published_rule"] == "yes" for r in rows))
    # control: the stars WBC14 (18) and WBC16 (7) rejected for the WDS, and an equal number they did not
    U = V | {r["source_id"]: r for f in sorted(Path(sys.argv[2]).glob("controls_*.csv")) for r in read_csv(f)}
    ctl = []
    for f, tag in ((B262 / "WBC14_wds.csv", "WBC14"), (B98 / "WBC16_wds.csv", "WBC16")):
        for r in read_csv(f):
            ids = (r["sid_A"], r["sid_B"], r["third_sid"])
            if r["CATALOGUED_WDS"] == "True" or all(i in U for i in ids):
                if any(i not in U for i in ids):
                    sys.exit(f"no DR4 values for control {ids}")
                c = check(dict(A=P(U, ids[0]), B=P(U, ids[1]), C=P(U, ids[2])), W, decs, bisect_left)
                ctl.append(dict(lane=tag, third_sid=ids[2], published=r["CATALOGUED_WDS"], here=c["published_rule"], here_with_additions=c["CATALOGUED_WDS"],
                                match=c["match_host"] or c["match_reversed"] or c["match_position"]))
    write_csv(HERE / "WBC18_wds_control.csv", ctl)
    bad = 0
    for tag, want in (("WBC14", 18), ("WBC16", 7)):
        k = [r for r in ctl if r["lane"] == tag]
        y = [r for r in k if r["published"] == "True"]
        g = sum(r["here"] == "yes" for r in y)
        extra = sum(r["here"] == "yes" for r in k if r["published"] != "True")
        ok = len(y) == want and g == want and extra == 0
        bad += not ok
        print("PASS" if ok else "FAIL", tag, f"control: {g} of {want} rejected stars flagged again; {extra} of the {len(k) - len(y)} others flagged by the published rule;",
              sum(r["here_with_additions"] == "yes" for r in k if r["published"] != "True"), "by the additions")
    return bad


if __name__ == "__main__":
    sys.exit(main())

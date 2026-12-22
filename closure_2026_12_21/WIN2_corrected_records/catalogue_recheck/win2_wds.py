#!/usr/bin/env python3
"""WIN2: the Washington Double Star Catalog again, for all published companions, in both directions.

The published check compared each entry's angle with the direction from the host to the companion C. The catalogue measures from the primary, usually the
brighter star, so a pair whose brighter star is C has the opposite angle. This script asks four questions about every entry near the system:
  host-C    separation and angle fit host -> C                                  (the published question)
  C-host    separation and angle fit C -> host                                  (the direction that was not asked)
  C first   the entry's position is C's                                         (C is the primary of some pair)
  C second  the entry's position plus separation and angle lands on C           (C is the secondary of some pair)
Fit = the published tolerances: separation within max(1", 15 %), angle within 15 degrees; positions within 3" (5" or 5 % of the separation for C second).

  python3 -I win2_wds.py TABLE.tsv            writes win2_wds.csv, win2_wds.out
  python3 -I win2_wds.py TABLE.tsv --shift60  control: all our stars moved 60" north; writes win2_wds_SHIFT60.out only
  python3 -I win2_wds.py TABLE.tsv --control  control: the 25 candidates that the published check found in the catalogue, as they are (must fit host-C) and with
                                              host and companion swapped (must fit C-host); writes win2_wds_CONTROL.out only
TABLE.tsv: B/wds/wds from VizieR (CfA mirror), all rows, columns WDS Disc Comp Obs1 Obs2 pa1 pa2 sep1 sep2 mag1 mag2 RAJ2000 DEJ2000.
"""
import csv, math, os, sys
from bisect import bisect
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18"); SHIFT, CONTROL = "--shift60" in sys.argv, "--control" in sys.argv
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))
D2R = math.pi / 180


def vec(a, b):   # separation (arcsec) and position angle (deg) of b seen from a
    x = ((b[0] - a[0] + 180) % 360 - 180) * math.cos((a[1] + b[1]) / 2 * D2R) * 3600; y = (b[1] - a[1]) * 3600; return math.hypot(x, y), math.degrees(math.atan2(x, y)) % 360


def j2000(r):    # DR4 position (2017.5) moved to 2000.0
    d = float(r["dec"]); f = -17.5 / 3.6e6; return float(r["ra"]) + float(r["pmra"]) * f / math.cos(d * D2R), d + float(r["pmdec"]) * f + (60 / 3600 if SHIFT else 0)


fl = lambda s: float(s) if s.strip() else math.nan
rows, head = [], None
for line in open(sys.argv[1], encoding="utf-8", errors="replace"):
    if line.startswith("#") or not line.strip(): continue
    p = line.rstrip("\n").split("\t")
    if head is None: head = p; continue
    if len(p) != len(head) or p[0].startswith("-") or not p[0].strip(): continue
    r = dict(zip(head, (x.strip() for x in p)))
    if r["RAJ2000"] and r["DEJ2000"]:
        h, m, s = map(float, r["RAJ2000"].split()); q = r["DEJ2000"].split(); g = -1 if q[0].startswith("-") else 1
        rows.append((g * (abs(float(q[0])) + float(q[1]) / 60 + float(q[2]) / 3600), 15 * (h + m / 60 + s / 3600), r))
rows.sort(key=lambda x: x[0]); decs = [x[0] for x in rows]
fits = lambda e, v: any(not math.isnan(s) and not math.isnan(a) and abs(s - v[0]) <= max(1.0, 0.15 * v[0]) and abs((a - v[1] + 180) % 360 - 180) <= 15 for s, a in ((fl(e["sep2"]), fl(e["pa2"])), (fl(e["sep1"]), fl(e["pa1"]))))


def entries(C, H):   # every catalogue entry near a system with companion C and host stars H, with the ways it fits
    box = (max(60, 1.3 * max(vec(h, C)[0] for h in H)) + 5) / 3600
    for dec, ra, e in rows[bisect(decs, C[1] - box):bisect(decs, C[1] + box)]:
        if abs((ra - C[0] + 180) % 360 - 180) * math.cos(dec * D2R) > box: continue
        P = (ra, dec); s, a = fl(e["sep2"]), fl(e["pa2"]); q = []; dC, dH = vec(P, C)[0], min(vec(P, h)[0] for h in H)
        if any(fits(e, vec(h, C)) for h in H): q.append("host-C")
        if any(fits(e, vec(C, h)) for h in H): q.append("C-host")
        if dC <= 3 and dC < dH: q.append("C first")
        if not math.isnan(s) and not math.isnan(a):
            T = (ra + s * math.sin(a * D2R) / 3600 / math.cos(dec * D2R), dec + s * math.cos(a * D2R) / 3600); dT = vec(T, C)[0]
            if dT <= max(5, 0.05 * s) and dT < min(vec(T, h)[0] for h in H): q.append("C second")
        yield e, q, dC, dH


if CONTROL:
    n, as_is, swapped = 0, {}, {}
    for d in ("WBC14_wbc13_verification/WBC14", "WBC16_wbc15_verification/WBC16"):
        F = {r["third_sid"]: r for r in rd(os.path.join(W, d + "_final.csv"))}
        for w in rd(os.path.join(W, d + "_wds.csv")):
            if w["CATALOGUED_WDS"] != "True": continue
            C = j2000(F[w["third_sid"]]); k = "AC" if " vs AC" in w["wds_match"] else "BC"; s, a = float(w["th_" + k]), float(w["pa_" + k]) * D2R; h = (C[0] - s * math.sin(a) / 3600 / math.cos(C[1] * D2R), C[1] - s * math.cos(a) / 3600); n += 1
            for D, x, y in ((as_is, C, h), (swapped, h, C)):   # x plays the companion, y the host
                for q in {q for _, z, _, _ in entries(x, [y]) for q in z}: D[q] = D.get(q, 0) + 1
    text = f"control: {n} candidates that the published check found in the catalogue\n  as they are: {as_is}\n  host and companion swapped: {swapped}\n"
    open(os.path.join(HERE, "win2_wds_CONTROL.out"), "w").write(text); print(text); sys.exit(0 if as_is.get("host-C") == n == swapped.get("C-host") and "C-host" not in as_is and "host-C" not in swapped else 1)
V = {r["source_id"]: r for r in rd(os.path.join(HERE, "win2_star_values.csv"))}; out, log = [], []
for tag, src, old in (("262 list", "WBC14_wbc13_verification/WBC14_new_v1_1.csv", None), ("98 list", "WBC16_wbc15_verification/WBC16_new.csv", None)):
    n = 0
    for r in rd(os.path.join(W, src)):
        C = j2000(V[r["third_sid"]]); H = [j2000(V[i]) for i in dict.fromkeys((r["sid_A"], r["sid_B"] or r["sid_A"]))]
        for e, q, dC, dH in entries(C, H):
            n += 1
            if q: out.append(dict(list=tag, name=r.get("name", ""), dr4_source_id=r["third_sid"], wds=e["WDS"], disc=" ".join(e["Disc"].split()), comp=e["Comp"], sep2=e["sep2"], pa2=e["pa2"], obs2=e["Obs2"], mag1=e["mag1"], mag2=e["mag2"], found_as="; ".join(q),
                                  entry_to_C_arcsec=f"{dC:.2f}", entry_to_host_arcsec=f"{dH:.2f}", our_sep="; ".join(f"{vec(h, C)[0]:.2f}" for h in H), our_pa_host_to_C="; ".join(f"{vec(h, C)[1]:.0f}" for h in H), C_G=f"{float(V[r['third_sid']]['G']):.2f}"))
    log.append(f"{tag}: {n} catalogue entries near the systems; {len({o['dr4_source_id'] for o in out if o['list'] == tag})} companions with a fit of any kind")
log.insert(0, f"Washington Double Star Catalog, {len(rows)} entries with positions{'; control: our stars moved 60 arcsec north' if SHIFT else ''}")
for o in out: log.append(f"  {o['list']} {o['name']} {o['dr4_source_id']} G {o['C_G']}: WDS {o['wds']} {o['disc']} {o['comp']} sep {o['sep2']} pa {o['pa2']} mags {o['mag1']} {o['mag2']}; ours {o['our_sep']} at {o['our_pa_host_to_C']}; {o['found_as']}; entry {o['entry_to_C_arcsec']} from C, {o['entry_to_host_arcsec']} from host")
text = "\n".join(log) + "\n"; open(os.path.join(HERE, "win2_wds" + ("_SHIFT60" if SHIFT else "") + ".out"), "w", encoding="utf-8").write(text); print(text)
if not SHIFT:
    F = ["list", "name", "dr4_source_id", "wds", "disc", "comp", "sep2", "pa2", "obs2", "mag1", "mag2", "found_as", "entry_to_C_arcsec", "entry_to_host_arcsec", "our_sep", "our_pa_host_to_C", "C_G"]
    with open(os.path.join(HERE, "win2_wds.csv"), "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, F); w.writeheader(); w.writerows(out)

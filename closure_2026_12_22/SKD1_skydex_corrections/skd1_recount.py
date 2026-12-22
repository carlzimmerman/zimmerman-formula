#!/usr/bin/env python3
"""SKD1, second count: reads only the pages and tables that would be sent (OUT) and compares every count in the texts with the tables. Usage: python3 -I skd1_recount.py OUT"""
import csv, os, re, statistics as st, sys
D = os.path.join(sys.argv[1], "findings"); L = []; bad = 0


def say(name, want, got):
    global bad
    ok = want == got or (name.endswith("separations") and all(abs(int(a) - int(b)) <= 1 for a, b in zip(want, got))); bad += not ok   # the table is rounded to six digits, so 1 AU of play
    L.append(f"{'ok  ' if ok else 'FAIL'} {name}: page {want}, table {got}")


def page(b): return open(os.path.join(D, b + ".md"), encoding="utf-8").read()


def nums(t, pat): m = re.search(pat, t); return tuple(x.replace(",", "") for x in m.groups()) if m else None


for b, tag in (("gaia-dr4-304-uncatalogued-companions-resolved-binaries", "262"), ("gaia-dr4-98-uncatalogued-companions-acceleration-solution-stars", "98")):
    t = page(b); R = list(csv.DictReader(open(os.path.join(D, "code", b, "catalog.csv"), encoding="utf-8"))); N = [r for r in R if r["status"] == "new"]; O = [r for r in R if r["status"] != "new"]; s = lambda *x: tuple(str(y) for y in x); f = lambda r, k: float(r[k])
    say(f"{tag}: batch_count", nums(t, r"(?m)^batch_count: (\d+)"), s(len(N))); say(f"{tag}: new, by group", nums(t, r'value: "(\d+) \((\d+) Newtonian-bound, (\d+) bound only'), s(len(N), sum(r["tier"] == "newtonian_bound" for r in N), sum(r["tier"] == "a0_line_only" for r in N)))
    say(f"{tag}: listed before", nums(t, r'value: "(\d+) \((\d+) in vetted catalogues, (\d+) only as'), s(len(O), sum("vetted" in r["status"] for r in O), sum("candidate" in r["status"] for r in O)))
    G = [f(r, "G") for r in N]; Z = [f(r, "sep_AU") for r in N]; say(f"{tag}: magnitudes", nums(t, r'value: "G ([\d.]+) - ([\d.]+) \(median ([\d.]+)\)"'), tuple(f"{x:.1f}" for x in (min(G), max(G), st.median(G)))); say(f"{tag}: separations", nums(t, r'value: "([\d,]+) - ([\d,]+) AU \(median ([\d,]+)\)"'), tuple(f"{x:.0f}" for x in (min(Z), max(Z), st.median(Z))))
    say(f"{tag}: in clusters", nums(t, r"In (\d+) of the (\d+) systems the companion or its host"), s(sum(bool(r["cluster_or_moving_group"]) for r in N), len(N))); moved = [r for r in N if r["tier"] != r["tier_better_masses"]]
    if tag == "262":
        a = [r["tier_centre_of_mass"] for r in N if r["tier"] == "a0_line_only"]; n = [r["tier_centre_of_mass"] for r in N if r["tier"] == "newtonian_bound"]; k = lambda q: s(q.count("newtonian_bound"), q.count("a0_line_only"), q.count("neither"))
        say("262: a0 group against the centre of mass", nums(t, r"host pair (\d+) of the \d+ are ordinary Newtonian companions, (\d+) stay between the two limits and (\d+) exceed both"), k(a)); say("262: Newtonian group, same", nums(t, r"\(of the 119: (\d+), (\d+) and (\d+)\)"), k(n))
        say("262: better masses", nums(t, r"With better masses (\d+) of the \d+ leave the Newtonian-bound group, (\d+) to the a0 line and (\d+) beyond"), s(len(moved), sum(r["tier_better_masses"] == "a0_line_only" for r in moved), sum(r["tier_better_masses"] == "faster_than_both" for r in moved))); say("262: none of the a0 group moves", True, all(r["tier"] == "newtonian_bound" for r in moved))
        for q, w in (("Bandit", "Shariat"), ("Smokey", "Shariat"), ("Fried Okra", "SUPERWIDE"), ("Crispy Chicken", "SUPERWIDE")): r = [x for x in R if x["name"] == q][0]; say(f"{q}: listed in {w}", True, w in r["listed_in"] and r["status"] != "new")
    else:
        q = [r for r in N if r["tier"] == "a0_line_only"]; v = [abs(f(r, "host_velocity_change_5_5yr")) for r in q]; say("98: excess and host motion", nums(t, r"by at most ([\d.]+) km/s, while their hosts.*?by ([\d.]+) to ([\d.]+) km/s"), (f"{max(f(r, 'v_rel') - f(r, 'v_esc') for r in q):.2f}", f"{min(v):.1f}", f"{max(v):.1f}")); say("98: better masses move none", 0, len(moved))
        b0 = min(N, key=lambda r: f(r, "G")); say("98: brightest new star", nums(t, r"Brightest new one: Gaia DR4 (\d+)"), s(b0["gaia_dr4_companion"]))
print("\n".join(L + [f"{len(L) - bad} of {len(L)} agree"])); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "skd1_recount.out"), "w").write("\n".join(L + [f"{len(L) - bad} of {len(L)} agree"]) + "\n"); sys.exit(bool(bad))

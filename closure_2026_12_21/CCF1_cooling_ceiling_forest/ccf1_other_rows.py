#!/usr/bin/env python3
"""CCF1, section 9's "other rows" (membership only, sets no word): who sits below each cooling ceiling V_c by law speed (G a0 M_b)^(1/4): SPARC, RC100 discs,
Lovisari groups, X-COP. Observed baryons throughout (groups and clusters: gas + stars at R500, a lower bound on what they brought). For a pass-all switch: SPARC and
the discs below, groups (FLP1 A1) and X-COP above. python3 -B ccf1_other_rows.py -> ccf1_other_rows.json / .out. Adopts nothing. kappa = 1/2 FITTED."""
import os, csv, json
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); G, MS = 6.674e-11, 1.98892e30; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; OUT, R = [], {}
def P(s): print(s); OUT.append(s)
VC = {"canonical": dict(CL=208.06, CC=353.16, CH=617.16), "alt": dict(CL=223.29, CC=371.67, CH=656.11)}
F = json.load(open(os.path.join(UP, "FLP1_flip_shape_galaxies_clusters", "flp1.json")))["footings"]
rc = [(r["name"], 10 ** float(r["logMbar_Msun"])) for r in csv.DictReader(open(os.path.join(REPO, "data_assembly", "rc100_provenance", "rc100_table3_six_fields_paper_values.csv")))]
sp = {}
for l in open(os.path.join(REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
    q = l.split()
    if len(q) >= 18 and os.path.exists(os.path.join(REPO, "real_research", "data", "sparc_data", q[0] + "_rotmod.dat")): sp[q[0]] = (0.5 * float(q[7]) + 1.33 * float(q[13])) * 1e9
for ft, a0 in A0.items():
    v = lambda M: (G * a0 * M * MS) ** .25 / 1e3; S = {n: v(M) for n, M in sp.items()}; D = {n: v(M) for n, M in rc}; g = {n: q["v"] for n, q in F[ft]["groups"].items()}; c = {n: q["v"] for n, q in F[ft]["clusters"].items()}; R[ft] = {}
    P(f"[{ft}] law speeds: SPARC up to {max(S.values()):.0f} (n {len(S)}); RC100 discs {min(D.values()):.0f} to {max(D.values()):.0f} (n {len(D)}); groups {min(g.values()):.0f} to {max(g.values()):.0f}; X-COP {min(c.values()):.0f} to {max(c.values()):.0f} km/s")
    for k, V in VC[ft].items():
        R[ft][k] = dict(V=V, sparc_on_law=sum(x <= V for x in S.values()), n_sparc=len(S), discs_on_law=sum(x <= V for x in D.values()), n_discs=len(D), groups_cold=sum(x > V for x in g.values()), xcop_cold=sum(x > V for x in c.values()), n_xcop=len(c)); q = R[ft][k]
        P(f"[{ft}] {k} {V:.0f} km/s: SPARC on the law {q['sparc_on_law']}/{len(S)}, discs at z 0.6 to 2.5 on the law {q['discs_on_law']}/{len(D)}, groups on the cold side {q['groups_cold']}/20, X-COP on the cold side {q['xcop_cold']}/{len(c)}")
json.dump(R, open(os.path.join(HERE, "ccf1_other_rows.json"), "w"), indent=1); open(os.path.join(HERE, "ccf1_other_rows.out"), "w").write("\n".join(OUT) + "\nMembership only. Adopts nothing. kappa = 1/2 FITTED.\n")

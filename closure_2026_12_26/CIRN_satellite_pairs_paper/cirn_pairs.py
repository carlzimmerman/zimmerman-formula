"""CIRN: writes the galaxies behind the paper's three main numbers, so that anyone can count again without our long lists. python3 -B -W ignore cirn_pairs.py
cirn_companions.csv  every lone galaxy with two or more companions by the wider rules, and those companions (first claim and D)
cirn_pairs_2014.csv  the pairs within 8 degrees of exactly opposite by the rules of 2014, one pair a line, to read by eye
cirn_pairs_2024.csv  every heavier galaxy with its two heaviest companions (second claim)
Needs CIR1's lists (_external_data/cir1). cirn_recount.py counts from these tables alone. No new choice is made here: the pairs are those of cir1.py, and each table is compared with its own before it is written.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "CIR1_do_companions_circle"))
import numpy as np, cir1
from cir1_lib import *
from scipy.spatial import cKDTree
t0 = time.time(); SRC = ("DESI-groups", "DESI", "SDSS", "SGA", "2MRS"); num = lambda v, d: "" if not np.isfinite(v) else "%.*f" % (d, v)
def sky(u): return np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360, np.degrees(np.arcsin(np.clip(u[:, 2], -1, 1)))
def put(name, head, cols, rows):
    with open(os.path.join(H, name), "w") as f: f.write("".join("# " + l + "\n" for l in head) + cols + "\n" + "\n".join(rows) + "\n")
    print("%s: %d lines, %.2f MB" % (name, len(rows), os.path.getsize(os.path.join(H, name)) / 1e6))
FROM = "Redshifts: DESI Data Release 1 (CC BY 4.0), first through its group catalogue BGS groups v1.0 (DESI-groups); SDSS; Siena Galaxy Atlas 2020 (SGA); 2MASS Redshift Survey (2MRS). lgM: star mass, log10 suns, empty if none is listed."
SCALE = "Distances: flat space, H0 = 67.74 km/s/Mpc, matter 0.3089, from the redshift z0 of the big galaxy. Speeds along the line of sight: c (z - z0)/(1 + z0)."
# ------------------------------------------------------------- first claim
L = cir1.list_a(); u, cz, m, src, old = (L[k] for k in ("u", "cz", "m", "src", "old")); ra, de = sky(u); W, N = cir1.table_a("wide"), cir1.table_a("claim")
mem = lambda T: {(int(a), int(b)) for a, b in np.r_[T[:, [0, 6]], T[:, [0, 7]]]}; mw, mn = mem(W), mem(N); assert mn <= mw; hw, hn = sorted({a for a, _ in mw}), {a for a, _ in mn}; by = {}; [by.setdefault(a, []).append(b) for a, b in sorted(mw)]; rows = []
assert sum(len(v) * (len(v) - 1) // 2 for v in by.values()) == len(W)      # every pair of the listed companions of one galaxy is a pair of cir1.py, and no other
one = lambda n, role, i, f: "%d,%s,%.7f,%.7f,%.3f,%s,%s,%d,%d" % (n, role, ra[i], de[i], cz[i], num(m[i], 3), SRC[int(src[i])], old[i], f)
for n, h in enumerate(sorted(hw, key=lambda i: (ra[i], de[i])), 1): rows += [one(n, "big", h, h in hn)] + [one(n, "sat", l, (h, l) in mn) for l in by[h]]
put("cirn_companions.csv", ["Paper CIRN (satellite_pairs_2026): lone galaxies with two or more companions, by the wider rules of its Table 1 (out to 300 kpc, 35.4 to 400 km/s).", "system: number of the big galaxy; role: big or sat; ra, dec in degrees; cz in km/s; source of the redshift; sdss: 1 if SDSS had measured it; rules2014: 1 if it is in a pair by the rules of 2014.", "A pair is new if one or more of its three galaxies has sdss = 0.", SCALE, FROM], "system,role,ra,dec,cz,lgM,source,sdss,rules2014", rows)
k = np.where(N[:, 1] < 8)[0]; k = k[np.lexsort((N[k, 1], N[k, 4]))]; rows = []
for r in N[k]:
    h, a, b = int(r[0]), int(r[6]), int(r[7]); v = [(cz[j] - cz[h]) / (1 + cz[h] / C) for j in (a, b)]; R = [np.hypot(*cir1.offsets(u, h, np.array([j]), L["D"][h])[0]) for j in (a, b)]
    rows.append("%s,%s,%.2f,%s" % ("old" if r[4] else "new", "against" if r[2] < 0 else "same way", r[1], ",".join(["%.6f,%.6f,%.6f,%s,%s" % (ra[h], de[h], cz[h] / C, num(m[h], 2), SRC[int(src[h])])] + ["%.6f,%.6f,%.6f,%s,%s,%.1f,%+.1f" % (ra[j], de[j], cz[j] / C, num(m[j], 2), SRC[int(src[j])], q, w) for j, q, w in zip((a, b), R, v)])))
put("cirn_pairs_2014.csv", ["Paper CIRN: the pairs within 8 degrees of exactly opposite, by the rules of 2014. new: SDSS lacks one or more of the three redshifts.", "off: angle from exactly opposite, degrees. For the big galaxy (0) and its two satellites (1, 2): ra, dec, z, lgM, source; kpc: distance on the sky from the big galaxy; v: speed along the line of sight against it, km/s.", SCALE, FROM], "kind,direction,off," + ",".join(["ra0,dec0,z0,lgM0,source0"] + ["ra%d,dec%d,z%d,lgM%d,source%d,kpc%d,v%d" % ((j,) * 7) for j in (1, 2)]), rows)
# ------------------------------------------------------------- second claim
Q = cir1.list_b(); u, z, m = Q["u"], Q["z"], Q["m"]; ra, de = sky(u); T = cir1.table_b(Q); D = DA(z); t = cKDTree(u); rows = []; h = T[:, 0].astype(int); assert len(np.unique(h)) == len(h)
for r, i, l in zip(T, h, t.query_ball_point(u[h], 2 * np.sin(RB["iso2"] / 1e3 / D[h] / 2), workers=2)):
    l = np.array(l); l = l[l != i]; dv = (z[l] - z[i]) * C / (1 + z[i]); q = np.abs(dv) < RB["isov"]; l, dv = l[q], dv[q]; x = cir1.offsets(u, i, l, D[i]); s = cir1.pick_b(m[i], m[l], x, np.hypot(*x.T), dv, RB)[0]; a, b = int(s[0]), int(s[1]); assert abs(s[2] - r[1]) < 1e-9 and dv[a] == r[2] and dv[b] == r[3]; w = (i, l[a], l[b])
    rows.append((ra[i], ",".join("%.7f,%.7f,%.7f,%.3f,%d,%d" % (ra[j], de[j], z[j], m[j], Q["desi"][j], Q["old"][j]) for j in w)))
put("cirn_pairs_2024.csv", ["Paper CIRN: every galaxy of 10^11.0 to 10^11.5 suns in stars, lone by the rules of Table 1 (last column), with its two heaviest companions: 0 the big galaxy, 1 and 2 the companions.", "ra, dec in degrees; z; lgM: star mass, log10 suns; desi: 1 if DESI measured the redshift, 0 if the group catalogue took it from SDSS; sdss: 1 if SDSS had measured it.", "A pair is new if z0 is 0.065 or more, or if one or more of the three has sdss = 0. All redshifts and masses: DESI DR1 BGS groups v1.0 (CC BY 4.0).", SCALE], ",".join("ra%d,dec%d,z%d,lgM%d,desi%d,sdss%d" % ((j,) * 6) for j in range(3)), [r for _, r in sorted(rows)])
print("%.0fs" % (time.time() - t0)); print(END.replace("CIR1", "CIRN"))

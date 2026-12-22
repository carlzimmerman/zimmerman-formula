"""CLF4 step C: do companions keep their halos? python3 -B clf4_members.py. Rules FROZEN_CRITERIA.md section 6. SPARC rotation curves of galaxies that KT2017 puts in a group with a member at least 1 mag brighter in K within 300 kpc on the sky. m = held over ordinary mass at the last point = V_obs^2/V_bar^2 - 1, stars 0.5 (disc), 0.7 (bulge), gas as listed. No footing enters m."""
import os, sys, numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); K = REPO + "/campaign_fresh_gravity/CFG393_group_catalogue_rar/data"; D = os.environ.get("SPARC_DIR") or [d for d in (REPO + "/real_research/data", REPO + "/data", REPO + "/research/data") if os.path.isdir(d + "/sparc_data")][0]; OUT = open(HERE + "/clf4_members.out", "w")
def P(*a): print(*a, flush=True); print(*a, file=OUT, flush=True)
def tsv(f):
    L = [l.rstrip("\n").split("\t") for l in open(f) if l.strip() and not l.startswith("#")]; i = next(k for k, l in enumerate(L) if l[0].startswith("---")); h = [x.strip() for x in L[i - 2]]; return h, [[x.strip() for x in l] for l in L[i + 1:]]
h, G = tsv(K + "/kt2017_table3.tsv"); c = {x: i for i, x in enumerate(h)}; num = lambda x: float(x) if x not in ("", "-") else np.nan; col = lambda n: np.array([num(g[c[n]]) if len(g) > c[n] else np.nan for g in G]); ra, de, Ks, vls, dist = (col(x) for x in ("RAJ2000", "DEJ2000", "Ksmag", "VLS", "Dist")); g1 = np.array([int(g[c["PGC1"]]) for g in G]); name = [g[c["Name"]] for g in G]
hs, S = tsv(K + "/sparc_table1_pos.tsv"); s = {x: i for i, x in enumerate(hs)}; un = lambda a, d: np.stack([np.cos(np.radians(d)) * np.cos(np.radians(a)), np.cos(np.radians(d)) * np.sin(np.radians(a)), np.sin(np.radians(d))], -1); U = un(ra, de); R = []; nomatch = 0
for row in S:
    n = row[s["Name"]]; f = f"{D}/sparc_data/{n}_rotmod.dat"; q = int(row[s["Qual"]]); inc = float(row[s["i"]])
    if not os.path.exists(f): continue
    u = un(float(row[0]), float(row[1])); sep = np.degrees(np.arccos(np.clip(U @ u, -1, 1))) * 60; j = int(np.argmin(sep))
    if sep[j] > 1.0: nomatch += 1; continue
    mem = np.flatnonzero(g1 == g1[j]); dg = np.nanmedian(dist[mem]) if np.isfinite(dist[mem]).any() else np.nanmedian(vls[mem]) / 75.0; d = dist[j] if np.isfinite(dist[j]) else dg; big = mem[(Ks[mem] <= Ks[j] - 1)]; rp = np.radians(np.degrees(np.arccos(np.clip(U[big] @ U[j], -1, 1)))) * dg * 1e3
    if not len(big) or rp.min() > 300: continue
    T = np.array([[float(x) for x in l.split()[:6]] for l in open(f) if l.strip() and not l.startswith("#")]); v = T[-1]; vb = v[3] * abs(v[3]) + .5 * v[4] * abs(v[4]) + .7 * v[5] * abs(v[5]) if len(v) > 5 else np.nan; k = int(np.argmin(rp)); R.append((n, len(mem), rp[k], name[big[k]], Ks[j] - Ks[big].min(), v[0], v[1] ** 2 / vb - 1, q, inc))
R.sort(key=lambda r: r[2]); m = np.array([r[6] for r in R]); P(f"CLF4 step C. SPARC galaxies in KT2017's list {len(S)-nomatch}; companions (a member at least 1 mag brighter in K within 300 kpc on the sky): {len(R)}")
for r in R: P(f"   {r[0]:12s} group of {r[1]:3d}, {r[2]:4.0f} kpc from {r[3]:18s} {r[4]:4.1f} mag fainter than the brightest near; last point {r[5]:5.1f} kpc: m = {r[6]:5.2f}   (quality {r[7]}, inclination {r[8]:.0f})")
def say(k, t): P(f"{t}: {k.sum()} galaxies, median m {np.median(m[k]):.2f}, 16 to 84 per cent {np.percentile(m[k],16):.2f} to {np.percentile(m[k],84):.2f}; above 1: {(m[k]>1).mean():.2f}; median 1/(1+m), the share of the pull at which they would fall inside a held halo: {np.median(1/(1+m[k])):.2f}")
al = np.ones(len(m), bool); good = np.array([r[7] < 3 and r[8] >= 30 for r in R]); near = np.array([r[2] < 150 for r in R]); say(al, "all"); say(good, "quality 1 or 2, inclination 30 or more (stress)"); say(near, "within 150 kpc (stress)")
ok = len(m) >= 10 and np.median(m) > 1 and (m > 1).mean() >= .8; P("WORD step C: " + ("COMPANIONS KEEP THEIR HALOS" if ok else "NOT SHOWN: step B is conditional on them")); np.save(os.environ["CLF4_SCRATCH"] + "/members_m.npy", m)

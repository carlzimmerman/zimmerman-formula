"""OCL1, after the reading: the second program's own tool on the first program's 24 frozen clusters (388 stars) for the line-of-sight check. The frozen page forgot to name the cuts.  -> ocl1_los_twin.out"""
import sys, os; sys.path.insert(0, "second_program"); import s_lib as T2; import ocl1_lib as L; from ocl1_lib import *
C, m = table(), members(); k0, U = pick(m, C); k, W = los_stars(m, C, U); V = {}
for i in W: j = np.flatnonzero(k0 & (m["c"] == i)); V[i] = (across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]))
T = T2.clusters(); nm = {str(n).strip(): q for q, n in enumerate(T["Name"])}; ids = np.array([nm[str(C["Name"][i]).strip()] for i in W]); sp = T2.speeds(T, ids); say(f"{len(W)} clusters, {int((k & np.isin(m['c'], W)).sum())} stars; masses the same in both tables: {np.allclose(T['MassJ'][ids], C['MassJ'][W])}")
al = [np.flatnonzero(k & (m["c"] == i)) for i in W]; us = [m["RV"][j] - radial(m["RA_ICRS"][j], m["DE_ICRS"][j], V[i][4]) for i, j in zip(W, al)]; es = [m["e_RV"][j] for j in al]; ua, ea = [V[i][0] for i in W], [V[i][2] for i in W]; ac = T2.fitA(ua, ea, sp)
for lab, kw in (("doubles share free", {}), ("no doubles", dict(fixf=0.)), ("share 0.3, other recipe", dict(recipe="dm", fixf=.3))):
    r = T2.fitA(us, es, sp, los=True, **kw)
    for ft in ("canonical", "alt"): a, b = r[ft], ac[ft]; say(f"{lab:26s} {ft:10s} along {a['A']:+.2f} +- {a['e']:.2f}, across the sky {b['A']:+.2f} +- {b['e']:.2f}, gap {(a['A'] - b['A']) / np.hypot(a['e'], b['e']):+.1f} errors")
save("ocl1_los_twin.out")

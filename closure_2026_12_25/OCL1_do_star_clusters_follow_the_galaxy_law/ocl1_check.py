"""OCL1: hand checks of the gravity formulas and counts. No speed of a real cluster is read. -> ocl1_check.out"""
from ocl1_lib import *
say("Newton, 200 suns, half the stars inside 3 pc on the sky: %.4f km/s; by hand sqrt(pi G M / 96 R) = %.4f" % (spread(200, 3)[0], (GN * 200 * np.pi / 32 / 3) ** .5))
say("deep in the law sigma^2 = (2/9) sqrt(G M a0): %.4f, by hand %.4f" % (spread(200, 300, 1.2e-10)[0], (2 / 9 * (GN * 200 * 1.2e-10 / UN) ** .5) ** .5))
s = spread(200, 3, 1.2e-10)[0]; gb = GN * 200 / 2 / 9; gl = .5 * (gb + (gb ** 2 + 4 * gb * 1.2e-10 / UN) ** .5); say("the claim's own shortcut, 3 sigma^2 / R = law of G M / 2 R^2: %.3f km/s; ours %.3f" % ((gl * 3 / 3) ** .5, s))
C, m = table(), members(); k, U = pick(m, C); u = C["NJ"][U] <= 250; M, R = C["MassJ"][U][u], C["r50Jpc"][U][u]; say("clusters", len(U), "small", int(u.sum()), "stars in small ones", int((k & np.isin(m["c"], U[u])).sum())); gi = GN * M / 2 / R ** 2 * UN
for ft, a in A0.items(): n, l = spread(M, R), spread(M, R, a); say(f"{ft}: small clusters, middle: own pull {np.median(gi) / a:.3f} a0, Newton {np.median(n):.3f}, law {np.median(l):.3f} km/s; law over Newton in speed {np.median(l / n):.2f} (16 to 84 in 100: {np.percentile(l / n, 16):.2f} to {np.percentile(l / n, 84):.2f})")
t = (C["Type"] == "o") & (C["dist50"] < 3000) & (abs(C["Z"]) < 150); say("the claim's cuts give", int(t.sum()), "clusters (theirs 3618), small", int((t & (C["N"] <= 250)).sum()), "(theirs 3251)"); save("ocl1_check.out")

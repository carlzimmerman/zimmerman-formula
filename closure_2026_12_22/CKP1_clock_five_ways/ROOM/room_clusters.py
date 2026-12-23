"""CKP1 ROOM, clusters and rotation curves. Clusters: OFC1's 12 X-COP clusters and draws, unchanged. Inside R1 the measured mass must be the law's for the gas and stars; outside it is free (any amount, any slope; negative density not allowed).
B(R1) = mean of ln(measured mass / law's mass) over ln r from 30 kpc (or R1/2 if smaller) to R1. Score = |mean of 12| / sqrt(mean error^2/12 + 0.2^2). Rules for R1 from galaxies to clusters: FIXED kpc; SCALED with r_M; CUBE ROOT of the ordinary mass inside R500; and the largest R1 each cluster allows by itself.
SPARC: share of galaxies whose last point lies beyond R1 (CLF3's rule and sample), and those where the halo there misses the law's pull by more than 5 per cent. python3 -B room_clusters.py"""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(UP); sys.path[:0] = [os.path.join(UP, "OFC1_clock_in_clusters")]
import numpy as np; from ofc1_core import G, A0, X, L, DL, NAMES, load, draws, at, law
END = "CKP1 ROOM; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; LG = []; J = {}; MP = 5e10; KPCM = 3.0856776e19; GSI = 6.6743e-11 * 1.98892e30; ASI = dict(canonical=9.3603e-11, alt=1.1312e-10)
def P(s=""): print(s, flush=True); LG.append(s)
C = load(); R1S = (30., 50., 100., 170., 300.); RULES = ("FIXED", "CUBE ROOT", "SCALED"); PW = dict(FIXED=0., SCALED=.5); PW["CUBE ROOT"] = 1 / 3
P("check in SI: r_M of 5e10 Msun, kpc: " + ", ".join(f"{f} {math.sqrt(GSI * 5e10 / a) / KPCM:.2f}" for f, a in ASI.items()) + "; ordinary mass of A1795 inside R500 " + f"{at((C['A1795']['gas'] + C['A1795']['star'])[None], C['A1795']['R500'])[0]:.2e} Msun")
for f in A0:
    Y = {}
    for i, n in enumerate(NAMES):
        c = C[n]; rng = np.random.default_rng([20261222, i]); dm, dg, ds = draws(c, rng, 300, "common"); y = lambda a, b, s: np.log(np.atleast_2d(c["M"] * a)) - np.log(law(G * (c["gas"] * b + c["star"] * s) / X ** 2, A0[f]) * X ** 2 / G); Y[n] = y(1., 1., 1.)[0], y(dm, dg, ds), float(at((c["gas"] + c["star"])[None], c["R500"])[0])
    P(f"\n{f}: measured mass over the law's, middle of the 12 clusters, at 50, 100, 200, 400, 800 kpc: " + ", ".join(f"{math.exp(np.median([np.interp(math.log(r), L, Y[n][0]) for n in NAMES])):.2f}" for r in (50, 100, 200, 400, 800)))
    for u in RULES:
        for R in R1S:
            a, e, rr = [], [], []
            for n in NAMES:
                r1 = min(R * (Y[n][2] / MP) ** PW[u], C[n]["R500"]); k = (X >= min(30., r1 / 2)) & (X <= r1); a.append(Y[n][0][k].mean()); e.append(Y[n][1][:, k].mean(1).std()); rr.append(r1)
            m = float(np.mean(a)); s = math.sqrt((np.array(e) ** 2).sum() / 144 + .2 ** 2); s3 = math.sqrt((np.array(e) ** 2).sum() / 144 + .3 ** 2); J[f"{f}|{u}|{R:g}"] = dict(C=abs(m) / s, C3=abs(m) / s3, mean=m, R1=float(np.median(rr))); P(f"  {u:9s} {R:4g} at 5e10: R1 in clusters {np.median(rr):5.0f} kpc (never beyond R500); mean ln(measured/law) {m:.2f} +- {s:.2f}: {abs(m) / s:.2f} errors; common error 0.3: {abs(m) / s3:.2f}")
    # each cluster by itself: the largest radius to which the law's mass is within 0.2 dex-e of the measured one, from 30 kpc outward
    own = [float(X[(X > 30) & (abs(Y[n][0]) > .2)][0]) for n in NAMES]; P(f"  first radius beyond 30 kpc where the law misses the measured mass by more than 0.2 in ln: middle {np.median(own):.0f} kpc, 12 clusters {sorted(int(v) for v in own)}")
# ---- rotation curves
D_ = REPO + "/real_research/data"; SP, GA = {}, []
for line in open(D_ + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; SP[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Q=v[16])
    except ValueError: pass
for n, q in SP.items():
    p = f"{D_}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(p): continue
    a = np.loadtxt(p, comments="#", ndmin=2); a = a[a[:, 1] > 0]; r, V, eV, Vg, Vd, Vb = a[-1, :6]; gb = (abs(Vg) * Vg + .5 * Vd ** 2 + .7 * Vb ** 2) / r; GA.append(((.5 * q["L"] + 1.33 * q["HI"]) * 1e9, r, V * V / r, gb, .5 * q["L"] * 1e9, 2 * eV / V))
GA = np.array(GA); P(f"\nSPARC, {len(GA)} galaxies of CLF3's sample")
def spf(M, r, f, R, u, X_=None):
    """pull over the law's at r for the halo cut at R1 with no outer charge (the hardest case)"""
    rm = np.sqrt(GSI * M / ASI[f]) / KPCM; e = lambda x: .5 + np.sqrt(.25 + x * x); r1 = R * (M / MP) ** PW[u]; return e(np.minimum(r, r1) / rm) / e(r / rm), r1
for f in A0:
    for u in RULES:
        t = []
        for R in R1S: q, r1 = spf(GA[:, 0], GA[:, 1], f, R, u); J[f"sparc|{f}|{u}|{R:g}"] = [float((GA[:, 1] > r1).mean()), float((q < .95).mean())]; t.append(f"{R:g}: {100 * (GA[:, 1] > r1).mean():.1f} / {100 * (q < .95).mean():.1f}")
        P(f"  {f} {u}: per cent beyond R1 / with the halo cut there and more than 5 per cent off: " + "; ".join(t))
# ---- what the law still does that curves can see: last points of galaxies with log star mass above 10.3, against ordinary halos of the mass light asks for
Q = json.load(open(HERE + "/room_light_real.json"))["rows"]["canonical"]["main"]["ORD"]; mid = (10.5, 10.85, 11.1, 11.35); nf = lambda y: np.log1p(y) - y / (1 + y); S = GA[np.log10(GA[:, 4]) > 10.3]; RV = float(np.load(REPO + "/_external_data/clf5/company.npz")["RV12"]); Mh = S[:, 4] * np.exp(np.interp(np.log10(S[:, 4]), mid, np.log(Q["Y"]))); cc = 9 * (Mh / 1e12) ** -.1; rs = RV * (Mh / 1e12) ** (1 / 3) / cc; gh = G * Mh * nf(S[:, 1] / rs) / nf(cc) / S[:, 1] ** 2
P(f"\n{len(S)} SPARC galaxies with log star mass above 10.3, last points at {np.median(S[:, 1]):.0f} kpc (middle): ln(measured pull / forecast), middle and half the 16-84 range"); h68 = lambda x: (np.percentile(x, 84) - np.percentile(x, 16)) / 2
for nme, g in [(f"the law, {f}", law(S[:, 3], A0[f])) for f in A0] + [("ordinary halo of the mass light asks for (uncontracted, middle concentration)", S[:, 3] + gh), ("ordinary matter alone", S[:, 3])]: x = np.log(S[:, 2] / g); P(f"  {nme}: {np.median(x):+.2f}, {h68(x):.2f}")
P("Termination line: " + END); json.dump(J, open(HERE + "/room_clusters.json", "w"), indent=0); open(HERE + "/room_clusters.out", "w").write("\n".join(LG) + "\n")

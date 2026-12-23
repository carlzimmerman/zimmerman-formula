"""CLR1 addendum 2, after the fact, no vote: what rotation curves say to each setting of the clock that is soft where it is held. No lone pair, no light, no collision enters the count.
  python3 -W ignore -B addendum2_rotation.py -> addendum2_rotation.out, .json;   ... seven -> addendum2_rotation_seven.out, .json (7 per Mpc, with the halos of addendum2_seven.json)
Inside the soft core the pull is the law's; beyond it lies an empty gap, where the pull falls to about half, then a shell. KWH1 printed only the share of SPARC galaxies measured beyond the core, at its best settings. Here every setting of its list and the values of theta between the two candidates (addendum2_between.py):
(1) that share, with the halo light asks for, and with the largest core the equations allow; KWH1's line is 5 per cent;
(2) a misfit at the last measured point of each of KWH1's 153 galaxies: d = log10(measured pull / law's pull from the measured star and gas curves, stars 0.5, bulge 0.7) less log10 of what this halo pulls there over the law. Error per galaxy = the scatter of the measured part by itself; one common shift allowed, 0.06 dex wide. Errors = root of (chi-square - chi-square of the plain law), 0 if better. (a) with the halo light asks for (KWH1's fit, main row; held beyond its four mass bins), (b) every galaxy with the halo that stays nearest to the law at its own last point, whatever light says: the kindest there can be.
Halos round a point of the galaxy's ordinary mass, as in KWH1. Adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math; sys.dont_write_bytecode = True; H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(H); REPO = os.path.dirname(UP); KD = UP + "/KWH1_whole_halo_of_the_soft_clock"; MY = REPO + "/_external_data/clr1_between"; sys.path.insert(0, KD)
import numpy as np, kwh1_lib as KL; OWN = KL.STORE; KL.STORE = MY; import kwh1_table as K; L = []; P = lambda s="": (print(s, flush=True), L.append(s))
G = 4.300917e-6; A0 = {"canonical": 2888.307771, "alt": 3490.54384}; MU = (2., 3.5, 5., 6.3, 8., 10., 16.); MID = np.array([10.5, 10.85, 11.1, 11.35]); D_ = REPO + "/real_research/data"; SP = {}; GA = []; NM_ = int((K.MT < 1).sum()); LMT = np.log(K.MT[:NM_]); SEV = sys.argv[1:] == ["seven"]; TAIL = "_seven" if SEV else ""; S7 = json.load(open(H + "/addendum2_seven.json")) if SEV else None; MU = (7.,) if SEV else MU
for line in open(D_ + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; SP[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Q=v[16])
    except ValueError: pass
for n, q in SP.items():
    f = f"{D_}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, comments="#", ndmin=2); a = a[a[:, 1] > 0][-1]; gb = (a[3] * abs(a[3]) + .5 * a[4] ** 2 + .7 * a[5] ** 2) / a[0]; GA.append(((.5 * q["L"] + 1.33 * q["HI"]) * 1e9, a[0], a[1] ** 2 / a[0], max(gb, 1e-3)))
GA = np.array(GA); M, R, go, gb = GA.T; LT = json.load(open(KD + "/kwh1_light_real.json"))["rows"]["main"]; T = {}; prof = {}
def pull(th, i, j, r):
    """this halo's pull at r (in r_M) over the law's; the enclosed mass is held beyond the end of all charge"""
    if (th, i, j) not in prof:
        o = T[th][i, j]; a, _ = K.halo(o[4], K.MT[i], th); k = a[:, 0] <= o[1] * 1.0001; prof[th, i, j] = np.log(a[k, 0]), a[k, 1]
    lr, m = prof[th, i, j]; return float(np.interp(math.log(r), lr, m) / K.lawM(r))
def errs(d, s):
    """root of the added chi-square over the plain law"""
    c2 = lambda y: (lambda w, c0: ((y - c0) ** 2).sum() * w + c0 ** 2 / .06 ** 2)(1 / sd ** 2, y.sum() / sd ** 2 / (len(y) / sd ** 2 + 1 / .06 ** 2)); sd = d.std(); x = c2(d - np.log10(s)) - c2(d); return math.sqrt(max(x, 0))
P("rotation curves of %d SPARC galaxies against the clock that is soft where it is held; theta 0.4 to 0.1 lies between the two candidates\ncolumns: measured beyond the core with the halo light asks for, with the largest core allowed (per cent; line 5) | errors with the halo light asks for, with the kindest halo for each galaxy | middle and lowest pull over the law's at the last point" % len(GA)); OUT = {}
for f in ("canonical", "alt"):
    gl = gb / 2 + np.sqrt(gb ** 2 / 4 + gb * A0[f]); d = np.log10(go / gl); rM = np.sqrt(G * M / A0[f]); P(f"\n{f}: the plain law at the last points, mean {d.mean():+.3f} +- {d.std() / len(d) ** .5:.3f} dex, scatter {d.std():.3f}")
    for th in sorted({float(k.split("|")[1]) for k in S7}, reverse=True) if SEV else (.8, .95, .5, .4, .25, .1):
        if th not in T: T[th] = np.array([np.load("%s/w_%g_%03d.npz" % (OWN if th in (.8, .95, .5) else MY, th, i))["o"] for i in range(NM_)])
        F = json.load(open(MY + "/light_%g.json" % th))["fits"] if th < .5 and not SEV else None
        for mu in MU:
            v = S7["%s|%g|7" % (f, th)]["fit"] if SEV else F["%s|%g" % (f, mu)] if F else LT[f]["W"]["%g|%g" % (mu, th)]; lb = MID + np.log10(v["N"]); lx = np.log(np.array(v["X"])); X = np.exp(np.interp(np.log10(M), lb, lx)); s, best, bc, bl = [], [], [], []
            for m_, r_, x_, rm in zip(M, R, X, rM):
                i = int(np.argmin(abs(LMT - np.log(np.clip(mu / 1e3 * rm, K.MT[0], K.MT[NM_ - 1]))))); o = T[th][i]; k = np.flatnonzero(np.isfinite(o[:, 1])); j = k[np.argmin(abs(np.log(o[k, 6] / x_)))]; s.append(pull(th, i, j, r_ / rm)); bc.append(r_ > o[j, 2] * rm); bl.append(r_ > np.nanmax(o[:, 2]) * rm)
                w = dict.fromkeys(k[np.r_[True, np.diff(o[k, 6]) != 0]]); best.append([pull(th, i, q, r_ / rm) for q in {int(j), *map(int, w)}])
            s = np.array(s); b = np.array([min(q, key=lambda z: abs(math.log(max(z, 1e-3)))) for q in best]); e = errs(d, s), errs(d, b); OUT["%s|%g|%g" % (f, th, mu)] = dict(beyond=float(np.mean(bc)), beyond_largest=float(np.mean(bl)), light=e[0], kind=e[1])
            P(f"  theta {th:g}, {mu:4g} per Mpc: {100 * np.mean(bc):5.1f}, {100 * np.mean(bl):5.1f} | {e[0]:5.1f}, {e[1]:5.1f} | {np.median(s):.2f}, {s.min():.2f}")
json.dump(OUT, open(H + "/addendum2_rotation%s.json" % TAIL, "w"), indent=0); P("\nCLR1 addendum 2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/addendum2_rotation%s.out" % TAIL, "w").write("\n".join(L) + "\n")

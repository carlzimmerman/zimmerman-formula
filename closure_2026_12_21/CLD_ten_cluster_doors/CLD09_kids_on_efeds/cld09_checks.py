#!/usr/bin/env python3
"""CLD09 step 3: checks that need the single sources (scratch cut-out). Writes cld09_checks.json.   python3 -I cld09_checks.py      about 2 minutes
 route2    one amplitude fitted to all single sources at 0.67 to 3 Mpc, no radial bins: every source is predicted with the calibrated n(z) and shear bias of its own tomographic bin; own random points (seed 31)
 closure   the HSC prediction put on noise-free sources, run through the record's estimator, the calibration factor and the matched filter
 trials    the real sources with their shapes turned by random angles, plus that signal at full strength or 0.21 dex less; each trial is graded by the plan's rule, with both calibration errors drawn at random
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import sys, time; sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else "."); from cld09_lib import *; sys.path.pop(0)
T0 = time.time(); src = open(os.path.join(HERE, "cld09_templates.py")).read(); a_ = sys.argv; sys.argv = ["x", "hsc"]; ns = {"__file__": os.path.join(HERE, "cld09_templates.py"), "__name__": "tpl"}; exec(compile(src[:src.index('if part == "hsc":')], "tpl", "exec"), ns); sys.argv = a_; nfw, bwl, GH, GW = ns["nfw"], ns["bwl"], ns["GH"], ns["GW"]
S = Sources("LEGACY"); cal = kids_cal(); CL = [c for c in clusters() if not c["star"] and .05 <= c["z"] <= .5 and 128.3 < c["ra"] < 142 and -2.2 < c["dec"] < 3.2]; CL = [c for c in CL if bool(S.covered(c["ra"], c["dec"])) and area(S, c["ra"], c["dec"], c["z"])[8] >= .5]; N = len(CL); lM = np.array([c["lM"] for c in CL]); z = np.array([c["z"] for c in CL])
CAL = json.load(open(os.path.join(LSC, "lsc1_calib.json"))); fz = np.interp(z, CAL["zl"], CAL["LEGACY"]["bin"]); Rg = np.logspace(np.log10(.1), np.log10(3.3), 60)
def model(c):       # Delta Sigma and Sigma on a radial grid, averaged over the mass scatter
    M = 10 ** c["lM"]; ln = math.log(M * float(bwl(M, c["z"]))); s = math.hypot(c["elM"] * math.log(10), .238); o = [nfw(math.exp(ln + s * t), c["z"], Rg) for t in GH[0]]; return sum(u * q[0] for u, q in zip(GW, o)), sum(u * q[1] for u, q in zip(GW, o))
MOD = [model(c) for c in CL]; SUB = np.array([np.linspace(EDGES[b], EDGES[b + 1], 9) for b in range(8)])
def geom(ra, de, zl):
    Dl = float(FLAT(zl)) / (1 + zl); ii = S.near(ra, de, math.degrees(3. / Dl) * 1.02); zs = S.c["zb"][ii].astype(float); k = zs > zl + .2; ii, zs = ii[k], zs[k]; dra = np.radians(S.c["ra"][ii] - ra) * math.cos(math.radians(de)); dde = np.radians(S.c["dec"][ii] - de); R = np.hypot(dra, dde) * Dl; k = (R >= .15) & (R < 3.); ph = np.arctan2(dde, dra)[k]; return ii[k], zs[k], R[k], np.cos(2 * ph), np.sin(2 * ph), Dl
def shear(i, zs, R, Dl): c = cal(CL[i]["z"], zs, Dl) * KG_PC2; d, s = (np.exp(np.interp(np.log(R), np.log(Rg), np.log(v))) for v in MOD[i]); return c * d / (1 - c * s)      # tangential shear a source would show, its bin's shear bias in
rng = np.random.default_rng(31); ci, cj = np.where(S.cov); PT = []
for i, c in enumerate(CL):
    PT.append((i, -1, c["ra"], c["dec"])); n = 0
    while n < 6:
        q = rng.integers(len(ci)); p = (S.gx[ci[q]] + S.CELL * rng.random(), S.gy[cj[q]] + S.CELL * rng.random())
        if area(S, *p, c["z"])[8] >= .5: PT.append((i, n) + p); n += 1
# concatenated per-source arrays for clusters and randoms
I_, J_, IDX, BB, C2, S2, WI, WII, WG, GP, LKT = [], [], [], [], [], [], [], [], [], [], []; w_all = S.c["w"].astype(float)
for i, j, ra, de in PT:
    ii, zs, R, c2, s2, Dl = geom(ra, de, CL[i]["z"]); g = shear(i, zs, R, Dl); a, b = float(FLAT(CL[i]["z"])), FLAT(zs); isc = 4 * np.pi * G / C ** 2 * Dl * MPC * (b - a) / b; bn = np.digitize(R, EDGES) - 1; w = w_all[ii]
    I_.append(np.full(len(ii), i)); J_.append(np.full(len(ii), j)); IDX.append(ii); BB.append(bn); C2.append(c2); S2.append(s2); WI.append(w * isc); WII.append(w * isc ** 2); WG.append(w * g); GP.append(g); LKT.append(-(S.l1[ii] * c2 - S.l2[ii] * s2))
I_, J_, IDX, BB, C2, S2, WI, WII, WG, GP, LKT = (np.concatenate(v) for v in (I_, J_, IDX, BB, C2, S2, WI, WII, WG, GP, LKT)); e1, e2 = S.c["e1"].astype(float), S.c["e2"].astype(float); ET = -(e1[IDX] * C2 - e2[IDX] * S2); cl = J_ < 0; out = {}; print(f"{N} clusters, {len(PT)} points, {len(IDX)} source pairs [{time.time() - T0:.0f} s]", flush=True)
# ---------------- second route: unbinned
use = BB >= 4; num = np.bincount(I_[cl & use], (WG * (ET - LKT))[cl & use], N); den = np.bincount(I_[cl & use], (WG * GP)[cl & use], N); rn, rd = np.bincount(I_[~cl & use], (WG * (ET - LKT))[~cl & use], N), np.bincount(I_[~cl & use], (WG * GP)[~cl & use], N); num2 = num - rn * den / rd; m = np.random.default_rng(5).multinomial(N, np.ones(N) / N, 3000)
A = num2.sum() / den.sum(); dr = (m @ num2) / (m @ den); out["route2"] = dict(r_norand=math.log10(num.sum() / den.sum()), A=float(A), r=math.log10(A), s=float(np.std(dr) / A / math.log(10)), light=float(num2[lM < 14].sum() / den[lM < 14].sum()), heavy=float(num2[lM >= 14].sum() / den[lM >= 14].sum()))
# ---------------- closure through the record's own estimator function, one cluster at a time
b1, b2 = np.zeros(S.n), np.zeros(S.n); T_, D_, V_ = [], [], []
for i, c in enumerate(CL): k = cl & (I_ == i); b1[IDX[k]], b2[IDX[k]] = -(GP * C2)[k], (GP * S2)[k]; o = esd(S, c["ra"], c["dec"], c["z"], ("flat",), e=(b1, b2))["flat"]; b1[IDX[k]] = b2[IDX[k]] = 0; r = esd(S, c["ra"], c["dec"], c["z"], ("flat",))["flat"]; T_.append(o["t"].sum(0)); D_.append(o["den"].sum(0)); V_.append(r["var"].sum(0))
SIG, DEN, W = np.array(T_), np.array(D_), 1 / err(np.array(V_), np.array(D_)) ** 2; F = np.array([(np.exp(np.interp(np.log(SUB), np.log(Rg), np.log(d))) * SUB).sum(1) / SUB.sum(1) for d, s in MOD])
LZ = np.load(os.path.join(HERE, "cld09_sums.npz")); nm = [str(x) for x in LZ["name"]]; F = LZ["H|base"][[nm.index(c["name"]) for c in CL]].astype(float); b = [4, 5, 6, 7]       # the graded template, reduced shear in
def grade(D, k): return float((W * D * F)[k][:, b].sum() / (W * F * F)[k][:, b].sum())
D0 = ds(SIG, DEN) * fz[:, None]; al = np.ones(N, bool); out["closure"], out["closure_light"], out["closure_heavy"] = grade(D0, al), grade(D0, lM < 14), grade(D0, lM >= 14); print(f"route 2 done (printed by cld09.py, not here); closure {out['closure']:.4f} {out['closure_light']:.4f} {out['closure_heavy']:.4f} [{time.time() - T0:.0f} s]", flush=True)
# ---------------- trials
NT = 100; rng = np.random.default_rng(77); key = np.where(cl, I_ * 8 + BB, N * 8 + (I_ * 6 + np.maximum(J_, 0)) * 8 + BB); nk = N * 8 + N * 48; DR = np.bincount(key, WII, nk)[N * 8:].reshape(N, 6, 8); wd = dict(low=[], full=[]); rs = dict(low=[], full=[])
def word(r, s): return "C" if abs(r) <= .10 and (r + .21) / s >= 2 else "L" if r <= -.10 and r / s <= -2 else "H" if r >= .10 and r / s >= 2 else "N"
for t in range(NT):
    al_ = rng.random(S.n) * 2 * np.pi; ca, sa = np.cos(al_), np.sin(al_); r1, r2 = e1 * ca - e2 * sa, e1 * sa + e2 * ca; q = np.bincount(key, WI * -(r1[IDX] * C2 - r2[IDX] * S2), nk); n, nr = q[:N * 8].reshape(N, 8), q[N * 8:].reshape(N, 6, 8); rn = ds(nr, DR).mean(1); mm = rng.multinomial(N, np.ones(N) / N, 300); off = rng.normal(0, math.hypot(.034, .010))
    for lab, d in (("low", -.21), ("full", 0.)):
        D = (ds(n + SIG * 10 ** d, DEN) - rn) * fz[:, None]; x, y = (W * D * F)[:, b].sum(1), (W * F * F)[:, b].sum(1); A = x.sum() / y.sum(); s = math.sqrt((np.std((mm @ x) / (mm @ y)) / A / math.log(10)) ** 2 + .034 ** 2 + .010 ** 2); r = math.log10(A) + off; wd[lab].append(word(r, s)); rs[lab].append(r)
out["trials"] = dict(n=NT, lower=wd["low"].count("L") / NT, confirm=wd["full"].count("C") / NT, mean_low=float(np.mean(rs["low"])), sd_low=float(np.std(rs["low"])), mean=float(np.mean(rs["full"])), sd=float(np.std(rs["full"])), words_low={k: wd["low"].count(k) for k in "CLHN"}, words_full={k: wd["full"].count(k) for k in "CLHN"})
print(out["trials"], f"[{time.time() - T0:.0f} s]"); json.dump(out, open(os.path.join(HERE, "cld09_checks.json"), "w"), indent=1)

"""Independent review of TNG1: own code from the raw tables, nothing imported from the lane.
Asks: are units and matching right; is the centre's core velocity motion or noise; what would noise do to t; does the sky it is read against (UM) have centres that move alike?
  OMP_NUM_THREADS=1 python3 -W ignore -B review_speeds.py   -> review_speeds.out
Information only; adopts nothing."""
import os, numpy as np
from scipy.integrate import quad
from scipy.spatial import cKDTree
ME = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.abspath(ME + "/../../../_external_data"); OUT = []
def say(*a): s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
F = lambda v, d=3: " ".join(f"{x:.{d}f}" for x in np.atleast_1d(v))
G, h, Om, L = 4.30091727e-6, .6774, .3089, 205000.; EDG = np.array([.08, .2, .35, .6, 1.]); TT = np.linspace(-1, 3, 801)
E = lambda a: np.sqrt(Om / a ** 3 + 1 - Om); wrap = lambda D: D - L * np.round(D / L); mu = lambda x: np.log(1 + x) - x / (1 + x)
MPC = 3.0856776e19                                                                                    # km
def step(z1, z2): return quad(lambda a: 1 / (a * a * (100 * h / MPC) * E(a)), 1 / (1 + z1), 1 / (1 + z2))[0] / (MPC / 1e3) * h      # comoving kpc/h per km/s peculiar
def table(n):
    d = np.load(f"{EXT}/tng1/TNG300-1_{n}.npy"); d = d[d["Subhalo_Flag"].astype(bool)]; c = lambda q: d[q].astype(float)
    return dict(id=d["Subhalo_id"].astype(np.int64), first=d["Group_FirstSub"].astype(np.int64), X=np.column_stack([c("Subhalo_Pos_" + k) for k in "xyz"]) % L, V=np.column_stack([c("Subhalo_Vel_" + k) for k in "xyz"]), ms=c("Subhalo_MassInRadType_stars") * 1e10 / h, dm=c("Subhalo_MassType_dm") * 1e10 / h, M2=c("Group_M_Crit200") * 1e10 / h, M5=c("Group_M_Crit500") * 1e10 / h, R2=c("Group_R_Crit200"), R5=c("Group_R_Crit500"))
ALL = np.load(EXT + "/lhl1/um_cen.npz")["all_"]; UV, TV = (250 / .678) ** 3, (205 / h) ** 3
def rank(ms): o = np.argsort(-ms); y = np.empty(len(ms)); y[o] = np.interp((np.arange(len(ms)) + 1) * UV / TV, np.arange(len(ALL)) + 1, ALL, right=0); return y
CC = np.geomspace(.5, 60, 4000)
def vcirc2(r, R, R5, M2, M5, st):
    st = np.minimum(st, .5 * M5); want = np.clip((M5 - st) / (M2 - st), .3, .95); q = R5 / R; qg = np.linspace(q.min(), q.max(), 60); c = np.empty(len(r)); k = np.abs(q[:, None] - qg).argmin(1)
    for i in np.unique(k): w = k == i; c[w] = np.interp(want[w], (mu(CC * qg[i]) / mu(CC)), CC)
    return G * (st + (M2 - st) * mu(c * r / R) / mu(c)) / r
u = np.load(EXT + "/lhl1/um_sat.npz"); U = {k: u[k] for k in u.files}
TAB = np.array([[.73 / .46, .80 / .48, .74 / .63, .78 / 1.06, .93 / 1.22], [.84 / .49, .83 / .47, .74 / .54, .68 / .78, .69 / .92], [.91 / .49, .86 / .50, .74 / .49, .67 / .49, .62 / .66]])
up = TAB[np.digitize(U["lM"], [12.7, 13.2]), np.digitize(U["xv"], [.15, .3, .5, .75])] - 1; QN = np.array([.32, .55, .75, .92, 1.])[np.digitize(U["d"], [60, 100, 150, 250])]
def cl(x, d, ls, lh): return (d > 40) & (x >= .08) & (x < 1) & (ls >= 10.6) & (abs(ls - lh) <= .5)
def um(extra=None, sel=None):
    k = cl(U["x"], U["d"], U["ls"], U["lh"]); k = k if sel is None else k & sel; b = np.digitize(U["x"][k], EDG) - 1; o = U["orp"][k]; w = np.where(o, QN[k], 1.); f = np.where(o, up[k], 0.); s = U["u2"][k]; n = np.bincount(b, w, 4)
    return .5 * np.log(np.array([[np.sum((w * s * (1 + t * f) ** 2)[b == j]) / n[j] + (0 if extra is None else extra[j]) for t in TT] for j in range(4)]))
def fit(y, e, M):
    w = 1 / e ** 2; D = y[:, None] - M; K = (w[:, None] * D).sum(0) / (w.sum() + 400); c = (w[:, None] * (D - K) ** 2).sum(0) + 400 * K ** 2; i = c.argmin(); return TT[i], np.exp(K[i]), c[i]
def groups(A): s = np.argsort(A["id"]); p = np.clip(np.searchsorted(A["id"][s], A["first"]), 0, len(s) - 1); return np.where(A["id"][s[p]] == A["first"], s[p], -1)
def build(n1, n2, z1, z2):
    A, B = table(n1), table(n2); T = step(z1, z2); g = groups(A); lm = rank(A["ms"]); q, j = cKDTree(B["X"], boxsize=L).query((A["X"] + A["V"] * T) % L, 6); ok = (q < 150 * h) & (abs(np.log10(np.maximum(B["ms"][j], 1) / A["ms"][:, None])) < .3); m = np.where(ok.any(1), j[np.arange(len(j)), ok.argmax(1)], -1); core = np.where(m[:, None] >= 0, wrap(B["X"][m] - A["X"]) / T, np.nan); return A, B, T, g, lm, m, core
rng = np.random.default_rng(3); MP = um(); iq = lambda v: 1.4826 * np.median(abs(v - np.median(v))) if len(v) > 5 else np.nan; rms = lambda v: np.sqrt((v ** 2).mean()) if len(v) > 5 else np.nan
for tag, n1, n2, z1, z2 in (("84-85", 84, 85, .1973, .1804), ("78-79", 78, 79, .2977, .2733)):
    A, B, T, g, lm, m, core = build(n1, n2, z1, z2); cen = A["id"] == A["first"]; f = m >= 0; lst = .5 * (A["V"] + B["V"][m]); a = 1 / (1 + z1); M2p = np.maximum(A["M2"], 1); R2p = np.maximum(A["R2"], 1e-3) * a / h; V200 = np.sqrt(G * M2p / R2p); big = A["M2"] > 1e12
    say(f"\n=== outputs {tag}: 1 km/s over the interval = {T:.4f} comoving kpc/h; density inside r200c over 200 critical {np.median((A['M2'] / (4 / 3 * np.pi * R2p ** 3))[big]) / (200 * 3 * (h / 10 * E(a)) ** 2 / (8 * np.pi * G)):.4f}")
    dist = np.full(len(lm), 9.); w = (g >= 0) & (A["R2"] > 0); dist[w] = np.sqrt((wrap(A["X"][w] - A["X"][g[w]]) ** 2).sum(1)) / A["R2"][w]
    sat = ~cen & f & (g >= 0) & (lm > 9.95); x, y = lst[sat], core[sat]; say(f"1. units: satellites, core's way against the mean listed velocity, slope of each component {F([(x[:, i] * y[:, i]).sum() / (x[:, i] ** 2).sum() for i in range(3)], 4)}")
    d1 = core - lst; say("2. (core's way less listed velocity), one direction: robust / rms")
    for nm, k in (("satellites 0.6 to 1.5 r200c, star mass above 10.6", sat & (dist > .6) & (dist < 1.5) & (lm > 10.6)), ("satellites 0.2 to 0.6", sat & (dist > .2) & (dist < .6) & (lm > 10.6)), ("satellites 0.08 to 0.2", sat & (dist > .08) & (dist < .2) & (lm > 10.6))): say(f"   {nm:52s} {iq(d1[k].ravel()):.0f} / {rms(d1[k].ravel()):.0f} km/s (n {k.sum()})")
    heavy = np.zeros(len(lm)); k = ~cen & (g >= 0); np.maximum.at(heavy, g[k], A["ms"][k] + A["dm"][k]); tot = A["ms"] + A["dm"]; dphys = dist * R2p; P0 = ~cen & (g >= 0) & (A["M2"] > 0) & cl(dist, dphys, lm, lm[g]); hostP = np.zeros(len(lm), bool); hostP[g[P0]] = True; lM = np.log10(M2p)
    for lo, hi in ((12.3, 12.7), (12.7, 13.2), (13.2, 13.8), (13.8, 15.5)):
        r = cen & f & (lM >= lo) & (lM < hi); v = lambda q: (d1[q] / V200[q][:, None]).ravel(); q0, q1, q2 = r & (heavy == 0), r & (heavy < .01 * tot), r & hostP; say(f"   centres, log M200 {lo}-{hi}, over V200 ({np.median(V200[r]):.0f} km/s): no other galaxy of the table in the group {iq(v(q0)):.3f} / {rms(v(q0)):.3f} (n {q0.sum()}); heaviest other below 1 per cent {iq(v(q1)):.3f} / {rms(v(q1)):.3f} (n {q1.sum()}); hosts of class P {iq(v(q2)):.3f} / {rms(v(q2)):.3f} (n {q2.sum()})")
    i = np.flatnonzero(~cen & f & (g >= 0) & (A["M2"] > 0) & (A["M5"] > 0) & (lm >= 10.6)); i = i[f[g[i]] & (abs(lm[i] - lm[g[i]]) <= .5) & (lm[g[i]] >= 10.6)]; j = g[i]
    def both(vs, vc, sel=None, M=MP, ways=(0, 1)):
        ii = np.arange(len(i)) if sel is None else np.flatnonzero(sel); X_, S_, I_ = [], [], []
        for at in ways:
            p, c = i[ii], j[ii]; aa = 1 / (1 + (z1, z2)[at]); D = wrap(A["X"][p] - A["X"][c] if at == 0 else B["X"][m[p]] - B["X"][m[c]]) * aa / h; r = np.sqrt((D ** 2).sum(1)); v = vs[at][ii] - vc[ii] + .1 * h * E(aa) * D; x = r / R2p[p]; k = (r > 40) & (x >= .08) & (x < 1); X_.append(x[k]); I_.append(ii[k]); S_.append((v ** 2).sum(1)[k] / 3 / vcirc2(r[k], R2p[p][k], A["R5"][p][k] * a / h, A["M2"][p][k], A["M5"][p][k], A["ms"][c][k]))
        x, s2 = np.concatenate(X_), np.concatenate(S_); b = np.digitize(x, EDG) - 1; n = np.bincount(b, minlength=4); y = .5 * np.log(np.bincount(b, s2, 4) / n); e = np.maximum(np.array([.012, .0135, .0107, .0096]) * np.sqrt(np.array([1094, 1780, 2836, 3310]) / n), 1e-3); return y, e, n / len(ways), fit(y, e, M), x, np.concatenate(I_), s2
    vl, vb, vc = (A["V"][i], B["V"][m[i]]), (core[i], core[i]), core[j]; show = lambda nm, z: say(f"   {nm:72s} s {F(np.exp(z[0]))}  t {z[3][0]:.2f} (factor {z[3][1]:.3f}, chi-square {z[3][2]:.1f}; n {z[2].sum():.0f})")
    say("3. class P, own code (errors by bin: the lane's rooms, scaled by numbers; UM at t 0 " + F(np.exp(MP[:, 200])) + ", at t 1 " + F(np.exp(MP[:, 400])) + ")"); main = both(vl, vc); show("listed satellites, core of the centre (the lane's mend)", main); show("way of the separation alone over the time (no listed velocity at all)", both(vb, vc)); show("the listed velocity of the centre", both(vl, lst[j])); show("mended, satellites at the first output alone", both(vl, vc, ways=(0,))); show("mended, satellites at the second output alone", both(vl, vc, ways=(1,)))
    lsi, lhj = lm[i], lm[j]; us = U["ls"] < U["lh"]; show("satellites with fewer stars than their centre, both sides", both(vl, vc, lsi < lhj, um(sel=us))); show("satellites with more stars than their centre, both sides", both(vl, vc, lsi >= lhj, um(sel=~us)))
    b = np.digitize(main[4], EDG) - 1; ku = cl(U["x"], U["d"], U["ls"], U["lh"]); bu = np.digitize(U["x"], EDG) - 1; say("   share of satellites with more stars than their centre, by bin: TNG " + F([(lsi >= lhj)[main[5]][b == q].mean() for q in range(4)], 2) + "; UM " + F([np.average((~us)[ku & (bu == q)], weights=np.where(U["orp"], QN, 1.)[ku & (bu == q)]) for q in range(4)], 2))
    bad = B["id"][m[j]] != B["first"][m[j]]; show(f"without centres no longer first at the second output (share {bad.mean():.3f})", both(vl, vc, ~bad))
    say("4. noise added on purpose to the centre's velocity, one direction, and the t that is read (mean of 4)")
    for sv, km in ((0, 10), (0, 20), (0, 40), (.05, 0), (.10, 0), (.15, 0)): rr = [both(vl, vc + rng.normal(size=vc.shape) * np.hypot(sv * V200[j], km)[:, None])[3][0] for _ in range(4)]; say(f"   {sv:.2f} V200, {km:2d} km/s: t {np.mean(rr):.2f} (change {np.mean(rr) - main[3][0]:+.2f})")
    for w_ in (.9, .75, .5): show(f"centre's own motion against its halo times {w_}", both(vl, lst[j] + w_ * (core[j] - lst[j])))
say("\n=== 5. a centre against the mean of its satellites (scatter of the mean taken off), one direction over V200, the same estimator in all; satellites above 9.95, 40 kpc to r200c, 4 and more")
def slosh(nm, gid, dv, v200, lM, hp, only=True):
    s = np.argsort(gid, kind="stable"); gid, dv, v200, lM, hp = gid[s], dv[s], v200[s], lM[s], hp[s]; q, st, n = np.unique(gid, return_index=True, return_counts=True); m1 = np.add.reduceat(dv, st) / n[:, None]; m2 = np.add.reduceat(dv ** 2, st) / n[:, None]; var = (m2 - m1 ** 2) * (n / np.maximum(n - 1, 1))[:, None]; c2 = (m1 ** 2 - var / n[:, None]).sum(1) / 3 / v200[st] ** 2; sg = var.sum(1) / 3 / v200[st] ** 2; any_ = np.logical_or.reduceat(hp, st) if only else np.ones(len(st), bool); r = []
    for lo, hi in ((12.7, 13.2), (13.2, 13.8), (13.8, 15.5)): k = (n >= 4) & any_ & (lM[st] >= lo) & (lM[st] < hi); v = c2[k].mean(); e = c2[k].std() / np.sqrt(max(k.sum(), 1)); r.append(f"{lo}-{hi}: {np.sqrt(max(v, 0)):.3f} ({np.sqrt(max(v - e, 0)):.3f}-{np.sqrt(max(v + e, 0)):.3f}), satellites {np.sqrt(sg[k].mean()):.3f}, n {k.sum()}")
    say(f"   {nm:44s} " + " | ".join(r))
A, B, T, g, lm, m, core = build(84, 85, .1973, .1804); a = 1 / 1.1973; cen = A["id"] == A["first"]; r = np.sqrt((wrap(A["X"] - A["X"][g]) ** 2).sum(1)) * a / h; R = A["R2"] * a / h; i = np.flatnonzero(~cen & (g >= 0) & (m[g] >= 0) & (lm >= 9.95) & (lm[g] >= 10.6) & (r < R) & (r > 40) & (A["M2"] > 0)); j = g[i]; V2 = np.sqrt(G * A["M2"][i] / R[i]); hpT = (lm[i] >= 10.6) & (abs(lm[i] - lm[j]) <= .5); lMT = np.log10(A["M2"][i]); SETS = [("TNG300, core's way of the centre", j, A["V"][i] - core[j], V2, lMT, hpT), ("TNG300, its listed velocity (whole halo)", j, A["V"][i] - A["V"][j], V2, lMT, hpT)]
z = np.load(EXT + "/ktp1/sc/simbase.npz"); gu = {q: z[q] for q in ("P", "V")}; hh = U["host"].astype(int); q, ii = cKDTree(gu["P"].astype(float) % 250, boxsize=250).query(U["P"].astype(float) % 250); k = (U["ls"] >= 9.95) & (U["x"] < 1) & (U["d"] > 40); lMu = np.log10(U["M2"]); v2 = np.sqrt(G * U["M2"] / (U["d"] / U["x"])); hp = (U["ls"] >= 10.6) & (abs(U["ls"] - U["lh"]) <= .5); dv = (gu["V"][ii].astype(float) - gu["V"][hh]); k2 = k & ~U["orp"]; SETS += [("UM, all satellites", hh[k], dv[k], v2[k], lMu[k], hp[k]), ("UM, only satellites that have a halo", hh[k2], dv[k2], v2[k2], lMu[k2], hp[k2])]
import h5py; fl = h5py.File(EXT + "/simba_m100n1024_s50_caesar/m100n1024_140.hdf5", "r"); gd, hd = fl["galaxy_data"], fl["halo_data/dicts"]; at = fl["simulation_attributes"].attrs; aS, bx = float(at["scale_factor"]), float(at["boxsize"]); ms = gd["dicts/masses.stellar"][:].astype(float); X, V, p, c = gd["pos"][:].astype(float), gd["vel"][:].astype(float), gd["parent_halo_index"][:], gd["central"][:].astype(bool); o = np.argsort(-ms); lS = np.zeros(len(ms)); lS[o] = np.interp((np.arange(len(ms)) + 1) * UV / (bx / 1e3) ** 3, np.arange(len(ALL)) + 1, ALL, right=0); M2, R2 = hd["virial_quantities.m200c"][:].astype(float), hd["virial_quantities.r200c"][:].astype(float) * aS; cr = np.full(len(M2), -1); w = np.flatnonzero(c & (p >= 0)); cr[p[w]] = w; H = np.where(p >= 0, cr[np.maximum(p, 0)], -1); D = X - X[H]; D -= bx * np.round(D / bx); r = np.sqrt((D ** 2).sum(1)) * aS; i = np.flatnonzero(~c & (H >= 0) & (lS >= 9.95) & (lS[H] >= 10.6) & (r > 40) & (r < R2[np.maximum(p, 0)])); hp = (lS[i] >= 10.6) & (abs(lS[i] - lS[H[i]]) <= .5); SETS.append(("Simba, velocity of the central galaxy", H[i], V[i] - V[H[i]], np.sqrt(G * M2[p[i]] / R2[p[i]]), np.log10(M2[p[i]]), hp))
say(f"   (UM satellites found again in its table, largest distance {q.max():.1e})\n   groups that hold a class P satellite"); [slosh(*s) for s in SETS]; say("   all such groups"); [slosh(*s, only=False) for s in SETS]
open(ME + "/review_speeds.out", "w").write("\n".join(OUT) + "\n")

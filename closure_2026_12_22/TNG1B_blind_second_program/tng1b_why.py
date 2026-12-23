"""TNG1B, after the reading, no vote: why is TNG slower than UM even in the outer bin (check (d))? Units; how the centre's velocity is defined; which satellites.
  python3 -W ignore -B tng1b_why.py      -> tng1b_why.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from tng1b_core import *
from scipy.spatial import cKDTree
LG = []
def P(s=""): print(s, flush=True); LG.append(s)
h, om = .6774, .3089; b0 = np.load(EXT + "/ktp1/sc/simbase.npz")
def rms(f):
    x = np.load(f"{EXT}/tng1/{f}.npy"); x = x[x["Subhalo_Flag"]]; q = x["Subhalo_id"] == x["Group_FirstSub"]; w = np.stack([x["Subhalo_Vel_" + i] for i in "xyz"], 1).astype(float); return f"centres {math.sqrt((w[q] ** 2).mean()):.0f}, others {math.sqrt((w[~q] ** 2).mean()):.0f}"
z = np.load(EXT + "/tng1/TNG300-1_84.npy"); c = z["Subhalo_id"] == z["Group_FirstSub"]; a = 1 / 1.1973; M, R = z["Group_M_Crit200"][c] * 1e10 / h, z["Group_R_Crit200"][c] * a / h
P(f"units: mean density inside r200c over critical, TNG {np.median(M / (4 / 3 * math.pi * R ** 3) / crit(h, om, a)):.1f} (should be 200)")
P("units: root mean square speed in the box, one direction, km/s: TNG300 z 0.2 " + rms("TNG300-1_84") + "; z 0 " + rms("TNG300-1_99") + f"; UM z 0.19 centres {math.sqrt((b0['V'][b0['cen']].astype(float) ** 2).mean()):.0f}, others {math.sqrt((b0['V'][~b0['cen']].astype(float) ** 2).mean()):.0f}")
U = um(); V0, P0 = b0["V"].astype(float), b0["P"].astype(float); _, i = cKDTree(P0).query(U["P"] * UB); hs = U["host"]; D = P0[i] - P0[hs]; D -= UB * np.round(D / UB); D *= 1e3 * UA / UH; U["w"] = (V0[i] - V0[hs] + hub(UH, UOM, UA) * D) / np.sqrt(G * 10 ** U["lM"] / (U["d"] / U["x"]))[:, None]; assert np.allclose((U["w"] ** 2).sum(1) / 3, U["vv"], rtol=1e-3)
T3, SI, EA = tng("TNG300-1_84"), simba(500), eagle()
P("\nhow fast do the centres move? Spread in one direction over V200 of class A satellites, hosts with at least 5: about the centre | about the satellites' own mean (times N/(N-1)) | the centre's own motion that this leaves")
for nm, T, ok in (("UM, main q left out: all", U, cls(U, "A")), ("UM, others only", U, cls(U, "A") & ~U["lost"]), ("TNG300", T3, cls(T3, "A")), ("EAGLE", EA, cls(EA, "A")), ("Simba", SI, cls(SI, "A"))):
    for lo, hi in ((12.5, 13.7), (13.7, 15.5)):
        j = np.flatnonzero(ok & (T["lM"] >= lo) & (T["lM"] < hi)); u, inv, cnt = np.unique(T["host"][j], return_inverse=True, return_counts=True); g = cnt[inv] >= 5; j, inv = j[g], inv[g]; N = cnt[inv]
        m = np.stack([np.bincount(inv, T["w"][j, k], len(u)) for k in range(3)], 1) / cnt[:, None]; A = (T["w"][j] ** 2).mean(); B = ((T["w"][j] - m[inv]) ** 2 * (N / (N - 1))[:, None]).mean(); P(f"   {nm:26s} log M200 {lo} to {hi}: {math.sqrt(A):.3f} | {math.sqrt(B):.3f} | {'%.3f' % math.sqrt(A - B) if A > B else 'none'} ({len(np.unique(inv))} hosts, {len(j)} satellites)")
def free(T, c, w0, voters):
    """s by bin of class c without the centre's velocity: against the mean of at least 4 other satellites of the same host, their own scatter taken off; beside it the same galaxies against the centre"""
    k = cls(T, c); v = np.flatnonzero(voters); nh = int(T["host"].max()) + 1; n = np.bincount(T["host"][v], minlength=nh); S1 = np.stack([np.bincount(T["host"][v], T["w"][v, j], nh) for j in range(3)], 1); S2 = np.bincount(T["host"][v], (T["w"][v] ** 2).sum(1), nh)
    i = np.flatnonzero(k); me = voters[i]; H = T["host"][i]; m = n[H] - me; g = m >= 4; i, H, me, m = i[g], H[g], me[g], m[g]; s1 = S1[H] - T["w"][i] * me[:, None]; mean = s1 / m[:, None]; var = (S2[H] - (T["w"][i] ** 2).sum(1) * me - m * (mean ** 2).sum(1)) / (m - 1); q = ((T["w"][i] - mean) ** 2).sum(1) - var / m; f = T["u2"][i] / T["vv"][i] / 3; b = np.digitize(T["x"][i], EDGE) - 1; W = w0[i]; s = lambda y: np.sqrt(np.bincount(b, W * y, 4) / np.bincount(b, W, 4)); return s(q * f), s(T["u2"][i]), np.bincount(b, minlength=4)
P("\ns by bin with the centre's velocity left out (against the mean of at least 4 other satellites of the host): own mean | same galaxies against the centre")
w1 = np.where(U["lost"], qnum("main", U["d"]), 1.); r = {}
for c in "PAF":
    for nm, T, w0, vt in (("TNG300", T3, np.ones(len(T3["x"])), cls(T3, "A")), ("UM others only", U, ~U["lost"] * 1., cls(U, "A") & ~U["lost"]), ("UM main q, t 0", U, w1, cls(U, "A") & ~U["lost"])):
        x, y, n = free(T, c, w0, vt); r[nm] = (x, y); P(f"   class {c}, {nm:16s}: {f3(x)} | {f3(y)} (n {n.tolist()})")
    P(f"   class {c}, outer bin, TNG over UM (main q, t 0): without the centre {r['TNG300'][0][3] / r['UM main q, t 0'][0][3]:.3f}, against the centre {r['TNG300'][1][3] / r['UM main q, t 0'][1][3]:.3f}")
P("\nt read without the centre's velocity (satellites whose host has at least 4 other class A satellites; UM's lost ones moved to t before the mean of the others, which are never lost ones, is taken off), and the same galaxies against the centre")
def tfree(c, centre, T1=T3, need=4):
    TG = np.round(np.arange(-.5, 2.001, .05), 2)
    def sums(T, voters, w0, f):
        k = cls(T, c); v = np.flatnonzero(voters); nh = int(T["host"].max()) + 1; n = np.bincount(T["host"][v], minlength=nh); S1 = np.stack([np.bincount(T["host"][v], T["w"][v, j], nh) for j in range(3)], 1); S2 = np.bincount(T["host"][v], (T["w"][v] ** 2).sum(1), nh); i = np.flatnonzero(k); me = voters[i]; H = T["host"][i]; m = n[H] - me; g = m >= need; i, H, me, m = i[g], H[g], me[g], m[g]
        mean = (S1[H] - T["w"][i] * me[:, None]) / m[:, None]; var = (S2[H] - (T["w"][i] ** 2).sum(1) * me - m * (mean ** 2).sum(1)) / (m - 1); u = T["u2"][i] / T["vv"][i] / 3; b, rm = np.digitize(T["x"][i], EDGE) - 1, rooms(T["P"][i]); W = w0[i]; q = []
        for t in ([0.] if f is None else TG): y = T["w"][i] * (1. if f is None else (1 + t * f[i])[:, None]); q.append(cube(b, rm, W * u * ((y ** 2).sum(1) if centre else ((y - mean) ** 2).sum(1) - var / m)))
        return cube(b, rm, W), np.stack(q, -1)
    n, q = sums(T1, cls(T1, "A"), np.ones(len(T1["x"])), None); q = q[..., 0]; y, J = .5 * np.log(q.sum(1) / n.sum(1)), .5 * np.log(lno(q) / lno(n)); e = np.maximum(jk(J), 1 / np.sqrt(6 * n.sum(1))); N, Q = sums(U, cls(U, "A") & ~U["lost"], w1, np.where(U["lost"], factor(U), 0.)); m = .5 * np.log(Q.sum(1) / N.sum(1)[:, None]); mj = .5 * np.log((Q.sum(1, keepdims=True) - Q) / lno(N)[..., None]); t, K, X = best(y, m, e, .05, TG); ee = math.hypot(jk([best(J[:, i], m, e, .05, TG)[0] for i in range(27)]), jk([best(y, mj[:, i], e, .05, TG)[0] for i in range(27)])); j = int(np.abs(TG - t).argmin()); return f"t {t:.2f} +- {ee:.2f}, factor {math.exp(K):.3f}, chi-square {X:.1f}, outer bin TNG over UM {math.exp(y[3] - m[3, j]):.3f}"
for c in "PAF": P(f"   class {c}: without the centre {tfree(c, False)} | same galaxies against the centre {tfree(c, True)}")
P("   class P, hosts with at least 2 others: without the centre " + tfree("P", False, need=2) + "; at least 8: " + tfree("P", False, need=8)); P("   Simba, class A: without the centre " + tfree("A", False, SI) + " | same against the centre " + tfree("A", True, SI))
P("\nt if TNG's centres moved: b^2 V200^2 added to the mean square speed of every satellite")
for b in (0., .15, .21, .25, .30, .36):
    X = dict(T3, u2=T3["u2"] + b * b * T3["u2"] / T3["vv"]); q = {c: solve(X, U, c) for c in "PAF"}; p = q["P"]; j = int(np.abs(p["T"] - p["t"]).argmin()); P(f"   b {b:.2f}: " + "; ".join(f"class {c} t {q[c]['t']:.2f} +- {q[c]['err']:.2f}, factor {math.exp(q[c]['K']):.3f}, chi-square {q[c]['chi2']:.1f}" for c in "PAF") + f"; outer bin of P over UM {math.exp(p['y'][3] - p['m'][3, j]):.3f}")
P("\ns in the outer bin by star mass of the satellite, hosts of log M200 13 to 14: TNG, UM with main q at t 0, UM others only")
for lo, hi in ((9.95, 10.2), (10.2, 10.6), (10.6, 10.9), (10.9, 11.6)):
    v = []
    for T, w in ((T3, np.ones(len(T3["x"]))), (U, w1), (U, ~U["lost"] * 1.)): q = (T["d"] > 40) & (T["x"] >= .6) & (T["x"] < 1) & (T["lM"] >= 13) & (T["lM"] < 14) & (T["ls"] >= lo) & (T["ls"] < hi); v.append(math.sqrt((w[q] * T["u2"][q]).sum() / w[q].sum()))
    P(f"   log star mass {lo} to {hi}: " + f3(v) + f"; TNG over UM {v[0] / v[1]:.3f}")
P("\nouter bin, share faster than 1.4 times the circular speed (three directions), median and mean of u2: " + "; ".join(f"{n_} {np.mean(3 * T['u2'][q] > 1.96):.3f}, {np.median(T['u2'][q]):.3f}, {T['u2'][q].mean():.3f}" for n_, T, q in (("TNG P", T3, cls(T3, "P") & (T3["x"] > .6)), ("UM P others", U, cls(U, "P") & (U["x"] > .6) & ~U["lost"]), ("TNG A", T3, cls(T3, "A") & (T3["x"] > .6)), ("UM A others", U, cls(U, "A") & (U["x"] > .6) & ~U["lost"]))))
P("TNG1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/tng1b_why.out", "w").write("\n".join(LG) + "\n")

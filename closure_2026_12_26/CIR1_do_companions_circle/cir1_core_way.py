"""CIR1, after the reading, no vote: TNG300 with every central galaxy moving as its core does. TNG lists as a central galaxy's speed the mean of its whole halo; our lane TNG1 (closure_2026_12_22, amendment A1) met this trap and mended it: the speed of a centre is the way its core goes between two neighbouring outputs. The forecast of this lane used the listed speeds.
Here the outputs at z 0.197 and 0.180 (84, 85) and z 0.30 and 0.27 (78, 79). A centre is found again as the galaxy nearest to where its listed speed takes it, within 150 comoving kpc and 0.3 dex in star mass. Everything else is cir1_sky.py's. python3 -B cir1_core_way.py AXIS | all"""
from cir1_sky import *
import cir1_sky as K, json
H0, OM, LB = .6774, .3089, 205000.; OUTS = {"z 0.18": ("TNG300-1_84", "TNG300-1_85", 1 / 1.1973, 1 / 1.1804), "z 0.27": ("TNG300-1_78", "TNG300-1_79", 1 / 1.2977, 1 / 1.2733)}
def raw(n): b = np.load(os.path.join(X, "tng1", n + ".npy")); b = b[b["Subhalo_Flag"]]; g = lambda s: b[s].astype(float); return b, np.stack([g("Subhalo_Pos_" + c) for c in "xyz"], 1), np.stack([g("Subhalo_Vel_" + c) for c in "xyz"], 1), np.log10(np.maximum(g("Subhalo_MassInRadType_stars"), 1e-9)), b["Subhalo_id"] == b["Group_FirstSub"]
def sky_box(k):
    """the second output, centres' speeds twice: as listed, and as their cores go since the first output"""
    n1, n2, a1, a2 = OUTS[k]; b1, X1, W1, m1, c1 = raw(n1); b2, X2, W2, m2, c2 = raw(n2); a = np.linspace(a1, a2, 2001); y = 1 / (a * a * 100 * H0 * np.sqrt(OM / a ** 3 + 1 - OM)); T = float(((y[1:] + y[:-1]) / 2 * np.diff(a)).sum()) * 1e3 * H0          # comoving kpc/h per km/s
    j = np.flatnonzero(c2); back = (X2[j] - W2[j] * T) % LB; r, i = cKDTree(X1 % LB, boxsize=LB).query(back, k=12, distance_upper_bound=150 * H0); ok = np.isfinite(r); i = np.where(ok, i, 0); ok &= np.abs(m1[i] - m2[j][:, None]) < .3; f = ok.any(1); q = i[np.arange(len(j)), ok.argmax(1)]; D = X2[j] - X1[q]; D -= LB * np.round(D / LB); core = W2.copy(); core[j[f]] = (D / T)[f]
    g = lambda s: b2["Subhalo_" + s].astype(float); ms = np.log10(np.maximum(g("MassInRadType_stars"), 1e-6) * 1e10 / H0) + np.random.default_rng(7).normal(0, .12, len(b2)); L = 205 / H0; V2 = np.sqrt(4.30091e-6 * b2["Group_M_Crit200"].astype(float) * 1e10 / H0 / (b2["Group_R_Crit200"].astype(float) * a2 / H0 + 1e-9))
    return X2 / H0 / 1000 % L, W2, core, rank(ms, L ** 3), np.maximum(g("MassType_dm") * 1e10 / H0, 1.), b2["Subhalo_GrNr"].astype(int), L, 67.74 * np.sqrt(.3089 / a2 ** 3 + .6911) * a2, a2, j, f, V2
BB = {"0-90": (0, 90), "60-120": (60, 120), "90-180": (90, 180)}; BA = {"0-15": (0, 15), "60-120": (60, 120), "150-180": (150, 180)}
if sys.argv[1] != "all":
    ax = int(sys.argv[1]); o = {}; oth = [q for q in range(3) if q != ax]
    for k in OUTS:
        pos, listed, core, m, Mh, up, L, H, asc, j, f, V2 = sky_box(k); h = (m[j] > 11) & (m[j] < 11.5) & f; d = (core - listed)[j][h][:, ax]; v2 = V2[j][h]; w = np.abs(d) < v2; print("%s axis %d: centres found again %.4f; big galaxies' core against their halo, one direction, over V200: rms %.3f, middle |x|/0.6745 %.3f" % (k, ax, f[m[j] > 10].mean(), np.sqrt(np.mean((d[w] / v2[w]) ** 2)), np.median(np.abs(d / v2)) / .6745), flush=True)
        for nm, vel in (("listed", listed), ("core", core)):
            r = np.random.default_rng(100 + ax); s = m > 8.6; Q = dict(XY=pos[s][:, oth] % L, Sz=(pos[:, ax] * H + vel[:, ax] + r.normal(0, 12, len(m)))[s], m=m[s], Mh=Mh[s], up=up[s], lost=np.zeros(s.sum(), bool), L=L, LV=L * H, asc=asc, rng=r); o["%s|%s|B" % (k, nm)] = claim_b(Q, RB); o["%s|%s|W" % (k, nm)] = claim_a(Q, CUT["wide"])
    np.savez(os.path.join(S, "core_%d.npz" % ax), **o)
else:
    J = {}
    for k in OUTS:
        for nm in ("listed", "core"):
            def tab(c): v = [np.load(os.path.join(S, "core_%d.npz" % a))["%s|%s|%s" % (k, nm, c)] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); return T
            B, W = tab("B"), tab("W"); hb, hw = B[:, 2] * B[:, 3] > 0, W[:, 2] < 0; a = {n: share(B[:, 0], None, hb, (B[:, 1] >= q[0]) & (B[:, 1] < q[1]), nb=150)[:2] for n, q in BB.items()}; b = {n: share(W[:, 0], None, hw, (W[:, 1] >= q[0]) & (W[:, 1] < q[1]), nb=150)[:2] for n, q in BA.items()}; b["60-120, hosts below 11.0"] = share(W[:, 0], None, hw, (W[:, 1] >= 60) & (W[:, 1] < 120) & (W[:, 3] < 11), nb=150)[:2]; b["60-120, hosts above 11.0"] = share(W[:, 0], None, hw, (W[:, 1] >= 60) & (W[:, 1] < 120) & (W[:, 3] >= 11), nb=150)[:2]; J["%s %s" % (k, nm)] = dict(B=a, W=b)
            print("TNG300 %s, centres' speeds %-18s claim B, the same way: %s | wide form, against: %s" % (k, "as listed (halo)" if nm == "listed" else "by their cores", " ".join("%s %.3f+-%.3f" % (n, *x) for n, x in a.items()), " ".join("%s %.3f+-%.3f" % (n, *x) for n, x in b.items())), flush=True)
    json.dump(J, open("cir1_core_way.json", "w")); print("CIR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    from cir1 import list_b, table_b, table_a
    R = table_b(list_b()); R = R[R[:, 5] == 0]; W0 = table_a("wide"); bands = ((35, 80), (80, 150), (150, 300), (300, 1000)); print("\nsame way within 90 degrees, by the slower of the two speeds (km/s): " + " | ".join("%d-%d" % b for b in bands))
    def row(nm, T): h = T[:, 1] < 90; lo = np.minimum(abs(T[:, 2]), abs(T[:, 3])); print("%-42s" % nm, " | ".join("%.3f+-%.3f (%.2f of pairs)" % (*share(T[:, 0], None, T[:, 2] * T[:, 3] > 0, h & (lo >= a) & (lo < b), nb=150)[:2], (h & (lo >= a) & (lo < b)).sum() / h.sum()) for a, b in bands), flush=True)
    row("the real sky, new systems", R)
    for k in OUTS: v = [np.load(os.path.join(S, "core_%d.npz" % a))["%s|core|B" % k] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); row("TNG300 %s, centres by their cores" % k, T)
    v = [np.load(os.path.join(S, "sky_um_%d.npz" % a))["B_main"] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); row("UniverseMachine (cores)", T)
    print("\nsame way within 90 degrees without the pairs in which both are faster than 300 km/s")
    def rows(nm, T): h = (T[:, 1] < 90) & (np.minimum(abs(T[:, 2]), abs(T[:, 3])) < 300); print("%-42s %.3f+-%.3f (%d pairs)" % (nm, *share(T[:, 0], None, T[:, 2] * T[:, 3] > 0, h, nb=300)), flush=True)
    rows("the real sky, new systems", R); rows("UniverseMachine (cores)", T)
    for k in OUTS: v = [np.load(os.path.join(S, "core_%d.npz" % a))["%s|core|B" % k] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); rows("TNG300 %s, centres by their cores" % k, T)
    print("\nwide form, against at 60-120 degrees, by star mass of the big galaxy: 10.0-10.6 | 10.6-10.9 | 10.9-11.2 | 11.2-11.6"); MB = ((10, 10.6), (10.6, 10.9), (10.9, 11.2), (11.2, 11.6))
    def rowm(nm, T, p=None): print("%-42s" % nm, " | ".join("%.3f+-%.3f" % share(T[:, 0], p, T[:, 2] < 0, (T[:, 1] >= 60) & (T[:, 1] < 120) & (T[:, 3] >= a) & (T[:, 3] < b), nb=150)[:2] for a, b in MB), flush=True)
    rowm("the real sky, all pairs", W0, W0[:, 5])
    for k in OUTS: v = [np.load(os.path.join(S, "core_%d.npz" % a))["%s|core|W" % k] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); rowm("TNG300 %s, centres by their cores" % k, T)
    v = [np.load(os.path.join(S, "sky_um_%d.npz" % a))["wide"] for a in range(3)]; T = np.vstack(v); T[:, 0] += 1e8 * np.repeat(range(3), [len(q) for q in v]); rowm("UniverseMachine (cores)", T[T[:, 6] == 0])

"""PLG1, second program: how SPARC's galaxies are placed into halos. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, json, os
import numpy as np
sys.argv = [sys.argv[0], "none"]
import b_plg1 as P
OUTF = os.path.join(P.HERE, "b_plg1_scale.json"); FO = json.load(open(os.path.join(P.HERE, "b_plg1_follow.json"))); LINES = {"light": json.load(open(os.path.join(P.HERE, "b_plg1.json")))["A"]["line"], "light x3": FO["both"]["line"]}
UN = ("UniverseMachine", "Simba", "TNG100", "TNG300"); SETS = tuple(LINES) + UN; out = {}; rng = np.random.default_rng(21)
# ---------- 1. the two scales
lms, lmd = P.D.lms.values, P.D.lmd.values; off = lms - lmd; ED = np.arange(8.5, 11.76, .25); C = ED[:-1] + .125; rel = {}; out["scales"] = {}
for nm, k in (("radio", P.RAD_), ("optical", ~P.RAD_)):
    for vn, v in (("lms", lms), ("lmd", lmd)):
        rows = []
        for a, c in zip(ED[:-1], C):
            j = np.flatnonzero(k & (v >= a) & (v < a + .25))
            if len(j) >= 15: rows.append((float(c), len(j), float(np.median(off[j])), float(off[j].std()), float(1.253 * off[j].std() / len(j) ** .5)))
        out["scales"][nm + " at " + vn] = rows; q = np.array(rows)
        if vn == "lms": rel[nm] = lambda x, q=q: np.interp(x, q[:, 0], q[:, 2])
        print(f"{nm}, lms - lmd (middle, scatter) at given {vn}: " + "  ".join(f"{r[0]:.3f}: {r[2]:+.3f} ({r[3]:.2f}, n {r[1]})" for r in rows))
        print(f"   straight slope of lms - lmd on {vn}, 9.6 up: {np.polyfit(v[k & (v > 9.6)], off[k & (v > 9.6)], 1)[0]:+.3f}")
PLACE = {"relation": lambda s: s - (rel["radio"](s) + rel["optical"](s)) / 2, "constant": lambda s: s - .284, "radio's": lambda s: s - rel["radio"](s), "optical's": lambda s: s - rel["optical"](s)}
SIM = {n: P.simset(n) for n in UN}
def halo(setn, x, b, go, dc=0.):
    """log pull of the forecast; x log star mass on DESI's scale, b radius, go own speed squared (one entry per point)"""
    if setn in LINES: l = LINES[setn]; h = P.halo_v2(l[0] + l[1] * (x - 10.4), b); return (np.log10((go + h) / b) + np.log10((go + P.squeeze(h, go)) / b)) / 2
    S = SIM[setn]; ux, iv = np.unique(x, return_inverse=True); i = P.nearest(S, ux + .04)[iv]; B = b[:, None]; return np.log10((go + np.median(P.G * S["share"][i] * S["M"][i] * P.mu(S["c"][i] * B / S["R"][i]) / P.mu(S["c"][i]) / B, 1)) / b)
# ---------- 2. SPARC's whole curves
gid = np.unique(P.SP[:, 0], return_inverse=True)[1]; NG = gid.max() + 1; first = np.unique(gid, return_index=True)[1]; last = np.r_[first[1:], len(gid)] - 1; npt = np.bincount(gid); sr, so, gm = P.sr, P.so, np.log10(P.sv / P.sr); own = P.sm + .284; LA = np.arange(-12, -8.5, .004); LG = np.array([np.log10(P.law_g(so / sr, 10 ** a / P.SI)) for a in LA])
tab = lambda g: np.array([np.bincount(gid, (g - q) ** 2) for q in LG]); TM = tab(gm); W = rng.multinomial(NG, np.ones(NG) / NG, 300); N = W @ npt; law = np.sqrt((TM @ W.T).min(0) / N); lawb = np.sqrt(TM.sum(1).min() / len(sr))
gs = own[first]; grp = np.empty(NG, int); grp[np.argsort(gs)] = np.arange(NG) // (NG // 3); best = lambda T, j: float(10 ** LA[np.argmin(T[:, j].sum(1))]); G3 = [np.flatnonzero(grp == g) for g in range(3)]
boot3 = [[rng.choice(j, len(j)) for j in G3] for _ in range(300)]
def sp3(T): return [best(T, j) for j in G3], [float(np.std([np.log10(best(T, d[g])) for d in boot3])) for g in range(3)]
m3, e3 = sp3(TM); out["sparc"] = dict(law=dict(a0=best(TM, np.arange(NG)), rms=float(lawb), groups=m3, groups_err=e3), own_scale_groups=[[float(gs[j].min()), float(gs[j].max())] for j in G3]); print("\nSPARC", NG, len(sr), "law fitted", out["sparc"]["law"], out["sparc"]["own_scale_groups"])
for pn, pf in PLACE.items():
    x = pf(own); x1 = x[first]; print(f"placing: {pn}: DESI-scale star mass, middle by group", [round(float(np.median(x1[j])), 3) for j in G3], "highest", round(float(x1.max()), 3))
    for s in SETS:
        f = halo(s, x, sr, so); T = tab(f); m = gm - f; sq = np.bincount(gid, m * m); d = np.sqrt(W @ sq / N) - law; g, ge = sp3(T); o = dict(a0=best(T, np.arange(NG)), rms=float(np.sqrt(np.mean(m * m))), rms_gal=float(np.sqrt(np.mean(sq / npt))), mean=float(m.mean()), less=float(np.sqrt(np.mean(m * m)) - lawb), less_err=float(d.std()), last=float(np.sqrt(np.mean(m[last] ** 2))), groups=g, groups_err=ge); out["sparc"][pn + " | " + s] = o
        print(f"  {s:16s} own a0 {o['a0']:.2e} miss {o['rms']:.4f} (galaxies alike {o['rms_gal']:.4f}, last {o['last']:.4f}) mean {o['mean']:+.4f} less law {o['less']:+.4f} +- {o['less_err']:.4f} | groups " + " ".join(f"{a:.2e}" for a in g))
# ---------- 3. last point only
z = np.load(os.path.join(P.X, "eqp1_rings.npz")); R = []
for i in np.flatnonzero(z["kind"] == 1):
    if not 9.6 <= z["ms"][i] - .284 <= 11.2: continue
    k = np.flatnonzero((z["id"] == i) & (z["V"] > 0) & (z["eV"] < .1 * z["V"]) & (z["st"] + z["gs"] > 0))
    if len(k): k = k[np.argmax(z["r"][k])]; R.append((z["ms"][i], z["mg"][i], z["r"][k], z["V"][k], z["st"][k], z["gs"][k]))
R = np.array(R); hi = {}; ringgas = {}
for ln in open(os.path.join(P.REPO, "real_research/data/SPARC_Lelli2016c.mrt")).read().split("\n")[98:]:
    t = ln.split()
    if len(t) > 17:
        key = round(np.log10(.5 * float(t[7]) * 1e9), 6); hi[key] = np.log10(1.33e9 * float(t[13]))
        if t[0] in P.NG: q = np.loadtxt(os.path.join(P.REPO, "real_research/data/sparc_data", t[0] + "_rotmod.dat"), ndmin=2); ringgas.update({(key, a, round(b * b, 6)): c * abs(c) for a, b, c in q[:, [0, 1, 3]]})
sg = np.array([ringgas[(round(own[l], 6), sr[l], round(P.sv[l], 6))] for l in last]); S = np.column_stack([own[last], [hi[round(v, 6)] for v in own[last]], sr[last], np.sqrt(P.sv[last]), so[last] - sg, sg])
def a0i(g, gn): return (g * g / gn - g) * P.SI
def groups(mb, a, idx): j = idx[np.argsort(mb[idx], kind="stable")]; q = np.array_split(j, 4); y = [np.median(a[k]) for k in q]; xx = [np.median(mb[k]) for k in q]; return np.polyfit(xx, np.log10(np.maximum(y, 3e-12)), 1)[0], y, xx
out["last"] = {}
for nm, A in (("SPARC", S), ("other discs", R), ("both", np.vstack([S, R]))):
    for ds in (0., .1, -.1):
        f = 10 ** ds; go = np.maximum(A[:, 4] * f + A[:, 5], 1.); mb = np.log10(10 ** A[:, 0] * f + 10 ** A[:, 1]); b = A[:, 2]; n = len(A); al = np.arange(n); BI = [rng.integers(0, n, n) for _ in range(400)]; g = A[:, 3] ** 2 / b
        if ds == 0: print(f"\nlast point, {nm}: {n} discs; middle radius {np.median(b):.1f} kpc")
        am = a0i(g, go / b); s0, y, xx = groups(mb, am, al); B0 = np.array([groups(mb, am, i)[0] for i in BI]); lab = f"{nm} | stars {ds:+.1f} | "; out["last"][lab + "measured"] = dict(n=n, slope=float(s0), err=float(B0.std()), a0=[float(v) for v in y], mass=[float(v) for v in xx], all=float(np.median(am))); print(f" {lab}measured: climb {s0:+.3f} +- {B0.std():.3f} | a0 " + " ".join(f"{v:.2e}" for v in y) + " | log mass " + " ".join(f"{v:.2f}" for v in xx) + f" | all {np.median(am):.2e}")
        for pn in (("relation", "constant", "radio's", "optical's") if ds == 0 else ("relation",)):
            for s in SETS:
                fa = a0i(10 ** halo(s, PLACE[pn](A[:, 0]), b, go), go / b); s1, y, _ = groups(mb, fa, al); B = np.array([groups(mb, fa, i)[0] for i in BI]); d = B0 - B; out["last"][lab + pn + " | " + s] = dict(slope=float(s1), err=float(B.std()), a0=[float(v) for v in y], all=float(np.median(fa)), measured_less=float(s0 - s1), less_err=float(d.std())); print(f"   {pn:10s} {s:16s} climb {s1:+.3f} +- {B.std():.3f}, measured less this {s0 - s1:+.3f} +- {d.std():.3f} | a0 " + " ".join(f"{v:.2e}" for v in y) + f" | all {np.median(fa):.2e}")
json.dump(out, open(OUTF, "w"), indent=1)

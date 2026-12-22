#!/usr/bin/env python3
"""CGL2 addendum A2, step 2: is the light of the crowded red galaxies the needed gas? python3 -B cgl2_colour.py controls -> cgl2_colour_controls.out; python3 -B cgl2_colour.py -> cgl2_colour.out, cgl2_colour.json. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys; CC = "controls" in sys.argv; sys.argv = ["x"]; import os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); _s = open(os.path.join(HERE, "cgl2_grade.py")).read(); exec(compile(_s[:_s.index("if CONLY:")], "g", "exec"), globals()); from cgl2_col_lib import *; from scipy.stats import chi2 as C2
X = np.load(os.path.join(W2, "colour.npz")); K_ = X["k"]; at = np.full(len(u), -1); at[K_] = np.arange(len(K_)); O, eO = X["O"].astype(float), X["eO"].astype(float); MB = {}
def tab3(foot, fc, edge=250., Z=.3):
    k = (foot, fc, edge, Z)
    if k not in MB: MB[k] = np.array([[[rate3(f, 10 ** m, zz, fc, foot, edge, .37, Z) for zz in ZN] for m in MN] for f in FN[1:]])
    return MB[k]
class Col:
    """excess by band of a Group (its rest, bright places apart)"""
    def __init__(s, G, ring=0, src=None, places=EV, add=None):
        s.G = G; i = at[G.k]; c = O[i, ring] if src is None else eO[i, src, ring]; c = c + (0 if add is None else add[G.k]); n = eO[i][:, places, ring]; t = eE[G.k][:, places, ring]; tot = n.sum(2); m = np.where(t > 5, t * (tot.sum(1) / np.maximum(t.sum(1), 1))[:, None], 1e9); g = poisson.sf(tot - 1, m) > 1e-6; s.t = E[G.k, ring] if src is None else eE[G.k, src, ring]; b = s.t[:, None] * (n * g[:, :, None]).sum(1) / np.maximum((t * g).sum(1), 1e-9)[:, None]; s.x = c - b; w = G.w; a = np.array([G.per(w * s.x[:, j]) for j in range(3)]).T; d = G.per(w * s.t); jj = (a.sum(0) - a)[d > 0] / (d.sum() - d[d > 0])[:, None]; N = len(jj); s.N = N; s.v = a.sum(0); s.C = (N - 1) / N * (jj - jj.mean(0)).T @ (jj - jj.mean(0)) * d.sum() ** 2
    def shape(s, foot, edge=250., Z=.3):
        """weighted counts by band for every f"""
        T = tab3(foot, s.G.fc, edge, Z); return np.stack([want(np.concatenate([T[:1, :, :, b] * 0, T[:, :, :, b]]), mid[s.G.k], z[s.G.k], s.G.w * s.t)[1] for b in range(3)], 1)
    def one(s, p): p = p / p.sum(); I = np.linalg.inv(s.C) * (s.N - 5) / (s.N - 1); a = (p @ I @ s.v) / (p @ I @ p); r = s.v - a * p; return float(C2.sf(r @ I @ r, 2)), float(a)
    def temp(s):
        zz = np.average(z[s.G.k], weights=s.G.w); TT = np.geomspace(.15, 8, 120); q = []
        for t in TT: p = eps3(np.array([t]), .3, zz)[:, 0]; I = np.linalg.inv(s.C) * (s.N - 5) / (s.N - 1); p = p / p.sum(); a = (p @ I @ s.v) / (p @ I @ p); r = s.v - a * p; q.append(r @ I @ r)
        q = np.array(q); o = TT[q <= q.min() + 4]; return TT[q.argmin()], o[0], o[-1], float(C2.sf(q.min(), 1))
    def two(s, foot, hard, Z=.3):
        """gas left for the law beside a harder source: f, lower and upper 2-sigma end, share of the counts"""
        Tt = s.shape(foot, 250., Z); f0 = 4.; best = None
        for _ in range(4): p = np.array([np.interp(f0, FN, Tt[:, b]) for b in range(3)]); p = p / p.sum(); A = np.stack([p, hard / hard.sum()], 1); I = np.linalg.inv(s.C) * (s.N - 5) / (s.N - 1); V = np.linalg.inv(A.T @ I @ A); y = V @ A.T @ I @ s.v; f0 = max(solve(y[0], Tt.sum(1)), .3)
        e = np.sqrt(V[0, 0]); r = s.v - A @ y; W = Tt.sum(1); return dict(f=solve(y[0], W), lo=solve(y[0] - 2 * e, W), hi=solve(y[0] + 2 * e, W), part=float(y[0] / s.v.sum()), p=float(C2.sf(r @ I @ r, 1)))
def hards(zz): return {"index 1.5": PLW[0], "index 1.9": PLW[1], "index 2.3": PLW[2], "gas 1.5 keV": eps3(np.array([1.5]), .3, zz)[:, 0]}
def judge(s, foot, ub=0., phi=0., Z=.3):
    lo = NEED["crowded", foot][1]; p1 = {ed: s.one(np.array([np.interp(6., FN, s.shape(foot, ed, Z)[:, b]) for b in range(3)]))[0] for ed in (250., 400., 700.)}; h = {k: s.two(foot, v, Z) for k, v in hards(np.average(z[s.G.k], weights=s.G.w)).items()}; U2 = (1 - phi) * max(v["hi"] for v in h.values()) + phi * ub; w = "COLOUR OF THE NEEDED GAS" if max(p1.values()) > .05 else "MOSTLY SOMETHING ELSE" if U2 < lo else "ROOM REMAINS" if (1 - phi) * h["index 1.9"]["lo"] > lo else "CANNOT TELL"; return w, p1, h, U2
if CC:
    ok = {}; from astropy.io import fits; c = fits.getdata(os.path.join(REPO, "_external_data", "erass1_clusters_bulbul2024", "erass1cl_primary_v3.2.fits"), 1)[D["ks"]]; T = np.array(c["KT"], float); kz = np.array(c["BEST_Z"], float); kO, kE, th = X["kO"].astype(float), D["kE"], D["kth"]; b = kO[:, 2] / np.maximum(kE[:, 2] * (th[:, 2] ** 2 - th[:, 1] ** 2), 1e-9)[:, None] * (kE[:, 0] * th[:, 0] ** 2)[:, None]; x = kO[:, 0] - b; g = np.isfinite(T) & (T > .3) & (T < 15) & (kE[:, 2] > 5) & (x.sum(1) > 30); pr = np.array([(lambda e: e / e.sum())(eps3(np.array([t]), .3, min(max(v, ZG[0]), ZG[-1]))[:, 0]) for t, v in zip(T[g], kz[g])]); n = x[g].sum(1); seen_ = x[g].sum(0) / n.sum(); exp_ = (pr * n[:, None]).sum(0) / n.sum(); ok["KB1"] = bool(abs(seen_[0] - exp_[0]) < .05); P(f"KB1 known clusters with a temperature (n {g.sum()}, median {np.median(T[g]):.1f} keV): shares by band seen {np.round(seen_, 3)}, expected {np.round(exp_, 3)}: {ok['KB1']}")
    G0 = Group("crowded"); gen = np.random.default_rng(5)
    for foot in A0:
        T_ = tab3(foot, .89); i = [np.searchsorted(FN[1:], NEED["crowded", foot][0])]; f = NEED["crowded", foot][0]; j = i[0]; t = (f - FN[j]) / (FN[j + 1] - FN[j]); y = np.stack([np.exp((1 - t) * np.log(want(np.concatenate([T_[:1, :, :, b] * 0, T_[:, :, :, b]]), mid, z, np.ones(len(u)))[0][j - 1]) + t * np.log(want(np.concatenate([T_[:1, :, :, b] * 0, T_[:, :, :, b]]), mid, z, np.ones(len(u)))[0][j])) for b in range(3)], 1); pl = PLW[1] / PLW[1].sum()
        for nm in ("needed gas", "power law"):
            got = []
            for v in EV:
                kp = eE[:, v, 0] > 5; G = Group("crowded", extra=kp, counts=eC[:, v, 0].copy(), places=np.delete(EV, v)); m = (y if nm == "needed gas" else y.sum(1)[:, None] * pl) * eE[:, v, 0][:, None]; s = Col(G, src=v, places=np.delete(EV, v), add=gen.poisson(m)); w, p1, h, U2 = judge(s, foot); got.append((w, h["index 1.9"]["f"], U2, s.temp()[0]))
            W = [q[0] for q in got]; right = sum(q in (("COLOUR OF THE NEEDED GAS", "ROOM REMAINS") if nm == "needed gas" else ("MOSTLY SOMETHING ELSE", "CANNOT TELL")) for q in W); ok[f"KB2 {nm} {foot}"] = right >= 16; md = np.median([q[1:] for q in got], 0); P(f"KB2 [{foot}] {nm} planted at 20 sets: right {right}; {({q: W.count(q) for q in sorted(set(W))})}; median f2 {md[0]:.2f}, U2 {md[1]:.2f}, single temperature {md[2]:.2f} keV")
    P(f"checks {ok}"); json.dump({k: bool(v) for k, v in ok.items()}, open(os.path.join(HERE, "cgl2_colour_checks.json"), "w")); open(os.path.join(HERE, "cgl2_colour_controls.out"), "w").write("\n".join(L) + "\n"); sys.exit(0 if all(ok.values()) else 1)
CK = json.load(open(os.path.join(HERE, "cgl2_colour_checks.json"))); RES = dict(checks=CK); G = {g: Group(g) for g in GRP}; S = {g: Col(G[g]) for g in GRP}
for g in GRP:
    s = S[g]; e = np.sqrt(np.diag(s.C)); P(f"{g}: excess counts below 1.0, 1.0-1.5, 1.5-2.3 keV: " + ", ".join(f"{a:.0f} +- {b:.0f}" for a, b in zip(s.v, e)) + f"; share below 1.0 keV {s.v[0] / s.v.sum():.3f}; single temperature {'{:.2f} [{:.2f}, {:.2f}] keV, p {:.3f}'.format(*s.temp())}"); r = Col(G[g], ring=1); e = np.sqrt(np.diag(r.C)); P("   250 to 500 kpc: " + ", ".join(f"{a:.0f} +- {b:.0f}" for a, b in zip(r.v, e)) + (f"; single temperature {'{:.2f} [{:.2f}, {:.2f}] keV, p {:.3f}'.format(*r.temp())}" if r.v.sum() > 3 * np.sqrt(r.C.sum()) else ""))
P("power laws alone, p: " + ", ".join(f"index {i} {S['crowded'].one(q)[0]:.3g}" for i, q in zip((1.5, 1.9, 2.3), PLW)))
for foot in A0:
    s = S["crowded"]; fg = fgas(G["crowded"], foot); f1 = fgas(G["crowded"], foot, Z=.1); ub = solve(np.sum(G["crowded"].br.w * G["crowded"].br.x) + 2 * np.sqrt(np.sum(G["crowded"].br.w ** 2 * G["crowded"].br.c)), want(table(foot, .89), mid[G["crowded"].br.k], z[G["crowded"].br.k], G["crowded"].br.w * G["crowded"].br.e)[1]); w, p1, h, U2 = judge(s, foot, ub, fg["phi"]); w1, q1, h1, U1 = judge(s, foot, ub * 1.4, fg["phi"], Z=.1); w = (w + (" unless metal-poor" if w1 != w else "")) if all(CK.values()) else "NOT EVALUABLE"; RES[foot] = dict(word=w, p_one=p1, two=h, U2=U2, word_z01=w1, U2_z01=U1)
    P(f"[{foot}] needed {NEED['crowded', foot]} -> {w}"); P("   needed gas alone, p by edge: " + ", ".join(f"{a:.0f} kpc {b:.2g}" for a, b in p1.items())); [P(f"   needed gas and {k}: gas f2 {v['f']:.2f} [{v['lo']:.2f}, {v['hi']:.2f}], {100 * v['part']:.0f} % of the photons, p {v['p']:.2f}") for k, v in h.items()]; P(f"   U2 with the bright places {U2:.2f}; at 0.1 solar {U1:.2f} -> {w1}")
P("spread of the light between galaxies (bright places apart):")
for g in GRP:
    s = G[g]; foot = "canonical"; m = want(table(foot, s.fc), mid[s.k], z[s.k], s.w * s.e)[0][list(FN[1:]).index(6)] * s.e; n, t = eC[s.k][:, :, 0], eE[s.k][:, :, 0]; q = np.where(t > 5, t * (n.sum(1) / np.maximum(t.sum(1), 1))[:, None], 1e9); ok = (poisson.sf(n - 1, q) > 1e-6) & (t > 5); r = s.e[:, None] / np.maximum(t, 1); e2 = (n * (n - 1) * r ** 2 * ok).sum(1) / np.maximum(ok.sum(1), 1)
    for lab, sub in (("all", np.ones(s.n, bool)), ("z below 0.25", z[s.k] < .25)): v = s.w * sub; a1 = np.sum(v * s.x) / np.sum(v * m); a2 = (np.sum(v * s.c * (s.c - 1)) - np.sum(v * e2) - 2 * np.sum(v * s.b * s.x)) / np.sum(v * m * m); cv = a2 / a1 ** 2 - 1; sg = np.log(1 + max(cv, 0)); pw = 2.3; P(f"   {g}, {lab}: light over that of 6 star masses {a1:.3f}, mean square {a2:.3f}, squared scatter {cv:.1f}; for a lognormal the mean gas is {np.exp(-sg / 2 / pw * (1 - 1 / pw)):.2f} of the root mean square")
w = np.zeros(len(u)); lamr = np.argsort(np.argsort(lam[HM & red])) / (HM & red).sum(); k = np.flatnonzero(HM & red); P("light by twentieth of crowding, red, excess counts per galaxy and 135 s: " + ", ".join(f"{100 * a:.0f}-{100 * a + 5:.0f} %: {np.sum(x_[i]) / np.sum(E[k[i], 0]) * 135:.3f}" for x_ in [excess(clean=False)[0][k]] for a in np.arange(.6, 1, .05) for i in [np.flatnonzero((lamr >= a) & (lamr < a + .05))]))
json.dump(RES, open(os.path.join(HERE, "cgl2_colour.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cgl2_colour.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2 FITTED. Footings never pooled.\n")

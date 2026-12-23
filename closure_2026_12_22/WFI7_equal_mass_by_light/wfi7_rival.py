"""WFI7, post hoc (written after both readings): the law has one free number, its star masses; the simulated halos had none. Here both get the same freedom.
1. six amplitudes (three classes, red and blue): halos with one common factor, halos with one factor per colour, the law with one N (1.15 to 2; and free), the law with one N per colour
2. the shape, to 300 kpc and to 1 Mpc, all colours: simulated hosts weighted towards lighter halos (one number per class; at least 300 hosts left) against the law on N star masses (one number per class)
python3 -W ignore -B wfi7_rival.py -> wfi7_rival.out"""
import sys; sys.argv = [sys.argv[0], "x", "x"]
from wfi7_grade import *; from scipy.optimize import minimize_scalar
OUT = []
def P_(s): print(s, flush=True); OUT.append(s)
sim = Sim(); SK = {"kids": Sky("kids"), "new": Sky("new")}; RU = {q: Run(s, sim) for q, s in SK.items()}; GN = np.exp(np.linspace(np.log(.4), np.log(8), 50)); COL = ("red", "blue"); GB = np.linspace(-1, 6, 57)
def six(q):
    r = RU[q]; a, e, L = [], [], {ft: [] for ft in FT}
    for col in COL:
        for i in range(NC):
            x = r.c[i, col]; v, s = spread(x["A"]); a.append(v); e.append(s)
            for ft in FT: L[ft].append([(x["w"] * x["T"] * sim.law(i, SK[q].lm[x["k"]], x["W"], x["sv"], ft, N)).sum() / (x["w"] * x["T"] ** 2).sum() for N in GN])
    return np.array(a), np.array(e), {ft: np.array(L[ft]) for ft in FT}
S6 = {q: six(q) for q in RU}; w = [1 / S6[q][1] ** 2 for q in RU]; J = sum(S6[q][0] * w_ for q, w_ in zip(RU, w)) / sum(w); S6["joined"] = J, sum(w) ** -.5, {ft: sum(S6[q][2][ft] * w_[:, None] for q, w_ in zip(RU, w)) / sum(w)[:, None] for ft in FT}
cl = np.tile(np.arange(NC), 2); fits = {}
for q, (a, e, L) in S6.items():
    C = np.diag(e ** 2) + .05 ** 2 * (cl[:, None] == cl) + .04 ** 2; Ci = np.linalg.inv(C); X = lambda m: float((a - m) @ Ci @ (a - m)); one = np.ones(6); A = (one @ Ci @ a) / (one @ Ci @ one); B = np.array([one * (np.arange(6) < 3), one * (np.arange(6) >= 3)]).T; b = np.linalg.solve(B.T @ Ci @ B, B.T @ Ci @ a); p = lambda x, n: f"{x:.1f} for {n} (chance {chi2.sf(x, n):.1e})"
    P_(f"== {q}: signal over simulated, red {' '.join(f'{v:.2f}+-{s:.2f}' for v, s in zip(a[:3], e[:3]))}; blue {' '.join(f'{v:.2f}+-{s:.2f}' for v, s in zip(a[3:], e[3:]))}"); P_(f"halos as simulated {p(X(one), 6)}; halos times one factor {A:.2f}: {p(X(A * one), 5)}; one factor per colour {b[0]:.2f} {b[1]:.2f}: {p(X(B @ b), 4)}")
    for ft in FT:
        x = np.array([X(L[ft][:, k]) for k in range(len(GN))]); r_ = (GN >= 1.15) & (GN <= 2.); k, k2 = np.flatnonzero(r_)[x[r_].argmin()], x.argmin(); y = np.array([[X(np.r_[L[ft][:3, m], L[ft][3:, n]]) for n in range(len(GN))] for m in range(len(GN))]); m, n = np.unravel_index(y.argmin(), y.shape); P_(f"[{ft}] the law on {GN[k]:.2f} star masses, both colours alike (1.15 to 2): {p(x[k], 5)}; free, {GN[k2]:.2f}: {p(x[k2], 5)}; one N per colour, red {GN[m]:.2f} blue {GN[n]:.2f}: {p(y[m, n], 4)}")
def shape(nr):
    P_(""); P_(f"shape, {nr} rings from 60 kpc to {ED[nr] / 1000:.1f} Mpc, errors from the redraws; one free number per class on each side"); tot = {}; g = lambda x: x[:nr]
    for q, r in RU.items():
        s = SK[q]
        for i in range(NC):
            x = r.c[i, "all"]; k = x["k"]; n = redraws(s, k, 77 + i); Y = s.y(k, n)[:, :nr]; C = np.cov(Y[NP + 1:].T); h = (NBT - nr - 2) / (NBT - 1); Ci = np.linalg.inv(C) * h; X = lambda m: float((Y[0] - m) @ Ci @ (Y[0] - m)); D = sim.C[i]; lM = np.log10(D["M"]); mu = np.average(lM, weights=x["sv"]); o = []
            for b in GB: v = x["sv"] * 10 ** (-b * (lM - mu)); o.append((X(g(sim.halo(i, v))) if v.sum() ** 2 / (v ** 2).sum() > 300 else 1e9, np.log10(np.average(D["M"], weights=v)) - np.log10(np.average(D["M"], weights=x["sv"]))))
            o = np.array(o); j = o[:, 0].argmin(); tot.setdefault((i, "H"), []).append(o[:, 0]); lt = f"{q:4s} {('light', 'middle', 'heavy')[i]:6s}: halos as simulated {X(g(x['T'])):.1f} for {nr}; lighter halos (mean mass {o[j, 1]:+.2f} dex) {o[j, 0]:.1f} for {nr - 1}"
            for ft in FT: u = np.array([X(g(sim.law(i, s.lm[k], x["W"], x["sv"], ft, N))) for N in GN]); tot.setdefault((i, ft), []).append(u); lt += f"; law [{ft}] on {GN[u.argmin()]:.1f}: {u.min():.1f}"
            P_(lt)
    for lab in ("H", *FT): P_(f"both skies, one number per class: {'lighter halos' if lab == 'H' else 'the law [' + lab + ']'} chi-square {sum(sum(tot[i, lab]).min() for i in range(NC)):.1f} for {2 * NC * nr - NC}; by class " + " ".join(f"{sum(tot[i, lab]).min():.1f}" for i in range(NC)) + ("" if lab == "H" else "; star masses " + " ".join(f"{GN[sum(tot[i, lab]).argmin()]:.1f}" for i in range(NC)) + f"; one N for all three, {GN[sum(sum(tot[i, lab]) for i in range(NC)).argmin()]:.1f}: {sum(sum(tot[i, lab]) for i in range(NC)).min():.1f} for {2 * NC * nr - 1}"))
shape(IN); shape(NR)
open(os.path.join(HERE, "wfi7_rival.out"), "w").write("\n".join(OUT) + "\n")
# 3. DECADE's near and far distance bins apart, extra sources taken out, on the same redraws
from wfi7_new import repair, hidden, join
Z, B = np.load(os.path.join(STORE, "lens_new.npz")), np.load(os.path.join(STORE, "bins_new.npz")); O2 = repair(B["O"], B["R"], Z["z"], Z["kl"] * 2 + Z["red"], hidden(B["O"], B["R"], Z["z"], Z["kl"]))[0]; F = {}
P_("")
for lab, b in (("two near bins", (0, 1)), ("two far bins", (2, 3))): s = Sky("new"); s.O = join(O2, Z["z"], bins=b); s.R = sum(join(B["R"][i], Z["z"], bins=b) for i in (0, 1)); s.W = s.O[:, 2, :IN].sum(1); r = Run(s, sim); F[lab] = [r.c[i, "all"]["A"] for i in range(NC)] + [r.f()]; P_(f"DECADE, {lab}: signal over simulated by class {' '.join('%.2f+-%.2f' % spread(a) for a in F[lab][:3])}; f_light {'%.3f +- %.3f' % spread(F[lab][3])}")
P_("near less far: by class " + " ".join("%+.2f+-%.2f" % spread(a - b) for a, b in zip(F["two near bins"], F["two far bins"])) + " (last: f_light)")
open(os.path.join(HERE, "wfi7_rival.out"), "w").write("\n".join(OUT) + "\n")

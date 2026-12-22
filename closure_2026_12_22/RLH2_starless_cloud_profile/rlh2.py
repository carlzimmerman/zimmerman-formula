"""RLH2. Usage: python3 -I rlh2.py [MUTATE | SECOND]"""
import sys, os, math, json
HALF, SEC = "MUTATE" in sys.argv, "SECOND" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(HERE, "..", "RLH1_starless_cloud_without_halo"); sys.argv = ["x"]; src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); exec(src); s2 = open(os.path.join(L, "rlh1_repair.py")).read(); TB, GB = TT.copy(), GAM.copy(); exec(s2[s2.index("def cut("):s2.index('e = share(')])
from scipy.interpolate import RegularGridInterpolator as RGI
RO = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "rings_second.tsv" if SEC else "rings.tsv")) if l[0] != "#"]; F_ = {"VLA": 52.65 / 60, "FAST": 2.9}
def weight(t, a, b):
    if HALF and t == "VLA": a, b = a / 2, b / 2
    return (b * b * ring(b, F_[t]) - (a * a * ring(a, F_[t]) if a > 0 else 0)) / (b * b - a * a)
WT = [weight(t, float(a), float(b)) for t, a, b, *_ in RO]; V = np.array([float(x[3]) for x in RO]); S = np.array([(float(x[5]) - float(x[4])) / 2 for x in RO]); OBS, SIG = np.append(V, 30.7), np.append(S, 2.7); DD = np.arange(1.6, 6.61, .2); NB = float(0)
def tab(cl): return np.array([[[c.seen(w, D) for w in WT] + [c.W] for D in DD] for c in cl])
def fit(cl, par, use=slice(None), pull=0.):
    t = np.log(np.maximum(tab(cl), 1.)); pf = np.linspace(par[0], par[-1], 15 * (len(par) - 1) + 1); df = np.arange(DD[0], DD[-1], .02); v = np.exp(RGI((par, DD), t)(np.stack(np.meshgrid(pf, df, indexing="ij"), -1))); z = ((v - OBS) / SIG) ** 2; c = z[..., use].sum(-1) + ((df - 3.6) / .7) ** 2 + pull; i, j = np.unravel_index(np.argmin(c), c.shape); return float(c[i, j]), float(pf[i]), float(df[j]), v[i, j], np.sign(v[i, j] - OBS) * np.sqrt(z[i, j])
def halos(hot, eta, use):
    ms = lambda m, c: (lambda q: Cloud(q[0], q[1], eta))(cut(10 ** m, c, hot)); out = []
    for c in np.geomspace(1.6, 26, 17):
        def edge(w, lo=8.6, hi=11.4):
            for _ in range(15): m = (lo + hi) / 2; lo, hi = (m, hi) if ms(m, c).M < w else (lo, m)
            return (lo + hi) / 2
        lm = np.linspace(edge(6e4), edge(3e6), 18); z = fit([ms(m, c) for m in lm], lm, use); out.append((z[0], c, z))
    x = np.log10([o[1] for o in out]); y = np.array([o[0] for o in out]); g = np.linspace(x[0], x[-1], 600); s = np.interp(g, x, y); q = s + ((g - math.log10(13)) / .16) ** 2; k, j = int(np.argmin(s)), int(np.argmin(q)); near = lambda h: min(out, key=lambda o: abs(math.log10(o[1]) - h)); return (float(q[j]), 10 ** g[j], near(g[j])[2]), (float(s[k]), 10 ** g[k], near(g[k])[2]), [(round(o[1], 1), round(o[0], 1)) for o in out]
ALL = slice(None); R = {}; say = print
def run(hot, uvb, tag, use=ALL, full=False):
    global TT, GAM
    TT, GAM = TB * hot, GB; eta = share(uvb, "A")[0]; dof = (len(OBS) if use == ALL else len(use)) + 1 - 2; A, B, by = halos(hot, eta, use); o = R[tag] = dict(haloA=A[:2], haloB=B[:2], by=by, dof=dof); say(f"\n== {tag} (law and halo A: {dof} degrees of freedom, halo B: {dof - 1})")
    for ft, a0 in A0.items():
        n0 = np.geomspace(1.2e-3, .06, 40); r, Y, M = solve(n0, a0); cl = [Cloud(r, Y[:, k], eta) for k in range(len(n0))]; z = fit(cl, np.log(n0), use); p = float(chi2.sf(z[0], dof)); d = z[0] - A[0]; w = "FAVOURS THE LAW" if d <= -4 else "FAVOURS THE HALO" if d >= 4 else "CANNOT TELL"; o[ft] = dict(chi2=z[0], p=p, delta=d, word=w, alone=word(p), n0=math.exp(z[1]), D=z[2]); say(f"law {ft:9s}: chi2 {z[0]:6.2f} (p {p:.3g}, {word(p)}), n0 {math.exp(z[1]):.3g}, D {z[2]:.2f}; minus halo A {d:+.2f} -> {w}"); full and say("    misses in sigma: " + " ".join(f"{x:+.1f}" for x in z[4]))
    say(f"halo A (cosmic concentration): chi2 {A[0]:.2f} with the pull, c {A[1]:.1f}, D {A[2][2]:.2f}, {10 ** A[2][1]:.3g} Msun   | halo B (free): chi2 {B[0]:.2f}, c {B[1]:.1f}, {10 ** B[2][1]:.3g} Msun, p {chi2.sf(B[0], dof - 1):.3g}"); full and say("    misses in sigma, A: " + " ".join(f"{x:+.1f}" for x in A[2][4]) + " | B: " + " ".join(f"{x:+.1f}" for x in B[2][4]) + f"\n    chi2 by concentration: {by}")
say("RLH2", "MUTATED (VLA ring radii halved)" if HALF else ""); say("rings:", " ".join(f"{t}{a}-{b}: {v:.3g}+-{s:.2g}" for (t, a, b, *_), v, s in zip(RO, V, S)))
if not HALF:
    TT = TB * 1.16; r, y, _ = cut(7.49e9, 5.72, 1.16); c = Cloud(r, y, share("HM01", "A")[0]); at = lambda R_, f: float(np.sum(np.interp(TH * AM(3.6), RR, c.N, right=0) * (lambda sg, x: TH / sg ** 2 * np.exp(-(TH - x) ** 2 / (2 * sg ** 2)) * __import__("scipy.special", fromlist=["ive"]).ive(0, TH * x / sg ** 2))(f / 2.35482, R_ / AM(3.6))) * (TH[1] - TH[0])); K = []
    for t, R_, want in (("VLA", .23, 1.57e19), ("VLA", .69, 9.23e18), ("FAST", .52, 3.66e18), ("FAST", 1.57, 2.12e18), ("FAST", 2.62, 7.24e17), ("FAST", 3.67, 1.49e17)): v = at(R_, F_[t]); K.append((want > 1e18, v / want)); say(f"K {t} curve at {R_} kpc: mine {v:.3g}, theirs {want:.3g}, ratio {v / want:.2f}")
    KOK = all(abs(q - 1) <= .35 for u, q in K if u); say("KNOWN ANSWER", "PASS" if KOK else "FAIL (no word)")
run(1.16, "HM01", "main", full=True)
if not HALF:
    for hot, u, tag in ((1., "HM01", "printed gas temperature"), (1.16, "HM12", "background HM12"), (1.16, "FG09", "background FG09")): run(hot, u, tag)
    run(1.16, "HM01", "every second ring (VLA 1, FAST 1, 3, 5, width)", use=[0, 2, 4, 6, 7])
    for ft in A0: ws = [R[t][ft]["word"] for t in ("main", "printed gas temperature", "background HM12", "background FG09")]; say(f"WORD {ft}: {'FRAGILE ' if len(set(ws)) > 1 else ''}{ws[0]}; law alone {R['main'][ft]['alone']}" + ("" if KOK else "  (VOID: known answer failed)"))
json.dump(R, open(os.path.join(HERE, "rlh2_MUTATE.json" if HALF else "rlh2_second.json" if SEC else "rlh2.json"), "w"), indent=1, default=float)

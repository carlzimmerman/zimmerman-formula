"""SYN15, post hoc attacks on the word (no word of their own). python3 -B syn15_extra.py <foot>
A. A thin cold halo pulls the bend the other way (SYN14). Is there a share of the disc paper's halo at which the two cancel?  B. A smooth outside field from far structure that the neighbour tables miss would weaken what neighbours do.  C. A limit that needs no direction: discs that bend easily should be bent more, whichever way they are pulled."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); foot = sys.argv[1]; src = open(HERE + "/syn15_fit.py").read().split('\nif mode == "mock":')[0].replace('open(os.path.join(HERE, f"syn15_fit_{mode}_{foot}.out"), "w")', 'open(os.devnull, "w")').replace("def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)", "def P(*a): pass"); sys.argv = ["x", "all", foot]; G = {"__name__": "g", "__file__": HERE + "/syn15_fit.py"}; exec(compile(src, "fit", "exec"), G)
np, fit, load, dA, w, e, q, Rd, Mb, ob, BA, ok, med, RUN, A0, T, QG = (G[k] for k in ("np", "fit", "load", "dA", "w", "e", "q", "Rd", "Mb", "ob", "BA", "ok", "med", "RUN", "A0", "T", "QG")); L = open(HERE + f"/syn15_extra_{foot}.out", "w"); n_ = len(w); rng = np.random.default_rng(5)
def P(*a): print(*a, flush=True); print(*a, file=L, flush=True)
sys.path[:0] = [G["S14"], os.path.join(os.path.dirname(HERE), "SYN12_unequal_fall_warps")]; b = load("syn14_bend", 'if __name__ == "__main__":', {"__name__": "b", "__file__": G["S14"] + "/syn14_bend.py"}); NB = b["NB"]; t2 = T["0.2"]; tab = np.concatenate([t2[:, 2:2 + 2 * NB], t2[:, 2 + 2 * NB:] / QG[:, None], 0 * t2[:, 2 + 2 * NB:]], 1); lQ = np.log(QG)
def ops(q_):
    x = min(max(math.log(q_), lQ[0]), lQ[-1]); i = min(int(np.searchsorted(lQ, x, "right")) - 1, len(lQ) - 2); s = (x - lQ[i]) / (lQ[i + 1] - lQ[i]); return (1 - s) * tab[i] + s * tab[i + 1]
import math; b["ops"] = ops
def line(tag, Bv, n, k, cut=False):
    a = dA(RUN[n], n)[:, :, 0] * Bv[:, None]; F, s = np.nan_to_num(a.mean(1)), np.nan_to_num(a.std(1)); o = []
    for k_ in ((k, k & (np.abs(F) < np.percentile(np.abs(F[k]), 99))) if cut else (k,)): A, er, ef, _, _ = fit(w, e, F, s, k_, 400, rng); E = max(er, ef); o.append(f"A {A:+.3f} +- {E:.3f}, 0.55/error {0.55/E:4.1f}, (0.55 - A)/error {(0.55-A)/E:4.1f}")
    P(f"   {tag}: " + "; strongest 1 per cent out: ".join(o)); return F
P(f"SYN15 extra, {foot}\nA. law of the AQUAL type on ordinary matter + a share of the disc paper's cold halo that only Newton pulls (h 0.2). Discs the thin halo cannot hold get the law-alone bend")
x, m, G_ = G["g"]["x"], G["g"]["m"], G["g"]["G_"]; M200, R200, rs = (G["g"][k] for k in ("M200", "R200", "rs"))
for g_, md in ((0.5, "rigid"), (0.5, "live"), (1.0, "live")):
    for s in (0.003, 0.01, 0.02, 0.04, 0.08, 0.15, 0.3, 1.0):
        v = np.array([b["bend"](q[i], Mb[i], Rd[i], M200[i] * s, R200[i], rs[i], g_, md)[0] for i in range(n_)]) * ob; top = np.array([np.max(np.interp(x * a, x * a, m) / np.interp(R, x * a, m) * Mh * s / ((x * a) ** 2 + (1.7 * d) ** 2)) for a, R, Mh, d in zip(rs, R200, M200, Rd)]) * G_ * 1e6 / 3.0857e19 * (1 + Mb / (M200 * s))
        for n in (0, 8): h = med[n] < 0.5 * top; line(f"slope {g_} {md:5s} share {s:5.3f} reach {n}: held {np.mean(h[ok[n]]):.2f}, bend over the law's alone (median, held) {np.median((v/BA[0.2])[h&ok[n]]) if h.any() else float('nan'):+.2f}", np.where(h, v, BA[0.2]), n, ok[n], True)
P("B. smooth outside field from structure beyond the tables, Newton's pull of its ordinary matter g_b [m/s^2], direction unknown: neighbours' pull then W(sqrt(gN^2 + g_b^2)) gN (h 0.1)")
W = lambda y: np.sqrt(0.25 + 1 / y) - 0.5
for n in (0, 8):
    a = dA(RUN[n], n); t = np.linalg.norm(a, axis=2) / A0; gN = t * t / (1 + t); t = np.maximum(t, 1e-9)
    for gb in (0, 1e-15, 1e-14, 3e-14, 1e-13):
        f = W(np.sqrt(gN ** 2 + (gb / A0) ** 2) + 1e-12) * gN / t; z = a[:, :, 0] * f * BA[0.1][:, None]; A, er, ef, _, _ = fit(w, e, z.mean(1), z.std(1), ok[n], 400, rng); E = max(er, ef); P(f"   reach {n} g_b {gb:.0e} (law's pull of it {W(gb/A0)*gb if gb else 0:.1e}): neighbours' pull kept {np.median(f[ok[n]]):.2f}; A {A:+.3f} +- {E:.3f}; 0.55/error {0.55/E:.1f}; (0.55 - A)/error {(0.55-A)/E:.1f}; (1 - A)/error {(1-A)/E:.1f}")
P("C. no direction: w1 = noise (width by angular size) + bend per pull x pull along the axis, the pull a Gaussian of one rms for all discs (law alone, h 0.1)")
from scipy.optimize import minimize
LG, bins = G["LG"], G["bins"]; k = np.isfinite(w) & np.isfinite(e)
def nl(p, sg_, Bv): fo = 1 / (1 + math.exp(-p[1])); v0 = np.exp(2 * p[3:7])[bins[k]] * (1 + 0 * Bv[k]) + e[k] ** 2 + (Bv[k] * sg_) ** 2; r = w[k] - p[0] * 1e-4; return -np.logaddexp(math.log(1 - fo) + LG(r, v0), math.log(fo) + LG(r, math.exp(2 * p[2]) + e[k] ** 2)).sum()
def scan(Bv, tag):
    S_ = np.array([0, 1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 80]) * 1e-13; V = []
    for s in S_: V.append(min(minimize(nl, np.array([0, -2.5, math.log(4e-3)] + [st] * 4), args=(s, Bv), method="L-BFGS-B", bounds=[(-20, 20), (-7, -0.7), (math.log(1.5e-3), math.log(0.1))] + [(math.log(1e-5), math.log(3e-3))] * 4).fun for st in (math.log(7e-4), math.log(2e-4))))
    V = np.array(V); V -= V.min(); j = int(np.argmin(V)); f = np.linspace(S_[j], S_[-1], 4000); y = np.interp(f, S_, V); up = f[np.argmax(y > 4.5)]; P(f"   {tag}: 2 dlnL against the rms pull along the axis [1e-13] " + ", ".join(f"{a*1e13:.0f}: {2*c:.1f}" for a, c in zip(S_, V)) + f"; best {S_[j]:.1e}; below {up:.1e} m/s^2 = {up/A0:.4f} a0 at 3 errors ({up*3**0.5/A0:.4f} a0 for the whole vector if it points anywhere)")
BC = G["CubicSpline"](lQ, np.log(-T["0.1"][:, 0])); Bof = lambda q_: -np.exp(BC(np.log(np.clip(q_, QG[0], QG[-1])))) / A0 * ob
scan(BA[0.1], "law alone"); k0 = k.copy(); k = k0 & (q > 0.3) & (q < 10); scan(BA[0.1], f"law alone, only q 0.3 to 10 ({k.sum()} discs)"); k = k0
scan(Bof(q / 0.6 ** 2), "law alone, all discs 0.6 times as large as measured")
for i in range(3): p_ = np.arange(n_); [p_.__setitem__(np.where(bins == b_)[0], rng.permutation(np.where(bins == b_)[0])) for b_ in range(4)]; scan(BA[0.1][p_], f"control {i+1}: bend per pull handed to another disc of like angular size")

P("D. wrong sizes and masses, law alone, h 0.1 (the word needs 5)")
for tag, sz, ms, pl in (("sizes x 0.6 (as if the light profile were seen face-on)", .6, 1, 1), ("masses x 2, pulls as they are", 1, 2, 1), ("masses x 0.5", 1, .5, 1), ("sizes x 0.6, masses x 2, pulls x 0.7", .6, 2, .7)):
    for n in (0, 8): line(f"{tag}, reach {n}", Bof(q * ms / sz ** 2) * pl, n, ok[n], True)
P("E. how far out a galaxy could keep a held charge that does not feel the outside pull (form B in motion, MBF: between 0.5 and 1 times sqrt(G M_b/g_out))")
for n in (0, 8): x_ = np.sqrt(q * A0 / np.maximum(med[n], 1e-16)); P(f"   reach {n}: sqrt(G M_b/g_out) in disc lengths (16, 50, 84) {np.percentile(x_, [16, 50, 84]).round(1)}; half of it inside 3 disc lengths for {np.mean(0.5 * x_ < 3):.2f} of the discs")

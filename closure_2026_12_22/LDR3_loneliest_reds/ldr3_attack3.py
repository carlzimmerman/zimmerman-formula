#!/usr/bin/env python3
"""LDR3 attacks on the final word (post hoc, after it was read; none changes it): halos weighed by the real number of companions (ldr3_count.py; B's for B and C, A's and B's mean for D and E); halos as the program gives them back from invented skies; each sample left out; the law's level free. Lead = chi2 halos - chi2 law, halos' level error 0.40, one slope error of 0.20 shared by all samples on both sides as in the judge, 9 needed. python3 -B ldr3_attack3.py -> ldr3_attack3.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from ldr3_final import *; from ldr3_judge import mocks; from scipy.stats import chi2 as X2; from scipy.optimize import minimize_scalar
def lead(y, C, h, se=0., free=False, cs=None):                      # h[n] = (ln level, slope) of the halos; one shared level shift (error 0.40) and one shared slope error se
    N = list(y); a = [np.concatenate([y[n] for n in N])]; V = np.zeros((2 * len(N),) * 2)
    for i, n in enumerate(N): V[2 * i:2 * i + 2, 2 * i:2 * i + 2] = C[n]
    u = np.tile([1., 0.], len(N)); s = np.tile([0., 1.], len(N)); V = V + SB ** 2 * np.outer(s, s); r = a[0] - np.concatenate([h[n] for n in N]); Q = np.zeros_like(V)
    for i, n in enumerate(N): Q[2 * i:2 * i + 2, 2 * i:2 * i + 2] = cs.get(n, 0) if cs else 0
    ch = r @ np.linalg.inv(V + Q + .16 * np.outer(u, u) + se ** 2 * np.outer(s, s)) @ r; Vi = np.linalg.inv(V); g = lambda A: (a[0] - A * u) @ Vi @ (a[0] - A * u); A = u @ Vi @ a[0] / (u @ Vi @ u); A = A if free else np.clip(A, np.log(.65), np.log(1.05)); return ch - g(A), ch, X2.sf(ch, 2 * len(N)), g(A), X2.sf(g(A), 2 * len(N) - 1), np.exp(A)
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); K = json.load(open(os.path.join(T3, "ka.json"))); Zb = {n: SRC["Zhang+22"][i] - SRC["UniverseMachine"][i] for i, n in enumerate(("0", "0.1"))}; mem = {}
    def sl(n, f, no): return mem.setdefault((n, f, no), J.simline("D" if n == "E" else n, f, no))
    def data(NM, f):
        y, C = {}, {}
        for n in NM: q = np.array(R(n, "")[f]); B = np.cov(q[1:].T); k = np.array(K[n]); y[n] = q[0]; C[n] = k * max(1., B[1, 1] / k[1, 1])
        return y, C
    bias = {(n, no): mocks(n, "halo", no)[:, :2].mean(0) - sl(n, "canonical", no)[0] for n in "BCDE" for no in ("0", "0.1")}; lb = {n: mocks(n, "law")[:, :2].mean(0) - [np.log(.76), 0] for n in "BCDE"}
    P("given back less put in, slope: halos " + ", ".join(f"{n} {no} dex {bias[n, no][1]:+.2f}" for n, no in bias) + "; law " + ", ".join(f"{n} {lb[n][1]:+.2f}" for n in lb))
    for f in FT:
        P(f"[{f}]"); sh = lambda l, t: P(f"  {l:62s} lead {t[0]:+6.1f}; halos {t[1]:5.1f} (p {t[2]:.3f}), law {t[3]:5.1f} (p {t[4]:.3f}) at {t[5]:.2f}"); y, C = data("BCDE", f)
        for no in ("0", "0.1"):
            sh(f"check: UniverseMachine, {no} dex", lead(y, C, {n: sl(n, f, no)[0] for n in y}, cs={n: sl(n, f, no)[1] for n in y})); sh(f"check: Zhang+22, {no} dex", lead(y, C, {n: sl(n, f, no)[0] + [0, Zb[no]] for n in y}, cs={n: sl(n, f, no)[1] for n in y}))
            yb = {n: y[n] - lb[n] for n in y}; sh(f"as given back, both sides: UniverseMachine, {no} dex", lead(yb, C, {n: sl(n, f, no)[0] + bias[n, no] - lb[n] for n in y}, cs={n: sl(n, f, no)[1] for n in y})); sh(f"as given back, both sides: Zhang+22, {no} dex", lead(y, C, {n: sl(n, f, no)[0] + bias[n, no] + [0, Zb[no]] for n in y}, cs={n: sl(n, f, no)[1] for n in y}))
            c = {n: json.load(open(os.path.join(T3, f"count_{n}_{no}.json")))[f] for n in "AB"}; q = {n: np.array(c[n]["q"]) for n in c}; r = {n: np.array(c[n]["counts"]) for n in c}; e = {n: np.hypot(q[n][1:, 1].std(), r[n][:, 1].std()) for n in c}; w = {n: 1 / e[n] ** 2 for n in c}; m = (w["A"] * q["A"][0] + w["B"] * q["B"][0]) / sum(w.values()); se = sum(w.values()) ** -.5
            sh(f"halos weighed by companions, {no} dex: B {q['B'][0, 1]:+.2f} ({e['B']:.2f}), mean {m[1]:+.2f} ({se:.2f})", lead(y, C, {n: q["B"][0] if n in "BC" else m for n in y}, se)); sh("  the same, their slope taken as exact", lead(y, C, {n: q["B"][0] if n in "BC" else m for n in y}, cs={n: sl(n, f, no)[1] for n in y}))
        for NM in ("CDE", "BDE", "BCE", "BCD", "DE"): y, C = data(NM, f); t = min((lead(y, C, {n: sl(n, f, no)[0] + [0, Zb[no]] for n in y}, cs={n: sl(n, f, no)[1] for n in y}) for no in ("0", "0.1")), key=lambda t: t[0]); sh(f"samples {NM} only, against Zhang+22", t)
        y, C = data("BCDE", f); t = min((lead(y, C, {n: sl(n, f, no)[0] + [0, Zb[no]] for n in y}, free=True, cs={n: sl(n, f, no)[1] for n in y}) for no in ("0", "0.1")), key=lambda t: t[0]); sh("the law's level free, against Zhang+22", t)
        for b in np.arange(2.2, -.05, -.1):
            if lead(y, C, {n: np.array([np.log(.67), b]) for n in y})[0] < 9: P(f"  halos with one slope for all samples and any level lose by 9 or more down to a slope of {b + .1:.1f}"); break
    open(os.path.join(H3, "ldr3_attack3.out"), "w").write("\n".join(O) + "\n")

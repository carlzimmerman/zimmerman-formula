"""WFI5: what losing companions in different ways does to the speeds of the rest at equal star mass. UniverseMachine against itself, nine classes, pairs from 30 to 300 kpc,
one bell curve and a flat floor inside 1500 km/s. Information only; kappa = 1/2, 5.41 and L* are FITTED."""
import json, os, sys
import numpy as np, wfi5_lib as L, wfi5_main as M
from scipy.special import erf
OUT = []; NBIN = 150; E = np.arange(NBIN + 1) * 10.; NBT = 40; WAYS = ("at random", "orphans first", "most stripped first", "deepest in 3D first", "lightest first", "slowest first (control)")
SG = np.exp(np.linspace(np.log(60), np.log(800), 160)); AA = np.linspace(.02, .995, 60)


def say(t): print(t, flush=True); OUT.append(t)


GB = np.diff(erf(E[None, :] / (np.sqrt(2) * SG[:, None])), axis=1); GB /= GB.sum(1)[:, None]


def width(h):
    """most likely ln width for a histogram of |dv| (grid, then a parabola)"""
    best = np.full(len(SG), -np.inf)
    for a in AA: best = np.maximum(best, np.log(a * GB + (1 - a) / NBIN) @ h)
    i = int(np.clip(best.argmax(), 1, len(SG) - 2)); y = best[i - 1:i + 2]; return np.log(SG[i]) + .5 * (y[0] - y[2]) / (y[0] - 2 * y[1] + y[2]) * np.log(SG[1] / SG[0])


def table(S, lm, s, n):
    """pairs of isolated hosts of sample s: class, ring, |dv| bin, 3D distance, galaxy, part of the box"""
    out = []; o = L.simsample(S, lm, s, seed=n); ms = np.random.default_rng([5, n]).random(len(lm)) < L.MEAS
    for x, p in zip(o, S["P"]):
        c = np.full(len(S["host"]), -1); c[x["u"]] = np.digitize(x["lm"], L.MB) - 1; k = (c[p["I"]] >= 0) & ms[p["J"]] & (lm[p["J"]] >= L.LC[s]) & (p["R"] >= 30) & (p["R"] < 500)
        I, J = p["I"][k], p["J"][k]; out.append((c[I], L.ringof(p["R"][k]), np.minimum(np.abs(p["dv"][k]) / 10, NBIN - 1).astype(int), p["r3"][k], J, S["cell"][S["host"][I]], p["R"][k] < 300))
    return [np.concatenate(v) for v in zip(*out)]


if __name__ == "__main__":
    W = L.cached("world", L.world); M.W, M.CNT = W, {}; M.SKY = {s: L.cached("sky_" + s, None) for s in L.SM}; S = L.cached("um", L.um); M.SIM = dict(um=S); base = M.simsum(M.BASE); g = np.random.default_rng(4); cm = np.vstack([np.ones(27), [np.bincount(g.integers(0, 27, 27), minlength=27) for _ in range(NBT)]]); J = {}
    kd = json.load(open(os.path.join(L.HERE, "wfi5_kids_real.json"))); ex = np.sqrt(max(kd["hat red above 11.1"][0] ** 2 - kd["um noise"] ** 2, 0.)); shr = np.exp(M.D(M.BASE, 0, base, per=True)[:, 0]); say("sky over simulation by class and ring, all hosts:"); [say(f"  {L.SM[i // 3]:4s} {L.MB[i % 3]:.1f}: " + " ".join(f"{x:.2f}" for x in shr[i])) for i in range(9)]
    def hist(t, keep=None):
        k = t[6] if keep is None else t[6] & keep; H = np.zeros((27, 3, NBIN)); np.add.at(H, (t[5][k], t[0][k], t[2][k]), 1.); return H
    Y = {w: [] for w in WAYS + ("base", "noisier star masses")}
    for si, s in enumerate(L.SM):
        lm, _ = L.remap(S["lm"], S["V"], L.number(W, s, 2720.)); H = {w: 0. for w in Y}
        for n in range(2):
            t = table(S, lm, s, n); H["base"] = H["base"] + hist(t); c, r, b, r3, j = t[:5]; rnd = g.random(len(c)); hosts = sum(np.bincount(np.digitize(x["lm"], L.MB) - 1, minlength=3) for x in L.simsample(S, lm, s, seed=n)); ln, _ = L.remap(S["lm"] + np.random.default_rng([8, n]).normal(0, ex, len(S["lm"])), S["V"], L.number(W, s, 2720.)); H["noisier star masses"] = H["noisier star masses"] + hist(table(S, ln, s, n))
            for w in WAYS:
                key = {"at random": rnd, "orphans first": rnd - 2. * S["orph"][j], "most stripped first": S["strip"][j] + 1e-4 * rnd, "deepest in 3D first": r3 + 1e-3 * rnd, "lightest first": lm[j] + 1e-4 * rnd, "slowest first (control)": b + rnd}[w]; keep = np.ones(len(c), bool)
                for i in range(3):
                    for q in range(5):
                        k = np.flatnonzero((c == i) & (r == q) & (r3 < 1000)); lost = int(round((1 - min(shr[3 * si + i, q], 1.)) * base[0, 3 * si + i, 0, q] * hosts[i] * L.MEAS)); keep[k[np.argsort(key[k])[:lost]]] = False
                H[w] = H[w] + hist(t, keep)
        for w in Y: X = np.tensordot(cm, H[w], (1, 0)); Y[w].append(np.array([[width(X[d, i]) for i in range(3)] for d in range(len(cm))]))
        print(s, flush=True)
    b = np.hstack(Y["base"]); say("way of losing companions: factor on the pull read from speeds (mean of nine classes), and by class")
    for w in WAYS + ("noisier star masses",):
        d = 2 * (np.hstack(Y[w]) - b); m = np.exp(d.mean(1)); v, e = m[0], m[1:].std(); mv = abs(v - 1) > .03 and abs(v - 1) > 3 * e; J[w] = [float(v), float(e), bool(mv)]; say(f"  {w:26s} {v:.3f} +- {e:.3f} {'MOVES THE SPEEDS' if mv else 'does not move them'} | " + " ".join(f"{x:.2f}" for x in np.exp(d[0])))
    json.dump(J, open(os.path.join(L.HERE, "wfi5_speeds.json"), "w"), indent=0); open(os.path.join(L.HERE, "wfi5_speeds.out"), "w").write("\n".join(OUT) + "\n")

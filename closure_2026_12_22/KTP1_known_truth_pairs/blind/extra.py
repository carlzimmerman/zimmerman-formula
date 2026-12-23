"""KTP1 blind, no vote: S of every row when P's own error from the box (block jackknife, 0.052 0.041 0.035 0.037 at P 0.69 0.59 0.70 0.87: as ln, below) is added to the ring errors; satellites' speeds in twins and exact return; half step and 10 km/s kick; X45."""
import grade as g; from grade import *
g.SC, nf = pooled(); BOXE = np.array([.052, .041, .035, .037]) / np.array([.687, .593, .705, .867])
def sb(D, e, p): e2 = e ** 2 + .05 ** 2 + BOXE ** 2; y = D - np.log(p); a, s = .5 * np.log(.876), .5 * .127 / .876; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return np.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
for f in M1.FT:
    for mu in ("0", {"canonical": "0.95", "alt": "0.76"}[f], "2", "3.5"):
        o = {}
        for R in ("main", "R1", "R2", "R3", "R4", "R5"):
            x = P(R, f, mu)
            if x is None: continue
            for i, n in enumerate(DR) if R == "main" else [(0, R)]: v = [sb(DD[i, k, 0], DD[i, k, 1], x[0]) for k in range(13)]; o[n] = round(float(min(v[0], np.mean(v[1:]))), 2)
        if o: print(f"{f} mu_K {mu}, box error added: weakest {min(o.values())} ({min(o, key=o.get)}); {o}")
for key, nm in (("s", "all"), ("sc", "two centrals"), ("st", "with a satellite")):
    e = raw("main", "canonical", "none", "", key); t = speeds("main", "canonical", "none", key=key); print(f"no slow fall, {nm}: exact return {np.round(e.mean(0), 1).tolist()} (first three seeds {np.round(e[:3].mean(0), 1).tolist()}); kicked twins {np.round(t, 1).tolist()}")
for nm, ks in (("whole step, kick 1", ("_k1",)), ("half step, kick 1", ("_0p5_k1",)), ("10 km/s kick", ("_k10",))):
    for mu in ("0", "2"):
        s, t = raw("main", "canonical", mu, ks[0], "s"), raw("main", "canonical", "none", ks[0], "s")
        if s is not None and t is not None: print(f"{nm}, canonical mu_K {mu}: P {np.round(s[:3].mean(0) / t[:3].mean(0), 3).tolist()}; twin {np.round(t[:3].mean(0), 1).tolist()}")
for f, mu in (("canonical", "0"), ("canonical", "2"), ("alt", "2")):
    x = P("X45", f, mu)
    if x is not None: v = [score(DD[0, k, 0], DD[0, k, 1], np.log(x[0])) for k in range(13)]; print(f"X45 (forward only, with merging), {f} mu_K {mu}: P {np.round(x[0], 3).tolist()} +- {np.round(x[1], 3).tolist()} ({x[2]} / {x[3]} throws), S main data row {v[0]:.2f} / {np.mean(v[1:]):.2f}")

"""BRK1 blind, known answer 2: planted braking and halo factors must come back. No companion counts of the sky are read; only the number and star masses of its lone hosts.
(a) mock counts from the reweighted simulation with counting noise (guessed from the simulation), box noise and the common errors, then the fit.
(b) is the halo factor right? the same light halos made another way: lone hosts found again after every host's star mass is raised (so that halos are lighter at equal star mass), then compared with the reweighted ones."""
from bb_fit import *
OUT = []
def say(s): print(s, flush=True); OUT.append(s)


def main_tables(A=A0, var="main", key="coll_main"):
    def make(): T, D, info = table(L.cached(key, None), lnw(var, A)); return T.astype("f4"), D
    return L.cached(f"T_{key}_{var}_{A:.3f}", make)


def relabel(S, s, up, n=0):
    """hosts' star masses raised by up (companions unchanged), lone hosts found again; net companions [class, bin, ring] at f = 1 with all orphans, and the mean halo mass per class"""
    lm, low = L.remap(S["lm"], S["V"], L.number(world(), s, 2720.)); ms = np.random.default_rng([5, n]).random(len(lm)) < L.MEAS; host = S["host"]; lh = lm[host] + up; use = (lh >= 10.6) & (lh < 11.7); mix = skymix(s); N = np.zeros((3, 5, 6)); W, M = np.zeros((2, 3))
    for P in S["P"]:
        k = use[P["I"]]; I, J, R, dv = (P[q][k] for q in ("I", "J", "R", "dv")); dm = lm[J] - lh[I]; near = np.zeros(len(host), bool); near[I[(dm > -.15) & ms[J]]] = True; near[I[(dm > 0) & ~ms[J] & (R < 300)]] = True; u = use & ~near; b = np.clip(np.digitize(lh, SB) - 1, 0, len(SB) - 2); c = np.digitize(lh, L.MB) - 1
        d = np.bincount(b[u], minlength=len(mix)); w = np.where(u, mix[b] / np.maximum(d[b], 1), 0.); rg = L.ringof(R); q = u[I] & (rg >= 0) & ms[J] & (lm[J] >= max(L.LC[s], CB[0])) & (lm[J] < CB[-1])
        np.add.at(N, (c[I[q]], np.digitize(lm[J[q]], CB) - 1, rg[q]), w[I[q]] / L.MEAS); W += np.bincount(c[u], w[u], 3); M += np.bincount(c[u], (w * np.log10(S["Mv"][host]))[u], 3)
    N /= W[:, None, None]; return N[..., :5] - N[..., 5:] * FAC, M / W


if __name__ == "__main__":
    t0 = time.time() if "time" in globals() else 0; T, D = main_tables(); Y, B = finish(T, D); C = poisson(T, D, nhosts()); g = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    say(f"constant A = {A0}; light halos and braking: net companions per host, near sample, all bins and rings, hosts 10.6-10.9 / 10.9-11.2 / 11.2-11.7")
    i1, h0 = int(np.flatnonzero(FG == 1.)[0]), int(np.flatnonzero(HG == 0)[0]); nm = [f"f {x:g}" for x in FG] + list(NOB)
    for w in (0, 5, 7, i1, 14, 17, 18, 19, 20): say(f"  {nm[w]:10s}: h 0: " + " ".join(f"{x:.3f}" for x in Y[w, h0].sum(0)[0].sum((-1, -2))) + ";  h -0.3: " + " ".join(f"{x:.3f}" for x in Y[w, 4].sum(0)[0].sum((-1, -2))) + ";  companions above 0.1 of a 10.9-11.2 host only (bins 3, 4): " + " ".join(f"{x:.3f}" for x in Y[w, h0].sum(0)[0, 1, 2:4].sum(-1)))
    F0 = Fit(Y[i1, h0].sum(0).ravel(), C, Y, B); say(f"cells used {F0.n} of 225")
    for f, h, o in ((0., (-.4, -.4, -.4), .5), (.35, (-.2, -.3, -.4), .5), (1., (0, 0, 0), .5), (1., (-.33, -.23, -.47), .5), (2.5, (0, .05, .1), .5)):
        for n in range(3 if len(sys.argv) < 3 else int(sys.argv[2])):
            y = PchipInterpolator(np.sqrt(FG), Y[:len(FG)].reshape(len(FG), -1), axis=0)(np.sqrt(f)).reshape(Y.shape[1:]); y = PchipInterpolator(HG, y, axis=0); m = np.stack([(y(h[c])[0] + o * y(h[c])[1])[:, c] for c in range(3)], 1)
            b = B[g.integers(len(B))] / B.mean(0); b = np.where(np.isfinite(b), b, 1); d = m * b * (1 + .07 * g.standard_normal((3, 1, 5, 1)) + .07 * g.standard_normal(5) + .10 * g.standard_normal(m.shape)); d = d.ravel() + g.multivariate_normal(np.zeros(225), C)
            r = Fit(d, C, Y, B).run(); say(f" planted f {f:.2f}, h " + " ".join(f"{x:+.2f}" for x in h) + f", o {o}: {text(r)}")
    S = L.cached("um_small", None)
    for s in ("near", "far"):
        a0, m0 = relabel(S, s, 0.)
        for up in (.12, .25):
            a, m = relabel(S, s, up); hh = m - m0; y = PchipInterpolator(HG, Y[i1].sum(1)[:, SM.index(s)], axis=0); t = np.stack([y(max(hh[c], -.5))[c] for c in range(3)]); z = y(0.); q = lambda v, k: " ".join(f"{x:+.2f}" for x in np.log(v[:, k].sum((-1, -2))))
            say(f"(b) {s}, hosts raised by {up}: halos lighter by " + " ".join(f"{x:+.2f}" for x in hh) + f"; ln change of companions (all rings) by host class, found again " + " ".join(f"{x:+.2f}" for x in np.log(a.sum((1, 2)) / a0.sum((1, 2)))) + ", reweighted " + " ".join(f"{x:+.2f}" for x in np.log(t.sum((1, 2)) / z.sum((1, 2)))) + "; within 150 kpc, found again " + " ".join(f"{x:+.2f}" for x in np.log(a[..., :3].sum((1, 2)) / a0[..., :3].sum((1, 2)))) + ", reweighted " + " ".join(f"{x:+.2f}" for x in np.log(t[..., :3].sum((1, 2)) / z[..., :3].sum((1, 2)))))
    open(os.path.join(HERE, "bb_known2.out"), "w").write("\n".join(OUT) + "\n")

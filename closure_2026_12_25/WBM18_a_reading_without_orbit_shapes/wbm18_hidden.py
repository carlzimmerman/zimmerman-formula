"""WBM18, made-up skies only: what a hidden star does to the sum and to the tail of fast pairs. Newton's engine of WBM8 on the real pairs' places, masses and errors, no real motion used.
argv: sample. Prints per bin of pull: the sum of pairs under UC with no hidden star; the same with a hidden star in every pair; the tail UC to UT; and the ratio of both (what one tail pair tells about the pairs below)."""
from wbm18_lib import *
BINS = np.array([0, .4, 1, 2.5, 6, 20, 100, 1e9]); NB = len(BINS) - 1


def table(D, v, N):
    y, u = y_of(D, v, N); b = np.digitize(D["gN"] / W.A0["can"], BINS) - 1; ok = np.isfinite(u) & (u < UT); lo = ok & (u < UC); B = lambda q, x=None: np.bincount(b[q], None if x is None else x[q], NB)
    return np.array([B(ok), B(lo), B(lo, y), B(lo, y * y), B(ok & ~lo)], float)


if __name__ == "__main__":
    name = sys.argv[1]; D = load(name); N = counts(); al = W.alpha_of(D["s"], np.array([1.502, 1.601, 1.014, .836])); Z = W.Size(SIZE); n = np.histogram(D["gN"] / W.A0["can"], BINS)[0]; print(name, "pairs", n); keep = {}
    for nm, kw, m in (("none", dict(f=0.), 12), ("published", dict(f=1.), 12), ("slow only", dict(f=1., slow=True), 12)):
        T = sum(table(D, W.sky(D, al, Z, np.random.default_rng([18, 5, i, len(nm)]), None, **kw), N) for i in range(m)); keep[nm] = T; mean = T[2] / T[1]; tail = T[4] / T[0]; print("%-3s %-10s sum" % (name, nm), np.round(mean, 3), "| tail", np.round(tail, 4), "| spread", np.round(np.sqrt(T[3] / T[1] - mean ** 2), 2))
        if nm != "none": m0 = keep["none"][2] / keep["none"][1]; lo = T[1] / T[0]; print("      per tail pair, excess of the sum over all pairs: %s" % np.round(lo * (mean - m0) / tail, 2), flush=True)
    np.savez(OUT / ("hidden_%s.npz" % name), **{k.replace(" ", "_"): v for k, v in keep.items()})

"""SUP2, post hoc cross-check of S1 and S2 (ADDENDUM_A4.md, A5.md): the blind program's own single galaxies on DECADE (unshifted centres; its rings, its random points, its errors), against the law without edge, with and without an outside pull. Star mass: a grid over its singles' distribution (0.1 dex noise is in the free factor). python3 -B sup2_singles_blind.py <singles .out> -> sup2_singles_blind.out. For information; gives no word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import numpy as np; from scipy.stats import chi2; from concurrent.futures import ProcessPoolExecutor; OUT = []
GE = np.r_[0., np.geomspace(.004, .13, 14)]; LM = np.array([10.6, 10.8, 11., 11.2])
def P(s): print(s, flush=True); OUT.append(s)
def tab(a):
    from sup2_outside import dsig_e, ring, XS, A0, KMS2; f, l = a; rng = np.random.default_rng(2); u = rng.normal(size=(8, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; return sum(np.array([ring(d) for d in dsig_e(XS, [(0, 0, 0)], [1.3 * 10 ** l], A0[f], 1000., [v * (g * g / (1 + g) * A0[f] / KMS2 + 1e-12) for g in GE])]) for v in u) / 8
if __name__ == "__main__":
    B = np.array([[float(v) for v in l.split("-", 1)[1].split()[1:4]] for l in open(sys.argv[1]) if l.strip()[:3] in ("100", "160", "250", "400", "630") and "-" in l[:6]]); y, e = B[:, 0], B[:, 1]; m = np.load(os.path.join(HERE, "..", "..", "_external_data", "sup2_blind", "lenses.npz"))["s_m"]; w = np.histogram(m, np.r_[LM - .1, 11.3])[0].astype(float); w /= w.sum(); jobs = [(f, l) for f in ("canonical", "alt") for l in LM]
    with ProcessPoolExecutor(4) as ex: T = np.array(list(ex.map(tab, jobs))).reshape(2, len(LM), len(GE), 5)
    P(f"blind program's singles, Msun/pc^2: {y} +- {e}")
    for i, f in enumerate(("canonical", "alt")):
        t = np.einsum("l,lgr->gr", w, T[i]); g = np.r_[0, np.geomspace(.004, .13, 300)]; q = np.array([[np.interp(x, GE, t[:, r]) for r in range(5)] for x in g]); A = (q * y / e ** 2).sum(1) / (q * q / e ** 2).sum(1); c = (((y - A[:, None] * q) / e) ** 2).sum(1); b = c.argmin(); k = g[c < c[b] + 1]
        P(f"{f}: law without edge or outside pull {np.round(t[0], 2)}, best factor {A[0]:.2f}, chi-square {c[0]:.1f} for 4, p {chi2.sf(c[0], 4):.1e}; best outside pull {g[b]:.3f} a0 ({k.min():.3f} to {k.max():.3f}), factor {A[b]:.2f}, chi-square {c[b]:.1f} for 3")
    open(os.path.join(HERE, "sup2_singles_blind.out"), "w").write("\n".join(OUT) + "\n")

"""WBM16 second program, step 5: made-up skies with hidden stars, after the recipe of WBM15's second program (s2_sky.py), with my own finder.
 python3 -B w2_sky.py KIND field|pairs first last [variant]     KIND C slow30 LO HI      -> sky_<where>_<kind>_<variant>_<first>.npz
Hidden stars from the record's population (rw1_comp), light centre followed over each star's own visits, noise = the MATCHED recipe. Every star gets a new hidden star in every set, NO cut is made here: whether it passes our cuts (RUWE below 1.4, no second peak, speed limit) is kept beside it and used as a weight later, so that the link between bend and RUWE can be fitted afterwards (w2_link.py).
Variant gauss (field): plain Gaussian noise in place of the turned left-overs, for k in part 1.
Field, kind C: also the halves, with and without the hidden star on the same noise.
Difference between field and pairs: field stars have no partner (no limit on the orbit from it), and a third star beside them does not remove them."""
from w2_lib import *
from w2_world import *
from w2_noise import make
sys.path[:0] = [os.path.join(ROOT, "closure_2026_12_05/DR4RW1_ruwe_model_recalibrated_on_dr4"), os.path.join(ROOT, "closure_2026_12_24/WBM11_what_makes_them_fast")]
import rw1_comp as R, wbm11_lib as WL
RATIO = dict(C=.935, slow30=.97, LO=.96, HI=.89)              # s2_run.sh: noise turned down so that the middle D with hidden stars is the real one
_x = np.log(np.geomspace(.08, 3, 2000)); _m = R.mg_of_mass_ext(np.exp(_x)); _o = np.argsort(_m); mass = lambda M: np.exp(np.interp(M, _m[_o], _x[_o]))


def orbit(C, t):
    """place on the sky (east, north) for orbit size 1 at times t (star, visit)"""
    c, s, C2, S2, ci, e = np.cos(C["om"]), np.sin(C["om"]), np.cos(C["Om"]), np.sin(C["Om"]), C["ci"], C["e"][:, None]; M = np.mod(C["M0"][:, None] + 2 * np.pi * t / C["Pyr"][:, None] + np.pi, 2 * np.pi) - np.pi; E = M + e * np.sin(M) / (1 - np.sin(M + e) + np.sin(M))
    for _ in range(9): E = E - np.clip((E - e * np.sin(E) - M) / (1 - e * np.cos(E)), -1, 1)
    x, y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); return (c * S2 + s * C2 * ci)[:, None] * x + (c * C2 * ci - s * S2)[:, None] * y, (c * C2 - s * S2 * ci)[:, None] * x + (-s * C2 - c * S2 * ci)[:, None] * y


def hidden(G, dist, sep, g, kind, field):
    """one hidden star (or none) per star: orbit, amplitude of the light centre in mas, true mass, flags"""
    MG = G - 5 * np.log10(dist / 10); ml = mass(MG); C = R.draw_companions(ml, sep, g, R.pop_of(kind if kind in ("LO", "HI") else "C")); has = C["has"] & ((C["Pyr"] > 30) if kind == "slow30" else True); u, v = orbit(C, np.zeros((len(G), 1))); a = C["a"] * 1e3 / dist; rho = np.hypot(u, v)[:, 0] * a / 1e3; res = rho >= 1.2; r = C["q"]; M1 = MG.copy()
    for _ in range(12): m1 = mass(M1); l = 10 ** (-.4 * (R.mg_of_mass_ext(r * m1) - M1)); l = np.where(res | ~np.isfinite(l), 0, l); M1 = MG + 2.5 * np.log10(1 + l)      # share the light
    m1 = mass(M1); G2 = R.mg_of_mass_ext(r * m1) + 5 * np.log10(dist / 10); C["amp"] = np.where(has, a * (l / (1 + l) - r / (1 + r)), 0); C["up"] = np.where(has, m1 * (1 + r), ml); C["ml"] = ml; C["has"] = has; C["flag"] = has & (((rho >= .15) & ~res & (G2 - G < 4)) | (res & (G2 < 20.7) & (not field))); return C


def rough_more(name, ratio, real):
    z = load(os.path.join(OUT, name)); return np.maximum(z["more"] - real * (1 - ratio), 0)


if __name__ == "__main__":
    kind, where, a, z = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); name = sys.argv[5] if len(sys.argv) > 5 else "base"; gs = name == "gauss"; v = "base" if gs else name; Q = Sample(); S, T = Q.S, Q.T; S.set_blocks(10. if v == "b10" else 4.); n = z - a; field = where == "field"; g = np.random.default_rng([161, field, ["C", "slow30", "LO", "HI"].index(kind), a, len(name)])
    if field: rows = Q.f; real = Q.k[v][0]; b = Q.bF[rows]; more = rough_more("more_%s.npz" % v, RATIO[kind], real)[b]; more = np.maximum(real * RATIO[kind] - 1, 0)[b] if gs else more; dist = 1000 / Q.C["parallax"][rows]; sep = np.full(len(rows), 1e12)
    else:
        P = WL.load("U"); pr = Q.w["pairs"]; P = {k: x[pr] for k, x in P.items() if isinstance(x, np.ndarray) and len(x) == 7386}; rows = np.r_[Q.i, Q.j]; real = Q.k[v][1]; b = Q.bP[rows]; more = rough_more("more_pairs.npz", RATIO[kind], real)[b]; dist = np.r_[P["d"], P["d"]]; sep = np.r_[P["sep"], P["sep"]] * 1e3
    N = len(rows); CC = [hidden(Q.G[rows], dist, sep, g, kind, field) for _ in range(n)]; mu = np.zeros((n, N, 2), np.float32)
    def add(q, k, ok, i):
        C = {x: y[k] for x, y in CC[i].items()}; t, s, c, e, use = S.pad(q, *(S.V[x] for x in "tsce"), T[v + "|use"])[1:]; h = C["has"]; W = np.zeros(ok.shape)
        if h.any(): e_, n_ = orbit({x: y[h] for x, y in C.items()}, t[h]); W[h] = np.where(ok[h], (e_ * s[h] + n_ * c[h]) * C["amp"][h][:, None], 0)
        if not field: _, X = S.design(q); iv = use / (np.where(ok, e * e, 1) + T[v + "|s2"][q][:, None]); Y = X[..., :5] * iv[..., None]; K = np.swapaxes(Y, 1, 2) @ X[..., :5] + 1e-12 * np.eye(5); mu[i, k] = np.linalg.solve(K, np.einsum("nvi,nv->ni", Y, W)[..., None])[:, 3:5, 0]
        return W
    seed = [162, a, len(kind), field]; halves = field and kind == "C"; F = None if field else np.full((n, N), np.nan, np.float32); assert len(np.unique(rows)) == N; D, H, A, x = make(S, T, v, rows, np.random.default_rng(seed), more, n, add, halves, F, gs); O = dict(rows=rows, D=D, x=x, b=b)
    if halves: O["H1"], O["A1"] = H, A; O["D0"], O["H0"], O["A0"], _ = make(S, T, v, rows, np.random.default_rng(seed), more, n, gauss=gs)
    for k in ("has", "flag"): O[k] = np.array([C[k] for C in CC])
    O["P"] = np.array([np.where(C["has"], C["Pyr"], 0) for C in CC])
    if not field:                                                # firmness; speed of every pair: Newton's orbit, false motion of both light centres, the pair finder's limit
        pool = np.load(os.path.join(EXT, "wbm5/sky_nohidden.npz"))["U|N"][:, pr].astype(float); m = len(pr); O["firm"] = F; O["v"] = np.zeros((n, m)); O["vok"] = np.zeros((n, m), bool)
        for i, C in enumerate(CC):
            up = np.sqrt((C["up"][:m] + C["up"][m:]) / (C["ml"][:m] + C["ml"][m:])); d = (mu[i, m:] - mu[i, :m]) * P["u"][:, None]; ca, sa = np.cos(P["axis"]), np.sin(P["axis"]); w = g.random(m) * 2 * np.pi; s0 = pool[g.integers(0, len(pool), m), np.arange(m)] * up; X_, Y_ = s0 * np.cos(w) + d[:, 0] * ca + d[:, 1] * sa, s0 * np.sin(w) - d[:, 0] * sa + d[:, 1] * ca; sp = np.hypot(X_, Y_); O["v"][i] = sp; O["vok"][i] = sp < P["lim"] + 2 * np.sqrt((X_ * P["long"]) ** 2 + (Y_ * P["short"]) ** 2) / np.maximum(sp, 1e-9)
    np.savez(os.path.join(OUT, "sky_%s_%s_%s_%d.npz" % (where, kind, name, a)), **O); say(where, kind, name, a, z, "stars with a hidden one %.3f, over the line %.4f (no cut yet)" % (O["has"].mean(), (D / middles(D.ravel(), np.tile(b, n))[b] > LINE).mean()))

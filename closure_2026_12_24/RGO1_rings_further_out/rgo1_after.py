"""RGO1 after the word, no votes: does this program give EQP1's number on EQP1's cuts? Why do the new discs differ: their mass? What of the gas-share trend itself in the new discs?
python3 -W ignore -B rgo1_after.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import rgo1 as Q; from rgo1 import *
BINS = ((0, 9.), (9., 9.6), (9.6, 10.2), (10.2, 10.7), (10.7, 13.))
def general(Z, cols):
    """fit with these columns in front of the mass term and the free curve"""
    X = np.concatenate([np.stack(cols, -1) * Z["mk"][..., None], design(Z)[..., 1:]], -1); Vi = invcov(Z); y = Z["y"] * Z["mk"]; XV = np.einsum("nkq,nkl->nql", X, Vi); Ai, bi = XV @ X, np.einsum("nql,nl->nq", XV, y); n = Z["mk"].sum(1) - 1.; top = n + 2 * np.sqrt(2 * n); w = np.ones(len(n)); pr = loose(X.shape[-1])
    for _ in range(4): b = np.linalg.solve(np.tensordot(w, Ai, 1) + pr, w @ bi); r = y - np.einsum("nkq,q->nk", X, b); c = np.einsum("nk,nkl,nl->n", r, Vi, r); w = np.minimum(1, top / np.maximum(c, 1e-9))
    return b, Ai, bi, w
def show(Z, cols, m=None): f = general(Z, cols); k = len(cols); e = redraw(f, idx=range(k)); return f[0][:k], e
fmt = lambda b, e: ", ".join(f"{u:+.3f} +- {v:.3f}" for u, v in zip(b, e))
def bybin(Z): return [Z["w"] * ((Z["m"] >= a) & (Z["m"] < c))[:, None] for a, c in BINS]
def main():
    D = get(); s = sets(D)
    for foot in A0:
        a0 = A0[foot]; P(f"== {foot}"); old = sub(D, D["new"] == 0)
        P("  1. from EQP1's number to this one, old discs:")
        for lab, kw, z in (("EQP1's cuts and errors (no beam cut, star size taken as exact)", dict(beams=0.), 0.), ("beam cut added", {}, 0.), ("star size error added, no beam cut", dict(beams=0.), 1.), ("both, as in the rules", {}, 1.)):
            keep = Q.SZ.copy(); Q.SZ[:] = keep * z; Z = table(old, a0, foot, **kw); f = fit(Z); P(f"     {lab:66s} {len(Z['x'])} discs {f[0][0]:+.3f} +- {redraw(f)[0]:.3f}"); Q.SZ[:] = keep
        P("  2. outward slope by ordinary mass, one free curve for all; what the truths give on the same discs (mean of 24 made-up skies)")
        A_ = sub(D, s["ALL"]); Z = table(A_, a0, foot); b, e = show(Z, bybin(Z)); Zs = table(A_, a0, foot, shift=True); bs, es = show(Zs, bybin(Zs)); rng = np.random.default_rng(77); T = {t: np.mean([general(q, bybin(q))[0][:5] for q in (table(fake(A_, t, rng, a0, foot), a0, foot) for _ in range(24))], 0) for t in ("LAW", "FULL", "MOSTER", "BEHROOZI")}
        for j, (lo, hi) in enumerate(BINS): c = (Z["m"] >= lo) & (Z["m"] < hi); P(f"     10^{lo:g} to 10^{hi:g}: {c.sum():3d} discs, seen {b[j]:+.3f} +- {e[j]:.3f}; against the full equation {bs[j]:+.3f} +- {es[j]:.3f} | formula {T['LAW'][j]:+.3f}, full equation {T['FULL'][j]:+.3f}, halos {T['MOSTER'][j]:+.3f} / {T['BEHROOZI'][j]:+.3f}")
        u = (Z["m"] - 10.)[:, None]; b, e = show(Z, [Z["w"], u * Z["w"]]); P(f"     as a straight line in mass: at 10^10, and per factor ten of mass: {fmt(b, e)}")
        P("  3. new against old at the same mass")
        N_ = np.zeros(len(D["ms"]), bool); N_[s["ALL"]] = True; ids = good(A_, a0, foot); isnew = (A_["new"][ids] == 1)[:, None]; b, e = show(Z, [Z["w"], u * Z["w"], isnew * Z["w"]]); P(f"     outward at 10^10, per factor ten of mass, extra in new discs: {fmt(b, e)}")
        for lab, lo, hi in (("below 10^9.3", 0, 9.3), ("above 10^9.3", 9.3, 13)):
            for w, k in (("old", ~isnew[:, 0]), ("new", isnew[:, 0])):
                c = k & (Z["m"] >= lo) & (Z["m"] < hi)
                if c.sum() >= 12: q = take(Z, c); f = fit(q); P(f"     {w}, {lab}: {c.sum()} discs {f[0][0]:+.3f} +- {redraw(f)[0]:.3f}")
        P("  4. the gas-share trend in the new discs, no outward term: gas share x fall of pull (the puzzle needs a number below 0); gas share x place in the disc")
        for w in ("NEW", "OLD", "ALL"): q = table(sub(D, s[w]), a0, foot); a = show(q, [q["x"][:, None] * -q["p"]]); c = show(q, [q["x"][:, None] * q["w"]]); P(f"     {w}: {len(q['x'])} discs, gas x fall of pull {fmt(*a)}; gas x log ring over disc length {fmt(*c)}")
        for lab, lo, hi in (("below 10^9.3", 0, 9.3), ("above 10^9.3", 9.3, 13)): q = take(Z, (Z["m"] >= lo) & (Z["m"] < hi)); a = show(q, [q["x"][:, None] * -q["p"]]); c = show(q, [q["x"][:, None] * q["w"], q["w"]]); P(f"     all discs {lab}: {len(q['x'])}, gas x fall of pull {fmt(*a)}; gas x outward and outward together {fmt(*c)}")
def good(D, a0, foot):
    """which discs table() keeps, in order"""
    i, r = D["id"], D["r"]; b = np.maximum(D["st"] + D["gs"], 1.); p = L10(b / r / a0); ok = (r >= D["Rd"][i]) & (r >= .98 * D["beam"][i]) & (p > LO) & (p < HI) & (b > 1) & (D["V"] > 0); q = np.unique(i[ok] * 100 + np.floor((p[ok] - LO) / STEP).astype(int)) // 100; return np.flatnonzero(np.bincount(q, minlength=len(D["ms"])) >= 2)
if __name__ == "__main__": main(); P(END); open(os.path.join(HERE, "rgo1_after.out"), "w").write("\n".join(Q.OUT) + "\n")

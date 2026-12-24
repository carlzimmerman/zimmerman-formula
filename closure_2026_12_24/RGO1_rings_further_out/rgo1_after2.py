"""RGO1 after the word, no votes, second part: how solid is the small discs' answer? Does leaving out rings within a beam also touch the usual gas-share reading?
python3 -W ignore -B rgo1_after2.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import rgo1_after as R; from rgo1_after import *
def nocurve(Z, col):
    """the usual reading: the law's curve taken as exact; own level, mass term, one column"""
    X = np.stack([col, (Z["m"][:, None] - 10.3) * -Z["p"]], -1) * Z["mk"][..., None]; Vi = invcov(Z); y = Z["y"] * Z["mk"]; XV = np.einsum("nkq,nkl->nql", X, Vi); Ai, bi = XV @ X, np.einsum("nql,nl->nq", XV, y); n = Z["mk"].sum(1) - 1.; top = n + 2 * np.sqrt(2 * n); w = np.ones(len(n))
    for _ in range(4): b = np.linalg.solve(np.tensordot(w, Ai, 1), w @ bi); r = y - np.einsum("nkq,q->nk", X, b); c = np.einsum("nk,nkl,nl->n", r, Vi, r); w = np.minimum(1, top / np.maximum(c, 1e-9))
    rng = np.random.default_rng(9); o = []
    for _ in range(400): q = np.bincount(rng.integers(0, len(w), len(w)), minlength=len(w)) * w; o.append(np.linalg.solve(np.tensordot(q, Ai, 1), q @ bi)[0])
    return b[0], np.std(o)
def main():
    D = get(); s = sets(D); mb = L10(10 ** D["ms"] + 10 ** D["mg"]); i = D["id"]
    for foot in A0:
        a0 = A0[foot]; P(f"== {foot}"); P("  5. discs below 10^9 alone, outward slope with their own curve in pull"); sm = s["ALL"] & (mb < 9.); one = lambda E, lab, **kw: (lambda Z: P(f"     {lab:58s} {len(Z['x'])} discs {fit(Z)[0][0]:+.3f} +- {redraw(fit(Z))[0]:.3f}"))(table(E, a0, foot, **kw)); S_ = sub(D, sm)
        one(S_, "all"); one(sub(D, sm & (D["src"] == 0)), "SPARC alone"); one(sub(D, sm & (D["src"] > 0)), "Apertif and WALLABY alone"); one(S_, "last ring out", drop=True); one(S_, "beyond two disc lengths", rmin=2.); one(S_, "gas 0.15 dex heavier", gas=.15); one(S_, "stars 0.3 dex lighter", stars=-.3); one(S_, "against the full equation", shift=True)
        j = S_["id"]; one(dict(S_, V=np.sqrt(S_["V"] ** 2 + 64. * S_["r"] / (2 * S_["Rd"][j]))), "pressure added, 8 km/s, gas thinning by e in 2 lengths"); one(sub(D, sm & (D["inc"] >= 45) & (D["inc"] <= 80)), "tilt 45 to 80")
        Z = table(S_, a0, foot); f = fit(Z); lo = [float(fit(take(Z, np.arange(len(Z["x"])) != k))[0][0]) for k in range(len(Z["x"]))]; P(f"     leaving out one disc at a time: {min(lo):+.3f} to {max(lo):+.3f}")
        rng = np.random.default_rng(5); T = {t: np.array([fit(table(fake(S_, t, rng, a0, foot), a0, foot))[0][0] for _ in range(60)]) for t in ("LAW", "FULL", "MOSTER", "BEHROOZI", "PLANT")}; P("     60 made-up skies each on these discs: " + ", ".join(f"{t} {v.mean():+.3f} +- {v.std():.3f}" for t, v in T.items()))
        P("  6. the usual gas-share reading (law's curve exact, gas share x fall of pull), and the outward slope, by how much of the centre is left out; old discs above 10^9")
        for b in (0., 1., 1.5, 2.):
            for lab, k in (("all old", D["new"] == 0), ("Apertif and WALLABY", (D["new"] == 0) & (D["src"] > 0))):
                Z = table(sub(D, k), a0, foot, beams=b); u = nocurve(Z, Z["x"][:, None] * -Z["p"]); f = fit(Z); P(f"     {lab:20s} rings from {b:g} beams: {len(Z['x'])} discs, usual gas reading {u[0]:+.3f} +- {u[1]:.3f}; outward {f[0][0]:+.3f} +- {redraw(f)[0]:.3f}")
        Z = table(sub(D, (D["new"] == 0) & (D["src"] == 0)), a0, foot); u = nocurve(Z, Z["x"][:, None] * -Z["p"]); f = fit(Z); P(f"     SPARC (no beam known): {len(Z['x'])} discs, usual gas reading {u[0]:+.3f} +- {u[1]:.3f}; outward {f[0][0]:+.3f} +- {redraw(f)[0]:.3f}")
        Z = table(sub(D, s["NEW"]), a0, foot); u = nocurve(Z, Z["x"][:, None] * -Z["p"]); P(f"     NEW discs: {len(Z['x'])}, usual gas reading {u[0]:+.3f} +- {u[1]:.3f}"); Z = table(sub(D, s["NEW"] & (mb >= 9)), a0, foot); u = nocurve(Z, Z["x"][:, None] * -Z["p"]); P(f"     NEW discs above 10^9: {len(Z['x'])}, usual gas reading {u[0]:+.3f} +- {u[1]:.3f}")
        P("  7. fair weight of the new discs above 10^9 beside the old ones"); a, b = (table(sub(D, k), a0, foot) for k in (s["NEW"] & (mb >= 9), s["OLD"])); fa, fb = fit(a), fit(b); ea, eb = redraw(fa)[0], redraw(fb)[0]; P(f"     new {fa[0][0]:+.3f} +- {ea:.3f}, old {fb[0][0]:+.3f} +- {eb:.3f}, apart by {abs(fa[0][0] - fb[0][0]) / math.hypot(ea, eb):.1f} errors")
if __name__ == "__main__": Q.OUT.clear(); main(); P(END); open(os.path.join(HERE, "rgo1_after2.out"), "w").write("\n".join(Q.OUT) + "\n")

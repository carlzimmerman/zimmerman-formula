"""OCL1, after the reading: the line-of-sight check for SMALL clusters only, with looser cuts, real and made-up. Does the looser check see fast stars that the member lists dropped?  -> ocl1_los_small.out"""
from ocl1_lib import *
C, m = table(), members(); k0, U = pick(m, C); BV = {}
for i in U: j = np.flatnonzero(k0 & (m["c"] == i)); BV[i] = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i])[4]
def groups(emax, need, col=(.6, 1.7), pmin=0., small=True, dr=None):
    more = m["Prob"] >= pmin; k, W = los_stars(dict(m, inrj=np.where(more, m["inrj"], 0)), C, U, emax=emax, need=need, col=col); W = W[C["NJ"][W] <= 250] if small else W; return k, W
def run(lab, G, W, ft="canonical", extra=0.):
    M, R = C["MassJ"][W], C["r50Jpc"][W]; N, L_ = np.log10(spread(M, R)), np.log10(spread(M, R, A0[ft])); Q = Los(G, N, L_ - N, extra); a, d = Q.best(); t = Q.l.sum(0); f = Q.FF[np.unravel_index(t.argmax(), t.shape)[1]]; say(f"   {lab:52s} A {a:+.2f} +- {max(d, Q.draws(100)):.2f}  share of doubles {f:.1f}"); return a
for emax, need in ((.4, 4), (.6, 4), (1., 5), (1.5, 8)):
    k, W = groups(emax, need); say(f"errors below {emax} km/s, {need} stars or more: {len(W)} small clusters, {int((k & np.isin(m['c'], W)).sum())} stars, middle error {np.median(m['e_RV'][k & np.isin(m['c'], W)]):.2f}")
    if len(W) < 3: continue
    J = [np.flatnonzero(k & (m["c"] == c)) for c in W]; G = [(m["RV"][j] - radial(m["RA_ICRS"][j], m["DE_ICRS"][j], BV[c]), m["e_RV"][j]) for c, j in zip(W, J)]
    run("real", G, W); run("real, 0.25 km/s of star-to-star offsets allowed for", G, W, extra=.25); run("real, errors 1.3 times", [(v, 1.3 * e) for v, e in G], W, extra=.25)
    M, R = C["MassJ"][W], C["r50Jpc"][W]
    for kind in ("Newton", "law"):
        a = []
        for seed in range(3):
            g = np.random.default_rng(seed); b = doubles_los(seed=66 + seed, share=.5, med=4.8, wid=2.3, m1=1.1); s = spread(M, R, A0["canonical"] if kind == "law" else None); H = [(g.normal(0, z, len(j)) + (g.random(len(j)) < .5) * b[g.integers(0, len(b), len(j))] + g.normal(0, .25, len(j)) + g.normal(0, 1, len(j)) * 1.15 * m["e_RV"][j], m["e_RV"][j]) for z, j in zip(s, J)]; a.append(run(f"made-up {kind}, errors 1.15 times those quoted, {seed}", H, W, extra=.25))
save("ocl1_los_small.out")

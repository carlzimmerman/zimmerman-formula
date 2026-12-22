#!/usr/bin/env python3
"""GOC2, after the word was read; changes no word. SPT map: (1) the other catalogued clusters cut out of every ring (GOC1's rule: their own R500, from 0.5 to 9 theta500 away); (2) are light clusters' centres painted over? (3) how the far shell and the neighbours' term trade off.
    python3 goc2_after.py read, zero -> work/cutout.npz, cutzero.npz (about 140 s each on a busy machine);   python3 goc2_after.py inner -> work/inner.npz (the map inside R500 alone, through the filter);   python3 goc2_after.py -> goc2_after.out"""
import sys; STAGE = sys.argv[1] if len(sys.argv) > 1 else "fit"; sys.argv = [sys.argv[0], "none"]
from goc2 import *
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
import goc2; goc2.P = P                                                                      # tell() prints through this P, so that its lines are saved too
BIG = np.where((C["M5"] > 0) & (C["th"] > 0) & (C["z"] > .003) & (C["pc"] < .5))[0]
class Holes:
    """the pixel mask with discs of other clusters added, for one place"""
    def __init__(s, base, F, discs): s.b, s.F, s.d = base, F, discs
    def __getitem__(s, q):
        i = int(np.searchsorted(s.F.off, q.start, side="right") - 1); j = np.arange(q.start, q.stop) - s.F.off[i]; f = s.F.phi0[i] + s.F.dphi[i] * j; o = np.asarray(s.b[q]) != 0
        for a, b, r in s.d: o |= np.cos(math.radians(b)) * s.F.cd[i] * np.cos(f - a) + math.sin(math.radians(b)) * s.F.sd[i] > math.cos(math.radians(r / 60))
        return o.astype("u1")
def discs(i, ra=None, de=None):
    ra, de, th = C["ra"][i] if ra is None else ra, C["de"][i] if de is None else de, C["th"][i]; j = BIG[BIG != i]; d = np.hypot(((C["ra"][j] - ra + 180) % 360 - 180) * math.cos(math.radians(de)), C["de"][j] - de) * 60; j = j[(d < 9 * th) & (d > .5 * th)]; return [(math.radians((C["ra"][k] + 180) % 360 - 180), C["de"][k], C["th"][k]) for k in j]
def init(p): global F, BAD, PR; F, BAD, PR = Field(), bad_pixels(), p
def cutone(i): th = C["th"][i]; d = discs(i); q = look(F, C["ra"][i], C["de"][i], th, prof=smooth(PR, SB2 / th), nbr=Neighbours(C["R5"][i] * (1 + C["z"][i]), C["DA"][i], C["z"][i]), bad=Holes(BAD, F, d)); return q[0][0], q[4][0], q[3], q[2], len(d)
def cutempty(a): i, ra, de = a; th = C["th"][i]; return look(F, ra, de, th, bad=Holes(BAD, F, discs(i, ra, de)))[0][0]
def inner(i):
    """ring means through the own filter of a map that holds only the pixels inside R500 of this cluster"""
    th = C["th"][i]; s, n = np.zeros(NB), np.zeros(NB)
    for r, j0, f, d, dy, p0 in F.rows(C["ra"][i], C["de"][i], 8 * th):
        x = d / th; k = np.minimum(np.searchsorted(XE, x, side="right") - 1, NB - 1); q = slice(F.off[r] + j0, F.off[r] + j0 + len(f)); y = np.asarray(F.y[q], float); g = (y != 0) & (np.asarray(BAD[q]) == 0); n += np.bincount(k[g], minlength=NB); y = y * (x <= 1)
        if y.any(): E = powers(f); y = y - (E @ (GL[:, 0] * (y @ E.conj() / F.n[r]))).real; s += np.bincount(k[g], y[g], NB)
    return s / np.maximum(n, 1)
if __name__ == "__main__":
    D = real(); g = C["M5"][D.i] <= GR[1]
    if STAGE == "read":
        od = np.argsort(-C["th"][D.i])
        with Pool(3, init, (shells3d(D.c5),)) as p: r = p.map(cutone, D.i[od], chunksize=1)
        k = np.argsort(od); r = [r[a] for a in k]; np.savez(os.path.join(WORK, "cutout.npz"), i=D.i, y=np.array([x[0] for x in r]), X=np.array([x[1] for x in r]), rms=np.array([x[2] for x in r]), good=np.array([x[3] for x in r]), n=np.array([x[4] for x in r])); print(f"{len(r)} clusters, {time.time() - T0:.0f} s")
    elif STAGE == "inner":
        with Pool(4, init, (None,)) as p: r = p.map(inner, D.i, chunksize=4)
        np.savez(os.path.join(WORK, "inner.npz"), i=D.i, y=np.array(r)); print(f"{len(r)} clusters, {time.time() - T0:.0f} s")
    elif STAGE == "zero":
        e = np.load(os.path.join(WORK, "empty.npz")); pos = {int(a): k for k, a in enumerate(e["i"])}; j = [(int(i), e["r"][pos[int(i)]][k, 4 * NB + 1], e["r"][pos[int(i)]][k, 4 * NB + 2]) for i in D.i for k in range(4)]
        with Pool(4, init, (None,)) as p: r = p.map(cutempty, j, chunksize=4)
        np.savez(os.path.join(WORK, "cutzero.npz"), i=D.i, y=np.array(r).reshape(len(D.i), 4, NB)); print(f"{len(j)} places, {time.time() - T0:.0f} s")
    else:
        P("After the word was read. Changes no word."); z = np.load(os.path.join(WORK, "cutout.npz")); A = C["A"][D.i]; y0 = np.load(os.path.join(WORK, "cutzero.npz"))["y"]; X = D.X.copy(); X[..., :NS8] = z["X"][..., :NS8]; X[..., -2:] = z["X"][..., -2:] / A[:, None, None]; ok = z["good"].min(1) > .3; lev = np.array([[np.average(y0[m].mean(1)[:, k], weights=(D.w / A ** 2)[m]) for k in range(NB)] for m in (g, ~g)]); Q = Data(D.i, U * (z["y"] - np.where(g[:, None], lev[0], lev[1])) / A[:, None], X, D.w, D.x, D.c5, D.V); P(f"1. Other catalogued clusters cut out: {(z['n'] > 0).sum()} of {len(D.i)} clusters have one or more within 9 theta500, {z['n'].sum()} discs; {(~ok).sum()} clusters lose more than 70 % of a ring and are left out")
        P("   Cutting bright spots out leaves the rest of the map slightly negative; that level is read at empty places with the same cut and taken off, by ring (1e-9): " + " ".join(f"{1e3 * x:+.0f}" for x in lev[0])); h0, h1 = fit2(D.take(~g & ok)), fit2(Q.take(~g & ok)); a0, a1 = fit2(D.take(g & ok)), fit2(Q.take(g & ok)); tell("graded, as graded", a0, h0); tell("graded, others cut out", a1, h1); tell("heavy, as graded", h0); tell("heavy, others cut out", h1)
        for n_, m in (("light", C["M5"][D.i] < 1.5e14), ("medium", g & (C["M5"][D.i] >= 1.5e14))): tell(f"{n_}, others cut out", fit2(Q.take(m & ok)), h1)
        z = np.load(os.path.join(WORK, "inner.npz")); assert (z["i"] == D.i).all(); H_ = Data(D.i, .5 * D.T + .5 * U * z["y"] / A[:, None], D.X, D.w, D.x, D.c5, D.V); a2, h2 = fit2(H_.take(g)), fit2(H_.take(~g)); P("2. The first mutation of check 6 again, with everything outside R500 halved all round the sky (goc2.py: only out to 8 R500). It does not test what it was meant to: the released map carries a wide dip round every cluster from the release's own filter, halving that too gives rings that no gas profile fits (see chi2), and the share read from them means nothing. The blind program's rings are the same and its fit is as bad (chi2 61.8), yet it reads 0.37"); tell(f"graded, all outside halved [{word(a2, h2)}]", a2, h2); tell("heavy, all outside halved", h2)
        open(os.path.join(HERE, "goc2_after.out"), "w").write("\n".join(OUT) + "\n")

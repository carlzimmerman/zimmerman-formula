"""WFI20 step 1: speeds and numbers of companions in the box when hosts are raised in star mass by u and the lone ones are found again. WFI4's pairs, losses and rule and WFI10's tables are used as they are; only the hosts' star masses change.
python3 -W ignore -B wfi20_box.py <desi|fresh> <noise> <draw> <A|C> <u> ... -> STORE20/pairs_<...>.npz (sums by star-mass bin, so that any mix of star masses can be taken later)
A: a galaxy is raised as host only. C: raised in every role, then neighbours are taken out at random until the number at each star mass is the sky's again.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys; sys.dont_write_bytecode = True; H20 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(H20), "WFI10_one_halo_for_all"))
import wfi10_box as W10; from wfi10_box import *; STORE20 = os.environ["WFI20_STORE"]
UPS = (-.20, -.10, 0., .10, .20, .30, .42, .55); NJ = 22; JC = np.repeat([0, 1, 2], [6, 6, 10])          # star-mass bins of 0.05 dex and their class
def thin(lm, u, r, top=12.6):
    """way C: chance that a raised galaxy stays, by star mass, so that raised and thinned galaxies have the numbers of the untouched ones"""
    e = np.arange(8.9, top, .1); a, b = np.histogram(lm, e)[0], np.histogram(lm + u, e)[0]; c = (e[1:] + e[:-1]) / 2; k = b > 30; return r.random(len(lm)) < np.interp(lm + u, c[k], np.minimum(a[k] / b[k], 1.))
def simpairs_up(den, o, seed, u, way, axes=(0, 1, 2)):
    """wfi4_lib.simpairs with one star mass for the role of host and one for the role of neighbour; at u = 0 the same numbers come out"""
    shells(o); g = simcat(); r = np.random.default_rng(seed); lm = np.log10(g["obs_sm"].astype(float)); lm = lm + o["noise"] * r.standard_normal(len(lm)); a = np.sort(lm)[::-1]; Vb = (250 / o["h"]) ** 3; t, n = den; p = np.interp(n * Vb, np.arange(1, len(a) + 1), a); lm = L.remap(lm, (p, t)); cut = min(LC.values()) - .15
    lh = lm + u; lj = lm if way == "A" or u == 0 else np.where(thin(lm, u, np.random.default_rng([20, seed])), lm + u, -9.); k = (lj > cut) | ((lh >= MC[0]) & (lh < MC[-1])); g, lh, lj, oj = g[k], lh[k], lj[k], orphans()[k]; BOX = 250.; VH = 100 * np.sqrt(OM / AS ** 3 + 1 - OM) * AS; kpc = 1e3 * AS / o["h"]; true = 1e3 * AS / HB; P, V = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); out = []
    for ax in axes:
        q = [0, 1, 2]; q.remove(ax); X = P[:, q] % BOX; ve = o["verr"] * r.standard_normal(len(lh)); s = (P[:, ax] + (V[:, ax] + ve) / VH) % BOX; rp = 1000. / kpc; kk = rp / (1500. / VH); Lz = BOX * kk; Q_ = np.c_[np.minimum(X, BOX * (1 - 1e-6)), np.minimum(s * kk, Lz * (1 - 1e-6))]; H = np.flatnonzero((lh >= MC[0]) & (lh < MC[-1])); T = cKDTree(Q_, boxsize=[BOX, BOX, Lz]); I, J = [], []
        for i0 in range(0, len(H), 5000): x = T.query_ball_point(Q_[H[i0:i0 + 5000]], rp * 1.4143, workers=2); m = np.array([len(y) for y in x]); I.append(np.repeat(np.arange(i0, i0 + len(m)), m)); J.append(np.concatenate([np.array(y, int) for y in x]))
        I, J = np.concatenate(I), np.concatenate(J); k = lj[J] > 0; I, J = I[k], J[k]; h = H[I]; w = lambda d: d - BOX * np.round(d / BOX); dx = w(X[J] - X[h]); R = np.sqrt((dx ** 2).sum(1)); dl = w(s[J] - s[h]) * VH; k = (J != h) & (R * kpc < 1000) & (np.abs(dl) < 1500); I, J, R, dl = I[k], J[k], R[k], dl[k]; oc = (np.floor(X[H] / BOX * 3).astype(int) @ [1, 3] + 9 * np.floor(P[H, ax] / BOX * 3).astype(int))
        out.append(dict(lm=lh[H], cen=g["upid"][H] == -1, Mv=g["m"][H] / HB, blk=np.clip(oc, 0, 26), I=I, J=J, R=R * kpc, dv=dl, lmj=lj[J], orph=oj[J], n=len(H)))
    return out
_den = {}
def table_up(nm, noise, draw, way, u):
    o = dict(OB[nm], noise=noise); shells(o)
    if nm not in _den: _den[nm] = places(nm)[0] if nm == "fresh" else skypairs("desi", OS["desi"])[1]
    B = simpairs_up(_den[nm], o, draw, u, way); r = np.random.default_rng(1000 + draw); PS = [[prep(T, s, o, see(T, s, o, r)) for T in B] for s in SM]; HV = np.zeros((3, len(CUT), 2, NJ, nb)); nh, nc, sy, Kn, Ko = np.zeros((5, 3, NJ))
    for si, s in enumerate(SM):
        for T, P in zip(B, PS[si]):
            u_ = P["ok"]; j = np.clip(((T["lm"] - MC[0]) / .05 + 1e-6).astype(int), 0, NJ - 1); y = np.log10(T["Mv"]); ko = net(T, s, o, P, T["orph"]); bc = lambda q, w=None: np.bincount(j[q], None if w is None else w[q], NJ); nh[si] += bc(u_); nc[si] += bc(u_ & T["cen"]); sy[si] += bc(u_ & T["cen"], y); Ko[si] += bc(u_, ko); Kn[si] += bc(u_, P["K"] - ko); R = T["R"][P["k"]]; oq = T["orph"][P["k"]].astype(int); jp = j[P["I"]]
            for ci, (a, b, W) in enumerate(CUT.values()): q = (R > a) & (R < b); HV[si, ci] += np.bincount((oq[q] * NJ + jp[q]) * nb + P["b"][q], minlength=2 * NJ * nb).reshape(2, NJ, nb)
    np.savez(os.path.join(STORE20, f"pairs_{nm}_{noise}_{draw}_{way}_{u:+.2f}.npz"), HV=HV, nh=nh, nc=nc, sy=sy, Kn=Kn, Ko=Ko)
def tables(nm, noise=0., draws=(1, 2), way="A", ups=UPS):
    """WFI10's tables with the raises in place of its weights: Y[cut, raise, q, 9], N[raise, q, 9], D[raise, 9]; star masses inside a class keep the shares of u = 0"""
    out = []
    for d in draws:
        g = lambda w, u: np.load(os.path.join(STORE20, f"pairs_{nm}_{noise}_{d}_{w}_{u:+.2f}.npz")); z0 = g("A", 0.); Y, N, D = np.full((len(CUT), len(ups), len(Q), 9), np.nan), np.zeros((len(ups), len(Q), 9)), np.zeros((len(ups), 9))
        for ui, u in enumerate(ups):
            z = g("C" if way == "C" and u > 0 else "A", u)
            for si in range(3):
                w = z0["nh"][si] / np.maximum(z["nh"][si], 1e-9) * (z["nh"][si] > 0)
                for c in range(3):
                    m = JC == c; k = 3 * si + c; yb = (w * z["sy"][si])[m].sum() / (w * z["nc"][si])[m].sum(); y0 = z0["sy"][si][m].sum() / z0["nc"][si][m].sum(); D[ui, k] = yb - y0; nn = (w * z["nh"][si])[m].sum()
                    for qi, q in enumerate(Q):
                        N[ui, qi, k] = (w * (z["Kn"][si] + q * z["Ko"][si]))[m].sum() / nn
                        for ci, (_, _, W) in enumerate(CUT.values()): Y[ci, ui, qi, k] = lnfit((w[m, None] * (z["HV"][si, ci, 0][m] + q * z["HV"][si, ci, 1][m])).sum(0), W)
        out.append(dict(Y=Y, N=N, D=D))
    B = {k: np.mean([x[k] for x in out], 0) for k in out[0]}; B["ess"] = np.ones((len(ups), 9)); B["j"] = np.mean([np.load(os.path.join(W10.STORE, f"box_{nm}_{noise}_{d}.npz"))["j"] for d in draws], 0); return B
if __name__ == "__main__":
    a = sys.argv[1:]; np.seterr(all="ignore")
    for u in a[4:]: t0 = time.time(); table_up(a[0], float(a[1]), int(a[2]), a[3], float(u)); print(*a[:4], u, f"{time.time() - t0:.0f} s", flush=True)

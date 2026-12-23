#!/usr/bin/env python3
"""LGX1 step 1: photons in rings. `empty`: 30 empty places per host in the host's own tile, the exposure at the hosts (their photons are thrown away unseen), and the beam from bright sources that are no host. `hosts`: the photons at the hosts, only after FROZEN_CRITERIA.md. Prints nothing about hosts but exposures. python3 -W ignore -B lgx1_stage.py empty | hosts -> _external_data/lgx1/ (outside git), lgx1_stage_empty.out, lgx1_stage_hosts.out"""
from lgx1_lib import *; from concurrent.futures import ProcessPoolExecutor; import time, warnings; warnings.simplefilter("ignore"); NE = 30
def sel():
    D = dict(np.load(os.path.join(XL, "hosts.npz"))); k = np.flatnonzero(np.isin(D["cl"], (0, 1, 2, 3, 5)) & (D["lm"] >= 10.6) & (D["lm"] < 11.8) & (D["sep"] < 2.5)); return D, k
def job(a):
    q, ra, de, z, sd, what = a; import logging; logging.disable(50); t = Tile(q); o = {}; x, y = t.w.all_world2pix(ra, de, 0); inside = (x > 60) & (y > 60) & (x < t.X.shape[1] - 60) & (y < t.X.shape[0] - 60); i = np.clip(np.round(y).astype(int), 0, t.X.shape[0] - 1), np.clip(np.round(x).astype(int), 0, t.X.shape[1] - 1); inside &= t.X[i] > 30; o["inside"] = inside; k = np.flatnonzero(inside)
    if what == "hosts": o["C"], o["T"], o["NP"], o["S0"] = t.rings(ra[k], de[k], z[k]); o["Cn"], o["Tn"], _, _ = Tile(q, mask=False).rings(ra[k], de[k], z[k]); return q, o
    _, o["T"], o["NP"], _ = t.rings(ra[k], de[k], z[k], keep=False); rng = np.random.default_rng(sd); n = len(k); er, ed = np.zeros((n, NE)), np.zeros((n, NE)); left = np.ones((n, NE), bool)
    for _ in range(200):
        if not left.any(): break
        a_, b_ = np.nonzero(left); s = np.sqrt(rng.uniform(.3 ** 2, 2.2 ** 2, len(a_))); p = rng.uniform(0, 2 * np.pi, len(a_)); d = de[k][a_] + s * np.sin(p); r = (ra[k][a_] + s * np.cos(p) / np.cos(np.radians(d))) % 360; X, Y = t.w.all_world2pix(r, d, 0); g = (X > 60) & (Y > 60) & (X < t.X.shape[1] - 60) & (Y < t.X.shape[0] - 60); h = np.zeros(len(g), bool); h[g] = t.X[np.round(Y[g]).astype(int), np.round(X[g]).astype(int)] > 30; er[a_[h], b_[h]], ed[a_[h], b_[h]] = r[h], d[h]; left[a_[h], b_[h]] = False
    C, T, _, S0 = t.rings(er.ravel(), ed.ravel(), np.repeat(z[k], NE)); o["eC"], o["eT"], o["eS0"] = C.reshape(n, NE, NR, 2), T.reshape(n, NE, NR), S0.reshape(n, NE); o["er"], o["ed"] = er, ed; o["bad"] = left.sum()
    # the beam: sources of 40 to 400 photons with no host within 2 arcmin and no other source within 5
    S = t.src; pr = []; wx, wy = S[:, 1], S[:, 0]; nn = np.array([np.sort(np.hypot(wx - a, wy - b))[1] if len(S) > 1 else 1e9 for a, b in zip(wx, wy)]) * 4 if len(S) else np.zeros(0); hh = np.array([np.hypot(x - a, y - b).min() for a, b in zip(wx, wy)]) * 4 if len(S) else np.zeros(0)
    for a, b in S[(S[:, 2] > 40) & (S[:, 2] < 400) & (nn > 300) & (hh > 120)][:, :2]:
        if not (80 < a < t.X.shape[0] - 80 and 80 < b < t.X.shape[1] - 80): continue
        yy, xx = np.mgrid[int(a) - 76:int(a) + 77, int(b) - 76:int(b) + 77]; Q = t.C.sum(0)[yy, xx]; cy, cx = a, b
        for _ in range(5): g = np.hypot(yy - cy, xx - cx) < 10; cy, cx = (Q * yy)[g].sum() / Q[g].sum(), (Q * xx)[g].sum() / Q[g].sum()
        r = np.hypot(yy - cy, xx - cx) * 4; e = np.r_[0, 10, 20, 30, 45, 60, 90, 120, 180, 300]; u = np.searchsorted(e, r.ravel(), side="right") - 1; g = u < 9; pr.append([np.bincount(u[g], Q.ravel()[g], 9), np.bincount(u[g], minlength=9)])
    o["beam"] = np.array(pr).reshape(-1, 2, 9); o["nsrc"] = len(S); o["cover"] = float((t.X * t.mask(S)).sum() / t.X.sum()); o["phot"] = [int(t.C.sum()), t.listed]; return q, o
if __name__ == "__main__":
    what = sys.argv[1]; t0 = time.time(); L = []
    def P(s): print(s, flush=True); L.append(s)
    D, k = sel(); tq = D["tiles"][D["tile"][k]]; J = [(str(q), D["ra"][k][tq == q], D["dec"][k][tq == q], D["z"][k][tq == q], 700 + n, what) for n, q in enumerate(np.unique(tq))]; P(__doc__.split("`hosts`")[0]); P(f"hosts near a tile {len(k):,}, tiles {len(J)}")
    with ProcessPoolExecutor(int(os.environ.get("NPROC", "4"))) as ex: R = dict(ex.map(job, J))
    keys = ("C", "T", "NP", "S0", "Cn", "Tn") if what == "hosts" else ("T", "NP", "eC", "eT", "eS0", "er", "ed"); idx = np.concatenate([k[tq == j[0]][R[j[0]]["inside"]] for j in J]); O = {a: np.concatenate([R[j[0]][a] for j in J]) for a in keys}; tl = np.concatenate([np.full(R[j[0]]["inside"].sum(), n) for n, j in enumerate(J)]); np.savez(os.path.join(XL, "hosts_counts.npz" if what == "hosts" else "empty.npz"), idx=idx, tl=tl, **O)
    if what == "empty":
        np.savez(os.path.join(XL, "beam.npz"), beam=np.concatenate([R[j[0]]["beam"] for j in J])); ph = np.array([R[j[0]]["phot"] for j in J]); P(f"photons inside the maps {ph[:, 0].sum():,}; the same from the survey's own images {ph[:, 1].sum():,}"); P(f"sources found per tile, median {np.median([R[j[0]]['nsrc'] for j in J]):.0f}; share of the exposed sky left after masking them {np.mean([R[j[0]]['cover'] for j in J]):.3f}")
        e = O["T"] / O["NP"]; P(f"hosts inside a map {len(idx):,}; exposure at 0 to 300 kpc after masking, median {np.median(e[:, :IN].mean(1)):.0f} s, 5 to 95 % {np.percentile(e[:, :IN].mean(1), 5):.0f} to {np.percentile(e[:, :IN].mean(1), 95):.0f}"); c = O["eC"].sum(3).sum((0, 1)); P(f"empty places {O['er'].size:,}, not placed {sum(R[j[0]]['bad'] for j in J)}; with a source of their own within 45 arcsec {(O['eS0'] > 0).mean():.4f}; rate per ring {np.round(c / O['eT'].sum((0, 1)) / (4 / 60) ** 2 * 1e3, 3).tolist()} e-3 counts/s/arcmin2")
    else: P(f"hosts read {len(idx):,}")
    P(f"[{time.time() - t0:.0f} s]"); open(os.path.join(HERE, f"lgx1_stage_{what}.out"), "w").write("\n".join(L) + "\n")

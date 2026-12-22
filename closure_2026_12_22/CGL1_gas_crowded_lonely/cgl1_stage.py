#!/usr/bin/env python3
"""CGL1 step 1 (6b871b065d): read both maps at RGX1's lenses, at 3 empty places per lens and at the X-ray hosts. Prints counts and empty-sky numbers only, no value at a lens. -> _external_data/cgl1/rings.npz (outside git), cgl1_stage.out"""
from cgl1_lib import *; from concurrent.futures import ProcessPoolExecutor
L = []
def P(s): print(s, flush=True); L.append(s)
R = os.path.join(REPO, "_external_data", "rgx1"); Q, F = np.load(os.path.join(R, "lens.npz")), np.load(os.path.join(R, "flags.npz")); ra, de, z, mid = (Q[k] for k in ("ra", "dec", "z", "mid")); use = np.flatnonzero(((mid >= 10.9) & (mid < 11.3)) | F["hx"]); da = DA(z)
def job(a):
    k, r, d, s = a; m = openmap(k); o = [rings(m, x, y, v) for x, y, v in zip(r, d, s)]; return np.array([q[0] for q in o]), np.array([q[1] for q in o])
def read(ex, k, r, d, s): c = np.array_split(np.arange(len(r)), 24); o = list(ex.map(job, [(k, r[i], d[i], s[i]) for i in c])); return np.concatenate([x[0] for x in o]), np.concatenate([x[1] for x in o])
if __name__ == "__main__":
    rng = np.random.default_rng(20261224); out = dict(use=use)
    with ProcessPoolExecutor(4) as ex:
        E = []; j = np.repeat(use, 3); left = np.arange(len(j)); rr, dd = np.zeros(len(j)), np.zeros(len(j)); ES = {k: np.full((len(j), NB), np.nan) for k in MAPS}
        for it in range(6):                                                                           # an empty place on a blank patch is drawn again
            s, p = rng.uniform(.5, 2, len(left)), rng.uniform(0, 2 * np.pi, len(left)); i = j[left]; rr[left] = (ra[i] + s * np.cos(p) / np.cos(np.radians(de[i]))) % 360; dd[left] = de[i] + s * np.sin(p); bad = np.zeros(len(left), bool)
            for k in MAPS: v, sd = read(ex, k, rr[left], dd[left], da[i]); ES[k][left] = v; bad |= ~(sd > BLANK)
            left = left[bad]
            if not len(left): break
        P(f"lenses read {len(use):,}; empty places {len(j):,}, still blank after 6 draws {len(left)}")
        for k in MAPS:
            v, sd = read(ex, k, ra[use], de[use], da[use]); e = ES[k]; e[left] = np.nan; out["y_" + k], out["ok_" + k], out["e_" + k] = v, sd > BLANK, e.reshape(-1, 3, NB); P(f"{k}: lenses on usable map {np.mean(sd > BLANK):.4f}; empty places mean {np.round(np.nanmean(e, 0) * 1e8, 2)}e-8, scatter {np.round(np.nanstd(e, 0) * 1e6, 2)}e-6")
    np.savez(os.path.join(W_, "rings.npz"), era=rr.reshape(-1, 3), ede=dd.reshape(-1, 3), **out); open(os.path.join(HERE, "cgl1_stage.out"), "w").write("\n".join(L) + "\n")

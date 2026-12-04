#!/usr/bin/env python3
"""DR4FA1 second path for the headline C1 (criteria e08b30c962, section 6): inverse-probability weights in 28 fine
log g_N bins, weighted medians over the whole pool, the same per-pair weights on every mock sky.  Separate code: it reads
the pool cache directly and uses none of fa1_common's cell functions.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B fa1_check.py
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4fa1_work")
Gc, MSUN, KAU, VTCAP = 6.674e-11, 1.989e30, 1e3 * 1.495978707e11, 6.0
NF, NB = 28, 200


def wmed(x, w):
    o = np.argsort(x); x, w = x[o], w[o]
    c = np.cumsum(w)
    return x[np.searchsorted(c, 0.5 * c[-1])]


def main():
    out = {}; lines = []
    for t in ("U", "V"):
        z = np.load(os.path.join(WORK, f"fa1_pool_{t}.npz"))
        s, vt, M, m, ss, sv = z["s"], z["vt"], z["M"], z["m"], z["sky_s"], z["sky_v"]
        lg = np.log10(Gc * M * MSUN / (s * KAU) ** 2)
        lgs = np.log10(Gc * M[None, :] * MSUN / (ss * KAU) ** 2)
        e = np.percentile(lg, np.linspace(0, 100, NF + 1)); e[0], e[-1] = -np.inf, np.inf
        fb = np.clip(np.digitize(lg, e) - 1, 0, NF - 1)
        fbs = np.clip(np.digitize(lgs, e) - 1, 0, NF - 1)
        # halves of m inside each fine bin (own ranking)
        faint = np.zeros(len(s), bool)
        for k in range(NF):
            ib = np.where(fb == k)[0]
            r = np.argsort(np.argsort(m[ib], kind="mergesort"), kind="mergesort")
            faint[ib] = r >= len(ib) / 2.0
        # per-pair weights: N_pool,k / N_half,k (data counts), the mock pair takes the weight of its own mock fine bin
        npool = np.bincount(fb, minlength=NF).astype(float)
        nf = np.bincount(fb[faint], minlength=NF).astype(float); nbr = np.bincount(fb[~faint], minlength=NF).astype(float)
        wf, wb = npool / np.maximum(nf, 1), npool / np.maximum(nbr, 1)
        # normalisation: mean over skies of each fine bin's median mock vtilde
        nrm = np.zeros(NF)
        for k in range(NF):
            nrm[k] = np.mean([np.median(sv[j][(fbs[j] == k) & (sv[j] < VTCAP)]) for j in range(64)])

        def stat(v, b):
            ok = v < VTCAP
            x = v / nrm[b]
            F = ok & faint; B = ok & ~faint
            return wmed(x[F], wf[b[F]]) - wmed(x[B], wb[b[B]])
        d_data = stat(vt, fb)
        d_sky = np.array([stat(sv[j], fbs[j]) for j in range(64)])
        val = d_data - d_sky.mean()
        rng = np.random.default_rng(424242 + (0 if t == "U" else 1))
        bs = []
        for _ in range(NB):
            i = rng.integers(0, len(s), len(s))
            ok = vt[i] < VTCAP
            x = vt[i] / nrm[fb[i]]; f = faint[i]
            bs.append(wmed(x[ok & f], wf[fb[i][ok & f]]) - wmed(x[ok & ~f], wb[fb[i][ok & ~f]]))
        sig = float(np.hypot(np.std(bs, ddof=1), d_sky.std(ddof=1) / 8.0))
        out[t] = dict(C1_2=float(val), sig=sig, z=float(val / sig), data_raw=float(d_data), mock_mean=float(d_sky.mean()))
        lines.append(f"{t}: C1 second path (IPW, 28 fine log g_N bins) {val:+.4f} +- {sig:.4f} (z {val / sig:+.2f}); "
                     f"data raw {d_data:+.4f}, mock mean {d_sky.mean():+.4f}")
    json.dump(out, open(os.path.join(HERE, "fa1_check.json"), "w"), indent=1)
    lines.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only.")
    open(os.path.join(HERE, "fa1_check.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

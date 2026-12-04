#!/usr/bin/env python3
"""DR4RS1 second path for the headline (criteria 73fb611c49, section 3): inverse-probability weights in 28 fine sub-bins
(each wide bin quartered in log s), vtilde / modmed(bin), one weighted median per group over the whole wide pool, the same
per-pair weights on each of the 64 mock skies (mock pairs by their mock s); D2 = [wmed(data removed) - mean wmed(mock removed)]
- [same for kept]; error from 200 weighted bootstraps plus SD_skies / 8.  Own code: reads only the per-pair arrays rs1_run.py
saved (s, vtilde, wide / removed / kept masks, model medians) and the sky file; no cell function of DR4ZX1 or rs1_run.
POST HOC, information only.  No network.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B rs1_check.py
"""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4rs1_work")
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
EDGES = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
WIDE = EDGES[5:]
FINE = np.concatenate([np.exp(np.linspace(np.log(lo), np.log(hi), 5))[:-1] for lo, hi in zip(WIDE[:-1], WIDE[1:])] + [[30.0]])
VTCAP = 6.0
NBOOT = 200
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."


def wmed(x, w):
    o = np.argsort(x)
    c = np.cumsum(w[o])
    return float(x[o][np.searchsorted(c, 0.5 * c[-1])])


def main():
    out, lines = {}, []
    for ti, t in enumerate(["U", "V"]):
        z = np.load(os.path.join(WORK, f"rs1_inputs_{t}.npz"))
        s, vt, wide, rem, kept, modmed = z["s"], z["vt"], z["wide"], z["rem"], z["kept"], z["modmed"]
        fk = np.searchsorted(FINE, s, "right") - 1
        fk = np.where(wide & (fk >= 0) & (fk < 28), fk, -1)
        Npool = np.bincount(fk[fk >= 0], minlength=28).astype(float)
        w = np.zeros(len(s))
        for grp in (rem, kept):
            Ng = np.bincount(fk[grp & (fk >= 0)], minlength=28).astype(float)
            m = grp & (fk >= 0)
            w[m] = Npool[fk[m]] / Ng[fk[m]]
        def normv(s_, v_):
            j = np.searchsorted(EDGES, s_, "right") - 1
            ok = (j >= 5) & (j < 12) & (v_ < VTCAP)
            return np.where(ok, v_ / modmed[np.clip(j, 0, 11)], np.nan), ok
        xd, okd = normv(s, vt)
        sk = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        Hs, Hv = sk["H0_s"].astype(float), sk["H0_v"].astype(float)
        res = {}
        for nm, grp in (("removed", rem), ("kept", kept)):
            m = grp & okd & (w > 0)
            dval = wmed(xd[m], w[m])
            rng = np.random.default_rng([20261269000, ti, 0 if nm == "removed" else 1])
            ii = np.flatnonzero(m)
            bs = [wmed(xd[ii[b]], w[ii[b]]) for b in (rng.integers(0, len(ii), len(ii)) for _ in range(NBOOT))]
            mk = []
            for k in range(Hs.shape[0]):
                xm, okm = normv(Hs[k], Hv[k])
                mm = grp & okm & (w > 0)
                mk.append(wmed(xm[mm], w[mm]))
            mk = np.array(mk)
            res[nm] = dict(data=dval, boot_sd=float(np.std(bs, ddof=1)), mock_mean=float(mk.mean()), mock_sd=float(mk.std(ddof=1)), n=int(m.sum()))
        D2 = (res["removed"]["data"] - res["removed"]["mock_mean"]) - (res["kept"]["data"] - res["kept"]["mock_mean"])
        s2 = math.sqrt(sum(res[g]["boot_sd"] ** 2 + res[g]["mock_sd"] ** 2 / Hs.shape[0] for g in res))
        D1, s1 = float(z["headline_D"]), float(z["headline_sig"])
        agree = abs(D1 - D2) <= s1 and not ((abs(D1 / s1) >= 2 or abs(D2 / s2) >= 2) and np.sign(D1) != np.sign(D2))
        out[t] = dict(D2=D2, sig2=s2, z2=D2 / s2, D1=D1, sig1=s1, agree=bool(agree), groups=res)
        ln = (f"{t}: D2 = {D2:+.4f} +- {s2:.4f} (z {D2 / s2:+.2f}); headline D = {D1:+.4f} +- {s1:.4f}; |D - D2| = {abs(D1 - D2):.4f} "
              f"(tolerance {s1:.4f}) -> {'AGREE' if agree else 'DISAGREE'}")
        print(ln, flush=True); lines.append(ln)
    json.dump(out, open(os.path.join(HERE, "rs1_check.json"), "w"), indent=1)
    open(os.path.join(HERE, "rs1_check.out"), "w").write("DR4RS1 second path. " + HDR + "\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

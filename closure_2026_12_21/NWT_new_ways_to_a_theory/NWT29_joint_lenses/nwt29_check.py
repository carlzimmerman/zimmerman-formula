#!/usr/bin/env python3
"""NWT29 check of the certificates, written apart from the solver (imports nothing from nwt29_core.py). For every stored box of levels it rebuilds the quadratic
at the stored tangent point with plain sums, takes the least value over the corners, checks that the boxes tile the whole range of levels, that this range holds the
levels of random members, and that no random or near-best member of the class lies under the floor.
    nice -n 10 python3 -B nwt29_check.py  -> nwt29_check.out ; exit 0 iff all hold. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
np.seterr(all="ignore"); H = os.path.dirname(os.path.abspath(__file__)); Z = dict(np.load(os.path.join(H, "cache", "response.npz"))); K = dict(np.load(os.path.join(H, "cache", "kids.npz"))); C = np.load(os.path.join(H, "certificates.npz")); J = json.load(open(os.path.join(H, "nwt29.json"))); OUT = []; good = True; rng = np.random.default_rng(11)
def say(ok, t): global good; good &= bool(ok); l = ("PASS  " if ok else "FAIL  ") + t; print(l, flush=True); OUT.append(l)
RG, IX = Z["RG"], Z["IX"]; bn = IX // 15; hf = 150.0 / 199.0; iK = np.linalg.inv(K["CK"][IX][:, IX]); iR = hf * np.linalg.inv(K["CR"][IX][:, IX]); dK, dR = K["dK"][IX], K["dR"][IX]; G = []
for b in range(4): r = np.array([i for i, x in enumerate(IX) if x // 15 == b and 0.08 <= Z["RR"][x % 15] <= 0.45]); M = np.zeros((48, 48)); M[np.ix_(r, r)] = np.linalg.inv(K["CR"][np.ix_(IX[r], IX[r])]); G.append(M)
def model(q, lg_mass_terms):
    """60 numbers from a function lg M_b -> enclosed mass on RG, lens by lens (no shared response per mass)"""
    o = Z["PTA"][q].reshape(60).copy(); st = lambda l: np.diff(lg_mass_terms(l), prepend=0.0)
    for w, l in zip(Z["WL"], Z["lgl"]): o += np.outer(w, Z["L15"] @ st(l)).ravel()
    for a, l in zip(Z["NBA"][q], Z["lgn"]): o += (a @ st(l)).ravel()
    for b in range(4): o[15 * b:15 * b + 15] += Z["HOST"][b] @ st(Z["HM"][b])
    return o[IX]
for q, f in enumerate(("canonical", "alt")):
    A = float(Z["QU"][q]); rt = lambda l: float(Z["rta"][q][np.argmin(abs(Z["lga"] - l))]); m0 = model(q, lambda l: 0.5 * 10 ** l + np.sqrt(0.25 * 10 ** (2 * l) + 10 ** l * A * RG ** 2))
    for dex, nb in ((0.3, 4), (0.15, 8)):
        cols = []
        for g in range(7):
            for j in range(nb):
                lo, hi = 10 ** (-dex * (nb - j)), 10 ** (-dex * (nb - j - 1))
                def bump(l): c = min(max(l, 9.0), 12.0); return max(0.0, 1 - abs(c - (9 + 0.5 * g)) / 0.5) * 10 ** l * np.clip(np.log(RG / (lo * rt(l))) / math.log(hi / lo), 0, 1)
                cols.append(model(q, bump) - Z["PTA"][q].reshape(60)[IX])
        B = np.array(cols).T
        def ex(th, full=False):
            m = m0 + B @ th; L = np.array([(m @ P @ dR) / (m @ P @ m) for P in G]); r = dK - m; t = dR - L[bn] * m; e = (r @ iK @ r - 73.68, t @ iR @ t - 68.71); return (e, L) if full else max(e)
        for key in [k[:-3] for k in C.files if k.startswith(f"{f}|{dex}|") and k.endswith("|lo")]:
            s = float(key.split("|")[2]); lo, hi, tau, mu, TH = (C[f"{key}|{k}"].astype(float) for k in ("lo", "hi", "tau", "mu", "th")); fl = np.inf; psd = np.inf; cache = {}
            for i in range(len(tau)):
                kk = (tau[i], *mu[i])
                if kk not in cache: Q = (1 - tau[i]) * iR + sum(mu[i, b] * G[b] for b in range(4)); cache[kk] = (Q, (1 - tau[i]) * iR @ dR + 0.5 * sum(mu[i, b] * G[b] @ dR for b in range(4)), np.linalg.eigvalsh((Q + Q.T) / 2)[0])
                Q, g, ev = cache[kk]; psd = min(psd, ev); m = m0 + B @ TH[i]; L = (lo[i] + hi[i]) / 2; u = L[bn] * m; r = m - dK; val = tau[i] * (r @ iK @ r - 73.68) + (1 - tau[i]) * (dR @ iR @ dR - 68.71) + u @ Q @ u - 2 * g @ u; gm = 2 * tau[i] * iK @ r; gu = 2 * (Q @ u - g); least = np.inf
                for c in range(16):
                    l = np.array([hi[i, b] if c >> b & 1 else lo[i, b] for b in range(4)])[bn]; w = gm + l * gu; gain = (w @ B).reshape(7, nb); least = min(least, val - gm @ m - gu @ u + w @ m0 + s * np.minimum(gain.min(1), 0).sum())
                fl = min(fl, least)
            a, z = lo.min(0), hi.max(0); vol = float(np.prod(hi - lo, axis=1).sum() / np.prod(z - a)); mem = [ex((rng.dirichlet(np.full(nb, 0.3), 7) * s * rng.choice([1.0, rng.uniform()], (7, 1))).ravel(), True) for _ in range(1500)]; Ls = np.array([x[1] for x in mem]); st = J[f]["joint"][str(dex)]["floor"] if key.endswith("|5.41") else J[f]["share"][str(dex)]["floor"]
            pts = [max(x[0]) for x in mem]
            if key.endswith("|5.41"):
                tb = np.array(J[f]["joint"][str(dex)]["th"])
                for _ in range(1500): t = np.maximum(tb + rng.normal(0, 0.2, tb.size) * (rng.random(tb.size) < 0.4), 0).reshape(7, nb); t *= np.minimum(1, s / np.maximum(t.sum(1, keepdims=True), 1e-9)); pts.append(ex(t.ravel()))
                say(abs(ex(tb) - J[f]["joint"][str(dex)]["value"]) < 1e-3, f"{key}: best value recomputed {ex(tb):+.3f}")
            cov = (lambda p: ((p[:, None] >= lo[None]) & (p[:, None] <= hi[None])).all(2).sum(1).min() >= 1)(a + (z - a) * rng.random((2000, 4))); inside = cov and bool(np.all(Ls >= a - 1e-9) and np.all(Ls <= z + 1e-9)); say(fl > st - 2e-3 and abs(vol - 1) < 1e-9 and psd > 0 and inside and min(pts) >= fl, f"{key}: floor {fl:+.3f} (solver {st:+.3f}) from {len(tau)} boxes; they fill the range (volume {vol:.6f}, 2000 random points covered); least eigenvalue {psd:.1e}; levels of 1500 members inside; lowest of {len(pts)} members {min(pts):+.2f}")
open(os.path.join(H, "nwt29_check.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if good else 1)

#!/usr/bin/env python3
"""DR4KN1 second path for the exponent (FROZEN_CRITERIA.md section 4; criteria a8fa3e3cb7). Independent code: its own
cell grouping (a dictionary over pair cells), its own references, and a different fit: per sample,
E(cell) = o_c + A L((-<log10 s> - t_c) / w) with a free onset t_c per mass class (shared A, w = 0.25), scipy least_squares from
several starts; then the weighted straight line t_c = z0 - p2 <log10 M>_c gives p2. Run on the data and on the templates'
calibration skies (information). Reads kn1_result.json (path 1) for the PASS check.
POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B kn1_second_path.py <catalogue U> <catalogue V> <scratch dir> [nproc]
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import sys, os
sys.dont_write_bytecode = True
import csv, hashlib, json, math, warnings
import multiprocessing as mp
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."
SHA = {"U": "d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199",
       "V": "f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3"}
MASS_EDGES = (0.98, 1.24, 1.51, 1.86)
SEP_EDGES = (0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0)
DROPPED = {"U": set(), "V": {(0, 11), (4, 0)}}
WIDTH = 0.25
TEMPLATES = ["H0tw", "TP6_canonical", "TP6_alt", "H2_canonical", "H2_alt", "COMP", "CC", "CHI"]
GLB = {}
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s); print(s, flush=True)


def keyof(s, M):
    """(mass class, separation bin) per pair, or None."""
    if not (0.3 <= s < 30.0):
        return None
    k = sum(M >= e for e in MASS_EDGES)
    b = max(i for i in range(12) if s >= SEP_EDGES[i])
    return (k, b)


def group(s, vt, M):
    cells = {}
    for i in range(len(s)):
        if vt[i] >= 6.0:
            continue
        kk = keyof(s[i], M[i])
        if kk is None:
            continue
        cells.setdefault(kk, []).append(i)
    out = {}
    for kk, idx in cells.items():
        idx = np.array(idx)
        out[kk] = (float(np.median(vt[idx])), float(np.mean(np.log10(s[idx]))), float(np.mean(np.log10(M[idx]))), len(idx))
    return out


def data_set(sample, path):
    h = hashlib.sha256(open(path, "rb").read()).hexdigest()
    assert h == SHA[sample]
    rows = list(csv.DictReader(open(path)))
    s = np.array([float(r["sep_kAU"]) for r in rows]); v = np.array([float(r["v_perp_kms"]) for r in rows])
    M = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    vt = v * 1e3 / np.sqrt(6.674e-11 * M * 1.989e30 / (s * 1.496e14))
    return s, vt, M


def sky_set(path):
    z = np.load(path)
    return z["sk"].astype(float), z["vt"].astype(float), z["Mt"].astype(float)


def prep(sample, scr):
    keys = [(k, b) for k in range(5) for b in range(12) if (k, b) not in DROPPED[sample]]
    d = os.path.join(scr, f"skies_{sample}")
    ref = np.array([[g[kk][0] for kk in keys] for g in (group(*sky_set(os.path.join(d, f"ref_H0_{k:03d}.npz"))) for k in range(64))])
    R = ref.mean(0)
    sig = (ref / R).std(0, ddof=1) * math.sqrt(1 + 1 / 64)
    GLB[sample] = dict(keys=keys, R=R, sig=sig, d=d)


def fit_path2(sample, s, vt, M):
    g = GLB[sample]
    gr = group(s, vt, M)
    keys = [kk for kk in g["keys"] if kk in gr]
    ii = [g["keys"].index(kk) for kk in keys]
    E = np.array([gr[kk][0] for kk in keys]) / g["R"][ii] - 1.0
    sg = g["sig"][ii]
    x = -np.array([gr[kk][1] for kk in keys])
    lmc = np.array([gr[kk][2] for kk in keys]); nn = np.array([gr[kk][3] for kk in keys])
    cl = np.array([kk[0] for kk in keys])

    def resid(th):
        o, A, t = th[:5], th[5], th[6:]
        u = (x - t[cl]) / WIDTH
        return (E - (o[cl] + A / (1.0 + np.exp(-u)))) / sg

    lo_t, hi_t = x.min() - 0.5, x.max() + 0.5
    best = None
    for A0 in (-0.1, 0.1):
        for t0 in np.linspace(lo_t + 0.3, hi_t - 0.3, 5):
            th0 = np.r_[np.zeros(5), A0, np.full(5, t0)]
            lb = np.r_[np.full(5, -2.0), -2.0, np.full(5, lo_t)]
            ub = np.r_[np.full(5, 2.0), 2.0, np.full(5, hi_t)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r = least_squares(resid, th0, bounds=(lb, ub), method="trf")
            if best is None or r.cost < best.cost:
                best = r
    J = best.jac
    with np.errstate(all="ignore"):          # D-KN1-01: spurious matmul flags on this BLAS; finiteness asserted
        cov = np.linalg.pinv(J.T @ J)
    assert np.all(np.isfinite(cov))
    t = best.x[6:]; st = np.sqrt(np.clip(np.diag(cov)[6:], 1e-12, None))
    lmk = np.array([np.sum(lmc[cl == k] * nn[cl == k]) / np.sum(nn[cl == k]) for k in range(5)])
    w = 1.0 / st ** 2
    X = np.c_[np.ones(5), lmk]
    with np.errstate(all="ignore"):
        Cv = np.linalg.pinv(X.T @ (w[:, None] * X))
        beta = Cv @ (X.T @ (w * t))
    assert np.all(np.isfinite(Cv)) and np.all(np.isfinite(beta))
    return dict(p2=float(-beta[1]), sig2=float(math.sqrt(Cv[1, 1])), chi2=float(2 * best.cost), A=float(best.x[5]),
                t=t.tolist(), st=st.tolist(), lm=lmk.tolist())


def job(arg):
    sample, name, k = arg
    s, vt, M = sky_set(os.path.join(GLB[sample]["d"], f"tpl_{name}_{k:03d}.npz"))
    return arg, fit_path2(sample, s, vt, M)


def comb(a, b):
    w1, w2 = 1 / a["sig2"] ** 2, 1 / b["sig2"] ** 2
    return float((w1 * a["p2"] + w2 * b["p2"]) / (w1 + w2)), float(1 / math.sqrt(w1 + w2))


def main():
    catU, catV, scr = sys.argv[1], sys.argv[2], sys.argv[3]
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 5
    P("DR4KN1 second path (criteria a8fa3e3cb7). POST HOC, information only. " + HDR)
    for S in ("U", "V"):
        prep(S, scr)
    R1 = json.load(open(os.path.join(HERE, "kn1_result.json")))
    RES = {"data": {}}
    for S, cat in (("U", catU), ("V", catV)):
        r = fit_path2(S, *data_set(S, cat))
        RES["data"][S] = r
        p1 = R1["data"][S]["fit"]
        ok = abs(p1["p"] - r["p2"]) <= max(p1["sig"], r["sig2"])
        RES["data"][S]["pass"] = bool(ok)
        P(f"  data {S}: p2 {r['p2']:+.3f} +- {r['sig2']:.3f} (A {r['A']:+.4f}; onsets t_c " + " ".join(f"{a:+.2f}+-{b:.2f}" for a, b in zip(r["t"], r["st"])) +
          f"); path 1 {p1['p']:+.2f} +- {p1['sig']:.2f} -> {'PASS' if ok else 'FAIL'}")
    pc, sc = comb(RES["data"]["U"], RES["data"]["V"])
    c1 = R1["data_comb"]
    okc = abs(c1["p"] - pc) <= max(c1["sig"], sc)
    RES["comb"] = dict(p2=pc, sig2=sc, pass_=bool(okc))
    P(f"  data combined: p2 {pc:+.3f} +- {sc:.3f}; path 1 {c1['p']:+.3f} +- {c1['sig']:.3f} -> {'PASS' if okc else 'FAIL'}")
    jobs = [(S, nm, k) for S in ("U", "V") for nm in TEMPLATES for k in range(20)]
    F = {}
    with mp.get_context("fork").Pool(nproc) as Pl:
        for key, r in Pl.imap_unordered(job, jobs, chunksize=4):
            F[key] = r
    P("  templates (calibration skies 0-19; median of the combined p2 over sky pairs; information):")
    RES["templates"] = {}
    for nm in TEMPLATES:
        pcs = np.array([comb(F[("U", nm, k)], F[("V", nm, k)])[0] for k in range(20)])
        RES["templates"][nm] = dict(p2=float(np.median(pcs)), sd=float(np.std(pcs, ddof=1)))
        P(f"    {nm:14s} p2 {np.median(pcs):+.3f} (SD {np.std(pcs, ddof=1):.3f}); path 1 {R1['templates'][nm]['p']:+.3f}")
    P(HDR)
    json.dump(RES, open(os.path.join(HERE, "kn1_second_path.json"), "w"), indent=1)
    open(os.path.join(HERE, "kn1_second_path.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

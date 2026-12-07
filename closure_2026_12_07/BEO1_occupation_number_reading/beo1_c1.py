#!/usr/bin/env python3
"""BEO1 C1: are the SPARC discs pinned at fugacity z = 1?  FROZEN_CRITERIA.md (aee0866573), part C1.

    nice -n 17 python3 beo1_c1.py            -> beo1_c1.out / .json        (real + K0 + FIT + K1 / K2 mocks)
    nice -n 17 python3 beo1_c1.py --mutate   -> beo1_c1_MUTATE.out / .json (M1: g_N permuted among points)

LCT1's module is imported read-only (bytecode off; nothing written outside this folder). Families: L (primary, the
record's law nu = 1/2 + sqrt(1/4 + 1/y) = 1 + n(2 arsinh(sqrt(y)/2))) and E (secondary, nu = 1/(1 - exp(-sqrt y))).
nu_z = 1 + z / (t - z). kappa = 1/2 FITTED. Footings never pooled. Adopts nothing."""
import os, sys, io, json, math, contextlib
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LCTD = os.path.join(REPO, "closure_2026_12_05", "LCT1_tests_that_split_the_law_from_lcdm")
sys.path.insert(0, LCTD)
_argv = sys.argv; sys.argv = [_argv[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import lct1_rar_residuals as LC
sys.argv = _argv
MUT = "--mutate" in sys.argv
TAG = "beo1_c1_MUTATE" if MUT else "beo1_c1"
A0 = LC.A0; FOOTS = LC.FOOTS; I50 = LC.I50; UPS = LC.UPS
ZG = np.array([1, 0.9995, 0.999, 0.998, 0.995, 0.99, 0.98, 0.97, 0.95, 0.9, 0.8, 0.6])
NB, NM = 2000, 200
LN10 = math.log(10.0)
OUT = []; J = dict(lane="BEO1", part="C1", criteria="aee0866573", mutate=MUT)
def P(s=""):
    print(s, flush=True); OUT.append(s)

def t_of(y, fam):
    y = np.maximum(np.asarray(y, float), 1e-300)
    if fam == "L":
        return (np.sqrt(y) / 2 + np.sqrt(1 + y / 4)) ** 2
    return np.exp(np.minimum(np.sqrt(y), 700.0))
def lognu_z(y, z, fam):
    t = t_of(y, fam)
    return np.log10(1 + z / (t - z))

def build(gals):
    """per point: galaxy index, g_N, g_obs, W, sigma (dex), at Upsilon 0.5 / 0.7"""
    gi, gN, go, W, sg = [], [], [], [], []
    for i, q in enumerate(gals):
        m = q["OK"][:, I50]
        gi.append(np.full(m.sum(), i)); gN.append(q["GB"][m, I50]); go.append(q["GO"][m]); W.append(q["W"][m])
        eV, Vo = q["eV"][m], q["Vobs"][m]
        s = (2 / LN10) * eV / Vo
        sg.append(np.where(np.isfinite(s) & (eV > 0) & (Vo > 0), s, 0.056))
    return [np.concatenate(a) for a in (gi, gN, go, W, sg)]

def per_gal_sums(gi, lgo, lgN, W, y, fam, ng):
    """S[g, k] = sum W r^2, Wg[g] = sum W, for each z in ZG"""
    S = np.zeros((ng, len(ZG)))
    for k, z in enumerate(ZG):
        r = lgo - lgN - lognu_z(y, z, fam)
        S[:, k] = np.bincount(gi, W * r * r, minlength=ng)
    return S, np.bincount(gi, W, minlength=ng)

def word_from(S, Wg, rng):
    rms = np.sqrt(S.sum(0) / Wg.sum()); kb = int(np.argmin(rms)); d = rms - rms[kb]
    ng = len(Wg)
    idx = rng.integers(0, ng, (NB, ng))
    C = np.zeros((NB, ng)); np.add.at(C, (np.repeat(np.arange(NB), ng), idx.ravel()), 1.0)
    rb = np.sqrt((C @ S) / (C @ Wg)[:, None])
    sd = (rb - rb[:, [kb]]).std(0, ddof=1)
    allowed = d <= 2 * sd
    one_ok = bool(allowed[0]); low_ok = bool(np.any(allowed & (ZG <= 0.95)))
    w = "BELOW ONE PREFERRED" if not one_ok else ("NO POWER" if low_ok else "PINNED AT ONE")
    return dict(word=w, rms=rms.tolist(), z_best=float(ZG[kb]), d=d.tolist(), sd=sd.tolist(), allowed=allowed.tolist(),
                lowest_allowed=float(ZG[allowed].min()))

def main():
    with contextlib.redirect_stdout(io.StringIO()):
        gals, pre = LC.load()
    ng = len(gals)
    gi, gN, go, W, sg = build(gals)
    P(f"BEO1 C1: SPARC fugacity profile at Upsilon 0.50 / 0.70. {ng} galaxies, {len(gN)} points. "
      f"L-family PRIMARY (record's law at z = 1), E-family SECONDARY (exponential nu; not the record's law).{'  MUTATION M1' if MUT else ''}")
    lgo = np.log10(go)
    if MUT:
        gN = gN[np.random.default_rng(20261207506).permutation(len(gN))]
    lgN = np.log10(gN)
    lct = json.load(open(os.path.join(LCTD, "lct1_rar_residuals_real.json")))
    for fam in ("L", "E"):
        J[fam] = {}
        for f in FOOTS:
            a0 = A0[f]; y = gN / a0; R = {}
            S, Wg = per_gal_sums(gi, lgo, lgN, W, y, fam, ng)
            # K0
            if not MUT:
                r1 = lgo - lgN - lognu_z(y, 1.0, fam)
                mg = np.bincount(gi, W * r1, minlength=ng) / np.bincount(gi, W, minlength=ng)
                npt = np.bincount(gi, minlength=ng)
                refA0 = np.array([np.nan if p["A0"] is None else p["A0"] for p in lct[f]["per_galaxy"]], float)
                names_ok = [p["name"] for p in lct[f]["per_galaxy"]] == [q["name"] for q in gals]
                fin = np.isfinite(refA0) & (npt >= 3)
                k0i = float(np.max(np.abs(mg[fin] - refA0[fin])))
                lgl = np.log10(LC.glaw(gN, a0))
                rms_lct = math.sqrt(np.sum(W * (lgo - lgl) ** 2) / W.sum())
                rms1 = math.sqrt(S[:, 0].sum() / Wg.sum())
                k0ii = abs(rms1 - rms_lct)
                ok = names_ok and k0i <= 5e-5 and k0ii <= 5e-5
                R["K0"] = dict(names_match=names_ok, n_gal=int(fin.sum()), max_dev_per_galaxy=k0i, rms_z1=rms1, rms_lct1_glaw=rms_lct,
                               dev_rms=k0ii, pass_=bool(ok))
                P(f"[{fam} {f}] K0: per-galaxy mean residual at z = 1 vs LCT1 A0 ({fin.sum()} galaxies): max dev {k0i:.2e}; pooled rms "
                  f"{rms1:.5f} vs LCT1 glaw {rms_lct:.5f} (dev {k0ii:.2e}): {'PASS' if ok else ('FAIL' if fam == 'L' else 'FAIL (expected: E is not the record law; information)')}")
                if fam == "L" and not ok:
                    R["word"] = "STOPPED (K0 FAILS)"; J[fam][f] = R; continue
            rng = np.random.default_rng(20261207501)
            Rw = word_from(S, Wg, rng); R.update(real=Rw)
            P(f"[{fam} {f}] rms(z): " + ", ".join(f"{z:g}:{v:.5f}" for z, v in zip(ZG, Rw["rms"])))
            P(f"[{fam} {f}] z_best {Rw['z_best']:g}; d/sd: " + ", ".join(f"{z:g}:{d:.5f}/{s:.5f}{'' if a else 'x'}" for z, d, s, a in
              zip(ZG, Rw["d"], Rw["sd"], Rw["allowed"])) + "   (x = not allowed)")
            P(f"[{fam} {f}] reading: {Rw['word']}; lowest allowed z {Rw['lowest_allowed']:g}")
            if not MUT:
                # FIT: one best Upsilon per galaxy (not graded)
                fit = []
                for z in ZG:
                    num = den = 0.0
                    for q in gals:
                        OK = q["OK"]; GB = np.where(OK, q["GB"], 1.0)
                        r = np.log10(q["GO"])[:, None] - np.log10(GB) - lognu_z(GB / a0, z, fam)
                        Wm = np.where(OK, q["W"][:, None], 0.0)
                        s = (Wm * r * r).sum(0); w_ = Wm.sum(0); k = int(np.argmin(s / np.maximum(w_, 1e-300)))
                        num += s[k]; den += w_[k]
                    fit.append(math.sqrt(num / den))
                R["FIT_one_upsilon_per_galaxy"] = dict(rms=fit, z_best=float(ZG[int(np.argmin(fit))]))
                P(f"[{fam} {f}] FIT (one best Upsilon per galaxy, not graded): " + ", ".join(f"{z:g}:{v:.5f}" for z, v in zip(ZG, fit)))
                # K1 / K2 mocks
                for kname, z0, need, cond in (("K1", 1.0, 0.95, lambda w: w != "BELOW ONE PREFERRED"),
                                              ("K2", 0.95, 0.90, lambda w: w == "BELOW ONE PREFERRED")):
                    rm = np.random.default_rng(20261207502); words = []; zb = []
                    mean_pred = lgN + lognu_z(y, z0, fam)
                    for _ in range(NM):
                        lgm = mean_pred + rm.normal(0.0, sg)
                        Sm, _ = per_gal_sums(gi, lgm, lgN, W, y, fam, ng)
                        o = word_from(Sm, Wg, rm); words.append(o["word"]); zb.append(o["z_best"])
                    frac = float(np.mean([cond(w) for w in words]))
                    R[kname] = dict(z0=z0, frac=frac, need=need, pass_=bool(frac >= need),
                                    counts={w: words.count(w) for w in set(words)}, z_best_median=float(np.median(zb)))
                    P(f"[{fam} {f}] {kname} (z0 = {z0}): {frac:.3f} (need {need}) {'PASS' if frac >= need else 'FAIL'}; words {R[kname]['counts']}")
                R["word"] = Rw["word"] if (R["K1"]["pass_"] and R["K2"]["pass_"]) else "NO WORD"
                P(f"[{fam} {f}] C1 WORD: {R['word']}")
            else:
                R["word"] = Rw["word"]
                P(f"[{fam} {f}] M1 must not read PINNED AT ONE: {'PASS' if Rw['word'] != 'PINNED AT ONE' else 'FAIL'}")
            J[fam][f] = R
    P("kappa = 1/2 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    json.dump(J, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)

if __name__ == "__main__":
    main()

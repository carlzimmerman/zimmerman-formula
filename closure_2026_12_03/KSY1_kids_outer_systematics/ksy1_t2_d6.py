#!/usr/bin/env python3
"""KSY1 DEPARTURES D6: T2 redone with uniform sky randoms (ksy1_stage_d6.py), because the frozen randoms sit on real source
galaxies and carry those galaxies' own lensing (their profile rises to 10 Msun/pc^2 at 35 kpc). Same statistic as the frozen
T2 (inverse-variance weighted G1M amplitude with the randoms' patch-jackknife covariance and the Hartlap factor; f_rand
against B21 - ISO1 CENTRAL with the same weights; MATTERS if >= 3 sigma and abs(f_rand) >= 0.2). Check D6a: the uniform
randoms' inner profile (0.03-0.1 Mpc) must be consistent with zero (chi^2 p >= 0.01), else T2' is NO VERDICT.
Information: T4's random-subtracted Delta G1M on HF with uniform randoms (lens index-matched); the uniform randoms' cross.
  nice -n 17 python3 -I -B ksy1_t2_d6.py   -> ksy1_t2_d6.json / .out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
ISO = os.path.join(ISOD, "iso1_g11a.py"); T0 = time.time(); OUT = []; RES = dict(lane="KSY1", part="D6 T2 with uniform randoms")
def P(s=""): OUT.append(s); print(s, flush=True)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]; exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
NS = G["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(181477, bool)); assert NS["KA_OK"]
GIDX = NS["GIDX"]; RR = NS["RR"]; dvec = NS["dvec"]; FOOTS = NS["FOOTS"]; NP = 50; NL = 181477
MOD = {f: np.concatenate([c["base"] + c["a1"] + 0.013 * c["host"] for c in NS["components"]("B", f, 3, "central", "R6cX")]) for f in FOOTS}
ST = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); U = np.load(os.path.join(DATA, "ksy1_randoms_uniform_R.npz")); KG = float(ST["KG2SUN"])
lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
BIN = np.full(NL, -1)
for i in range(4): BIN[(lmS >= EDG[i]) & (lmS < EDG[i + 1])] = i
def prof(mask, G_, W_, pa):
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]; tg[b] = G_[ix].sum(0); tw[b] = W_[ix].sum(0)
        np.add.at(pg[:, b], pa[ix], G_[ix]); np.add.at(pw[:, b], pa[ix], W_[ix])
    return (tg / tw * KG).reshape(60), ((tg[None] - pg) / (tw[None] - pw) * KG).reshape(NP, 60)
def jk(loo): d = loo - loo.mean(0); return (NP - 1) / NP * d.T @ d
ALL = np.ones(NL, bool); UG, UW, UX, UP = U["UWGt"], U["UWW"], U["UWGx"], U["upatch"]
eU, lU = prof(ALL, UG, UW, UP); eUx, lUx = prof(ALL, UX, UW, UP)
# D6a: inner profile consistent with zero
inn = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.03 <= RR[i] <= 0.10]); n = len(inn)
Ci = jk(lU)[np.ix_(inn, inn)] / ((NP - n - 2) / (NP - 1)); c2 = float(eU[inn] @ np.linalg.solve(Ci, eU[inn])); pv = float(CHI2.sf(c2, n)); okA = pv >= 0.01
RES["D6a"] = dict(chi2=c2, n=n, p=pv, pass_=okA); P(f"D6a uniform randoms' inner profile (0.03-0.10 Mpc, {n} points) vs zero: chi2 {c2:.1f}/{n} p {pv:.2g} -> {'PASS' if okA else 'FAIL'}")
pooled = (UG.sum(0) / UW.sum(0) * KG); P("  pooled uniform-random ESD per R bin: " + " ".join(f"{x:+.3f}" for x in pooled))
# T2' amplitude
def amp(e, loo, g):
    ix = GIDX[g]; C = jk(loo)[np.ix_(ix, ix)] / ((NP - len(ix) - 2) / (NP - 1)); Cinv = np.linalg.inv(C); o = np.ones(len(ix))
    wv = Cinv @ o / (o @ Cinv @ o); return float(wv @ e[ix]), float(1 / math.sqrt(o @ Cinv @ o)), wv
aU, sU, wv = amp(eU, lU, "G1M"); a3, s3, _ = amp(eU, lU, "G3M")
P(f"T2' uniform randoms: G1M amplitude {aU:+.4f} +- {sU:.4f} Msun/pc^2 ({aU / sU:+.1f} sigma); G3M {a3:+.4f} +- {s3:.4f}")
RES["T2prime"] = {}
for f in FOOTS:
    gap = float(wv @ (dvec - MOD[f])[GIDX["G1M"]]); fr = aU / gap; m = abs(aU) >= 3 * sU and abs(fr) >= 0.2
    w2 = "RANDOM SIGNAL MATTERS" if m else "RANDOM SIGNAL NEGLIGIBLE"
    RES["T2prime"][f] = dict(amp_G1M=aU, sigma=sU, amp_G3M=a3, sigma_G3M=s3, gap_G1M=gap, f_rand=fr, word=w2, pass_D6a=okA)
    P(f"  [{f}] G1M gap {gap:+.4f} Msun/pc^2; f_rand {fr:+.3f} -> {w2 if okA else 'NO VERDICT (D6a)'}")
# cross of uniform randoms (information)
for g in ("G1M", "G3M"):
    ix = GIDX[g]; nn = len(ix); C = jk(lUx)[np.ix_(ix, ix)] / ((NP - nn - 2) / (NP - 1)); c2x = float(eUx[ix] @ np.linalg.solve(C, eUx[ix]))
    RES[f"uniform_cross_{g}"] = dict(chi2=c2x, n=nn, p=float(CHI2.sf(c2x, nn))); P(f"  info: uniform randoms' cross at {g}: chi2 {c2x:.1f}/{nn} p {CHI2.sf(c2x, nn):.2g}")
# information: T4 random-subtracted Delta G1M with uniform randoms (lens index-matched), HF and f30, ratio form
HFM = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz")); KJ = json.load(open(os.path.join(HERE, "ksy1.json")))
eW, lW = prof(ALL, ST["WGt"], ST["WW"], ST["patch"]); euW, luW = prof(ALL, UG, UW, UP)
for S, mk in (("f30", FL["f30"].astype(bool)), ("HF", HFM)):
    eS, lS = prof(mk, ST["WGt"], ST["WW"], ST["patch"]); euS, luS = prof(mk, UG, UW, UP)
    r = (eS - euS) / (eW - euW); ix = GIDX["G1M"]; rG = float(r[ix].mean()); r0 = float((eS / eW)[ix].mean())
    reps = np.array([((lS[k] - luS[k]) / (lW[k] - luW[k]))[ix].mean() for k in range(NP)]); sr = float(np.sqrt((NP - 1) / NP * ((reps - reps.mean()) ** 2).sum()))
    RES[f"info_rsub_{S}"] = dict(mean_r_G1M_subtracted=rG, sigma=sr, mean_r_G1M_unsubtracted=r0)
    P(f"  info [{S}]: mean r at G1M with uniform randoms subtracted {rG:.3f} +- {sr:.3f} (unsubtracted {r0:.3f})")
RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "ksy1_t2_d6.json"), "w"), indent=1, default=lambda o: bool(o) if isinstance(o, np.bool_) else float(o))
open(os.path.join(HERE, "ksy1_t2_d6.out"), "w").write("\n".join(OUT) + "\n"); P(f"done [{time.time() - T0:.0f} s]")

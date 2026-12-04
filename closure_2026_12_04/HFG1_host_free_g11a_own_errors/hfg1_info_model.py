#!/usr/bin/env python3
"""HFG1 information script (POST HOC, sets no word; written after HFG1's criteria a002f8b038 on the lead's relay of an
independent review of the KIL1 draft, findings 3 and 6). Splits KSY1's host-free Delta_G1M (log A(HF) - log A(W10), each
set on its own model) into a data part and a model part, and shows how much of each set's model at G1M / G3M is the
neighbour term a1 (FBR1 A2's convention: excess neighbours inside r_ta as baryons only, outside as their own layouts).
  Delta = [log A(D_HF; M_W10) - log A(B21; M_W10)]   (data part: the same model on both data vectors)
        + [log A(D_HF; M_HF)  - log A(D_HF; M_W10)]  (model part: the same data under both models)
Data in KSY1's frozen ratio form, D_HF = B21 x ESD_rec,HF / ESD_rec,W10, covariance C_B21 (x) s s^T (KSY1's rung()).
  nice -n 17 python3 -I -B hfg1_info_model.py   -> hfg1_info_model.out / .json
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
NL = 181477; NP = 50; T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="HFG1", part="information: data / model split of KSY1's host-free Delta, and the a1 share", rows={})
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
MASK = {"W10": np.ones(NL, bool), "HF": HF}
NBF = {"W10": os.path.join(ISOD, "iso1_nb_iso.npz"), "HF": os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")}
NSS = {S: G["build"](NBF[S], MASK[S]) for S in MASK}; NS = NSS["W10"]
GIDX = NS["GIDX"]; COV = NS["COV"]; dvec = NS["dvec"].copy(); RR = NS["RR"]
P(f"builds done [{time.time() - T0:.0f} s]")
_ST = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); WGt = _ST["WGt"]; WW = _ST["WW"]; KG = float(_ST["KG2SUN"]); patch = _ST["patch"]; del _ST
lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
BIN = np.full(NL, -1); [BIN.__setitem__((lmS >= EDG[i]) & (lmS < EDG[i + 1]), i) for i in range(4)]
def profile(mask):
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]; tg[b] = WGt[ix].sum(0); tw[b] = WW[ix].sum(0)
        np.add.at(pg[:, b], patch[ix], WGt[ix]); np.add.at(pw[:, b], patch[ix], WW[ix])
    return (tg / tw * KG).reshape(60), ((tg[None] - pg) / (tw[None] - pw) * KG).reshape(NP, 60)
def jkcov(loo):
    n = loo.shape[0]; d = loo - loo.mean(0); return (n - 1) / n * d.T @ d
eW, lW = profile(MASK["W10"]); eH, lH = profile(MASK["HF"])
s = np.sqrt(np.diag(jkcov(lH)) / np.diag(jkcov(lW))); CH = COV * np.outer(s, s); DH = dvec * (eH / eW)
II_ = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR[i] <= 0.45])
kap = np.repeat([np.mean((dvec / eW)[[i for i in II_ if i // 15 == b]]) for b in range(4)], 15); DHa = dvec + kap * (eH - eW)
def lA(model, d, C, g):
    ix = GIDX[g]; Cg = C[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); A = float(m @ Ci @ d[ix] / (m @ Ci @ m))
    return math.log10(A) if A > 0 else float("nan")
for f in NS["FOOTS"]:
    M = {}
    for S in MASK:
        o, _ = NSS[S]["corner_set"]("B", f, 3, "R6cX"); M[S] = np.asarray(o["CENTRAL"], float); M[S + "-a1"] = np.asarray(o["CENTRAL minus a1"], float)
    g = "G1M"; tot = lA(M["HF"], DH, CH, g) - lA(M["W10"], dvec, COV, g)
    dat = lA(M["W10"], DH, CH, g) - lA(M["W10"], dvec, COV, g); mod = lA(M["HF"], DH, CH, g) - lA(M["W10"], DH, CH, g)
    row = dict(Delta_G1M=tot, data_part=dat, model_part=mod)
    for S, d_, C_ in (("W10", dvec, COV), ("HF", DH, CH)):
        row[f"a1_share_G1M|{S}"] = lA(M[S], d_, C_, "G1M") - lA(M[S + "-a1"], d_, C_, "G1M")
    for S, d_, C_ in (("W10", dvec, COV), ("HF", DHa, CH)):
        row[f"a1_share_G3M_additive|{S}"] = lA(M[S], d_, C_, "G3M") - lA(M[S + "-a1"], d_, C_, "G3M")
    RES["rows"][f] = row
    P(f"[{f}] KSY1 host-free Delta G1M {tot:+.4f} = data part {dat:+.4f} + model part {mod:+.4f} (a higher HF model gives a negative model part)")
    P(f"  a1's share of log A (log A with a1 minus without; negative = a1 raises the model): G1M W10 {row['a1_share_G1M|W10']:+.4f}, HF {row['a1_share_G1M|HF']:+.4f}; "
      f"G3M (additive form for HF) W10 {row['a1_share_G3M_additive|W10']:+.4f}, HF {row['a1_share_G3M_additive|HF']:+.4f}")
RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "hfg1_info_model.json"), "w"), indent=1)
open(os.path.join(HERE, "hfg1_info_model.out"), "w").write("\n".join(OUT) + "\n")
P(f"done [{time.time() - T0:.0f} s]. Information only; adopts nothing.")

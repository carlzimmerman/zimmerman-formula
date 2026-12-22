#!/usr/bin/env python3
"""NWT29 step 3: how far do the two KiDS stacks differ, bin by bin, and how far may they, given that they share lenses, shear catalogue and source cut?
CANDIDATES.md section 6.   nice -n 10 python3 -B nwt29_stacks.py  -> nwt29_stacks.out / .json
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nwt29_core import *
from scipy.stats import chi2 as CH
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
dK, dR = KD["dK"][IX], KD["dR"][IX]; ii = np.ix_(IX, IX); CK, CR = KD["CK"][ii], KD["CR"][ii]; sK, sR = np.sqrt(np.diag(CK)), np.sqrt(np.diag(CR)); R12 = RR[RR >= 0.08]
def jk(x): y = x[1:][:, IX]; y = y - y.mean(0); return 199 / 200 * y.T @ y
def test(Cof, free, hf):
    """chi2 of d_KRR - L d_RAW11; Cof(L) = its covariance; L = one level per bin (free) or 1. Levels iterated because the covariance holds them"""
    L = np.ones(4)
    for _ in range(60 if free else 1):
        W = np.linalg.inv(Cof(L[BIN]))
        if free: A = np.array([(BIN == b) * dR for b in range(4)]).T; L = np.linalg.solve(A.T @ W @ A, A.T @ W @ dK)
    W = np.linalg.inv(Cof(L[BIN])) * hf; r = dK - L[BIN] * dR; c = float(r @ W @ r); n = 48 - 4 * free; return dict(chi2=c, dof=n, p=float(CH.sf(c, n)), levels=L.tolist())
P("NWT29 stacks: KRR (B21's published profile) against RAW11 D7 (rebuilt from the raw shear). Same 181,477 lenses, same shear catalogue, same source cut 0.2.")
RES["allow"] = {}
Dv = {c: jk(KD["reps_" + c] - KD["reps_0.2"]) for c in ("0.1", "0.3")}
P("  allowance                                             levels free (44)              levels fixed at 1 (48)")
for nm, Cof, hf in [("generous: the two noises independent", lambda l: CK + np.outer(l, l) * CR, 1.0), ("the same, RAW11's covariance widened by Hartlap (D5)", lambda l: CK + np.outer(l, l) * CR / h48, 1.0)] + [(f"shared: own cell with cut {c} minus own cell with cut 0.2", lambda l, c=c: np.outer(l, l) * Dv[c], h48) for c in Dv]:
    a, b = test(Cof, 1, hf), test(Cof, 0, hf); RES["allow"][nm] = dict(free=a, fixed=b); P(f"  {nm:58s} chi2 {a['chi2']:9.1f}  p {a['p']:.2g}      chi2 {b['chi2']:9.1f}  p {b['p']:.2g}   levels " + " ".join(f"{x:.3f}" for x in a["levels"]))
g = RES["allow"]["generous: the two noises independent"]; sh = [v for k, v in RES["allow"].items() if k.startswith("shared")]; W = {}
for k, n in (("free", "levels free"), ("fixed", "levels fixed")): W[k] = "DISAGREE BEYOND ANY NOISE" if g[k]["p"] < 0.01 else "DISAGREE BEYOND SHARED NOISE" if all(v[k]["p"] < 0.01 for v in sh) else "AGREE"; P(f"  WORD, {n}: {W[k]}")
RES["words"] = W; L = np.array(g["free"]["levels"]); P(f"  levels KRR / RAW11 per lens bin {np.round(L, 3).tolist()}: with errors +- " + " ".join(f"{e:.3f}" for e in np.sqrt(np.diag(np.linalg.inv((lambda A, Wm: A.T @ Wm @ A)(np.array([(BIN == b) * dR for b in range(4)]).T, np.linalg.inv(CK + np.outer(L[BIN], L[BIN]) * CR)))))) + " if the noises were independent")
KC, RC = np.linalg.cholesky(CK), np.linalg.cholesky(CR / h48); RES["by_rho"] = {}
def cr(rho): return test(lambda l: CK + np.outer(l, l) * CR / h48 - rho * (KC @ (l[:, None] * RC).T + (l[:, None] * RC) @ KC.T), 1, 1.0)
for rho in (0.0, 0.2, 0.4, 0.6, 0.8): RES["by_rho"][rho] = cr(rho)
P("  information (D5): levels free, both error sets taken as right (RAW11's with Hartlap), noises correlated by rho: " + "; ".join(f"rho {r}: chi2 {a['chi2']:.0f}, p {a['p']:.1g}" for r, a in RES["by_rho"].items()) + f". If KRR is simply the better use of the same noise, rho = sigma ratio, about {np.median(sK / sR):.1f}")
v = np.sqrt(np.diag(Dv["0.3"])); rho = 1 - 0; r3 = KD["reps_0.3"][1:][:, IX]; r2 = KD["reps_0.2"][1:][:, IX]; rho = np.array([np.corrcoef(r3[:, i], r2[:, i])[0, 1] for i in range(48)]); RES["rho"] = rho.tolist(); P(f"  noise shared by our own cells with cuts 0.2 and 0.3: correlation {rho.min():.2f} to {rho.max():.2f}, median {np.median(rho):.2f}; sigma ratio KRR / RAW11 median {np.median(sK / sR):.2f}")
P("\n  bin by bin: (a) (KRR - RAW11)/sigma_KRR as graded; (b) the same / sigma_RAW11; (c) (KRR - level x RAW11)/sigma_KRR, levels as above; (d) as c in units of the shared allowance (cut 0.3)"); P("  Mpc            " + " ".join(f"{r:6.2f}" for r in R12)); RES["bins"] = {}
for b in range(4):
    s = BIN == b; rows = dict(a=(dK - dR)[s] / sK[s], b=(dK - dR)[s] / sR[s], c=(dK - L[b] * dR)[s] / sK[s], d=(dK - L[b] * dR)[s] / (L[b] * v[s])); RES["bins"][b + 1] = {k: x.tolist() for k, x in rows.items()}
    for k, x in rows.items(): P(f"  lens bin {b + 1} ({k})  " + " ".join(f"{y:+6.1f}" for y in x))
P("\n  data swapped, model held: chi2 of the joint profile and of the law alone with the other stack's data under each line's own errors (RAW11's data brought to KRR's level by the levels above; KRR's data in RAW11's grade, which fits its own level)")
J = json.load(open(os.path.join(HERE, "nwt29.json"))); RES["swap"] = {}
for q, f in enumerate(FEET):
    F = Foot(q); PK = np.linalg.inv(CK); G = Foot.__new__(Foot); G.__dict__.update(F.__dict__); G.data(KD["dK"], KD["dK"])
    for n, m in [("law alone", F.m0)] + [(f"joint {d} dex", F.m0 + F.B[float(d)] @ np.array(J[f]["joint"][d]["th"])) for d in ("0.3", "0.15")]:
        e = F.excess(m); r = L[BIN] * dR - m[IX]; c = float(r @ PK @ r); o = G.excess(m)[1] + LR; RES["swap"][f"{f} {n}"] = dict(krr=e[0] + LK, krr_swapped=c, raw=e[1] + LR, raw_swapped=o); P(f"    {f:9s} {n:16s} KRR line {e[0] + LK:6.1f} -> {c:6.1f}   RAW11 line {e[1] + LR:6.1f} -> {o:6.1f}")
json.dump(RES, open(os.path.join(HERE, "nwt29_stacks.json"), "w"), indent=1); open(os.path.join(HERE, "nwt29_stacks.out"), "w").write("\n".join(OUT) + "\n")

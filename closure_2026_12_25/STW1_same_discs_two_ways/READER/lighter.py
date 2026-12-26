"""STW1, the reader's own check: how much lighter would the stars have to be for the middle disc of the mended wide samples to lie on the law with its own a0? (The "0.14 / 0.22 dex lighter" of RESULT.md, line 9 of the summary.)
Mended list, every distance on a Hubble constant of 67.4 (FASHI's from 74, the others from 70), PLG1's reader's own solver. Prints; writes nothing. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math; sys.dont_write_bytecode = True
TOP = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))); sys.path.insert(0, os.path.join(TOP, "closure_2026_12_25", "PLG1_does_the_law_come_out_by_itself", "READER"))
import numpy as np, pandas as pd, one_scale as O
S = pd.read_pickle(os.path.join(TOP, "_external_data", "stw1", "list_all.pkl")); v = lambda k, d=0.: S[k].astype(float).fillna(d).values; rad = (S.kind == "radio").values; f = np.where(rad & (S.tel == "F").values, 74 / 70., 1.); l2 = 2 * np.log10(f); hi = v("lmhi", 9.)
O.WD = dict(rad=rad, r=np.where(rad, .55 * 10 ** (.506 * hi - 3.293), v("rk", 5.)) * f, hi=hi + l2, ms=v("lms") + l2, md=v("lmd"), h=v("h", 3.) * f, mg=v("lmg", 9.) + l2, lv=np.where(rad, v("lv"), v("lvo"))); X, Y = [], []
for dm in (0., -.05, -.10, -.15, -.20, -.25):
    W = O.Wide(67.4, dm=dm); mid = [np.mean([np.median(W.y["measured"][j] - O.law(W.gn[j], math.log10(a))) for j in W.K]) for a in (O.A0, O.A1)]; X.append(dm); Y.append(mid); print("star masses %+.2f dex: a0 %.3f e-10 | middle disc less the law, canonical %+.3f, alt %+.3f" % (dm, 10 ** (W.a0("measured") + 10), *mid), flush=True)
Y = np.array(Y); print("on the law with its own a0 at: canonical %.2f dex, alt %.2f dex" % tuple(np.interp(0., Y[:, i], X) for i in (0, 1)))

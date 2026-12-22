#!/usr/bin/env python3
"""ALL17 step 3 (FROZEN_CRITERIA.md section 2, last lines): the floor. Least G11a over ANY kept share between 0 and 1, free at every lump mass, at each puff p; with the group condition beside, and with the share at the
Milky Way's lump held to what G12 allows (DEPARTURES.md D1). One linear least squares with bounds per puff.
    nice -n 10 python3 -B all17_floor.py       -> all17_floor.out
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time
from scipy.optimize import lsq_linear
from all17_lib import *
T0 = time.time(); OUT = []
def P(s=""): OUT.append(str(s)); print(s, flush=True)
W = L.mw(); LMW = float(np.mean(L.lump_gal(W["Mb"]))); C = np.linalg.cholesky(L.PK).T; c_, R_ = L.pars(L.LL, 0.3); X = np.maximum(L.RG, 1e-9)[None] * 1e3 / R_[:, None]; CC = c_[:, None]
P(f"ALL17 step 3, the floor; line 73.68. The Milky Way's lump {LMW:.2e} Msun; {len(L.LL)} lump masses from {L.LL.min():.1e} to {L.LL.max():.1e}")
for f in FEET:
    room = json.load(open(os.path.join(HERE, f"all17_fit2_{f}.json")))["room"]; cap50 = min(room.values()); m0 = lens_model(f, lambda M, r, k: 0.0)
    for p in (2, 3, 4, 5, 6, 8):
        V = np.einsum("aik,ak->ai", L.RESP[f], np.diff(mn(np.minimum(X / p, 1) * CC) / mn(np.minimum(X, 1) * CC) * L.COLDF * L.LUMPL, prepend=0.0, axis=1)); A = C @ V[:, L.IX].T; y = C @ (L.DK - m0)[L.IX]
        full50 = float(L.puffed(lambda M, k: 1.0, float(p))(np.array(LMW), np.array(50.0), "milkyway") * L.lump(LMW, 50.0)); allow = min(1.0, cap50 / full50); near = np.argsort(np.abs(np.log(L.LL / LMW)))[:2]
        for tag, hi in (("free everywhere", np.ones(len(L.LL))), ("Milky Way held", np.where(np.isin(np.arange(len(L.LL)), near), max(allow, 1e-9), 1.0))):
            o = lsq_linear(A, y, bounds=(0, hi), tol=1e-10); s = o.x; g = g11a(m0 + s @ V); band = np.abs(np.log10(L.LL / LMW)) < 0.3; wt = V[band][:, L.IX].sum(1); want = float((s[band] * wt).sum() / wt.sum())
            P(f"[{f}] puff {p} {tag:15s}: least G11a {g['chi2']:6.2f}, groups {show_g(g['groups'])}, worst {g['worst']:.2f} sigma, {'G11a met' if g['ok'] else 'not met':8s} | share wanted within a factor 2 of the Milky Way's mass {want:.2f}; allowed there by G12 {allow:.2f}")
P(f"{time.time() - T0:.0f} s"); open(os.path.join(HERE, "all17_floor.out"), "w").write("\n".join(OUT) + "\n")

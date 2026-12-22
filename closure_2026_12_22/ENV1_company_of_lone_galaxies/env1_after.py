#!/usr/bin/env python3
"""ENV1, checks made after the words were read (post hoc, they set none): (a) does the row "no thinning, weights on the sky" give 1 on made skies? (b) is the share of measured redshifts even in star mass? (c) what moves A_out: number of neighbours, their masses, or how tightly they stand?
nice -n 10 python3 -B env1_after.py -> env1_after.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env1_lib import *
from env1_controls import lent_table, get
out = []; P = lambda t="": (print(t, flush=True), out.append(str(t))); f = "10.0"; lo, z0, z1 = FLOORS[f]
P("(b) share of targets with a redshift, by star mass, z 0.05 to 0.14 (targets with a lent redshift counted at the lent one), and by brightness"); q = Z["IN"] & (Z["z"] > z0) & (Z["z"] < z1)
P("    " + "  ".join(f"{a:.1f}: {Z['ms'][q & (Z['lm'] >= a) & (Z['lm'] < a + .2)].mean():.3f}" for a in np.arange(10, 11.79, .2)))
R = real(); S = Sky(R, f); B = [Box(Side(f, a, Z["F" + f]), R["z"][S.cand], R["lm"][S.cand], lent=lent_table(f)) for a in range(3)]; Bx = sum(b.X * b.n.sum(1)[None, :, None] for b in B) / sum(b.n.sum(1) for b in B)[None, :, None]; Es, Eb = S.E(), boxE(B)
P("(c) even background per lens, sky over box, 1 to 3 Mpc: weighted " + " ".join(f"{x:.3f}" for x in S.X[0][:, OUT_].sum(1) / Bx[0][:, OUT_].sum(1)) + "; plain " + " ".join(f"{x:.3f}" for x in S.X[1][:, OUT_].sum(1) / Bx[1][:, OUT_].sum(1)))
c = lambda E, X, w: E[w][:, OUT_].sum(1) / X[w][:, OUT_].sum(1); P("    excess over the even background, sky over box (free of numbers per volume): weighted " + " ".join(f"{x:.3f}" for x in c(Es, S.X, 0) / c(Eb, Bx, 0)) + "; plain " + " ".join(f"{x:.3f}" for x in c(Es, S.X, 1) / c(Eb, Bx, 1)))
P("    by the neighbour's star mass, 1 to 3 Mpc, plain excess, sky over box, all lens masses:")
class cut:                                                                              # a neighbour class: the weight table is one inside the class and zero outside
    def __init__(s, a, b): s.a, s.b = a, b
    def __call__(s, f): return lambda m: ((m >= s.a) & (m < s.b)).astype(float) + 1e-9
import env1_lib as L; keep = L.WTAB
for a, b in ((10, 10.4), (10.4, 10.8), (10.8, 11.1), (11.1, 11.4), (11.4, 13)):
    L.WTAB = cut(a, b); s = Sky(R, f); bx = [Box(Side(f, x, Z["F" + f]), R["z"][S.cand], R["lm"][S.cand], lent=lent_table(f)) for x in range(3)]; A, e, a_, e_ = ratio(s.E(), boxE(bx), s.draws(), boxdraws(bx), OUT_); X = sum(y.X * y.n.sum(1)[None, :, None] for y in bx) / sum(y.n.sum(1) for y in bx)[None, :, None]; P(f"       {a}-{b}: {A:.3f} +- {e:.3f}; numbers per volume {s.X[0][:, OUT_].sum() / X[0][:, OUT_].sum():.3f}")
L.WTAB = keep
P("(a) the row 'no thinning, weights on the sky' on made skies (should be 1 if the row is sound)")
D = [Side(f, a, Fmock(), sc=Z["SC10.0"], thin=False) for a in range(3)]; v = []
for s in (11, 12, 13, 14):
    d = dict(np.load(os.path.join(CA, f"mock_{s}.npz"))); wt = 1 / np.clip(pmeas(around(unit(d["ra"], d["de"])), Z["pb"]), .1, 1); K = Sky(d, f, weights=wt); b = [Box(x, d["z"][K.cand], d["lm"][K.cand]) for x in D]; Db = boxdraws(b); v.append([ratio(K.E(), boxE(b), K.draws(), Db, r)[0] for r in (IN_, OUT_)])
v = np.array(v); P(f"    A_in {v[:, 0].mean():.3f} +- {v[:, 0].std(ddof=1) / 2:.3f}, A_out {v[:, 1].mean():.3f} +- {v[:, 1].std(ddof=1) / 2:.3f}")
open(os.path.join(HERE, "env1_after.out"), "w").write("\n".join(out) + "\n")

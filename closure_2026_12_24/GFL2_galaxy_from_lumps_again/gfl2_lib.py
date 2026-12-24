"""GFL2 library: GFL1's program with the push from the field equation (FROZEN_CRITERIA.md, section 2). GFL1's file is read, one line of its run is changed, and nothing else.
Information only; adopts nothing; kappa = 1/2, 5.41 FITTED; footings never pooled."""
import os, sys, hashlib; sys.dont_write_bytecode = True
_H = os.path.dirname(os.path.abspath(__file__)); _R = os.path.dirname(os.path.dirname(_H)); _P = _R + "/closure_2026_12_24/GFL1_galaxy_from_lumps/gfl1_lib.py"; _S = open(_P).read(); SHA = hashlib.sha256(_S.encode()).hexdigest()
def _r(a, b):
    global _S
    assert _S.count(a) == 1, (a, _S.count(a)); _S = _S.replace(a, b)
_r("c_ = selfpush()", "c_ = selfpush() if FIELD is None else FIELD(x, bx if seeded else None, m, calm, ef, hp, foot, env(t), t, net)")
_r('"/_external_data/gfl1"', '"/_external_data/gfl2"')
exec(compile(_S.replace("os.path.abspath(__file__)", repr(_P)), _P, "exec"), globals())
HERE = _H; END = "GFL2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled"
from gfl2_field import Grid, solve, cloud
X60, NG, SOFT, ROUNDS, GRAIN = 60., 128, .5, 60, True
def field_push(x, mid, m, calm, ef, hp, foot, env, t, net, n=None):
    """what has to be taken off the stand-in's push at every calm point (GFL1's sign): stand-in less field equation, both from the same pull on the nodes of a grid that holds the pushed charge"""
    n = NG if n is None else n; _, D0, bc, _, _, _ = env; new = np.zeros_like(x); k = np.flatnonzero((hp * hp).sum(1) > 0)
    if not len(k): return new
    c0 = np.average(x[k], axis=0, weights=m[k]) if mid is None else mid; far = np.abs(x[k] - c0).max(1); o = np.argsort(far); w = np.cumsum(m[k][o]); reach = float(far[o][np.searchsorted(w, .98 * w[-1])]); side = float(np.clip(2 * 1.3 * reach + 60, 300, 2600))
    gr = Grid(n, side); Z = L3.Points(m, calm, ef); Z.place(x, c0); a = G * Z.sums(gr.nodes, np.ones(n ** 3), max(1.5, SOFT * side / n))[0][:, 3:] + G * bc * (gr.nodes + c0); g = (a / A0[foot]).T.reshape(3, n, n, n); lam, alg, _, e, _, _ = solve(gr, g, D0, ETA, rounds=ROUNDS); d = np.array(alg) - np.array(lam); c = np.flatnonzero(calm); new[c] = A0[foot] * cloud(gr, d, x[c] - c0)
    if GRAIN: H = hp[c] - new[c]; w = m[c] * ((H * H).sum(1) > 0); new[c[w > 0]] += (w[:, None] * H).sum(0) / w.sum()                                  # the field equation leaves no net push on the whole; what the grain of the points leaves is taken off (DEPARTURES D1)
    net.append((t * TU, side, e, float(np.sqrt((m[k, None] * new[k] ** 2).sum() / (m[k, None] * hp[k] ** 2).sum())), float((far > side / 2).mean()))); return new
FIELD = field_push

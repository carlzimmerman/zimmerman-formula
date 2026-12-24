"""JLY1, question 3 (FROZEN_CRITERIA.md): SHO39's score on its clean discs, sets A and B (both spent), for calm charge that holds its shape. SHO23's mass models, SHO39's fit, both read-only; tables and trial rows go to _external_data/jly1/discs.
  python3 -W ignore -B jly1_discs.py [workers]  -> jly1_discs.out
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; a0 free in the score, so no footing is chosen here; footings never pooled."""
import os, sys, json, time; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from jly1_lib import *; REPO = os.path.abspath(os.path.join(HERE, "..", "..")); NW = int(sys.argv[1]) if len(sys.argv) > 1 else 10
OUT = os.path.join(REPO, "_external_data", "jly1", "discs"); [os.makedirs(os.path.join(OUT, d), exist_ok=True) for d in ("cache", "parts")]; S39 = os.path.join(REPO, "closure_2026_12_21", "SHO_shutoff_swing", "SHO39_disc_equation"); sys.path[:0] = [S39, os.path.join(S39, "..", "SHO23_disc_field_kappa")]; cwd = os.getcwd(); os.chdir(S39)
import s39_try as Y, sho23_field as SF, sho23_solver as S; from multiprocessing import get_context
Y.H = OUT; LMAX = 40; KIND = {"JLY1a": 1., "JLY1stiff": STIFF, "JLY1a03": .3, "JLY1fluid": FLUID}
def cells(g, M, lmax):
    """Legendre orders of a mass model given as mass per cell of the upper half: density orders on the grid's own shells"""
    P = legs(lmax, np.cos(g.tc)); v = 4 * math.pi / 3 * (g.rf[1:] ** 3 - g.rf[:-1] ** 3); return np.array([(2 * l + 1) * 2 * (M * P[l]).sum(1) / v for l in range(0, lmax + 1, 2)])
def one(a):
    name, n = a; p = os.path.join(OUT, "cache", "eq_%s_%s.npz" % (name, n))
    if os.path.exists(p): return a
    m = Y.model(n)
    if m is None: return a
    al = KIND[name]; o = np.full((5, 5, len(m.R)), np.nan); q = [cells(m.g, M, LMAX) for M in (m.Mg, m.Md, m.Mb)]; rs = np.geomspace(m.g.rc[0], m.g.rc[-1], len(m.g.rc))
    for i, U in enumerate(SF.UN):
        rl = q[0] + U * q[1] + 1.4 * U * q[2]; gN = m.gc[0] + U * m.gc[1] + 1.4 * U * m.gc[2]
        for j, a_ in enumerate(SF.AN):
            a0 = a_ / S.ACC; J = Jelly(rs, rl, a0, 0.).solve(al); gx = gN + J.cold(m.R, 0. * m.R)[0]; ok = (gx > 0) & (gN > 0); o[i, j] = np.where(ok, np.log(np.where(ok, gx, 1) / np.where(ok, S.nu_s(np.maximum(gN, 1e-9) / a0) * gN, 1)), np.nan)
    np.savez(p + ".tmp.npz", t=o); os.replace(p + ".tmp.npz", p); return a
if __name__ == "__main__":
    t0 = time.time(); AB = Y.F.names("AB"); print("galaxies:", len(AB), flush=True); LOG = []
    with get_context("fork").Pool(NW) as p: list(p.imap_unordered(one, [(k, n) for k in KIND for n in AB], chunksize=1))
    print("tables %.0f s" % (time.time() - t0), flush=True); import io, contextlib; RES = {}
    zero = lambda x: np.zeros_like(x["T"]); L = [("round relation itself", zero), ("the action's own field, SHO39's tables", Y.T)] + [(k, Y.load(k)) for k in KIND]; sets = {"A": Y.F.names("A"), "B": Y.F.names("B"), "A and B": AB}
    def job(z): nm, st, sm = z; r = Y.one(sm, dict(L)[nm], gal=sets[st]); return z, {k: (v if np.isscalar(v) else [float(x) for x in v]) for k, v in r.items() if k != "each"}, {k: float(v) for k, v in r["each"].items()}
    J_ = [(nm, st, "clean") for nm, _ in L[1:] for st in sets] + [(nm, "A and B", sm) for nm, _ in L[1:] for sm in ("clean inside", "beyond")]
    with get_context("fork").Pool(NW) as p: R = p.map(job, J_, chunksize=1)
    for (nm, st, sm), r, e in R:
        best = sorted(e.values())[::-1]; RES["%s|%s|%s" % (nm, st, sm)] = r; t = "  %-40s %-8s %-13s %3d galaxies: over the round relation %+6.1f (without its best three %+6.1f), over the action's field %+6.1f; size if free %+.2f +- %.2f, action's size left %+.2f +- %.2f; a0 %.2f" % (nm, st, sm, r["n"], r["gain"], r["gain"] - sum(best[:3]), r["over_action"], *r["size"], *r["left"], r["a0"]); print(t, flush=True); LOG.append(t)
    m = RES["JLY1a|A and B|clean"]; a = RES["the action's own field, SHO39's tables|A and B|clean"]; LOG.append("  %s  4 SHO39's number for the action's field comes back (round ahead by 90, within 1): %.1f" % ("PASS" if abs(a["gain"] + 90) < 1 else "FAIL", -a["gain"])); LOG.append("  WORD Q3: %s (stiffness 1: %+.1f against the round relation, %+.1f against the calm fluid by the same solver)" % ("KEEPS PACE" if m["gain"] >= -9 else "BETWEEN" if m["gain"] - RES["JLY1fluid|A and B|clean"]["gain"] >= 9 else "NO BETTER", m["gain"], m["gain"] - RES["JLY1fluid|A and B|clean"]["gain"])); print("\n".join(LOG[-2:]), "\n%.0f s" % (time.time() - t0))
    open(os.path.join(HERE, "jly1_discs.out"), "w").write("\n".join(LOG) + "\nJLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled\n"); json.dump(RES, open(os.path.join(HERE, "jly1_discs.json"), "w"), indent=0)

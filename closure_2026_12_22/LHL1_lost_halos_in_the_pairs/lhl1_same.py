"""LHL1, check (a) by its cause: lhl1_pairs.py projects the pairs in another order than OPR12 did (the ones with a lost galaxy last), so each pair is seen from another random direction and two of the three stored skies come back with noise only. Here the same moved pairs are projected in OPR12's own order: the stored speeds must come back exactly.
  NPROC=6 python3 -W ignore -B lhl1_same.py   -> lhl1_same.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = ["x"]; from lhl1_pairs import *
JS = [("canonical", "main", ("none", 0), 1.), ("canonical", "main", ("kwh", 6.3), 1.), ("alt", "main", ("kwh", 8.), 1.), ("canonical", "lag 0.5 Gyr", ("kwh", 5.), 1.), ("alt", "back first", ("own", .1), 1.), ("alt", "main", ("own", .13), .876), ("canonical", "held 3", ("one", 2.), 1.), ("alt", "main", ("one", 2.), .852)]
def same(j):
    f, nm, (kd, m), al = j; z, _ = prep(); K = ("r", "v", "l1", "l2", "M1", "M2", "Rv1", "Rv2"); o = z["o"]; n = len(o); i, e, E = np.flatnonzero(~o), np.flatnonzero(o), np.arange(n, len(z["l1"])); T = {k: np.concatenate([z[k][i]] + [z[k][e] if k != "v" else z["v"][e] + t * (z["v"][E] - z["v"][e]) for t in (0., 1.)]) for k in K}
    T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); op = dict(WS.FR[nm]); b = op.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T
    q = ML.run(T, T8, mu=None, foot=f, dt=.004) if kd == "none" else ML.run(T, T8, mu=m, foot=f, dt=.004, **op) if kd == "one" else KP.runW(T, T8, m, f, .5, **op) if kd == "kwh" else X.runX(T, T8, f, "own", m, **op)
    ln = len(i); at0 = np.empty(n, int); at0[i] = np.arange(ln); at0[e] = ln + np.arange(len(e)); S = dict(ASIS=at0, FAST=np.r_[np.arange(ln), ln + len(e) + np.arange(len(e))], OUT=np.arange(ln)); W = json.load(open(f"{EXT}/opr12/mv/{f}_{nm.replace(' ', '-')}_{kd}_{m:g}_{al:g}.json")); d = {}
    for s, k in S.items(): Q = {x: q[x][k] for x in ("r", "v", "l1", "l2")}; v = [ML.widths(*(lambda pr: (pr[0], pr[1][0]))(project(Q, [np.ones(len(k))], 5 if a == 0 else 4 + a)))[0][0] for a in WS.SD]; d[s] = float(np.abs(np.log(np.array(v)) - np.log(np.array(W[s]))).max())
    return f"{f} {nm} {kd} {m:g} x{al:g}", d
if __name__ == "__main__":
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 4))) as ex: R = list(ex.map(same, JS))
    for n, d in R: P(f"   {n:32s} largest difference in ln speed, 13 draws and four rings: " + ", ".join(f"{s} {x:.1e}" for s, x in d.items()))
    ck(max(max(d.values()) for _, d in R) < 1e-6, f"(a) with OPR12's own order of projection its three stored skies come back exactly in {len(R)} runs of all kinds"); P("LHL1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/lhl1_same.out", "w").write("\n".join(LG) + "\n"); sys.exit(sum(BAD) > 0)

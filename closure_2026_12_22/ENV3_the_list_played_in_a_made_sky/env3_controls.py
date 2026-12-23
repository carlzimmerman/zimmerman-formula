#!/usr/bin/env python3
"""ENV3 controls 2 and 3, and the pieces for MUTATE.
2: 60,000 random points per direction in the made sky, seen like lenses: zero within 2 errors.   3: ENV2's own lenses (its selection run again from its own source), every halo a point, its window and its rings, through this lane's pair sum: ENV2's surroundings within 15 per cent.
nice -n 10 python3 -B env3_controls.py run AXIS | mutate AXIS | table -> scratch ctl_AXIS.npz, sur_mut/own_mut; env3_controls.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env3_stack import *
import env3_sky as SK
E2D = os.path.join(REPO, "closure_2026_12_22", "ENV2_are_the_gate_lenses_alone")
def boxhalos(a):
    H = load("um")["H"].astype(float); Tx = [i for i in range(3) if i != a]; return np.mod(H[:, Tx + [a]] / h, BOX) * (1 - 1e-9), H[:, 3] / h, H[:, 3] < 1e11
def run(a):
    HX, Mv, lo = boxhalos(a); wt = np.where(lo, KAP, 1.); S = E3sky(a); rng = np.random.default_rng(70 + a); k = rng.permutation(len(S["b"]))[:60000]; X = rng.random((60000, 3)) * BOX; T, r = table(1.)
    O = dict(rX=X, rk=k, ry=pairs(X, S["r1"][k], np.full(60000, -1), HX, Mv, wt, T, r) * S["amp"][k][:, None])
    # ENV2's lenses: its main() up to the matter part, from its own file
    src = open(os.path.join(E2D, "env2_sim.py")).read(); s0 = src.index("BOX, h, a = 250."); s1 = src.index("def main(ax):"); s3 = src.index('    print(f"axis {ax}:'); ns = dict(np=np, os=os, NW=NW, CK=CK, time=time, load=E2.load, cKDTree=SK.cKDTree, DLUM=DLUM, DA=DA, CHI=CHI, D2R=D2R, cb=cb)
    exec(src[s0:s1] + src[s1:s3] + "    return dict(i=i, iso=iso, lm=lm, zl=zl, X=np.c_[w(g[:, T]), np.mod(g[:, ax], BOX)] / h, cen=cen)\n", ns); D = ns["main"](a); i, iso = D["i"], D["iso"]
    bn = cb(D["lm"]); cell = np.digitize(D["lm"], np.arange(8.5, 11, .1)) * 100 + np.digitize(D["zl"], np.arange(.05, .5, .04)); ref = np.bincount(cell[iso], minlength=4000); N = np.bincount(cell, minlength=4000); print(f"axis {a}: ENV2's lenses again, {iso.mean():.3f} pass (ENV2: 0.378 in the mean)", flush=True)
    # own halo row: central galaxies sit on their halo
    U = load("um"); T3 = SK.cKDTree(np.mod(U["H"][:, :3].astype(float), 250) * (1 - 1e-7), boxsize=250); u = np.unique(i); own = np.full(len(D["cen"]), -1); X3 = np.load(os.path.join(NW, "NWT31R_blind_review", "cache", "um_gal.npz"))["G"][u, :3].astype(float); dd, j = T3.query(np.mod(X3, 250) * (1 - 1e-7)); q = D["cen"][u] & (dd < 1e-3); own[u[q]] = j[q]; print(f"   central lenses whose halo was found: {q.sum() / D['cen'][u].sum():.4f}")
    Tp, rp = table(1., True); z1 = 1 + ZB; k = np.flatnonzero(bn >= 0); y = pairs(np.mod(D["X"][i[k]], BOX), np.full(len(k), RC[0] * z1), own[i[k]], HX, Mv, wt, Tp, rp, win=37.5 / h) * z1 ** 2
    for nm, w in (("all", iso[k] * 1.), ("every", (ref[cell] / np.maximum(N[cell], 1))[k])): O["p_" + nm] = np.array([(w[bn[k] == b] @ y[bn[k] == b]) / w[bn[k] == b].sum() for b in range(4)])
    np.savez(os.path.join(W, f"ctl_{a}.npz"), **O); print("done")
def mutate(a):
    """satellites treated as centrals: a central's halo of like star mass, no host"""
    S = E3sky(a); HX, Mv, lo = boxhalos(a); T, r = table(1.); O = {}
    for nm, s in (("res", ~lo), ("light", lo)): O[nm] = (pairs(S["X"], S["r1"], S["host"], HX, Mv, s * 1., T, r) * S["amp"][:, None]).astype("f4")
    np.savez(os.path.join(W, f"sur_mut_{a}_1.0.npz"), **O); c = np.flatnonzero(~S["sat"]); c = c[np.argsort(S["ms"][c])]; j = c[np.clip(np.searchsorted(S["ms"][c], S["ms"]), 0, len(c) - 1)]; mh = np.where(S["sat"], S["mh"][j], S["mh"])
    y = np.maximum(mh - 10 ** S["ms"], 0)[:, None] * SK.centred(T, mh, S["r1"]) * S["amp"][:, None]; o = load(f"own_{a}_1.0"); np.savez(os.path.join(W, f"own_mut_{a}_1.0.npz"), halo=y, halo_uncut=y, star=o["star"]); print("mutate", a)
def tabl():
    P = Out("env3_controls"); RES = {}; P(__doc__.split("\n")[0]); Q = measured(); c = 1 / prof(Q["all"])[1] ** 2; Z = [load(f"ctl_{a}") for a in range(3)]; y = []
    for a, z in enumerate(Z):
        S = E3sky(a); w = weights(dict(zp=S["zp"][z["rk"]]), Q, 0); q = (z["rX"][:, 0] > BOX / 2) * 2 + (z["rX"][:, 1] > BOX / 2); y.append([(w[q == k] * z["ry"][q == k]).sum(0) / w[q == k].sum(0) for k in range(4)])
    y = np.array(y); C1 = c.sum(0); o = lambda v: np.array([(v[RIX[k]] * C1[RIX[k]]).sum() / C1[RIX[k]].sum() for k in KN]); m = o(y.mean((0, 1))); e = spread(np.array([[o(y[a, k]) for k in range(4)] for a in range(3)]))
    P.check("control 2", bool(np.all(np.abs(m) <= 2 * e)), "random points: " + ", ".join(f"{k} {v:+.3f} +- {x:.3f}" for k, v, x in zip(KN, m, e)) + " Msun/pc^2"); RES["random"] = [m, e]
    J = json.load(open(os.path.join(E2D, "env2_sim.json")))["term"]; good = True
    for nm in ("all", "every"):
        t, n = np.array(J[nm]), np.mean([z["p_" + nm] for z in Z], 0); r = np.array([n[:, RIX[k]].mean() / t[:, RIX[k]].mean() for k in KN]); good &= bool(np.all(np.abs(r - 1) <= .15)); RES["point_" + nm] = r; P(f"   {'lenses that pass' if nm == 'all' else 'every galaxy'}: this code over ENV2, joined over bins " + ", ".join(f"{k} {v:.3f}" for k, v in zip(KN, r)))
        for b in range(4): P(f"      bin {b + 1}, this code | ENV2: " + "   ".join(f"{k} {n[b][RIX[k]].mean():.2f} | {t[b][RIX[k]].mean():.2f}" for k in KN))
    P.check("control 3", good, "all ratios within 0.15 of 1"); P.save(RES); sys.exit(1 if P.bad else 0)
if __name__ == "__main__":
    if sys.argv[1] == "table": tabl()
    else: (run if sys.argv[1] == "run" else mutate)(int(sys.argv[2]))

#!/usr/bin/env python3
"""BRK1 known answer 1: the model's own count of companions against the two simulations', whose halos are ordinary: which braking f does the model need to repeat them? True satellites inside the halo's edge, by peak (Simba: present star) mass ratio and distance.
 python3 -B brk1_yard.py [tag]. No sky number. Information only; adopts nothing."""
import os, sys, pickle; sys.dont_write_bytecode = True; import numpy as np; import brk1_model as B
tag = sys.argv[1] if len(sys.argv) > 1 else ""; O = []; P = lambda s="": (print(s, flush=True), O.append(s)); S = pickle.load(open(os.path.join(B.X, "um.pkl"), "rb")); XB = np.array([.05, .1, .2, .35, .6, 1.]); RB = np.array([.05, .15, .3, .5, .75, 1.])
P("BRK1 known answer 1, model " + (tag or "as adopted") + ": companions per halo inside its edge, UniverseMachine against the model at f; columns: peak mass over the host's halo now " + " ".join(f"{a}-{b}" for a, b in zip(XB[:-1], XB[1:])))
host = S["host"]; p = S["P"][0]; I, J, r3 = p["I"], p["J"], p["r3"]; q = (S["up"][J] == S["id"][host[I]]) & S["cen"][host[I]]; I, J, r3 = I[q], J[q], r3[q]; M = S["Mv"][host]; x = r3 / S["Rv"][host[I]]; xi = S["Mv"][J] / M[I]; tot = []
for lM in B.LM[1:]:
    h = S["cen"][host] & (np.abs(np.log10(M) - lM) < .12); k = h[I] & (x < 1) & (x > .05); n = lambda w: np.histogram2d(xi[k & w], x[k & w], (XB, RB))[0] / h.sum(); al, no = n(np.ones(len(x), bool)), n(~S["orph"][J]); e = np.sqrt(np.maximum(al * h.sum(), 1)) / h.sum()
    d = np.load(os.path.join(B.X, f"orb_{lM:.2f}{tag}.npz")); m = np.array([np.histogram2d(d["xi"][r > 0], r[r > 0] / float(d["Rv"]), (XB, RB), weights=d["w"][r > 0])[0] for r in d["r"][:11]]); f = np.array([float(str(a).split("|")[0]) for a in d["names"][:11]])
    P(f"\nhost log M {lM}, {h.sum()} halos"); P("  simulation, all      " + " ".join(f"{v:7.3f}" for v in al.sum(1))); P("  simulation, no orphans" + " ".join(f"{v:7.3f}" for v in no.sum(1)))
    for F in (0., .5, 1., 2.): P(f"  model, f = {F:3.1f}       " + " ".join(f"{v:7.3f}" for v in m[list(f).index(F)].sum(1)))
    P("  by distance over the edge, mass ratio 0.05 to 0.35: simulation " + " ".join(f"{v:.3f}" for v in al[:3].sum(0)) + "; no orphans " + " ".join(f"{v:.3f}" for v in no[:3].sum(0)) + "; model f 1 " + " ".join(f"{v:.3f}" for v in m[6][:3].sum(0)))
    for nm, y in (("all", al), ("no orphans", no)):
        L = m[:, :4].sum(2); v = [np.interp(np.log(y[i].sum()), np.log(L[::-1, i]), np.log(f[::-1] + .02)) for i in range(4)]; tot.append([nm] + list(np.exp(v))); P(f"  braking the model needs, {nm}: " + " ".join(f"{a:.2f}" for a in np.exp(v)))
for nm in ("all", "no orphans"): v = np.array([t[1:] for t in tot if t[0] == nm], float); P(f"\nall masses, {nm}: f = {np.exp(np.log(v).mean()):.2f}, spread in ln {np.log(v).std():.2f}; by mass ratio " + " ".join(f"{a:.2f}" for a in np.exp(np.log(v).mean(0))) + "; by host mass " + " ".join(f"{a:.2f}" for a in np.exp(np.log(v).mean(1))))
open(os.path.join(B.HERE, f"brk1_yard{tag}.out"), "w").write("\n".join(O) + "\n")

#!/usr/bin/env python3
"""LDR3 why the two programs give sample E another level (post hoc, after both words were read): the first program's fit on the hosts both keep, and on those only it keeps. The pairs themselves are the same. python3 -B ldr3_cross.py hosts; then python3 -B ldr3_cross.py fit -> ldr3_cross.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
import sys, os; import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); D2 = os.path.join(H, "second_program"); K = os.path.join(H, "tmp", "cross_hosts.npy")
if sys.argv[1] == "hosts": sys.path.insert(0, D2); os.chdir(D2); from real import pick; np.save(K, np.unique(pick("E", limit="p90")["h"]))
else:
    sys.path.insert(0, H); from ldr3_line import *; import ldr3_line as ln; from scipy.spatial import cKDTree
    O = [__doc__.split("python3")[0]]; S = real("E", True); a = np.load(os.path.join(D2, "cache", "nb_E.npz")); V = np.load(os.path.join(D2, "cache", "dv_E.npz"))["V"]; d, j = cKDTree(np.c_[np.log(a["R"]) * 300, V]).query(np.c_[np.log(S["R"]) * 300, S["dv"]]); k, _ = cells(S, USE["E"]); O.append(f"share of the first program's pairs found in the second's full list, same distance and speed: {(d[k] < .5).mean():.4f}")
    I = np.full(len(S["lm"]), -1); I[S["i"][d < .5]] = a["I"][j[d < .5]]; inn = np.isin(I, np.load(K))
    Q = {}
    for lab, u in (("all", np.ones(len(I), bool)), ("hosts both keep", inn), ("hosts only the first keeps", ~inn)):
        S = real("E", True); S["ok"] = S["ok"] & u; k = S["ok"][S["i"]]; [S.__setitem__(x, S[x][k]) for x in ("i", "R", "dv", "dl")]; S = ready(S); k, _ = cells(S, USE["E"]); h = np.unique(S["i"][k])
        for f in FT: Q[lab, f] = q = line3(S, heldln(S, f, g=ln.GAS, nb=0)[0], f, "E", nb=40); O.append(f"{lab:27s} [{f}] hosts {len(h):,}, pairs {k.sum():,}, median redshift {np.median(S['z'][h]):.3f}, median log star mass {np.median(S['lm'][h]):.2f}: level {np.exp(q[0][0]):.2f} +- {np.std(q[1:, 0]):.2f} in ln, slope {q[0][1]:+.2f} +- {np.std(q[1:, 1]):.2f}")
    import json; from ldr3_fc3 import every; import ldr3_fair as F; mem = {}; _s = F.simline; F.simline = lambda n, f, no="0": mem.setdefault((n, f, no), _s("D" if n == "E" else n, f, no)); KA = json.load(open(os.path.join(T3, "ka.json")))
    for f in FT:
        for lab in ("all", "hosts both keep"): y, C = F.data("BCD", f); B = np.cov(Q[lab, f][1:].T); k = np.array(KA["E"]); y["E"] = Q[lab, f][0]; C["E"] = k * max(1., B[1, 1] / k[1, 1], B[0, 0] / k[0, 0]); w = every(y, C, f, .4); O.append(f"rule of A3 on B, C, D and E ({lab}) [{f}]: {w[0]}, smallest lead {w[1]:+.1f}, law p {w[2]:.3f}, best halo p {w[3]:.3f}")
    print("\n".join(O)); open(os.path.join(H, "ldr3_cross.out"), "w").write("\n".join(O) + "\n")

"""CLF4 step A1: bend w1 per outside push for a galaxy free to move with its held halo. python3 -B clf4_bend.py rings <part> <parts> | table <part> <parts> | join <parts>. No measured warp is read.
rings: SYN15's rings (mesh, stiffness, projection) as a linear functional of any ring push, b = Sum_k K_k P(RR_k), hat functions in R; K also with the halo frozen while the rings lift (stress). table: P(R) of clf4_move on (q, M_b, footing, mu_K, T) times K. T in Gyr, 0 = stars pinned (the static answer), 1000 = settled."""
import sys, os, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["CLF4_SCRATCH"]; mode = sys.argv[1]; k, n = (int(sys.argv[2]), int(sys.argv[3])) if mode != "join" else (0, int(sys.argv[2]))
QG = [float(x) for x in __import__("numpy").geomspace(0.05, 40, 13)]; HS = (0.1, 0.2, 0.3); import numpy as np
RR = np.concatenate([[0.0, 0.1, 0.2, 0.35, 0.5], np.arange(0.75, 6.01, 0.25), np.arange(6.5, 12.1, 0.5), [13, 14, 16, 18, 20, 25, 30, 40]]); LM = np.arange(8.0, 12.01, 0.5); MU = (0.0, 2.0, 3.5, 6.3); TT = (0.0, 0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 1000.0); t0 = time.time()
if mode == "rings":
    sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends")); from syn15_ring import *; M = Mesh(); jobs = [(h, i) for h in HS for i in range(len(QG))][k::n]; fix = np.unique(np.concatenate([M.outer, M.plane])); fr = np.ones(M.N, bool); fr[fix] = False; KN = M.mat(coeff(M, np.zeros(M.N), False, False)); lN = splu(KN[fr][:, fr]); B = [basis(p["R"]) for p in M.Q]; R0 = np.array(RR); out = {}
    for h, i in jobs:
        q = QG[i]; d = rings(M, q, h); rho, dz = disc(h); mt = d["mt"]; Lm = np.array([M.load(lambda p, j=j: basis(p["R"])[j] * dz(p["R"], p["z"])) / mt for j in range(NB)]); PN = np.zeros((M.N, NB)); PN[fr] = lN.solve(4 * math.pi * q * Lm.T[fr]); C = np.zeros((NB, NB))
        for p, b in zip(M.Q, B): a, c = M.grad(d["phi"], p); C += np.einsum("ik,jk,k->ij", b, b, p["w"] * dz(p["R"], p["z"]) * (a * p["c"] - c * p["s"])) / mt
        Y = np.zeros((NB, len(R0)))                                                                                                    # Int rho b_j hat_k over the mass
        for p, b in zip(M.Q, B): w = p["w"] * rho(p["R"], p["z"]); R = np.minimum(p["R"], R0[-1]); j = np.clip(np.searchsorted(R0, R, side="right") - 1, 0, len(R0) - 2); f = (R - R0[j]) / (R0[j + 1] - R0[j]); H = np.zeros((len(R0), len(R))); H[j, np.arange(len(R))] = 1 - f; H[j + 1, np.arange(len(R))] += f; Y += (b * w) @ H.T / mt
        o = []
        for S in (d["S"], -(C + Lm @ PN)): S = 0.5 * (S + S.T); S = S - np.diag(S.sum(1)); W = WV @ np.linalg.pinv(S, rcond=1e-9); o.append(W @ (Y - np.outer(d["m"], Y.sum(0))))
        out[f"{h}_{i}"] = np.array(o); print(f"h {h} q {q:.3f}: SYN15's bend {B_of(d):+.5f}; uniform push {o[0].sum():.1e}; halo frozen while rings lift: stiffer or softer by {np.abs(o[0]).sum()/np.abs(o[1]).sum():.3f} [{time.time()-t0:.0f} s]", flush=True)
    np.savez(f"{SC}/rings_{k}.npz", **out)
elif mode == "table":
    from clf4_move import *; jobs = [(f, i, j) for f in A0 for i in range(len(QG)) for j in range(len(LM))][k::n]; out = {}
    for f, i, j in jobs:
        M = 10 ** LM[j]; L, tu = units(M, f); a = QG[i] ** -0.5; R = np.maximum(np.array(RR), 0.02) * a; r = []
        for mk in MU:
            g = Galaxy(Disc(a), R3(M) / L, mk * L / 1e3, h=0.015); r.append([(g.pinned()[0] if T == 0 else g.grow(T=T / tu)[0])(R) for T in TT])
        g = Galaxy(Disc(a), 1500.0, 0.0, h=0.015); r.append([(g.pinned()[0] if T == 0 else g.grow(T=T / tu)[0])(R) for T in TT]); out[f"{f}_{i}_{j}"] = np.array(r)                                    # last row: no edge
    np.savez(f"{SC}/push_{k}.npz", **out); print(f"part {k}: {len(jobs)} galaxies [{time.time()-t0:.0f} s]")
else:
    O = open(HERE + "/clf4_bend.out", "w"); BAD = 0
    def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
    K = {}; X = {}
    for a in range(n):
        for s, D in (("rings", K), ("push", X)):
            z = np.load(f"{SC}/{s}_{a}.npz") if os.path.exists(f"{SC}/{s}_{a}.npz") else {}
            for x in z: D[x] = z[x]
    R15 = np.load(os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends", "ring.npz")); T = {}
    for f in ("canonical", "alt"): T[f] = np.array([[[[K[f"{h}_{i}"][s] @ X[f"{f}_{i}_{j}"].reshape(-1, len(RR)).T for j in range(len(LM))] for i in range(len(QG))] for h in HS] for s in (0, 1)]).reshape(2, len(HS), len(QG), len(LM), len(MU) + 1, len(TT))
    s15 = np.array([R15[str(h)][:, 0] for h in HS]); r = T["canonical"][0, :, :, :, 4, 0].mean(2) / s15; P(f"static answer, no edge, round body in place of the flat disc: bend over SYN15's, thickness 0.1, 0.2, 0.3 (rows) at q {np.round(QG,2).tolist()}:"); [P("   ", r[h].round(2)) for h in range(3)]
    for f in T:
        P(f"{f}: bend per push over the static one of the same galaxy, thickness 0.2, halo to R_3"); P("      q    M_b  mu_K  " + "".join(f"  T {t:<5g}" for t in TT[1:]) + "  static with edge over without")
        for i in (3, 5, 7, 9):
            for j in (3, 4, 6):
                for m in (0, 2): a = T[f][0, 1, i, j]; P(f"   {QG[i]:5.2f} {LM[j]:5.1f} {MU[m]:5g}  " + "".join(f" {x:+.4f}" for x in a[m, 1:] / a[m, 0]) + f"    {a[m,0]/a[4,0]:.2f}")
    np.savez(HERE + "/bend.npz", QG=QG, HS=np.array(HS), LM=LM, MU=np.array(MU), TT=np.array(TT), RR=np.array(RR), **T); P("written bend.npz")

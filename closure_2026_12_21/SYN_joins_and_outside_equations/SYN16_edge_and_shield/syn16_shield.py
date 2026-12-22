"""SYN16 B step 1: the bend of a disc whose charge falls with it inside R_s (MBF4's state) and stands with the surroundings outside. python3 -B syn16_shield.py <part> <parts> | join <parts>. Rings and stiffness: SYN15's solver, thickness 0.2.
Push over the outside pull: u for R < R_s; e(R) + (u - e(R_s)) (R_s/R)^3 beyond. Linear in u: B = B0 + u B1. Units R_d, a0. Information only."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "SYN15_law_alone_bends")); from syn15_ring import *; HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.environ["SYN16_SCRATCH"]; QG = np.geomspace(0.05, 40, 13); RS = np.concatenate([[0.01], np.geomspace(0.25, 40, 34), [100.0]]); H = 0.2
if sys.argv[1] == "join":
    Z = [np.load(f"{SC}/s_{k}.npz") for k in range(int(sys.argv[2]))]; T = {int(i): t for z in Z for i, t in zip(z["i"], z["T"])}; T = np.array([T[i] for i in range(len(QG))]); R15 = np.load(os.path.dirname(HERE) + "/SYN15_law_alone_bends/ring.npz")["0.2"][:, 0]; L = []; bad = 0
    for nm, ok in (("R_s 0.01 returns SYN15's bend, u 0 and 1", max(np.abs((T[:, 0, 0] + u * T[:, 0, 1]) / R15 - 1).max() for u in (0, 1)) < 0.05), ("R_s 100 returns none", max(np.abs((T[:, -1, 0] + u * T[:, -1, 1]) / R15).max() for u in (0, 1)) < 0.02)): L.append(("PASS " if ok else "FAIL ") + nm); bad += not ok
    for i in (3, 5, 7, 9): L.append(f"q {QG[i]:.2f}: bend over the unshielded one at R_s " + ", ".join(f"{r:g}: {np.interp(np.log(r), np.log(RS), (T[i,:,0]+T[i,:,1])/R15[i]):+.2f} (u 1) {np.interp(np.log(r), np.log(RS), T[i,:,0]/R15[i]):+.2f} (u 0)" for r in (0.5, 1, 2, 3, 5, 8, 12)))
    np.savez(HERE + "/shield.npz", QG=QG, RS=RS, T=T); print("\n".join(L)); open(HERE + "/syn16_shield.out", "w").write("\n".join(L) + "\n"); sys.exit(bad > 0)
k, K = int(sys.argv[1]), int(sys.argv[2]); I = list(range(len(QG)))[k::K]; M = Mesh(); RR = np.array([0.05, 0.15] + list(np.arange(0.3, 12.01, 0.2)) + [13, 14, 16, 18, 20]); O = []; rho = disc(H)[0]; import time; t0 = time.time()
for i in I:
    d = rings(M, QG[i], H); ge = []
    e = prof(M, d, RR, H); S = 0.5 * (d["S"] + d["S"].T); S -= np.diag(S.sum(1)); W_ = WV @ np.linalg.pinv(S, rcond=1e-9); o = []
    num = lambda f: sum((p["w"] * rho(p["R"], p["z"]) * f(p["R"])) @ basis(p["R"]).T if basis(p["R"]).shape[0] == NB else 0 for p in M.Q) / d["mt"]           # Int rho f b_j over the mass
    ef = lambda R: np.interp(R, RR, e); base = num(ef); fix = d["E"] - base                                                                              # what the ring average of e(R) misses of the true push (small)
    for rs in RS: a = num(lambda R: np.where(R < rs, 0, ef(R) - ef(rs) * np.minimum(rs / np.maximum(R, 1e-6), 1) ** 3)); out = num(lambda R: (R >= rs) * 1.0) / d["m"]; b = num(lambda R: np.where(R < rs, 1, np.minimum(rs / np.maximum(R, 1e-6), 1) ** 3)); g = lambda y: W_ @ (y - d["m"] * y.sum()); o.append([g(a + fix * out), g(b)])
    O.append(o); print(f"q {QG[i]:.3f}: miss {np.abs(fix).max()/d['m'].max():.1e} [{time.time()-t0:.0f} s]", flush=True)
np.savez(f"{SC}/s_{k}.npz", i=np.array(I), T=np.array(O))

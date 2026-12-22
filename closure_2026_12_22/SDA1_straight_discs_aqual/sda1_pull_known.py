"""SDA1 step 2b, known answers with real neighbours, before any ratio is used: stored pulls come back; the AQUAL pull does not depend on the sphere or the mesh; QUMOND on these shells against SYN14's program. python3 -B sda1_pull_known.py"""
from sda1_neigh import *; from sda1_aqual3d import Shells, mean_pull
import time; O = open(os.path.join(HERE, "sda1_pull_known.out"), "w"); bad = 0; t0 = time.time()
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global bad; P(("PASS " if ok else "FAIL ") + m); bad += not ok
FC = np.load(ED + "/fc_far.npz")["dA"]; GMa = sp.GM / A0["canonical"]; pick = np.random.default_rng(7).choice(len(own), 14, replace=False); S1, S2 = Shells(), Shells(lmax=18, dl=0.10); d1, d2, d3, d4, tm = [], [], [], [], []
for k, i in enumerate(pick):
    M1, X, m, bg, rot, *_ = draws(i); r = np.linalg.norm(X[0], axis=1); q = r < RMAX; a = sp.pull(M1, X[0][q], m[q], [("canonical", 0)], rmax=2 * RMAX, rot=rot[0], bg=bg)[0]; st = FC[i, 0, 0]; d1.append(np.linalg.norm(a - st) / np.linalg.norm(st))
    X_, q_ = X[0][q].astype(float), GMa * m[q]; X_ = X_ * np.maximum(1, 0.01 / np.linalg.norm(X_, axis=1))[:, None]; rm = np.linalg.norm(X_, axis=1).min(); t1 = time.time(); F, it, c = S1.aqual("simple", GMa * M1, X_, q_, GMa * bg, full=True); tm.append(time.time() - t1); A, sd = mean_pull(S1, F, rm); Q = S1.qumond("simple", GMa * M1, X_, q_, GMa * bg); N_ = (q_[:, None] * X_ / np.linalg.norm(X_, axis=1)[:, None] ** 3).sum(0); n = np.linalg.norm; d2.append(n(sd) / n(A)); d3.append(n(Q - N_) / (n(st) / A0["canonical"])); ang = A @ Q / n(A) / n(Q)
    s = f"disc {i}: {q.sum()} neighbours, nearest {rm*1e3:.0f} kpc; stored {n(st)/A0['canonical']:.5f} a0, back to {d1[-1]:.1e}; AQUAL {n(A):.5f}, QUMOND here {n(Q):.5f} (extra part over the stored {d3[-1]:.3f}); ratio {n(A)/n(Q):.3f}, cos {ang:.4f}, along the axis {A[0]/Q[0]:.3f}; spread over spheres {d2[-1]:.1e}; {it} steps {tm[-1]:.1f} s"
    if k < 5: F2, it2, _ = S2.aqual("simple", GMa * M1, X_, q_, GMa * bg, full=True); A2 = mean_pull(S2, F2, rm)[0]; Q2 = S2.qumond("simple", GMa * M1, X_, q_, GMa * bg); d4.append(n(A2) / n(Q2) / (n(A) / n(Q)) - 1); s += f"; finer mesh: AQUAL {n(A2):.5f}, ratio moves {d4[-1]:+.3f}"
    P(s)
ck(max(d1) < 1e-3, f"SYN14's stored pulls come back: largest difference {max(d1):.1e}"); ck(np.median(d2) < 0.03, f"AQUAL pull, spread over spheres: median {np.median(d2):.1e}, largest {max(d2):.1e}"); ck(np.abs(d4).max() < 0.05, f"finer mesh moves the ratio by at most {np.abs(d4).max():.3f}"); ck(abs(np.median(d3) - 1) < 0.10, f"QUMOND on these shells over SYN14's: median {np.median(d3):.3f}, {min(d3):.3f} to {max(d3):.3f}")
P(f"seconds per AQUAL solve: median {np.median(tm):.1f}, largest {max(tm):.1f} [{time.time()-t0:.0f} s]"); P("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad > 0)

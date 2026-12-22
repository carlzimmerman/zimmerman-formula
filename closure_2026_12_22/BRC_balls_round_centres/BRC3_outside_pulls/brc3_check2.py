"""BRC3 check on real discs, with the list's mean taken out: the pull used for the word against differences of the whole energy, and against a run that follows every peak from the start. nice -n 10 python3 -W ignore -B brc3_check2.py -> brc3_check2.out
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from brc3_pull import *
OUT = []; BAD = 0; hv = np.load(os.path.join(B.SC, "heavy.npy")); rng = np.random.default_rng(77); t0 = time.time(); R = {1: [], 2: []}
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
P("BRC3 check on real discs. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); k = 0
for i in rng.permutation(hv):
    X, J = neighbours(i); w = np.linalg.norm(X[:, 0], axis=1) < RMAX if len(J) else np.zeros(0, bool)
    if not 2 < w.sum() < 60: continue
    x, mu, va, ty, mo, xb = bodies(i, X[w, 0] * 1e3, J[w]); lb, lc = lmean(dD[i]); q = np.linalg.norm(xb[1:], axis=1).min(); hx = 1.5 * B.halo(mu[0])[2]; a1, a2, _, _ = real(i, X[w, 0] * 1e3, J[w], h=H_); k += 1
    for t, a, X_, off in ((1, a1[:, 0], 1., -lb), (2, a2[:, 0], 1., -lb - lc)):
        c = dict(X_=(X_,), offs=(off,), means=(lb, lc)); ev = B.balls(x, mu, va, ty, mo, xb, t, h=H_, eps=H_, rmin=min(max(.12 * q, 2.), 30.), every=True, **c)[0][:, 0] / mu[:1 + KG][None, :, None]
        for lay, mv in ((0, 0), (4, 4)):
            D = 4.; e = [B.balls(x + s * D * np.outer(mo == mv, [1, 0, 0]), mu, va, ty, mo, xb + (s * D * np.outer(np.arange(len(xb)) == 0, [1, 0, 0]) if mv == 0 else 0), t, h=.005, eps=H_, rmin=min(max(.12 * q, 2.), 30.), every=True, energy=True, **c)[1][:, 0] for s in (1, -1)]; fd = (e[0] - e[1]) / 2 / D / mu[lay]; sc = np.linalg.norm(a[:, 0], axis=1) + 1e-300; R[t].append(np.r_[np.abs(a[:, lay, 0] - fd) / sc, np.linalg.norm(a[:, lay] - ev[:, lay], axis=1) / sc, sc])
    if k == 24: break
for t in (1, 2): r = np.array(R[t]); m = r[:, 4:] > 1e-17; v, u = r[:, :2][m], r[:, 2:4][m]; ck(np.median(v) < .02 and np.percentile(v, 90) < .1, f"T{t} (X = 1), {k} real discs, disc's stars and gas and its 4th halo layer, both footings: pull against differences of the energy, over the pull on the disc: median {np.median(v):.1e}, 90 per cent {np.percentile(v, 90):.1e}, worst {v.max():.1e}; against a run with every peak followed from the start: median {np.median(u):.1e}, 90 per cent {np.percentile(u, 90):.1e}, worst {u.max():.1e}")
P(f"[{time.time()-t0:.0f} s] " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); open(os.path.join(B.HERE, "brc3_check2.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(BAD > 0)

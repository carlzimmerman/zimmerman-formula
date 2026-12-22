"""SYN14 control of syn14_pull. python3 -B syn14_pull_test.py <part: two | main | member> -> syn14_pull_test_<part>.out. Exact two-body force; then, on SYN12's own discs and neighbours, the fast solver against (a) a reference (range term on a 0.125 Mpc grid, masses as points) and (b) SYN12's grid."""
from syn14_pull import *
import syn12_lib as s12, time
part = sys.argv[1]; O = open(os.path.join(HERE, f"syn14_pull_test_{part}.out"), "w"); BAD = 0; rng = np.random.default_rng(3); t0 = time.time(); a0 = A0["canonical"]
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
if part == "two":
    P("two bodies far apart, no reach limit: force on body 1 plus half the Newton pull, over the exact deep-regime (2/3) sqrt(G a0)/r [(M1+M2)^1.5 - M1^1.5 - M2^1.5]/M1; 24 turns, as in the run")
    for M1, M2, r in ((1e10, 1e10, 1.0), (1e10, 1e11, 1.0), (1e10, 1e12, 1.5), (1e9, 1e11, 0.5), (3e10, 1e10, 0.7)):
        ex = 2 / 3 * math.sqrt(GM * a0) / r * ((M1 + M2) ** 1.5 - M1 ** 1.5 - M2 ** 1.5) / M1; q = []
        for _ in range(24): R = randrot(rng); q.append(pull(M1, np.array([[0, 0, r]]), np.array([M2]), [("canonical", 0)], rmax=60, rot=R)[0][2])
        q = np.array(q); m = (q.mean() + GM * M2 / r ** 2 / 2) / ex; ck(abs(m - 1) < 0.06, f"M1 {M1:.0e} M2 {M2:.0e} r {r}: {m:.3f}, one turn scatters by {q.std()/ex:.2f}")
    for ft in FOOT:
        for n in (8, 10): s = np.array([.1, .3, .5, 1, 2.]); k = klook(kfun(ft, n), np.array([1e11]), s[:, None])[:, 0]; gn = GM * 1e11 / s ** 2; e = kone(ft, n)[3]; ck(e < 0.01, f"{ft} n {n}: extra pull kept around 1e11 Msun at 0.1, 0.3, 0.5, 1, 2 Mpc " + " ".join(f"{q:.3f}" for q in W(gn * k / A0[ft]) * k / W(gn / A0[ft])) + f" (SYN11A at 1 Mpc today: 0.946 / 0.955); one curve for all masses, error {e:.4f}")
else:
    c = s12.catalogue(**(dict(members=True) if part == "member" else {})); T, X = c["T"], c["X"]; pick = rng.permutation(len(T))[:40]
    for n, N in ((8, 256), (10, 384)):
        F = np.load(os.path.join(L12, f"field_canonical_{n}_{N}_{part}.npz"))["dA"][pick]; A_, R_ = [], []
        for i in pick:
            d = X - X[T[i]]; r = np.linalg.norm(d, axis=1); k = (r < 7.5) & (r > 1e-6); own = c["M"][r <= 1e-6].sum(); gc = reference(own, d[k], c["M"][k]); near = r[k] < 6
            rots = [randrot(rng) for _ in range(6)]; A_.append(np.mean([pull(own, d[k][near], c["M"][k][near], [("canonical", n)], rot=q)[0] for q in rots], 0)); R_.append(np.mean([pull(own, d[k], c["M"][k], [("canonical", n)], rot=q, gc=gc)[0] for q in rots], 0))
        A_, R_ = np.array(A_), np.array(R_); nm = lambda v: np.linalg.norm(v, axis=1)
        for tag, G_ in (("reference", R_), (f"SYN12 grid {N}", F)):
            a, b = nm(A_), nm(G_); al = (A_ * G_).sum(1) / a / b; tr = float((A_ * G_).sum() / (A_ ** 2).sum()); m = float(np.median(a / b)); line = f"{part} n {n}, fast over {tag}: median {m:.2f} (16 to 84: {np.percentile(a/b,16):.2f} to {np.percentile(a/b,84):.2f}); cosine median {np.median(al):.3f}, 16th {np.percentile(al,16):.2f}; true pull per unit of fast pull {tr:.2f}; medians {np.median(a):.2e}, {np.median(b):.2e}"
            ck(0.8 < m < 1.2, line) if tag == "reference" else P("     " + line)
        a, b = nm(F), nm(R_); P(f"     {part} n {n}, SYN12 grid over reference: median {np.median(a/b):.2f}, cosine {np.median((F*R_).sum(1)/a/b):.3f} [{time.time()-t0:.0f} s]")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)

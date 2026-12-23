"""Addendum B1, no vote: does the charge that gathers sit at the loose resting value? python3 -B hsf1b_loose.py run k n (twelve runs at theta 0.5) | show"""
from hsf1b_run import *
TH = os.path.join(EXT, "theta05"); os.makedirs(TH, exist_ok=True); SEEN = {name("canonical", 1e10, "6.3", 0)} | {name(*j) for j in CJ}
def loose(z, f, M, th, frac=0.25):
    """charge at rest while the clock is not held, inside frac R_s; charge of the run there (mean of the last 0.5 Gyr); of the law; in M_b"""
    r = frac * float(z["Re"]); gb = G * M * (r / (r + ah(M))) ** 2 / r ** 2; N = gb / A0[f]; y = lambda t: (-(N + t) + math.sqrt((N + t) ** 2 + 4 * (1 - t) * N)) / 2; k = A0[f] * r * r / G / M
    return y(th) * k, float(np.interp(r, z["rr"], z["S"].mean(0)[4])) / M, y(0.0) * k
if sys.argv[1] == "run":
    for i in range(12)[int(sys.argv[2])::int(sys.argv[3])]:
        p = os.path.join(TH, name("canonical", 1e10, "6.3", i))
        if not os.path.exists(p + ".npz"): one(p, "canonical", 1e10, "6.3", i, theta=0.5); print(i, "done", flush=True)
if sys.argv[1] == "show":
    L = []; R = []
    for f in A0:
        for mu in ("4", "6.3", "10"):
            for M in (1e9, 1e10, 1e11):
                q = [loose(np.load(os.path.join(OUT, name(f, M, mu, i) + ".npz")), f, M, 0.8) for i in range(12) if name(f, M, mu, i) not in SEEN]; r = np.array([b / a for a, b, _ in q]); R += list(r); L.append(f"{f} mu {mu:4s} {M:.0e}: loose value {q[0][0]:.2f} M_b, the law's {q[0][2]:.2f}; runs {np.median([b for _, b, _ in q]):.2f} (median), over the loose value {r.min():.2f} to {r.max():.2f}")
    R = np.array(R); p1 = 0.7 <= np.median(R) <= 1.5; s = np.mean((R > 0.5) & (R < 2)); L.append(f"1. {len(R)} runs, median of charge over the loose value {np.median(R):.2f} (0.7 to 1.5): {'HOLDS' if p1 else 'FAILS'}"); L.append(f"2. between 0.5 and 2: {100*s:.0f} per cent (80): {'HOLDS' if s >= .8 else 'FAILS'}")
    a = [loose(np.load(os.path.join(OUT, name("canonical", 1e10, "6.3", i) + ".npz")), "canonical", 1e10, 0.8) for i in range(12)]; b = [loose(np.load(os.path.join(TH, name("canonical", 1e10, "6.3", i) + ".npz")), "canonical", 1e10, 0.5) for i in range(12)]
    got = np.median([x[1] for x in b]) / np.median([x[1] for x in a]); want = b[0][0] / a[0][0]; L.append(f"3. theta 0.5 against 0.8: amount rises by {got:.2f}, loose values by {want:.2f}: {'HOLDS' if 1/1.5 <= got/want <= 1.5 else 'FAILS'}"); print("\n".join(L)); open(os.path.join(HERE, "hsf1b_loose.out"), "w").write("\n".join(L) + "\n")

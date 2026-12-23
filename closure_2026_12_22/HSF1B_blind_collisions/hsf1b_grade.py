"""HSF1B words, by HSF1's section 5; STEP and POWER from the runs with fine inner shells (D11). python3 -B hsf1b_grade.py > hsf1b_grade.out ; hsf1b_grade_first.out is the first grade, equal shells throughout"""
from hsf1b_run import *
ORDER = ["FORMS BY ITSELF", "FORMS BUT AMOUNT DEPENDS ON HISTORY", "DOES NOT FORM", "NOT EVALUABLE"]
for f in A0:
    W = {}
    for mu in MUS:
        cells = {}
        for M in (1e9, 1e10, 1e11):
            D_ = FI if mu in ("STEP", "POWER") else OUT; Z = [np.load(p) if os.path.exists(p := os.path.join(D_, name(f, M, mu, i) + ".npz")) else None for i in range(12)]; ok = [z for z in Z if z is not None]; q = [verdict(z) for z in ok]; F_ = sum(x[1] for x in q); A = np.array([x[2] for x in q]); med = np.median(A) if len(A) else np.nan; un = (A.max() - A.min()) / (2 * med) if len(A) and med > 0 else np.inf; cells[M] = (len(ok), F_, un <= 0.2, 0.8 <= med <= 1.25)
            g = np.array([z["g3"] for z in ok]); lo = np.array([float(z["loss"]) for z in ok]); sh = lo / np.maximum([float(z["vin2"]) for z in ok], 1e-9)
            print(f"{f} mu {mu:5s} {M:.0e}: runs {len(ok)}, form {F_:2d}; A median {med:.3f}, from {A.min():.3f} to {A.max():.3f} ({'unique' if un <= .2 else 'not unique'}, {'close' if .8 <= med <= 1.25 else 'not close'}); held to (kpc) {' '.join(f'{x[0]:.0f}' for x in q)} of edge {float(ok[0]['Re']):.0f}; log pull over law's at 10, 20, 50 kpc, median {np.round(np.median(g, 0), 2)}; energy lost {np.median(lo):.0f} ({lo.min():.0f} to {lo.max():.0f}) (km/s)^2, {np.median(sh):.2f} of the infall energy")
            print(f"      failed solves {sum(int(z['bad']) for z in ok)} in {sum(int(z['steps']) for z in ok)} steps, worst run {max(int(z['bad'])/int(z['steps']) for z in ok):.5f}; first sticking (Gyr) {np.min([float(z['first']) for z in ok]):.2f} to {np.max([float(z['first']) for z in ok]):.2f}")
            nd = np.array([need(z, f, M) for z in ok]); mm = np.array([meanlog(z, f, M, (0.25, 0.5, 1.0)) for z in ok]); print(f"      charge inside R_s/4 over Q_s: the law's halo {nd[0, 0]:.2f}, runs {nd[:, 1].min():.3f} to {nd[:, 1].max():.3f}, too little (under 0.8 of it) in {int(np.sum(nd[:, 1] < 0.8 * nd[:, 0]))}, too much (over 1.25) in {int(np.sum(nd[:, 1] > 1.25 * nd[:, 0]))}; mean pull over law's (dex) at 0.25, 0.5, 1 R_s, median {np.round(np.median(mm, 0), 2)}")
            if D_ == FI: old = [verdict(np.load(os.path.join(OUT, name(f, M, mu, i) + ".npz"))) for i in range(12)]; print(f"      finer inner shells (D11); with equal shells form {sum(x[1] for x in old)}, A median {np.median([x[2] for x in old]):.3f}, largest change of A {max(abs(a[2] - b[2]) for a, b in zip(q, old)):.3f}")
            print("      forms by history: " + " ".join("x" if x[1] else "." for x in q) + "; most that could form by the charge inside R_s/4: " + str(int(np.sum(nd[:, 1] >= 0.8 * nd[:, 0]))))
            print("      A by history: " + " ".join(f"{a:.2f}" for a in A))
        W[mu] = "NOT EVALUABLE" if any(c[0] < 10 for c in cells.values()) else "FORMS BY ITSELF" if all(c[1] >= 10 and c[2] and c[3] for c in cells.values()) else "DOES NOT FORM" if sum(c[1] < 6 for c in cells.values()) >= 2 else "FORMS BUT AMOUNT DEPENDS ON HISTORY"; print(f"  WORD {f} mu {mu}: {W[mu]}")
    print(f"LANE'S WORD {f}: {min(W.values(), key=ORDER.index)}\n")

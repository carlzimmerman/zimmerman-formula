"""LTP1: late-type law amplitude by bin range, with errors (reported before the prediction is frozen)."""
src = open("ilc1.py").read().split("# ---------------------------------------------------------------- run")[0]
src = src.replace('os.path.dirname(os.path.abspath(__file__))', 'os.path.dirname(os.path.abspath("ilc1.py"))')
exec(src)
OUT.clear()
def fitcols(D, C, M, cols):
    c = np.array(cols); Ci = np.linalg.inv(C[np.ix_(c, c)]) * ((NPAT - len(c) - 2) / (NPAT - 1))
    d, m = D[c], M[c]; a = m @ Ci @ m; A = float(m @ Ci @ d / a); r = d - A * m
    return A, float(r @ Ci @ r), float(1 / np.sqrt(a))
for tname, t in (("late", 0), ("early", 1)):
    mask = hf & (typ == t); D, C, _ = stack(mask)
    for f in A0:
        M = stack(mask, law_cells(A0[f], mask))[2]
        for cn, cols in (("bins 0-14", range(15)), ("bins 1-14", range(1, 15)), ("bins 4-14", range(4, 15))):
            A, x2, s = fitcols(D, C, M, list(cols))
            print(f"{tname:5s} {f:9s} {cn}: law A {A:.3f} +- {s:.3f}  chi2 {x2:.1f}  ({(A - 1) / s:+.1f} sigma from 1)")

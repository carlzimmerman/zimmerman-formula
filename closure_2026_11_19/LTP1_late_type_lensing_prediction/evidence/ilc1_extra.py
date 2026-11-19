"""ILC1 extras (reported, not gated): host-free per type, without the outermost bin; edge-free subset."""
import sys
src = open("ilc1.py").read().split("# ---------------------------------------------------------------- run")[0]
src = src.replace('os.path.dirname(os.path.abspath(__file__))', 'os.path.dirname(os.path.abspath("ilc1.py"))')
exec(src)
OUT.clear()
def fitcols(D, C, M, cols):
    c = np.array(cols); Ci = np.linalg.inv(C[np.ix_(c, c)]) * ((NPAT - len(c) - 2) / (NPAT - 1))
    d, m = D[c], M[c]; A = float(m @ Ci @ d / (m @ Ci @ m)); r = d - A * m
    return A, float(r @ Ci @ r)
cases = {"host-free, late": hf & (typ == 0), "host-free, early": hf & (typ == 1)}
V = [("Moster13", 0.0, 1), ("Moster13", 0.15, 1), ("Behroozi13", 0.0, 1), ("Behroozi13", -0.15, 0)]
for name, mask in list(cases.items()) + [("host-free", hf)]:
    D, C, _ = stack(mask)
    for cols_name, cols in (("all 15 bins", list(range(NB))), ("bins 1-14 (outermost dropped)", list(range(1, NB))),
                            ("bins 4-14 (g_bar > 9.7e-15 only)", list(range(4, NB)))):
        Ml = stack(mask, law_cells(A0["canonical"], mask))[2]
        Al, xl = fitcols(D, C, Ml, cols)
        line = f"{name:18s} {int(mask.sum()):6d} | {cols_name:32s} | law A {Al:.2f} chi2 {xl:5.1f}"
        for v in V:
            Mc = stack(mask, lcdm_cells(mask, *v)[0])[2]
            Ac, xc = fitcols(D, C, Mc, cols)
            line += f" | {v[0][:3]}{v[1]:+.2f}/{v[2]} A {Ac:.2f} d {xc - xl:+5.1f}"
        print(line, flush=True)

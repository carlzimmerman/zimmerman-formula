#!/usr/bin/env python3
"""NWT30, added after the first numbers (DEPARTURES D4): the same comparison where no isolated-lens list is needed. The published files also hold the profiles of ALL lenses (Fig. A4, four mass bins, 15 rings in g_bar).
Our stack: every unmasked KiDS-bright galaxy, 0.1 < z < 0.5, V8 masses, rings in g_bar = G M_gal / R^2. If the levels still differ, the lens list is not the reason. Also the isolated ones in the same rings (Fig. 9).
   nice -n 10 python3 -W ignore -B nwt30_all.py stack <all|allR|isoV8|isoV8R> <i/n> ; then: nwt30_all.py  -> nwt30_all.out / .json. No model is loaded. Information only."""
import json
import nwt30_stack as T
from nwt30_lib import *
from astropy.io import fits
VA = ["pt", "tomo", "mix", "all", "tomoMw"]; GE = np.logspace(np.log10(1e-15), np.log10(5e-12), 16); UE = 1 / np.sqrt(GE[::-1]) * 1e-7                    # R / sqrt(G M) in rising order
def job(nm, part):
    import ctypes
    L = T.LN; q = nm.rstrip("R"); masked = np.array(fits.getdata(os.path.join(T.D, "KiDS_DR4_brightsample.fits"), 1)["masked"]); lm = L["mbest"] + L["fs8"] + 0.056; z = L["z"]
    g = np.where((masked == 0) & (z > 0.1) & (z < 0.5) & (lm >= 8.5) & (lm < 11))[0] if q == "all" else L["row_V8"][L["lm_V8"] >= 8.5]; a, d, zz, l = L["ra"][g], L["dec"][g], z[g], lm[g]
    if nm.endswith("R"): a, d, rng = T.footprint_randoms(1000000, 34); s = rng.integers(0, len(g), len(a)); zz, l = zz[s], l[s]
    i, n = map(int, part.split("/")); b = T.mbin(l); pt = T.ns["apply_edges"](a, d, T.ns["Q"], 200); a, d, zz, l, b, pt = (x[i::n] for x in (a, d, zz, l, b, pt)); ch = T.dc(zz, 0.2793); M = 10 ** l * (1 + 10 ** (-0.69 * l + 6.63)); s0 = T.Mpc / np.sqrt(T.G * M * T.Msun) * 1e-7   # u = R[Mpc] s0
    sc = ch / (1 + zz) * s0; th = UE[-1] / sc; out = np.zeros((800, len(VA), 8, 15)); lib = ctypes.CDLL(os.path.join(C, "stack.so")); p = lambda x: x.ctypes.data_as(ctypes.c_void_p); S = T.S; src = {k: np.ascontiguousarray(S[k]) for k in ("ra", "dec", "e1", "e2", "w", "zi", "start")}; D8 = ctypes.c_double
    for j in range(0, len(a), 4000):
        s = slice(j, j + 4000); K, GF = T.tables(zz[s], ch[s], l[s], 0.2793, ["pt", "tomo", "mix", "all", "tomo"]); GF[:, 4] *= 10 ** (l[s][:, None] - 10.6); arr = [np.ascontiguousarray(x[s], "f8") for x in (a % 360, d, sc, th)]; gr = np.ascontiguousarray(b[s] * 200 + pt[s], "i4"); zk = np.ascontiguousarray(np.maximum(K[:, 0], 0))
        lib.stack(ctypes.c_int64(len(gr)), *map(p, arr), p(gr), len(VA), len(T.zv), p(K), p(GF), p(T.mz), p(src["start"]), D8(float(S["SW"])), p(src["ra"]), p(src["dec"]), p(src["e1"]), p(src["e2"]), p(src["w"]), p(src["zi"]), p(np.ascontiguousarray(UE)), D8(0.0), D8(0.0), p(zk), p(out))
        if j % 100000 == 0: print(nm, part, j, len(a), flush=True)
    np.savez(os.path.join(C, f"sum_g{nm}_{i}of{n}.npz"), out=out.reshape(4, 200, len(VA), 8, 15)[..., ::-1], n=np.bincount(b * 200 + pt, minlength=800).reshape(4, 200), var=VA); print(nm, part, "done", flush=True)
if __name__ == "__main__" and len(sys.argv) > 1:
    for q in sys.argv[2].split(","): job(q, sys.argv[3])
    sys.exit()
import nwt30_lib as N
OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
def pub(pre, cov):
    A = np.array([np.loadtxt(os.path.join(B21, f"{pre}_Massbin-{i}.txt")) for i in (1, 2, 3, 4)]); cv = np.loadtxt(os.path.join(B21, cov)); C_ = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3).reshape(60, 60); return A, C_
for title, pre, jb in (("ALL lenses (Fig. A4)", "Fig-A4_RAR-KiDS-all", "gall"), ("isolated lenses in the same rings (Fig. 9), V8", "Fig-9_RAR-KiDS-isolated", "gisoV8")):
    A, C_ = pub(pre, pre + "_Massbins_covmatrix.txt"); N.dP = (A[:, :, 1] / A[:, :, 4]).ravel(); N.xP = -(A[:, :, 2] / A[:, :, 4]).ravel(); N.sP = np.sqrt(np.diag(C_)); N.IX = np.arange(60); N.BIN = N.IX // 15; N.ii = np.ix_(N.IX, N.IX); N.SP = np.linalg.cholesky(C_); N.RP = C_ / np.outer(N.sP, N.sP); N.RPc = np.linalg.cholesky(N.RP)
    P(f"\n{title}: published g_bar {A[0, 0, 0]:.2e} to {A[0, -1, 0]:.2e}; mean variance of the ellipticities {A[0, 0, 5]:.5f}; 60 points")
    for v, rd in [(v, None) for v in VA] + ([("tomo", jb + "R")] if jb == "gall" else []):
        e = Est(jb, v, rd, m="tomo"); w = np.median(A[:, :, 6] / e.W, 1); a = agree(e, rho=None); r, er = rho_of(e); mw = np.median(A[:, :, 7] / A[:, :, 6], 1) / 0.078021; f = w * a["L"] ** 2
        P(f"  {v + (' - randoms' if rd else ''):16s} rho_x {r:+.2f}+-{er:.2f}  wk2 pub/ours " + " ".join(f"{x:.3f}" for x in w) + "  mean weight pub " + " ".join(f"{x:.2f}" for x in mw) + " ours " + " ".join(f"{x:.2f}" for x in np.median(e.w2 / e.W, 1)) + "  levels " + " ".join(f"{x:.3f}+-{y:.3f}" for x, y in zip(a["L"], a["s"])) + f"  shape {a['chi2']:.0f}/56  pairs implied pub/ours " + " ".join(f"{x:.2f}" for x in f))
        RES[f"{title}|{v}{'|randoms' if rd else ''}"] = dict(rho=r, wk2=w.tolist(), L=a["L"].tolist(), s=a["s"].tolist(), chi2=a["chi2"], n=e.n.tolist())
    e = Est(jb, "tomo", m="tomo"); a = agree(e); z_ = a["res"].reshape(4, 15); P("  1a, published - level x ours, in sigma of the difference, outer ring (low g_bar) first:"); [P("    " + " ".join(f"{x:+5.1f}" for x in r_)) for r_ in z_]
    P(f"  lenses ours {e.n.astype(int).tolist()}; error published over counted (1a) median {np.median(N.sP / Est(jb, 'tomo').sh):.3f}")
json.dump(RES, open(os.path.join(H, "nwt30_all.json"), "w"), indent=1); open(os.path.join(H, "nwt30_all.out"), "w").write("\n".join(OUT) + "\n")

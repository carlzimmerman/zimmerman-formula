"""GWP3 known answers (a) and (b), section 4.  python3 -W ignore -B gwp3_check.py -> gwp3_check.out. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json; from concurrent.futures import ProcessPoolExecutor
from gwp3_lib import *; import numpy as np; LG = []; bad = 0
B2 = T.ROOT + "/_external_data/gwp2"
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def one(a):
    k, q = a; fall(q)
    if k == "cl": r = cluster("clash", "canonical", .25, 250.)["q"]; return r, NEW[0].sct_now()
    r = galaxy("alt", 1e11, 3, 250.); return r[2].tolist(), NEW[1].sct_now()
if __name__ == "__main__":
    J = [("cl", 0), ("gal", 0), ("cl", 1), ("gal", 1)]
    with ProcessPoolExecutor(4) as ex: R = dict(zip(J, ex.map(one, J)))
    o = json.load(open(B2 + "/cl/clash_canonical_e0.25_s250_t2_j0.35.json"))["q"]; d = np.abs(np.array(R["cl", 0][0]) / np.array(o) - 1).max(); ok(d < 1e-9, "(a) cluster CLASH canonical, history 0.25, no fall: against GWP2's stored run, largest difference %.1e" % d)
    o = json.load(open(B2 + "/gal/alt_1e+11_03_s250_t2_j0.35.json"))["d"]; d = np.abs(np.array(R["gal", 0][0]) - np.array(o)).max(); ok(d < 1e-9, "(a) galaxy alt 1e11, history 3, no fall: against GWP2's stored run, largest difference %.1e dex" % d)
    # (b) at the end of the run: clusters are read at their own redshift, galaxies today
    ai, aobs, _ = T.start("clash", .25, (240, 80), (45, 15)); E = lambda z: math.sqrt(T.OM * (1 + z) ** 3 + T.OL); w = 250 / E(1 / aobs - 1); ok(abs(R["cl", 1][1] / w - 1) < 1e-3, "(b) clusters: the program's switch at its last step (redshift %.2f) %.4f km/s, formula %.4f" % (1 / aobs - 1, R["cl", 1][1], w)); ok(abs(R["gal", 1][1] / 250 - 1) < 1e-3, "(b) galaxies: at the last step (today) %.4f, formula 250" % R["gal", 1][1])
    # the same lines at redshift 0, 1 and 3, asked of the C code itself
    import ctypes; lib = NEW[1]; P = L.Q.Par(); P.Om, P.H0, P.sc = L.Q.OM, L.Q.H0, 250.
    src = open(BIG + "/gwp3_galaxy.c").read(); c = BIG + "/ask.c"; open(c, "w").write(src + "\ndouble ask(const Par *P, double t) { return P->sc * pow(P->Om / a3_of(P, t) + 1 - P->Om, -.5 * QZ); }\n"); import subprocess as sp; sp.check_call(["clang", "-O3", "-shared", "-fPIC", "-o", BIG + "/ask.dylib", c, "-lm"]); A = ctypes.CDLL(BIG + "/ask.dylib"); A.ask.restype = ctypes.c_double; A.ask.argtypes = [ctypes.POINTER(L.Q.Par), ctypes.c_double]; ctypes.c_double.in_dll(A, "QZ").value = 1.
    for z in (0., 1., 3.): g = A.ask(ctypes.byref(P), L.Q.t_of_z(z)); w = 250 / (L.Q.Hz(z) / L.Q.H0); ok(abs(g / w - 1) < 1e-6, "(b) galaxies, redshift %g: %.6f, formula %.6f km/s" % (z, g, w))
    ok(abs(vstar("canonical") - 668.5) < .1 and abs(vstar("alt") - 807.9) < .1, "v*(0) = %.2f / %.2f km/s (rule 6: 668.5 / 807.9); switch today OWN %.1f / %.1f, SCALED %.1f / %.1f" % (vstar("canonical"), vstar("alt"), SC["OWN", "canonical"], SC["OWN", "alt"], SC["SCALED", "canonical"], SC["SCALED", "alt"]))
    LG += ["ALL PASS" if not bad else "%d FAIL" % bad, END]; print(LG[-2]); open(HERE + "/gwp3_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)

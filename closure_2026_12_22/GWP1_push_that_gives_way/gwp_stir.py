"""GWP1, a known answer for rule B (added after the freeze, sets no word): does the program measure the random speed it is given?  python3 -W ignore -B gwp_stir.py -> gwp_stir.out
The lines that measure it are cut out of gwp_cluster.c as they stand and fed planted matter: random speed 300 km/s in each direction; the same while all of it falls in at 200; two streams through each other at +-400 (one direction only: 400/sqrt 3); a smooth fall that grows inward and holds no random motion.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, re, sys, math, tempfile, subprocess, ctypes as C, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(HERE + "/gwp_cluster.c").read()
a = src.index("S[0] = W1[0] = W2[0] = W3[0] = 0;"); b = src.index("sg[o[s]] = sqrt(z > 0 ? z / 3 : 0); }", a) + len("sg[o[s]] = sqrt(z > 0 ? z / 3 : 0); }"); cut = src[a:b]
code = "#include <math.h>\nvoid stir(int nc, const int *o, const double *r, const double *v, const double *L, const double *m, double *S, double *W1, double *W2, double *W3, double *sg) {\n" + cut + "\n}\n"
d = tempfile.mkdtemp(); open(d + "/s.c", "w").write(code); subprocess.check_call(["clang", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", d + "/s.dylib", d + "/s.c", "-lm"]); F = C.CDLL(d + "/s.dylib").stir
N = 48000; g = np.random.default_rng(1); r = np.exp(g.uniform(math.log(10), math.log(3000), N)); m = np.ones(N); LG = []; bad = 0
def stir(v, L):
    o = np.argsort(r).astype(np.int32); w = [np.zeros(N + 1) for _ in range(4)]; s = np.zeros(N); p = lambda x: x.ctypes.data_as(C.c_void_p); F(N, p(o), p(r), p(np.ascontiguousarray(v)), p(np.ascontiguousarray(L)), p(m), *map(p, w), p(s)); return s[(r > 20) & (r < 1500)]
n = lambda: g.normal(0, 300, N); z = np.zeros(N)
T = [("random speed 300 in each direction", n(), r * np.hypot(n(), n()), 300., .03), ("the same, all falling in at 200", n() - 200, r * np.hypot(n(), n()), 300., .03), ("two streams at +400 and -400", np.where(g.random(N) < .5, 400., -400.), z, 400 / 3 ** .5, .03), ("a smooth fall, 1000 km/s at 10 kpc, as r^-1/2", -1000 * (r / 10) ** -.5, z, 0., 15.)]
for t, v, L, want, tol in T:
    s = stir(v, L); ok = abs(np.median(s) - want) < (tol * want if want else tol); bad += not ok; LG.append("%s %s: wanted %.1f km/s, read %.1f (middle), %.1f to %.1f (5 to 95 per cent of places)" % ("PASS" if ok else "FAIL", t, want, np.median(s), *np.percentile(s, [5, 95])))
LG += ["ALL PASS" if not bad else "%d FAIL" % bad, "GWP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"]
print("\n".join(LG)); open(HERE + "/gwp_stir.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad > 0)

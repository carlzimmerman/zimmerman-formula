"""HOP2B: HOP1B's round galaxies with the clause that only streams touch (HOP2 FROZEN_CRITERIA.md section 2). python3 -W ignore -B hop2b.py check | run N set [set ...] | grade ; sets: vote a b c d e s0. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, ctypes as C, subprocess, numpy as np; sys.dont_write_bytecode = True; from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/../HOP1B_blind_own_push"); import hop1b_lib as B; Q, S1 = B.Q, B.BIG; BIG = HERE + "/../../_external_data/hop2b"
def rep(s, a, b): assert s.count(a) == 1, a; return s.replace(a, b)
s = open(B.HERE + "/hop1b_gal.c").read(); s = rep(s, "nopay, every; } Par;", "nopay, every, vs, noover; } Par;"); s = rep(s, "if (mk[a] == 2 || mk[d] == 2) continue;", "if (mk[a] == 2 || mk[d] == 2) continue; if (P->vs > 0 && (v[a] * v[a] + ta * ta <= P->vs * P->vs || v[d] * v[d] + td * td <= P->vs * P->vs)) continue;"); s = rep(s, "if (mk[a] != mk[d]) { int s =", "if (mk[a] != mk[d] && P->noover < .5) { int s =")
s = rep(s, "static int off = 0;", "int off = 0;")
c, so = BIG + "/hop2b_gal.c", BIG + "/gal%d.dylib" % B.FINE; os.makedirs(BIG + "/gal", exist_ok=True)
if not (os.path.exists(c) and os.path.exists(so) and open(c).read() == s):
    q = c[:-2] + str(os.getpid()) + ".c"; open(q, "w").write(s); subprocess.check_call(["clang", "-O3", "-ffast-math", "-mcpu=native", "-DFINE=%d" % B.FINE, "-shared", "-fPIC", "-o", so + str(os.getpid()), q, "-lm"]); os.replace(so + str(os.getpid()), so); os.replace(q, c)
class Par(C.Structure): _fields_ = [(k, C.c_double) for k in B.KS + ["vs", "noover"]]
X = C.CDLL(so)
for k in ("start", "run", "books", "depths", "box"): getattr(X, k).argtypes = [C.POINTER(Par) if a is B.PP else a for a in getattr(B.X_, k).argtypes]
X.run.restype = C.c_long; B.Par, B.X_ = Par, X; FLAT = lambda f, M: (Q.G * M * Q.A0[f]) ** .25
def gal(f, M, Xc, i, part=1 / 6., **k): R = Q.edge(M, f, .08); return B.galaxy(f, M, Xc, i, vs=part * FLAT(f, M), **k)
SET = dict(vote={}, a=dict(s=1.), b=dict(s=.25), c=dict(part=1 / 12.), d=dict(part=1 / 3.), e=dict(seed=2), s0=dict(s=0.), big=dict(n1=16000)); MS = (1e9, 1e10, 1e11, 3e11); HX = [(x, i) for x in (20., 34.) for i in (1, 2, 4, 5)]
path = lambda a: BIG + "/gal/%s_%s_%g_%g_%d.json" % a
def job(a):
    if os.path.exists(path(a)): return a, None
    C.c_int.in_dll(X, "off").value = 0; r = gal(*a[1:], **SET[a[0]]); q = path(a) + ".tmp"; json.dump(r, open(q, "w")); os.replace(q, path(a)); return a, r
def ck(a):
    k, f = a; C.c_int.in_dll(X, "off").value = int(k == "one1"); o = dict(one0=dict(part=0.), one1=dict(part=0.), two=dict(part=1e6), sab=dict(noover=1.))[k]; return a, gal(f, 1e11, 20., 1, **o)
if __name__ == "__main__":
    c = sys.argv[1:]; L = []
    if c[0] == "check":
        ok = True
        with Pool(3, maxtasksperchild=1) as p: Z = dict(p.map(ck, [(k, f) for k in ("one0", "one1", "two", "sab") for f in Q.A0], chunksize=1))
        for f in Q.A0:
            r = json.load(open(S1 + "/gal/vote_%s_1e+11_20_1.json" % f)); w = [k for k in (0, 1) if Z["one%d" % k, f]["d"] == r["d"] and Z["one%d" % k, f]["touch"] == r["touch"]]; g = len(w) > 0; t = Z["two", f]["touch"]; b = Z["sab", f]
            L += [("pass  " if g else "FAIL  ") + "(1) clause at zero speed, 1e11 Msun, X 20, history 1, %s: the stored run comes back to the last digit%s" % (f, ", with the half-place switch started at %d" % w[0] if g else ""), ("pass  " if t == 0 else "FAIL  ") + "(2) line above every speed, %s: %d slow touches" % (f, t), ("pass  " if not b["on"] else "FAIL  ") + "sabotage, no going over, %s: worst miss %+.3f dex at %.0f kpc, %s" % (f, b["worst"], b["at"], "refused" if not b["on"] else "NOT REFUSED")]; ok &= g and t == 0 and not b["on"]
        L.append("ALL PASS" if ok else "FAULT"); print("\n".join(L)); open(HERE + "/hop2b_known.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)
    if c[0] == "run":
        J = [(t, f, M, x, i) for t in c[2:] for i in (1, 4, 2, 5) for x in (20., 34.) for M in ((3e11, 1e11, 1e10, 1e9) if t == "vote" else (3e11, 1e11)) for f in Q.A0]
        with Pool(int(c[1])) as p:
            for a, r in p.imap_unordered(job, J):
                if r: print(*a, "on" if r["on"] else "OFF", "%+.3f at %.0f, R/2 %+.3f, R %+.3f, strangers left %.3f, free %.3f, %.0f s" % (r["worst"], r["at"], r["half"], r["edge"], r["str_in"], r["free"], r["sec"]), flush=True)

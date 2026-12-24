"""HOP3B, known answer 1: with no second share the program with two pushes and the one with one push are the same, to the last digit, when both are built without the compiler's freedom to reorder sums and make the same stops. python3 -W ignore -B hop3b_same.py -> hop3b_same.out. Information only; adopts nothing."""
import sys, os, subprocess, ctypes as C; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, HERE + "/../HOP2B_blind_streams_and_own_push"]; sys.dont_write_bytecode = True
import hop2b as h2, hop3b as h3, numpy as np; from multiprocessing import Pool; OLD = h3.B.X_
def go(a):
    f, fast, which = a; so = h3.BIG + "/same%d%d_%d.dylib" % (which, fast, os.getpid()); subprocess.check_call(["clang", "-O3"] + (["-ffast-math", "-mcpu=native"] if fast else ["-ffp-contract=off"]) + ["-DFINE=%d" % h3.B.FINE, "-shared", "-fPIC", "-o", so, h2.c if which == 2 else h3.c, "-lm"]); X = C.CDLL(so); os.remove(so); P = (h2 if which == 2 else h3).Par
    for k in ("start", "run", "books", "depths", "box"): getattr(X, k).argtypes = [C.POINTER(P) if hasattr(getattr(q, "_type_", None), "_fields_") else q for q in getattr(OLD, k).argtypes]
    X.run.restype = C.c_long; h3.X = X; h3.Par = P
    if which == 2: h3.num = lambda k: 0. if k == "dead" else C.c_double.in_dll(X, k).value; op = h3.B.par; h3.B.par = lambda *q, **k: op(*q, **{u: v for u, v in k.items() if u not in ("sm2", "tmax")})
    r = h3.galaxy(f, 1e11, 20., 1, share=0.); return a, r["d"], r["touch"], r["steps"]
if __name__ == "__main__":
    J = [(f, k, w) for f in ("canonical", "alt") for k in (0, 1) for w in (2, 3)]; L = []; ok = True
    with Pool(2) as p: Z = {a: (np.array(d), t, s) for a, d, t, s in p.imap(go, J)}
    for f in ("canonical", "alt"):
        for k in (0, 1):
            a, b = Z[f, k, 2], Z[f, k, 3]; e = abs(a[0] - b[0]).max(); g = e == 0 and a[1:] == b[1:]; ok &= g or k == 1
            L.append("%s, %s: largest difference %.1e dex, touches %d and %d, steps %d and %d%s" % (f, "built for speed, rounding differs" if k else "strict sums", e, a[1], b[1], a[2], b[2], "" if k else ", pass" if g else ", FAIL"))
    L.append("PASS" if ok else "FAULT"); print("\n".join(L)); open(HERE + "/hop3b_same.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok else 1)

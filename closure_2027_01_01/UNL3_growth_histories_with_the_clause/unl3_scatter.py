"""UNL3, shown only (addendum 2): the program's own scatter for changes of several sizes, at December's setting (history 3, 1e9 Msun, switch at 150 km/s,
one loss time of 2 Gyr, loss where the push is on). unl3.py is not changed; its galaxy() is repeated here with the two changes as arguments.

    python3 -B unl3_scatter.py task FT:jig9 | FT:jig6 | FT:push5        a file each in _external_data/unl3/scatter
    python3 -B unl3_scatter.py table                                   -> unl3_SCATTER.out
"""
import os, sys, json, time, ctypes as C
import numpy as np, unl3 as Z
Q = Z.Q; SW = Z.W + "/scatter"; os.makedirs(SW, exist_ok=True)
KIND = dict(jig9=dict(jig=1e-9), jig6=dict(jig=1e-6), push5=dict(push=1 - 1e-5))
def fn(name): return "%s/%s.json" % (SW, name.replace(":", "_"))
def run(name):
    if os.path.exists(fn(name)): return
    t0 = time.time(); ft, kind = name.split(":"); k = KIND[kind]; M, rh = Z.BODY["K"]; GA = Z.lib(); GA.slow.argtypes, GA.slow.restype = [Z.PP, Z.F, Z.F] + [Z.V] * 3 + [Z.VI] + [Z.V] * 4 + [Z.F] * 3 + [Z.V] * 2 + [Z.F], C.c_long
    Q.RH[M] = rh; s, t = Q.grown(ft, M, "HUBBLE", Q.REAL[3], streams=True, j=.35, y0=.08, each=6); s.p.Ec, s.p.sc, s.p.form = 1e30, 150., 2; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1)
    if "jig" in k: s.R[len(s.R) // 2] *= 1 + k["jig"]
    if "push" in k: s.p.push = k["push"]
    def go(ta, tb):
        s.steps += GA.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 2. / Q.TU, .05, s.met, s.gone, 0.); assert np.isfinite(s.R).all()
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, ft, .08, 1.); g = S[:, 3].mean(0); a0 = Q.A0[ft]
    json.dump(dict(name=name, rr=rr.tolist(), d=np.log10(g / (a0 * Q.law(Q.gb(M, rr) / a0))).tolist(), sec=time.time() - t0), open(fn(name), "w")); print("done", name, flush=True)
def table():
    L = ["UNL3, shown only (addendum 2): how far December's run (history 3, 1e9 Msun, its own setting) moves under small changes. Largest difference of the offsets over the read radii, and at 8.2 kpc, in dex."]
    for ft in Z.FTS:
        a = json.load(open(Z.fn(ft + ":K:dec:3"))); rows = [("one starting radius moved by 1e-12", json.load(open(Z.fn(ft + ":K:decjig:3")))), ("by 1e-9", json.load(open(fn(ft + ":jig9")))), ("by 1e-6", json.load(open(fn(ft + ":jig6")))),
                                                            ("the push times (1 - 1e-5)", json.load(open(fn(ft + ":push5")))), ("the switch off (known answer 2)", json.load(open(Z.fn(ft + ":K:decoff:3"))))]
        L.append(ft)
        for tag, o in rows:
            d = np.abs(np.array(o["d"]) - np.array(a["d"])); L.append("  %-36s largest %.4f (at %4.1f kpc)   at 8.2 kpc %.4f" % (tag, d.max(), a["rr"][int(np.argmax(d))], abs(Z.at(o, 8.2) - Z.at(a, 8.2))))
    print("\n".join(L)); open(Z.HERE + "/unl3_SCATTER.out", "w").write("\n".join(L) + "\n")
if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "task": [run(x) for x in a[1:]]
    else: table()

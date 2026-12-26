"""HBM5 step 4: both repaired programs. usage: refit.py run FOOTING:SAMPLE:ROW ... (first program) | run2 FOOTING:SAMPLE:ROW ... (second) | sky K ...   Restartable, one file per fit. Rows, samples and priors are HBM3's."""
import both, fixed, samp, sys, os, json, time, pickle, numpy as np
MAIN = ("base", "nobright", "seed2", "half")
def save(f, fn): json.dump(f, open(fn + ".tmp", "w")); os.replace(fn + ".tmp", fn)
def run(labs):
    import hbm3
    for lab in labs:
        fn = f"{both.W}/re_{lab.replace(':', '_')}.json"
        if os.path.exists(fn): continue
        ft, s, row = lab.split(":"); o = hbm3.ROW[row]; t = time.time(); A, C = samples(o.get("err", 3), o.get("step", 1), s)
        if ft.endswith("x10"):
            for X in [x for x in (A, C) if x]: X.S.setV(ft, hbm3.L.lawg(X.S.Mb, X.S.R, 10 * hbm3.L.A0[ft[:-3]]))
        if o.get("cut"): C = C.take(np.array([r["snc"] / r["W"] ** .5 < 40 for r in hbm3.hbm2.rows_C()]))
        m = fixed.P1R(s, ft, {k: v for k, v in (('A', A), ('C', C)) if v}, fix=o.get("fix"), opt=o.get("opt"), sigp=o.get("sigp", (7.5, 1.5))); big = row in MAIN
        f, x = samp.go(m, 2 if row == "seed2" else 1, burn=2500 if big else 2000, keep=4000 if big else 3000, maxkeep=40000 if big else 20000, need=1500 if big else 400, rmax=1.01 if big else 1.015); f.update(lab=lab, seconds=time.time() - t); save(f, fn); print(lab, np.round(f["q"], 3), "rhat %.3f ess %.0f keep %d %.0f s" % (f["rhat"], f["ess"], f["keep"], f["seconds"]), flush=True)
def samples(err, step, s):
    """HBM3's samples with the finer line tables (retable.py)"""
    import hbm3; d = pickle.load(open(hbm3.hbm2.W + "/samples.pkl", "rb")); return tuple(hbm3.S3(d[k], np.load(f"{both.W}/LL1_{n}_{err}.npy")[:, :, ::step, ::step], hbm3.SG[::step], hbm3.TG[::step]) if n in s else None for k, n in (("SA", "A"), ("C", "C")))
R2 = dict(base={}, seed2={}, nobright={}, f1=dict(f1=True), q02=dict(q0=.2), q05=dict(q0=.5), nodet=dict(nochance=True), sig10=dict(sig0c=10.), noadc=dict(p=0), err0=dict(err=0), err6=dict(err=6))
def run2(labs):
    sys.path[:0] = [both.D2]; cwd = os.getcwd(); os.chdir(both.D2); import load as ld, model as md; os.chdir(cwd); data = ld.load(); G = md.Grid("std")
    for lab in labs:
        fn = f"{both.W}/re2_{lab.replace(':', '_')}.json"
        if os.path.exists(fn): continue
        ft, s, row = lab.split(":"); o = dict(R2[row]); e, p = o.pop("err", 3), o.pop("p", 1); T = {}; t = time.time()
        for k in s: T[k] = (data[k], np.ascontiguousarray(np.load(f"{both.W}/K2_{k}_{e}_{p}.npy")), np.ascontiguousarray(np.load(f"{ld.WORK}/X_{'main' if p else 'nok'}_{k}.npy")))
        if row == "nobright": g, K, X = T["C"]; b = ld.sn(g, g["W50"]) < 40; T["C"] = ({a: ([z for z, c in zip(v, b) if c] if a == "spec" else np.asarray(v)[b]) for a, v in g.items()}, K[b], X[b])
        big = row in MAIN; a0 = ld.A0[ft.replace("x10", "")] * (10 if "x10" in ft else 1); m = md.Model(G, T, a0, **o)
        f, x = samp.go(m, 2 if row == "seed2" else 1, burn=2500 if big else 2000, keep=4000 if big else 3000, maxkeep=40000 if big else 20000, need=1500 if big else 400, rmax=1.01 if big else 1.015); f.update(lab=lab, seconds=time.time() - t); save(f, fn); print("second", lab, np.round(f["q"], 3), "rhat %.3f ess %.0f keep %d %.0f s" % (f["rhat"], f["ess"], f["keep"], f["seconds"]), flush=True)
class Got(Exception): pass
def sky(ks):
    import hbm3
    def catch(A, C, key, **k): raise Got(A, C)
    for k in ks:
        fn = f"{both.W}/sky_{int(k):02d}.json"
        if os.path.exists(fn): continue
        hbm3.fit = catch; t = time.time()
        l = hbm3.L; l.V0G = np.arange(-40, 40.5, 1.); l.AG = np.linspace(-.5, .5, 21); w = np.exp(-.5 * (l.AG / .25) ** 2); l.AW = w / w.sum()          # the repaired steps
        try: hbm3.plant(int(k)); continue
        except Got as g: A, C = g.args
        old = json.load(open(f"{hbm3.W}/plant_{int(k):02d}.json")); t1 = time.time(); m = fixed.P1R("AC", "canonical", dict(A=A, C=C)); assert [A.n, C.n] == old["n"]
        f, x = samp.go(m, 1 + int(k), burn=2000, keep=3000, maxkeep=20000, need=700, rmax=1.015); f.update(k=int(k), truth=old["truth"], old=old["post"]["D"], seconds=time.time() - t1); save(f, fn); print(k, old["truth"]["D"], np.round(f["q"], 3), "old", old["post"]["D"][2], "rhat %.3f" % f["rhat"], "make %.0f fit %.0f s" % (t1 - t, time.time() - t1), flush=True)
if __name__ == "__main__": dict(run=run, run2=run2, sky=sky)[sys.argv[1]](sys.argv[2:])

"""HBM5 step 1: one sampler for both programs. usage: samp.py TAG PROGRAM:FOOTING:SAMPLE[:SEED] ...
The sampler is the second program's long one (fit_long), with R-hat of D below 1.01 and 1500 independent draws asked for."""
import both, sys, os, json, time, numpy as np
def go(m, seed=1, burn=2500, keep=4000, maxkeep=40000, need=1500, rmax=1.01, nfast=6):
    sys.path[:0] = [both.D2]; cwd = os.getcwd(); os.chdir(both.D2); import model as md; os.chdir(cwd); return md.fit_long(m, seed, burn=burn, keep=keep, maxkeep=maxkeep, need=need, rmax=rmax, nfast=nfast)
if __name__ == "__main__":
    tag = sys.argv[1]
    for lab in sys.argv[2:]:
        q = lab.split(":"); fn = f"{both.W}/{tag}_{'_'.join(q)}.json"
        if os.path.exists(fn): print("there", lab); continue
        t = time.time(); m = dict(first=both.P1, second=both.P2)[q[0]](q[2], q[1]); f, x = go(m, int(q[3]) if len(q) > 3 else 1); f["seconds"] = time.time() - t; json.dump(f, open(fn, "w")); np.save(fn[:-5] + ".npy", x[::max(1, len(x) // 4000)].astype("f4")); print(lab, "D", np.round(f["q"], 3), "rhat %.3f ess %.0f keep %d, %.0f s" % (f["rhat"], f["ess"], f["keep"], f["seconds"]), {k: v[1] for k, v in f["pars"].items()}, flush=True)

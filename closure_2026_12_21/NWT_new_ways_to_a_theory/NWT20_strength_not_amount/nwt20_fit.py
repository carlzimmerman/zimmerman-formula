#!/usr/bin/env python3
"""NWT20 test 1: fit at a fixed share f of cold energy.  nwt20_fit.py TAG f [plain|strength|rescue] [start: fid | scaled | TAG of an earlier fit]
plain = strengths zero; strength = six strength values free; rescue = strengths and N_eff free.  NWT20_MUTATE=1: the pull is counted in the
expansion too (branch A in place of B): the energy that gravitates in the background is the full amount and no further force is left."""
from nwt20_lib import *
tag, f, mode, start = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]; MUT = os.environ.get("NWT20_MUTATE") == "1"
PT = os.path.join(HERE, "parts"); os.makedirs(PT, exist_ok=True); t = time.time()
free = NAMES[:5] if mode == "plain" else NAMES[:11] if mode == "strength" else NAMES
p = dict(P0)
if start == "scaled": p.update({k: 1 / f - 1 for k in ("cc1", "cc2", "cc3", "cc4", "cb1", "cb2")})
elif "+" in start:                                        # D7: straight-line continuation through two earlier fits
    A, B = (json.load(open(os.path.join(PT, t_ + ".json"))) for t_ in start.split("+")); w = (f - B["f"]) / (B["f"] - A["f"])
    p.update({k: B["p"][k] + w * (B["p"][k] - A["p"][k]) for k in NAMES}); p["tau"] = min(max(p["tau"], 0.02), 0.25)
elif start != "fid": p.update(json.load(open(os.path.join(PT, start + ".json")))["p"])
if mode == "plain": p.update({k: 0. for k in NAMES[5:11]})
oc = f * OC1
if MUT: oc = f * (1 / f) * OC1; free = NAMES[:5]
print(f"{tag}: f = {f}, {mode}, start {start}" + (" [MUTATE]" if MUT else ""), flush=True)
p, g, best, err = fit(oc, p, free, log=lambda s: print(s, flush=True), maxit=int(os.environ.get("NWT20_MAXIT", 8)))
json.dump(dict(tag=tag, f=f, mode=mode, start=start, mutate=MUT, p=p, chi2=best, Pcut=g["Pcut"], ACT=g["A"], err=err, seconds=time.time() - t), open(os.path.join(PT, tag + ".json"), "w"), indent=1)
print(f"  {tag} chi2 {best:.2f} (Planck {g['Pcut']:.2f}, ACT {g['A']:.2f}) {time.time()-t:.0f} s", flush=True)

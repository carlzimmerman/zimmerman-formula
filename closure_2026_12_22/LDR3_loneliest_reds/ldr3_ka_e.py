#!/usr/bin/env python3
"""LDR3 sample E: the errors of its level and slope from invented skies of the law (36, on E's own hosts and places), written to tmp/ka.json, and what planted halos give back; then what B, C, D as read plus an invented E would say by A2 to A4. No speed of E is read. python3 -B ldr3_ka_e.py -> ldr3_ka_e.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from ldr3_fc3 import *; from ldr3_judge import mockcov, mocks
import ldr3_fair as F
if __name__ == "__main__":
    O = []; P = lambda s: (print(s, flush=True), O.append(s)); P(__doc__.split("python3")[0]); K = json.load(open(os.path.join(T3, "ka.json"))); K["E"] = mockcov("E").tolist(); json.dump(K, open(os.path.join(T3, "ka.json"), "w")); q = mocks("E", "law"); P(f"law planted, level 0.76, slope 0, {len(q)} skies: back {np.exp(q[:, 0].mean()):.3f}, slope {q[:, 1].mean():+.3f} +- {q[:, 1].std() / len(q) ** .5:.3f}; one sky errs by {np.array(K['E'])[0, 0] ** .5:.3f} and {np.array(K['E'])[1, 1] ** .5:.3f}")
    h = {no: mocks("E", "halo", no) for no in ("0", "0.1")}
    for no in h: P(f"halos planted, {no} dex: {len(h[no])} skies, level {np.exp(h[no][:, 0].mean()):.3f}, slope {h[no][:, 1].mean():+.2f}, one sky {h[no][:, 1].std():.2f}")
    mem = {}; _s = F.simline; F.simline = lambda n, f, no="0": mem.setdefault((n, f, no), _s("D" if n == "E" else n, f, no)); f = "canonical"; y, C = F.data("BCD", f); C["E"] = np.array(K["E"]); rng = np.random.default_rng(5)
    for tr in ("law at 0.69", "UniverseMachine's halos", "the flattest halos (Zhang+22)"):
        w = {}
        for m in range(60):
            if tr[0] == "l": c = np.array([np.log(.69), 0.])
            else: no = ("0", "0.1")[m % 2]; k = m % 2; c = F.simline("E", f, no)[0] + (0 if tr[0] == "U" else np.array([0., SRC["Zhang+22"][k] - SRC["UniverseMachine"][k]]))
            y["E"] = rng.multivariate_normal(c, C["E"]); r = every(y, C, f, .4)[0]; w[r] = w.get(r, 0) + 1
        P(f"B, C, D as read + E as {tr}: " + ", ".join(f"{a} {n / 60:.0%}" for a, n in sorted(w.items(), key=lambda t: -t[1])))
    open(os.path.join(H3, "ldr3_ka_e.out"), "w").write("\n".join(O) + "\n")

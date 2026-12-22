#!/usr/bin/env python3
"""CFF1: both layouts with the record's FULL X-COP line imposed (|mean| <= 0.05 and rms <= 0.10 dex; the frozen table carried only the mean, see
ADDENDUM_A1.md). The scatter enters as one more score, rms / 0.05, so that 2 is the record's line. Solve, run through the real graders, correct, repeat.
    python3 cff1_rms.py       -> cff1_rms.out, tmp/rms.json       kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import glob, importlib.util, json, math, os
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sp = importlib.util.spec_from_file_location("rd", os.path.join(HERE, "cff1_round.py")); C = importlib.util.module_from_spec(sp); sp.loader.exec_module(C); S, J, NK = C.S, C.J, C.NK; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
class Model3(C.Model2):
    def __init__(s, lay):
        super().__init__(lay); s.r0 = J("cache", "L_base.json")["xcop"]["canonical"]["rms"]; q = []
        for f in glob.glob(os.path.join(HERE, "cache", "*.json")):
            j = json.load(open(f)); b = os.path.basename(f)
            if b[0] in "LMR" and (j["job"].get("layout", 1) == lay or b == "L_base.json"): q.append((np.array(j["job"]["lam"]), j["xcop"]["canonical"]["rms"]))
        s.rq = q; r = least_squares(lambda m: [s.rms(l, m) - v for l, v in q] + [1e-3 * (m.mean() - s.x0)], np.full(s.nx, s.x0)); s.m = r.x; s.rmiss = max(abs(s.rms(l, s.m) - v) for l, v in q)
        s.lab.append(("X-COP", "rms / 0.05")); s.samp = np.array([a for a, _ in s.lab]); s.corr = np.zeros(len(s.lab))
    def rms(s, lam, m):
        d = -np.log10(np.maximum(1 + s.f * (np.maximum(s.XB @ np.asarray(lam, float), 1e-6) ** s.p - 1), 1e-3)); return math.sqrt(max(s.r0 ** 2 + float((2 * m * d + d ** 2).mean()), 0))
    def raw(s, lam): return np.r_[super().raw(lam), s.rms(lam, s.m) / 0.05]
    def direct(s, tag): D, r = super().direct(tag); return np.r_[D, r / 0.05], r
if __name__ == "__main__":
    M = {l: Model3(l) for l in (1, 2)}; P("full X-COP line imposed; scatter model against every stored run, largest miss (dex): " + ", ".join(f"layout {l} {M[l].rmiss:.4f} over {len(M[l].rq)} runs" for l in M)); out = {}; todo = [(l, c) for l in (1, 2) for c in ("A", "C")]; corr = {k: np.zeros(len(M[k[0]].lab)) for k in todo}
    for rd in (1, 2, 3):
        tags = []
        for l, c in todo: M[l].corr = corr[l, c]; t, lam = S.minimax(M[l], c, starts=10); tags.append((f"RMS{rd}_{l}{c}", l, lam)); out[f"{l}{c}"] = dict(fast=t, lam=list(map(float, lam)), S=list(M[l].score(lam)))
        C.run_direct(tags); nxt = []
        for (l, c), (tag, _, lam) in zip(todo, tags):
            D, r = M[l].direct(tag); o = out[f"{l}{c}"]; gap = float(np.abs(D - np.array(o["S"])).max()); corr[l, c] = D - M[l].raw(lam); M[l].corr = corr[l, c]; o.update(direct=float(np.abs(D).max()), gap=gap, rms=r, round=rd)
            P(f"round {rd} layout {l} class {c}: t* fast {o['fast']:.2f}, real graders {o['direct']:.2f}, largest disagreement {gap:.3f}; X-COP rms {r:.3f}\n   lam " + " ".join(f"{x:.2f}" for x in lam) + "\n   " + S.show(M[l], lam))
            if gap > .10: nxt.append((l, c))
        todo = nxt
        if not todo: break
    json.dump(out, open(os.path.join(HERE, "tmp", "rms.json"), "w")); open(os.path.join(HERE, "cff1_rms.out"), "w").write("\n".join(OUT) + "\n")

"""VSG1 D3 (DEPARTURES.md): JGS1's pooled S4 / EXT at EVERY chi2-passing Part G point, read from
vsg1_main.json; the same gpool construction and seeds as vsg1.py.  kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time
import numpy as np
T0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
CRIT = 14.067140449340169; BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
M = json.load(open(os.path.join(HERE, "vsg1_main.json"))); GRID = M["partG"]["grid"]
JGS = os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1.py")
src = open(JGS).read(); cut = src.index("# ================================================================================================ LOCAL")
old = sys.argv; sys.argv = [JGS, "g2"]; GJ = dict(__file__=JGS, __name__="jgs1_vsg1d3"); exec(compile(src[:cut], "jgs1.py (prelude)", "exec"), GJ); sys.argv = old
g2, tsrc2 = GJ["tss_ns"]("g2")
blk2 = GJ["block"](tsrc2, "    CW1J = json.load(open(os.path.join(REPO, \"cw_lanes_2026_11_04", "    def gpool(f, n, T, set_=\"S4\"):")
exec(compile(blk2, "tss1.py:g2 setup", "exec"), g2)
SAVED, fit, vt_custom, SPQ, EXT, A0g = (g2[k] for k in ("SAVED", "fit", "vt_custom", "SPQ", "EXT", "A0")); LV = GJ["LVAL"]
def gpool(fo, f, E, L, set_, seed=20261209):            # identical to vsg1.py's (non-MUTATE)
    pops = SAVED[fo] if set_ == "S4" else EXT; out = []
    for k_, pop in enumerate(pops):
        gpq = SPQ[fo].gamma_avg((pop["g_true"] / A0g[fo]) ** -0.5)
        keep = np.random.default_rng([seed, int(round(f * 20)), k_]).random(len(gpq)) < f
        gam = np.where(pop["r3d"] < LV[L], 1.0, np.where(keep, 1 + E * (gpq - 1), 1.0))
        out.append(fit(fo, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if fo == "canonical" else 1, k_, 0 if set_ == "S4" else 1])))
    return float(np.mean(out))
# control: the main run's stored value at 0.35|3|k12 (canonical) is reproduced
R = {}; ctrl = None
for fo in ("canonical", "alt"):
    pts = sorted([(float(k.split("|")[0]) * float(k.split("|")[1]), k) for k, v in GRID[fo].items() if v["chi2"] <= CRIT])
    R[fo] = {}
    for fe, k in pts:
        f, E, L = k.split("|"); s4, ex = gpool(fo, float(f), float(E), L, "S4"), gpool(fo, float(f), float(E), L, "EXT"); lo, hi = BAND[fo]
        w = "PASSES" if (GRID[fo][k]["chi2"] <= CRIT and lo <= s4 <= hi and lo <= ex <= hi) else "FAILS"
        R[fo][k] = dict(fE=fe, chi2=GRID[fo][k]["chi2"], S4=s4, EXT=ex, G2R=w)
        P(f"[{fo}] {k} fE {fe:.3f}: chi2 {GRID[fo][k]['chi2']:.3f} S4 {s4:.4f} EXT {ex:.4f} -> G2R {w}")
        if w == "PASSES":
            sd = [all(BAND[fo][0] <= x <= BAND[fo][1] for x in (gpool(fo, float(f), float(E), L, "S4", s_), gpool(fo, float(f), float(E), L, "EXT", s_))) for s_ in range(1, 6)]
            R[fo][k]["seed_pass_fraction"] = sum(sd) / 5; P(f"     (post hoc) mask seeds 1-5 pass: {sd}")
        if "S4" in GRID[fo][k]: ctrl = max(ctrl or 0.0, abs(GRID[fo][k]["S4"] - s4), abs(GRID[fo][k]["EXT"] - ex))
ok = ctrl is not None and ctrl <= 1e-9
P(f"control: main run's stored S4 / EXT reproduced, max |d| {ctrl}: {'PASS' if ok else 'FAIL'}")
word = {fo: ("G2R PASSES FOR SOME KEY" if any(v["G2R"] == "PASSES" for v in R[fo].values()) else "NO SEPARATION-INDEPENDENT KEY PASSES G2R") for fo in R}
P(f"D3 words: {word}; wall {time.time() - T0:.0f} s")
json.dump(dict(points=R, word=word, control_ok=ok), open(os.path.join(HERE, "vsg1_d3.json"), "w"), indent=1)
open(os.path.join(HERE, "vsg1_d3.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)

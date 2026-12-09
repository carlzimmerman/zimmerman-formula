"""VSG1 (FROZEN_CRITERIA.md, origin 430e65b2db): the vector sectors ASG1 left NOT EVALUATED (AeST carrier A, TeVeS carrier
D) through ASG1's funnel and gate card with the record's graders, plus Part G: separation-independent velocity keys on
JGS1's G2 graders.   Usage:  python3 vsg1.py [--mutate]
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, signal, resource, itertools
from fractions import Fraction as Fr_
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = False; SFX = "D4"
OUT, FAILS = [], []; RES = dict(lane="VSG1", mutate=MUT, note="kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    ok = bool(ok); P(f"  [{'ok' if ok else 'FAIL'}] {name}: {msg}")
    if not ok: FAILS.append(name)
    RES.setdefault("checks", {})[name] = dict(ok=ok, msg=msg)
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
CK = os.path.join(HERE, f"vsg1_{SFX}_ckpt.json"); STATE = json.load(open(CK)) if os.path.exists(CK) else {}
def finish(code):
    RES.update(failed=FAILS, wall_s=time.time() - T0, peak_rss_gb=peak_gb())
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.3f} GB")
    dump(os.path.join(HERE, f"vsg1_{SFX}.json"), RES); open(os.path.join(HERE, f"vsg1_{SFX}.out"), "w").write("\n".join(OUT) + "\n")
    if code == 0 and os.path.exists(CK): os.remove(CK)
    sys.exit(code)
P(f"VSG1 {SFX} (post hoc, information only); kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word; no network")
FOOT = ("canonical", "alt"); CRIT = 14.067140449340169
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}

# ================================================================== Part G: JGS1's G2 bins grader, exec'd from pinned source
P("\n================ Part G: separation-independent keys on JGS1's G2 graders")
JGS = os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1.py")
src = open(JGS).read(); cut = src.index("# ================================================================================================ LOCAL")
old = sys.argv; sys.argv = [JGS, "bins"]
GJ = dict(__file__=JGS, __name__="jgs1_vsg1"); exec(compile(src[:cut], "jgs1.py (prelude)", "exec"), GJ); sys.argv = old
STOP = {"flag": False}
g, tsrc = GJ["tss_ns"]("bins")
blk = GJ["block"](tsrc, "    SUN = json.load(open(os.path.join(HERE, f\"tss1_sun{ADD}.json\")))\n    SRC_DATA", "    # MUTATE: S on the phantom density")
exec(compile(blk, "tss1.py:bins setup", "exec"), g)
template, chi2, GPQ, popF = g["template"], g["chi2"], g["GPQ"], g["popF"]
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))   # ours, after JGS1's and TSS1's
LV = GJ["LVAL"]; R3D = popF["r3d"]; NPAIR = len(R3D)
if MUT: GPQ = {f: 2.0 - GPQ[f] for f in FOOT}            # MUTATE: the boost turned into a deficit; K-G2's bare row must fail
P(f"JGS1/TSS1 bins grader loaded: {NPAIR} pairs; peak RSS {peak_gb():.3f} GB")
FG = [round(0.05 * i, 2) for i in range(21)]; EG = [0, 0.5, 1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3]
LG = ["k13", "k14", "k15"]
def mask(fi, f):
    rng = np.random.default_rng([20261209, fi]); return rng.random(NPAIR) < f
def gam_of(fo, f, E, L, keep):
    gm = np.where(keep, 1 + E * (GPQ[fo] - 1), 1.0); return np.where(R3D < LV[L], 1.0, gm)
def gam_exp(fo, f, E, L):
    return np.where(R3D < LV[L], 1.0, 1 + f * E * (GPQ[fo] - 1))
GRID = STATE.get("G", {})
for fo in FOOT:
    GRID.setdefault(fo, {})
    for fi, f in enumerate(FG):
        keep = mask(fi, f)
        for E in EG:
            for L in LG:
                k = f"{f}|{E}|{L}"
                if k in GRID[fo]: continue
                if STOP["flag"]: STATE["G"] = GRID; dump(CK, STATE); P("SIGTERM: checkpoint written"); sys.exit(143)
                c = float(chi2(template(gam_of(fo, f, E, L, keep), fo)))
                ce = None
                GRID[fo][k] = dict(chi2=c, chi2_exp=ce)
        STATE["G"] = GRID; dump(CK, STATE)
    P(f"  [{fo}] {len(GRID[fo])} points; peak RSS {peak_gb():.3f} GB; {time.time() - T0:.0f} s")

CW = json.load(open(os.path.join(REPO, "closure_2026_12_08/JGS1_joint_gate_search/jgs1_grade.json")))["class_words"]
del g, popF, template
old = sys.argv; sys.argv = [JGS, "g2"]
g2, tsrc2 = GJ["tss_ns"]("g2"); sys.argv = old
blk2 = GJ["block"](tsrc2, '    CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04', '    def gpool(f, n, T, set_="S4"):')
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

OUTR = {}
for fo in FOOT:
    OUTR[fo] = {}
    for L in LG:
        w = CW[fo][L]; P(f"[{fo}] {L} ({LV[L] / 1.495978707e14:.2f} kAU): JGS1 G1 {w['G1']} (Q2 {w['num']['Q2_park']:.3g} x Park) G3 {w['G3']} G6 {w['G6']}")
        pts = sorted((v["chi2"], k) for k, v in GRID[fo].items() if k.endswith("|" + L) and v["chi2"] <= CRIT)
        P(f"   chi2-passing points: {len(pts)}; min chi2 {min(v['chi2'] for k, v in GRID[fo].items() if k.endswith('|' + L)):.3f}")
        for c, k in pts:
            f, E, _ = k.split("|"); s4, ex = gpool(fo, float(f), float(E), L, "S4"), gpool(fo, float(f), float(E), L, "EXT"); lo, hi = BAND[fo]
            ok = lo <= s4 <= hi and lo <= ex <= hi; r = dict(chi2=c, S4=s4, EXT=ex, G2R="PASSES" if ok else "FAILS", G1=w["G1"], G6=w["G6"])
            if ok:
                r["seeds"] = [all(lo <= x <= hi for x in (gpool(fo, float(f), float(E), L, "S4", s_), gpool(fo, float(f), float(E), L, "EXT", s_))) for s_ in range(1, 6)]
                P(f"   {k}: chi2 {c:.3f} S4 {s4:.4f} EXT {ex:.4f} -> G2R PASSES; seeds 1-5 {r['seeds']}; G1 {w['G1']}, G6 {w['G6']}")
            OUTR[fo][k] = r
    n = sum(1 for r in OUTR[fo].values() if r["G2R"] == "PASSES" and r["G1"] == "PASSES")
    P(f"[{fo}] (information) points with G2R and G1 both PASSES at k13-k15: {n} (G6 FAILS at all of them)")
json.dump(dict(points=OUTR, grid={fo: GRID[fo] for fo in FOOT}), open(os.path.join(HERE, "vsg1_D4.json"), "w"), indent=1)
open(os.path.join(HERE, "vsg1_D4.out"), "w").write("\n".join(OUT) + "\n")

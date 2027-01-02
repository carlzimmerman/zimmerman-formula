"""BSS1 (FROZEN_CRITERIA.md): does UNL1's speed of birth sort the 143 unlit ultra-diffuse galaxies from the lit SPARC dwarfs?
    python3 -B bss1.py       -> bss1.out, bss1.json
    python3 -B bss1.py sab   -> bss1_SAB_vstar_x3.out
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import io, os, sys, json, math, contextlib, warnings
import numpy as np
warnings.filterwarnings("ignore")
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"; VX = 3. if SAB else 1.          # read before pam1.py resets sys.argv
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); ROOT = os.path.dirname(UP)
sys.path.insert(0, os.path.join(UP, "UNL1_bodies_below_the_threshold")); import unl1 as U
p = os.path.join(UP, "PAM1_the_patch_by_abundance", "pam1.py"); G = {"__file__": p, "__name__": "pam1_lib_run"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(p).read().split("ctx = {}")[0], p, "exec"), G)
FN, COLD = G["FN"], G["L"].COLD
HK = os.path.join(ROOT, "closure_2026_12_31", "HKR1_history_rule_at_rest", "hkr1.py"); H_ = {"__file__": HK, "__name__": "hkr1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(HK).read().split("# ---------- known answers")[0], HK, "exec"), H_)
OS, LS, GH = H_["OS"], H_["LS"], H_["G"]
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
GS, MSUN, KPC, H0, RHOC = U.G, U.MSUN, U.KPC, U.H0, U.RHOC
def vstar(a0, c=4.): return U.D0 * a0 * U.m(c) / (80 * H0) / 1e3 * (c / 4.) ** 0 if c == 4. else U.D0 * a0 * U.m(c) / (5 * H0 * c * c) / 1e3
def v200(M, dens=RHOC): r = U.edge(M, dens); return np.sqrt(GS * M * MSUN / r) / 1e3
def halo(ms, mb, rel="main", star=1., dens=RHOC):
    ms = star * np.asarray(ms, float); mb = np.asarray(mb, float) + (star - 1) * np.asarray(ms, float) / star
    return v200(COLD * 10 ** FN[rel](np.log10(ms)) + mb, dens)
# ---- the two samples
S = U.hbm4.load(); UMs = np.concatenate([S[s]["Ms"] for s in "AC"]); UMb = np.concatenate([S[s]["Mb"] for s in "AC"])
Uo, Ru, _ = OS["udgs"](); VN = np.sqrt(OS["G"] * Uo / Ru); lo, hi = np.percentile(VN, [10, 90]); Dd = os.path.join(LS.ROOT, "real_research", "data", "sparc_data"); sp = []
for nm, Rl, Vo, Vb in OS["sparc"]():
    if not (lo <= Vb <= hi): continue
    a = np.atleast_2d(np.loadtxt(os.path.join(Dd, nm + "_rotmod.dat"), comments="#")); rr = a[:, 0]
    vb2 = np.maximum(a[:, 3] * np.abs(a[:, 3]) + .5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0); vs2 = np.maximum(.5 * a[:, 4] * np.abs(a[:, 4]) + .7 * a[:, 5] * np.abs(a[:, 5]), 0)
    sp.append((nm, float(np.maximum.accumulate(rr * vs2 / GH)[-1]), float(np.maximum.accumulate(rr * vb2 / GH)[-1])))
SMs = np.array([x[1] for x in sp]); SMb = np.array([x[2] for x in sp])
P("BSS1: UNL1's speed of birth against the 143 unlit ultra-diffuse galaxies and %d SPARC dwarfs of the same depth (ordinary speed %.1f to %.1f km/s)%s" % (len(sp), lo, hi, "   SABOTAGE: V* x 3" if SAB else ""))
P(); P("known answers")
ok = sum(G["OK"]) == len(G["OK"]); P("  PAM1's checks before stage 2: %d of %d pass" % (sum(G["OK"]), len(G["OK"])))
for ft, want in (("alt", 38.8), ("canonical", 32.1)):
    v = vstar(U.A0[ft]); good = abs(v - want) < .1; ok &= good; P("  %-9s V* %.2f km/s (UNL1: %.1f): %s" % (ft, v, want, "holds" if good else "DOES NOT HOLD"))
    M = (v * 1e3) ** 3 / (10 * GS * H0) / MSUN; r = U.edge(np.array([M]), RHOC); mp = float(U.mid_pull(np.array([M]), r, 4.)[0]); good = abs(mp / (U.D0 * U.A0[ft]) - 1) < 1e-3; ok &= good
    P("  %-9s a halo with V200 = V*, c = 4: middle pull over D0 a0 = %.5f: %s" % (ft, mp / (U.D0 * U.A0[ft]), "holds" if good else "DOES NOT HOLD"))
if not ok: P("WORD: NOT EVALUABLE")
def word(f): return "SORTS" if f >= .9 else "PARTLY" if f >= .5 else "DOES NOT SORT"
out = {}
vu0, vs0 = halo(UMs, UMb), halo(SMs, SMb)
for ft in ("alt", "canonical"):
    V = vstar(U.A0[ft]) * VX; f = float((vu0 < V).mean()); w = word(f); frag = []
    P(); P("%s: V* = %.1f km/s" % (ft, V))
    P("  the 143: V200 of the patch's halo, middle %.1f km/s (16 to 84 per cent %.1f to %.1f), below V*: %d of %d = %.2f -> %s" % (np.median(vu0), *np.percentile(vu0, [16, 84]), int((vu0 < V).sum()), len(vu0), f, w))
    P("  rows:")
    for tag, kw in (("PAM1 row: despali16", dict(rel="despali16")), ("PAM1 row: baldry08", dict(rel="baldry08")), ("PAM1 row: scatter 0.2, middle", dict(rel="scatter 0.2, middle")), ("star masses halved", dict(star=.5)), ("star masses doubled", dict(star=2.)), ("r200 at 200 times the mean matter density", dict(dens=U.OM * RHOC))):
        v = halo(UMs, UMb, **kw); f2 = float((v < V).mean()); w2 = word(f2); P("    %-44s middle %.1f km/s, below V* %.2f -> %s" % (tag, np.median(v), f2, w2))
        if w2 != w: frag.append(tag)
    if frag: w += ", FRAGILE (" + "; ".join(frag) + ")"
    P("  THE WORD IN FULL: %s" % w)
    P("  shown, no vote:")
    P("    SPARC dwarfs: V200 middle %.1f km/s (%.1f to %.1f), below V*: %d of %d" % (np.median(vs0), *np.percentile(vs0, [16, 84]), int((vs0 < V).sum()), len(vs0)))
    grid = np.linspace(10, 150, 1401); wrong = np.array([(vu0 >= g).sum() + (vs0 < g).sum() for g in grid]); g = grid[int(wrong.argmin())]
    P("    the speed that best parts them (the 143 below, SPARC dwarfs above): %.1f km/s, %d of %d on the wrong side (%d ultra-diffuse above, %d SPARC below)" % (g, wrong.min(), len(vu0) + len(vs0), int((vu0 >= g).sum()), int((vs0 < g).sum())))
    P("    middle stars: ultra-diffuse %.2e, SPARC dwarfs %.2e; middle ordinary mass %.2e and %.2e" % (np.median(UMs), np.median(SMs), np.median(UMb), np.median(SMb)))
    B = {s: U.body(S[s], U.A0[ft], amount=COLD * 10 ** FN["main"](np.log10(S[s]["Ms"])) / (U.RATIO * S[s]["Mb"])) for s in "AC"}; ct = np.concatenate([B[s]["ct"] for s in "AC"])
    P("    PUL1's c_top against the 4 of birth: below 4 for %d of %d (middle %.2f)" % (int((ct < 4).sum()), len(ct), np.median(ct)))
    out[ft] = dict(word=w, f=f, vstar=V, v_mid=float(np.median(vu0)), best=float(g), wrong=int(wrong.min()))
if SAB:
    for ft in out: P("sabotage %s: %s -> %s" % (ft, out[ft]["word"], "BITES" if out[ft]["word"].startswith("SORTS") else "DOES NOT BITE"))
else: json.dump(out, open(os.path.join(HERE, "bss1.json"), "w"), indent=1)
P(); P("BSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "bss1_SAB_vstar_x3.out" if SAB else "bss1.out"), "w").write("\n".join(LOG) + "\n")

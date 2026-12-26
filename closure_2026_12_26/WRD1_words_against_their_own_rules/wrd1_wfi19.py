"""WRD1: the sum of ordinary causes for the misfit between bent light, speeds and companions (WFI19), and the same with the later hosts (WFI20) and the later light (WFI21), run once more with the factor on light that WFI17's frozen page gives (wrd1_wfi17.out) in the place of the one its amendments gave.
Uses the lanes' own functions unchanged; writes nothing into their folders. Needs the stores outside git: `. _external_data/wfi10/env.sh` for 19, wfi20's for 20, wfi21's and WFI20_STORE=<wfi21>/w20 for 21, and WFI14_STORE.
python3 -W ignore -B wrd1_wfi19.py 19 | 20 A | 20 C | 20 S2 | 21 A | 21 S2  -> wrd1_wfi19.out, wrd1_wfi20_A.out and so on. Each is a run of its own, one to two minutes; they can run side by side.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* are FITTED; no footing enters."""
import os, sys, json, time, pickle; T0 = time.time(); LANE, WAY = sys.argv[1], (sys.argv + [""])[2]; ME = os.path.dirname(os.path.abspath(__file__)); W22 = os.path.join(os.path.dirname(os.path.dirname(ME)), "closure_2026_12_22"); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(W22, "WFI19_five_causes_added_up")); sys.argv = ["wfi19_sum.py", "real"]
import numpy as np; import wfi19_sum as S
np.seterr(all="ignore"); OUT = []; M = ("LOW", "HIGH"); LT0, SV0, BASE0 = S.lt, S.sv, S.BASE
def P_(s): print(s, flush=True); OUT.append(s)
B = json.load(open(os.path.join(W22, "WFI17_is_the_light_too_low", "wfi17_bins_real.json"))); SI = json.load(open(os.path.join(W22, "WFI17_is_the_light_too_low", "wfi17_sim.json")))
cz = np.array(B["both, one f per class|1|True"]["f"]) / np.array(B["both, one f per class|0|True"]["f"]); cs = np.array([2 / (SI[c]["NFW, smooth edge at 2.6 virial radii"][0] + SI[c]["Einasto, slope 0.18"][0]) for c in "012"])
S.C17["frozen page"] = dict(f=list(cz * .900 * cs), own=[0., 0., 0.], common=.075 / .876); S.C17["frozen page, fading not counted"] = dict(f=list(cz * cs), own=[0., 0., 0.], common=.073 / .974)
KEPT = {("19", ""): ([9.6, 2.2, 10.4, 5.3], "PARTLY EXPLAINED"), ("20", "A"): ([5.8, 1.6, 6.3, 4.7], "RESOLVED BY ORDINARY CAUSES"), ("20", "C"): ([3.1, 1.4, 5.2, 4.1], "PARTLY EXPLAINED"), ("20", "S2"): ([7.1, 1.9, 8.0, 5.1], "PARTLY EXPLAINED"), ("21", "A"): ([5.8, 1.6, 6.5, 4.5], "RESOLVED BY ORDINARY CAUSES"), ("21", "S2"): ([7.1, 1.9, 8.1, 4.9], "PARTLY EXPLAINED")}      # the main rows as the lanes stored them
def graft(way):
    """WFI20's graft, as in its wfi20_sum.py: the later hosts' change with a lighter halo put on WFI14's boxes"""
    E = os.environ["WFI20_STORE"]; T = pickle.load(open(os.path.join(E, "tables.pkl" if way in "AC" else "tables_strict.pkl"), "rb")); k0 = S.k0; CC = {}
    def lt(tag, k):
        if ("l", tag, k) not in CC: l = LT0(tag, k); l1 = T["l"][k, way]; CC["l", tag, k] = dict(l, G=l["G"][k0] * l1["G"] / l1["G"][2], D=l1["D"], ess=l1["ess"])
        return CC["l", tag, k]
    def sv(tag, nm):
        if ("v", tag, nm) not in CC: v = SV0(tag, nm); v1 = T["v"][nm, way]; CC["v", tag, nm] = dict(v, P=v["P"][k0] + v1["P"] - v1["P"][2], M=v["M"][k0] + v1["M"] - v1["M"][2], D=v1["D"], ess=v1["ess"])
        return CC["v", tag, nm]
    S.lt, S.sv = lt, sv; S.BASE = np.array([S.joint(k, nm, None, c17="none", move=False, ranges=False).best()[0] for k, nm in S.PAIRS])
P_("order of the four numbers: KiDS with DESI, KiDS with the fresh sky, DECADE with DESI, DECADE with the fresh sky")
for (lane, way), (x0, w0) in KEPT.items():
    if (lane, way) != (LANE, WAY): continue
    if way: graft(way); P_(f"== WFI{lane}, way {way}; nothing put in: chi-square {S.f(S.BASE, 1)}")
    w, X = S.row(P_, "control: the lane's main row", M, {}); P_(f"{'PASS' if np.abs(X - np.array(x0)).max() < .06 and w == w0 else 'FAIL'}: the stored main row comes back ({' '.join(map(str, x0))}, {w0})")
    for c in ("frozen page", "frozen page, fading not counted"):
        P_(f"   factor on light by class {S.f(S.C17[c]['f'], 3)}, common error {S.C17[c]['common']:.3f}"); w, X = S.row(P_, f"WFI17 by its {c}", M, dict(c17=c)); half = [max(x - 5, 0) / (y - 5) for x, y in zip(X, S.BASE)]
        ch = [n for n, brs, kw in (("star-mass error at its low end", ("LOW",), {}), ("star-mass error, WFI14's middle box", ("MID",), {}), ("WFI14 left out", (None,), {}), ("WFI15 left out", M, dict(move=False, ranges=False)), ("WFI17 left out", M, dict(c17="none"))) if S.row(lambda s: P_("      " + s), n, brs, dict(dict(c17=c), **kw))[0] != w]
        P_(f"   WORD: {w}{' [FRAGILE: ' + '; '.join(ch) + ']' if ch else ', no voting row changes it'}; the misfit above 5 that is left, share by pairing {S.f(half)} (half or less in all four is one of the two ways to PARTLY EXPLAINED; the other is every chance at 0.01 or more)")
P_("WRD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); print(f"{time.time() - T0:.0f} s"); open(os.path.join(ME, f"wrd1_wfi{LANE}{'_' + WAY if WAY else ''}.out"), "w").write("\n".join(OUT) + "\n")

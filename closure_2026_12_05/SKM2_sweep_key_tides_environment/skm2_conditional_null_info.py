"""SKM2 information (POST HOC, written after the frozen word was read; no word): the null conditional on the tidal flag.
Among the T_imaging = 1 labelled systems, every choice of 3 as SWEEP (exact enumeration) is graded with F2's rule
(the other T = 1 labelled systems KEEP); counts how often a choice gives >= 1 survivor and >= the real count.
Also prints gpar = A C / B = G M / (r Vh^2) for the tidal systems."""
import os, sys, json, math, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
SK1 = os.path.join(CL, "SKM1_sweep_key_mutation_search", "skm1.py")
src = open(SK1).read(); ns = {"__file__": SK1, "__name__": "skm1_lib"}
exec(compile(src[:src.index("R = dict(lane=")], "skm1_prefix", "exec"), ns)
src2 = open(os.path.join(HERE, "skm2.py")).read(); ns2 = {"__file__": os.path.join(HERE, "skm2.py"), "__name__": "skm2_lib"}
exec(compile(src2[:src2.index("\nR = dict(lane=")], "skm2_prefix", "exec"), ns2)
E = np.array(ns["KEYS"], float); OUT = []
def P(s=""): print(s); OUT.append(s)
for f, a0 in ns["A0"].items():
    S = ns["systems"](f, a0)
    for rd in ("imaging", "strict"):
        Ts = ns2["READ"][rd]
        idx = [i for i, s in enumerate(S) if s["name"] in Ts and s["lab"] in ("SWEEP", "KEEP")]
        L = np.array([[math.log10(S[i]["A"]), math.log10(S[i]["B"]), math.log10(S[i]["C"])] for i in idx])
        LX = np.einsum("kj,ij->ki", E, L)
        real_sw = [j for j, i in enumerate(idx) if S[i]["lab"] == "SWEEP"]
        nsw = 3
        def nsurv(swj):
            m = np.zeros(len(idx), bool); m[list(swj)] = True
            return int(((LX[:, m].min(1) - LX[:, ~m].max(1)) > 0).sum())
        real = nsurv(real_sw) if len(real_sw) == nsw else None
        counts = np.array([nsurv(c) for c in itertools.combinations(range(len(idx)), nsw)])
        P(f"[{f}, T_{rd}] tidal labelled systems {len(idx)}; real SWEEP among them {len(real_sw)}; real survivors {real}")
        P(f"    all C({len(idx)},3) = {len(counts)} choices: >= 1 survivor in {int((counts > 0).sum())} ({(counts > 0).mean():.3f}); "
          + (f">= {real} survivors in {int((counts >= real).sum())} ({(counts >= real).mean():.4f})" if real else "real set incomplete"))
        if rd == "imaging":
            g = sorted(((S[i]["A"] * S[i]["C"] / S[i]["B"], S[i]["name"], S[i]["lab"]) for i in idx), reverse=True)
            P("    gpar = G M / (r Vh^2), tidal systems, high to low: " + ", ".join(f"{n} {v:.2e}{' [SWEEP]' if l == 'SWEEP' else ''}" for v, n, l in g))
open(os.path.join(HERE, "skm2_conditional_null_info.out"), "w").write("\n".join(OUT) + "\n")
# Out-of-sample look (POST HOC, information): tidally flagged systems with label NONE.
P("\nTidally flagged (T_imaging) systems labelled NONE (not used in the search):")
for f, a0 in ns["A0"].items():
    S = ns["systems"](f, a0)
    for s in S:
        if s["name"] in ns2["T_LOOSE"] and s["lab"] == "NONE":
            P(f"  [{f}] {s['name']}: gpar {s['A'] * s['C'] / s['B']:.2e}; z_keep {s['zk']:+.2f}, z_swept {s['zs']:+.2f} (static vs swept residual / sd)")
open(os.path.join(HERE, "skm2_conditional_null_info.out"), "w").write("\n".join(OUT) + "\n")

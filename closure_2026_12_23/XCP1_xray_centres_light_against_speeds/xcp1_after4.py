"""XCP1, AFTER both readings, no vote: light mass and spread of speeds against the X-ray mass, sky and twins, for X-ray scatter 0.05, 0.10 and 0.20 dex. The X-ray masses were themselves set by the lensing of DES, KiDS and HSC.
python3 -B -W ignore xcp1_after4.py -> xcp1_after4.out"""
import sys; sys.argv = ["x"]; from xcp1_data import *; L_ = []
def say(s): P(s); L_.append(s)
if __name__ == "__main__":
    S = sky(); r = reduce(S, S["w"], S["grp"]); b = jack(r); say(f"sky: light mass over X-ray {b['M']:.3f} +- {b['M'] * b['errM']:.3f}, spread over V200X {b['sp']:.3f} +- {b['sp'] * b['errsp']:.3f}"); u = USE(MAIN)
    for sm in (0.05, 0.1, 0.2):
        for nm in ("um", "tng"):
            C = box(nm, S, f"{sm}_40_0.12_1.0"); R = reduce(C, C["w"], C["grp"]); q = solve(R, e=b["e"]); L = r["L"].sum(0); y = (b["y"] / (1 + 0 * b["y"]))[u]; a = (y * q["y"][u] / b["e"][u] ** 2).sum() / (q["y"][u] ** 2 / b["e"][u] ** 2).sum(); ea = (q["y"][u] ** 2 / b["e"][u] ** 2).sum() ** -.5; say(f"X-ray scatter {sm} {nm}: light mass {q['M']:.3f}, spread {q['sp']:.3f}; sky over twins: light mass {b['M'] / q['M']:.3f}, light signal itself {a:.3f} +- {ea:.3f}, spread squared {(b['sp'] / q['sp']) ** 2:.3f}")
    open(HERE + "/xcp1_after4.out", "w").write("\n".join(L_) + "\n")

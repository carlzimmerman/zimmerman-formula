"""Writes TTA1.lean (real printed numbers) and TTA1_MUTATE.lean (the open-class word flipped) from the stage outputs.
Numbers are scaled to integers (units of 1e-6 in A); words are decided by `decide` against the frozen lines.
Run: python3 -I -B make_lean.py && lean TTA1.lean; lean TTA1_MUTATE.lean (must exit 1)."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
S1 = json.load(open(os.path.join(HERE, "tta1_stage1.json")))
S2 = json.load(open(os.path.join(HERE, "tta1_stage2_A1.json")))


def u(x):  # A in units of 1e-6, rounded away from the line's favour is not needed: lines are far; print exact rounding
    return int(round(x * 1e6))


def build(mutate):
    L = ["/- TTA1: word logic on the printed numbers (tta1_stage1.out / tta1_stage2.out) as integer instances.",
         "A in units of 1e-6. Lines: 0.035 = 35000 (SPLIT VISIBLE), switch s in 1e-3. Adopts nothing. kappa = 1/2 FITTED. -/",
         "namespace TTA1"]
    for foot in ("canonical", "alt"):
        W = S1["words"][foot]
        so = u(W["open_split"])
        flipw = mutate and foot == "canonical"   # MUTATE twin: the open-class word is flipped
        sh = u(W["halo_split"])
        f = foot[:3]
        open_vis = so >= 35000; halo_vis = sh >= 35000
        L.append(f"-- {foot}: open class max |A_U - A_B| = {W['open_split']:.6f}; word {W['open']}")
        L.append(f"def openSplit_{f} : Nat := {so}")
        L.append(f"theorem open_word_{f} : decide (openSplit_{f} ≥ 35000) = {str((W['open'] == 'SPLIT VISIBLE') != flipw).lower()} := by decide")
        L.append(f"-- halo class max |A_U - A_B| = {W['halo_split']:.6f}; word {W['halo']}")
        L.append(f"def haloSplit_{f} : Nat := {sh}")
        L.append(f"theorem halo_word_{f} : decide (haloSplit_{f} ≥ 35000) = {str(W['halo'] == 'SPLIT VISIBLE').lower()} := by decide")
        d10 = u(W["dU_rt10"])
        L.append(f"-- sign: A_U - A_N at r_t 10 pc = {W['dU_rt10']:+.6f}; word {W['sign']}")
        L.append(f"theorem sign_{f} : decide (({d10} : Int) > 0) = {str(W['sign'] == 'LEADING RICHER').lower()} := by decide")
        # stage 2: open-cluster chi2 for N / U / B scaled by 1000, with the p<0.05 line at chi2(4 dof) 9.488 = 9488
        g = S2[foot]["0.1"]["base"]
        cN, cU, cB = (int(round(g["chi2"][X] * 1000)) for X in ("N", "U", "B"))
        neither = all(g["p"][X] < 0.05 for X in ("N", "U", "B"))
        L.append(f"-- stage 2 open class chi2 N/U/B = {g['chi2']['N']:.3f}/{g['chi2']['U']:.3f}/{g['chi2']['B']:.3f}; word {g['word']}")
        L.append(f"theorem neither_{f} : decide ({cN} > 9488 ∧ {cU} > 9488 ∧ {cB} > 9488) = {str(neither).lower()} := by decide")
    L.append("end TTA1")
    return "\n".join(L) + "\n"


open(os.path.join(HERE, "TTA1.lean"), "w").write(build(False))
open(os.path.join(HERE, "TTA1_MUTATE.lean"), "w").write(build(True))
print("written")

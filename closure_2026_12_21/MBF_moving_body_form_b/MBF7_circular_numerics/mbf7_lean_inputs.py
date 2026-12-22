#!/usr/bin/env python3
"""MBF7: writes the rational-input part (C4 item 3) of MBF7.lean from mbf7_systems.json.

For each system and footing: Omega (scaled, per t_M) is bracketed by the rationals floor / ceil at 1e-7; the plunge t_f
values (C5's first time f_EFE < 0.5, and MBF5's settle time) are the exact output times of MBF5's stored series; r/R0 is
bracketed at 6 significant figures. Lean then certifies the brackets on Omega t_f and on sqrt(r / R0), and that every
Omega t_f (settle) is below 0.2, so (Omega t_f)^2 < 0.04 (C1(c)). The section is written between the markers
-- BEGIN GENERATED / -- END GENERATED of MBF7.lean (and of MBF7_MUTATE.lean, whose own mutated items are elsewhere).
"""
import json
import math
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))


def fl(x, s):
    return F(math.floor(x * s), s)


def ce(x, s):
    return F(math.ceil(x * s), s)


def q(x):
    return f"({x.numerator} / {x.denominator} : ℝ)" if x.denominator != 1 else f"({x.numerator} : ℝ)"


def sig_bracket(x, n=6):
    e = math.floor(math.log10(abs(x))) - (n - 1)
    s = 10 ** (-e)
    return (fl(x, s), ce(x, s)) if s >= 1 else (F(math.floor(x / 10 ** e)) * 10 ** e, F(math.ceil(x / 10 ** e)) * 10 ** e)


def main():
    J = json.load(open(os.path.join(HERE, "mbf7_systems.json")))
    lines = ["-- BEGIN GENERATED (mbf7_lean_inputs.py from mbf7_systems.json)"]
    for key, d in J["systems"].items():
        name, fo = key.split("|")
        nm = f"{name}_{fo}"
        om = d["Omega_scaled"]
        olo, ohi = fl(om, 10 ** 7), ce(om, 10 ** 7)
        lab = "10 kAU" if name == "WB" else d["rgr_lab"][0]
        t = d["tf"][lab]
        for kind in ("c5", "settle"):
            tf = F(t["tf_" + kind]).limit_denominator(1000)
            lo, hi = olo * tf, ohi * tf
            lines += [
                f"/-- {name} {fo} at {lab}: Omega in [{float(olo):.7g}, {float(ohi):.7g}] per t_M, plunge t_f ({kind}) "
                f"= {float(tf):g} t_M, so Omega t_f in [{float(lo):.6g}, {float(hi):.6g}] and below 1/5 -/",
                f"theorem omtf_{kind}_{nm} (Om : ℝ) (h1 : {q(olo)} ≤ Om) (h2 : Om ≤ {q(ohi)}) :",
                f"    {q(lo)} ≤ Om * {q(tf)} ∧ Om * {q(tf)} ≤ {q(hi)} ∧ Om * {q(tf)} < 1 / 5 := by",
                "  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩",
                ""]
        x = t["r"] / d["R0_scaled"]
        xlo, xhi = sig_bracket(x)
        slo, shi = fl(math.sqrt(float(xlo)), 10 ** 6), ce(math.sqrt(float(xhi)), 10 ** 6)
        assert slo * slo <= xlo and xhi <= shi * shi
        lines += [
            f"/-- {name} {fo} at {lab}: r/R0 in [{float(xlo):.6g}, {float(xhi):.6g}], so sqrt(r/R0) in "
            f"[{float(slo):.6g}, {float(shi):.6g}] (C1(d): no internal resonance at the physical rate) -/",
            f"theorem sqrt_rR0_{nm} (x : ℝ) (h1 : {q(xlo)} ≤ x) (h2 : x ≤ {q(xhi)}) :",
            f"    {q(slo)} ≤ Real.sqrt x ∧ Real.sqrt x ≤ {q(shi)} := by",
            "  constructor",
            f"  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show {q(slo)} ^ 2 ≤ {q(xlo)} by norm_num]",
            f"  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show {q(xhi)} ≤ {q(shi)} ^ 2 by norm_num]",
            ""]
    lines.append("-- END GENERATED")
    gen = "\n".join(lines) + "\n"
    for fn in ("MBF7.lean", "MBF7_MUTATE.lean"):
        p = os.path.join(HERE, fn)
        s = open(p).read()
        a, b = s.index("-- BEGIN GENERATED"), s.index("-- END GENERATED") + len("-- END GENERATED\n")
        open(p, "w").write(s[:a] + gen + s[b:])
    print(gen)


if __name__ == "__main__":
    main()

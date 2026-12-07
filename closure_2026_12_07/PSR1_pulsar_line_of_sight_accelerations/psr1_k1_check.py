#!/usr/bin/env python3
"""PSR1 K1: read the grader's outputs on the three blind planted files against their (now opened) labels.

  python3 -I psr1_k1_check.py <lane dir> <labels.json> [--mutate]

Frozen K1 (footing EVALUABLE): the mock drawn from the law must not read HALO PREFERRED, the mock drawn from the halo
must not read LAW PREFERRED, and the vertical-flipped mock must have the worst chi2 of the three under the law and
under every halo mass, on every graded census row. Exit 0 = pass, 1 = fail. --mutate reads the reversed-line-of-sight
outputs and must exit 1. Adopts nothing.
"""
import json, os, sys

ROWS = ["R_Lian_F_Lia", "R_Lian_F_Val", "R_APO_L_Lia", "R_APO_L_Val"]
MODELS = ["L", "H_M085", "H_M101", "H_M117", "H_M138"]


def main(argv):
    mut = "--mutate" in argv; a = [x for x in argv[1:] if x != "--mutate"]
    lane, lab = a
    labels = json.load(open(lab)); inv = {labels[k]: k for k in "XYZ"}
    J = {k: json.load(open(os.path.join(lane, f"psr1_grade_k1_{k}{'_MUTATE' if mut else ''}.json"))) for k in "XYZ"}
    lines = [f"PSR1 K1 check{' [MUTATE: line of sight reversed]' if mut else ''}: labels " + ", ".join(f"{k} = {labels[k]}" for k in "XYZ")]
    ok = True
    for comp in ("Moran2024", "Donlon2024"):
        for foot in ("canonical", "alt"):
            key = f"{comp}_{foot}"
            wL, wH, wF = (J[inv[t]][key]["inequality_reads"] for t in ("L", "H", "Hflip"))
            c1 = wL != "HALO PREFERRED"; c2 = wH != "LAW PREFERRED"
            worst = all(J[inv["Hflip"]][key]["rows"][r]["chi2"][m] > max(J[inv["L"]][key]["rows"][r]["chi2"][m], J[inv["H"]][key]["rows"][r]["chi2"][m])
                        for r in ROWS for m in MODELS)
            d = lambda t: f"D {J[inv[t]][key]['Dmin']:+.1f} to {J[inv[t]][key]['Dmax']:+.1f}"
            graded = comp == "Moran2024"
            if graded and not (c1 and c2 and worst): ok = False
            lines.append(f"  {comp:10s} {foot:9s} law mock reads {wL} ({d('L')}); halo mock reads {wH} ({d('H')}); flipped mock reads {wF} "
                         f"({d('Hflip')}), worst chi2 everywhere: {worst}  -> {'PASS' if c1 and c2 and worst else 'FAIL'}{'' if graded else ' (information)'}")
            n = J[inv["L"]][key]["n"]; r = "R_APO_L_Lia"
            lines.append(f"      chi2/N on the row the mocks were drawn from (L canonical / H 1.17e12 are the truths): "
                         + "; ".join(f"{t} mock: L {J[inv[t]][key]['rows'][r]['chi2']['L'] / n:.2f}, H {J[inv[t]][key]['rows'][r]['chi2']['H_M117'] / n:.2f}" for t in ("L", "H", "Hflip")))
    lines.append(f"[{'PASS' if ok else 'FAIL'}] K1 on the primary compilation, both footings")
    out = "\n".join(lines) + "\n"; print(out, end="")
    open(os.path.join(lane, f"psr1_k1_check{'_MUTATE' if mut else ''}.out"), "w").write(out)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))

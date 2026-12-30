"""Read the archived EVP1 results and check the two shape-guard formulas."""

import json
from collections import Counter
from fractions import Fraction
from math import isfinite
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
EVP = ROOT / "closure_2026_12_28/EVP1_every_part_at_once"
LTF = ROOT / "closure_2026_12_29/LTF1_the_final_check"
KEYS = ("p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p19", "p1b")
FOOTINGS = ("canonical", "alt")
TRIPLE = ("p4", "p8", "p1b")
WITNESSES = {
    "search": "with row 1b, without part 7",
    "second_look": "the same without row 1c (the page with addendum A1)",
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def meets(scores, group):
    # EVP1 includes the cosmic budget in every local subset test.
    return all(isfinite(scores[k]) and 0 <= scores[k] <= 1 for k in (*group, "p19"))


def check_search(foot):
    data = read(EVP / f"evp1_search_{foot}.json")
    subsets = [tuple(group) for group in data["excluded"]]
    conflicts = []
    for name, row in data.items():
        if not isinstance(row, dict) or "values" not in row:
            continue
        require(len(row["values"]) == len(KEYS), name)
        scores = dict(zip(KEYS, row["values"]))
        for group in subsets:
            if meets(scores, group):
                conflicts.append((group, name))
    expected = [(TRIPLE, WITNESSES["search"])] if foot == "canonical" else []
    require(conflicts == expected, (foot, "check changed exclusions", conflicts))
    print(foot, "excluded groups contradicted by saved search results:", conflicts)
    for kind, name in WITNESSES.items():
        values = read(EVP / f"evp1_{kind}_{foot}.json")[name]["values"]
        scores = dict(zip(KEYS, values)) if kind == "search" else values
        require(meets(scores, TRIPLE) and scores["p7"] > 1, (foot, name))
        print(" ", kind, {k: round(scores[k], 6) for k in (*TRIPLE, "p19", "p7")})


def check_card():
    card = read(EVP / "evp1_card.json")
    for foot in FOOTINGS:
        for model in ("T4", "T7", "T8"):
            cells = card[foot][model]["cells"]
            counts = Counter(cell[0] for cell in cells.values())
            require(len(cells) == 23, (foot, model, counts))
            print(foot, model, dict(counts))
            if model in ("T7", "T8"):
                # Sensitivity only. Missing evidence never becomes a failure.
                require("not run here" in cells["p21"][1], cells["p21"])
                require(cells["p22"][1] == "the same", cells["p22"])
                for key in ("p21", "p22"):
                    require(cells[key][0] == "ok" and not cells[key][2], cells[key])
                print("  passes excluding the two undocumented transfers:", counts["ok"] - 2)
        require(card[foot]["T7"]["set"] == card[foot]["T8"]["set"], foot)
        require(card[foot]["T7"]["over"] == card[foot]["T8"]["over"], foot)


def check_guard():
    # Positive definite F = [[101,0,10],[0,512,0],[10,0,1]] in radial coordinates.
    # Transverse block H = diag(512,1), cross term (0,10).
    det, trace, radial = 512, 513, 101
    q = Fraction(10**2, 1)
    schur = radial - q
    require(schur > 0 and det > 0, "invalid test matrix")
    a = Fraction(trace**2 - 4 * det, 8 * det)
    b = q / (2 * schur)
    # LTF1 uses gm = n^T F^-1 n and Dl = det(F) * gm.
    gm = 1 / schur
    dl = det * schur * gm
    second = trace**2 / (8 * dl) + radial * gm / 2 - 1
    require(a <= 100 and b <= 100 and a + b > 100 and a + b == second, (a, b))
    print("Shape test. Terms", float(a), float(b), "sum", float(second))
    print("LTS2/3 individual cut: keep. Written sum and LTF1 cut: reset.")


def main():
    for footing in FOOTINGS:
        check_search(footing)
    check_card()
    check_guard()


if __name__ == "__main__":
    main()

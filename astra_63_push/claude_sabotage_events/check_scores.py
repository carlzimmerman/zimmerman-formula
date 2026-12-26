"""Recount saved CRD1 and HEQ1 results. No solver runs or file changes."""

import json
import math
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRD = ROOT / "closure_2026_12_24/CRD1_card_of_the_calm_charge_form"
HEQ = ROOT / "closure_2026_12_22/HEQ1_wave_halo_equation/heq1_card.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def patches(name, tag):
    rows = json.loads((CRD / f"crd1_g8_a{name}.json").read_text(encoding="utf-8"))
    selected = [r for r in rows if r["job"][0] == tag]
    # Match the footing and all four physical coordinates, regardless of row order.
    table = {tuple(r["job"][1:]): r for r in selected}
    require(len(table) == len(selected), f"Duplicate patch in {name}")
    return table


def check_g8():
    a, b = patches("2_first_a", 1), patches("2_first_b", 1)
    keys = a.keys() | b.keys()
    require((len(a), len(b), len(keys)) == (72, 120, 192), "Unexpected A2 grid")
    # Only off-axis patches should have the old clock's extra mode.
    ref = {k: r["extra"][0]["w"] for k, r in a.items() if k[2] != 0}
    ref.update({k: r["rows"][0]["w"] for k, r in b.items()})
    require(len(ref) == 168 and all(k[2] != 0 for k in ref), "Unexpected A2 modes")
    print("CRD1 G8 old-clock control, omega squared outside 1% of A2")
    for suffix, label, expected in [("", "Original", (16, 14)), ("_thin", "Density / 10^9", (0, 0))]:
        rows = patches("3_first_lam" + suffix, "lam" + suffix)
        require(rows.keys() == keys, f"{label} grid changed")
        misses = Counter()
        for k, row in rows.items():
            modes = int(k in ref)
            require(row["n"] == 8 + modes and len(row["ex"]) == modes, f"Bad modes at {k}")
            if modes:
                error = abs(row["ex"][0][0] / ref[k] - 1)
                require(math.isfinite(error), f"Nonfinite error at {k}")
                if error > 0.01:
                    misses[k[0]] += 1
        counts = misses["canonical"], misses["alt"]
        print(f"  {label}: {sum(counts)}/{len(ref)} (canonical {counts[0]}, alt {counts[1]})")
        require(counts == expected, f"{label} miss counts changed")

    for program, tag in [("first", "even"), ("second", "helper")]:
        rows = patches(f"3_{program}_{tag}", tag)
        require(rows.keys() == keys, f"{program} even-clock grid changed")
        require(all(r["n"] == 8 + len(r["ex"]) for r in rows.values()), "Bad mode count")
        extra = sum(bool(r["ex"]) for r in rows.values())
        print(f"  Even clock, {program} program: extra modes on {extra}/{len(rows)} patches")
        require(extra == 0, f"Unexpected extra modes in {program} program")


def check_heq():
    cards = json.loads(HEQ.read_text(encoding="utf-8"))
    baseline = {"canonical": (9, 4), "alt": (9, 5)}  # Form B, HEQ1 criteria section 4
    require(set(cards) == {f"{f}|{h}" for f in baseline for h in ("bare", "tight")},
            "Unexpected HEQ1 cases")
    print("HEQ1 pass/fail/undecided compared with Form B, G7 as printed")
    for name, case in cards.items():
        p0, f0 = baseline[name.split("|")[0]]
        grades = {g: row[0] for g, row in case["card"].items()}
        require(len(grades) == 17 and grades["G0b"] == "PASS", f"Unexpected card in {name}")
        for scenario in ("as printed", "no sign-off on G0b"):
            if scenario == "no sign-off on G0b":
                grades["G0b"] = "FAILS"  # HEQ1 keeps all 17 gates in this scenario.
            counts = Counter(grades.values())
            p, f, u = counts["PASS"], counts["FAILS"], counts["NOT DECIDED"]
            require(p + f + u == 17, f"Unknown grade in {name}")
            word = "TRADE"
            if (p, f) != (p0, f0):
                if p >= p0 and f <= f0:
                    word = "BETTER"
                elif p <= p0 and f >= f0:
                    word = "WORSE"
            print(f"  {name} {scenario}: {p}/{f}/{u} {word}")
            require([[p, f, u], word] == case["against"][scenario], f"Mismatch in {name} {scenario}")


if __name__ == "__main__":
    try:
        check_g8()
        check_heq()
    except (OSError, ValueError, TypeError, LookupError, ArithmeticError, AttributeError) as exc:
        sys.exit(f"Score check failed: {exc}")

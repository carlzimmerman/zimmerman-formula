#!/usr/bin/env python3
"""QW5_FORMATION_ENERGY assembly: merge the three capture sections into
QW5_FORMATION_ENERGY_results.json and print the lane's words mechanically.

The words are assembled from the frozen check tables only (FROZEN_CRITERIA section 7); no
judgement is typed in by hand here.

Run from the repo root:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_assemble.py \
      > qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_ENERGY/qw5_fe_assemble.out 2>/dev/null
"""
from __future__ import annotations

import json

import qw5_fe_core as qc


def load(name):
    p = qc.SCRATCH / f"sec_{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def main():
    print("QW5_FORMATION_ENERGY assembly")
    secs = {n: load(n) for n in ("action", "merge", "twins")}
    for n, s in secs.items():
        if s is None:
            print("  MISSING section %s" % n)
    res = dict(lane="QW5_FORMATION_ENERGY", wave="2026-12-12",
               criteria_commit="d3ba282801",
               footings=dict(canonical="a0 = 9.3603e-11 m/s^2",
                             alt="a0 = 1.1312e-10 m/s^2", pooled=False),
               kappa="1/2 FITTED", share_5_41="FITTED", Lstar="FITTED",
               sections={n: s for n, s in secs.items() if s is not None},
               _termination=qc.TERMINATION)

    def table(name):
        s = secs["action"] if name in ("A1", "A2", "A3", "A4", "A5", "A6") else secs["merge"]
        if s is None:
            return None
        for c in s["checks"]:
            if c["name"] == name:
                return c
        return None

    a = {n: table(n) for n in ("A1", "A2", "A3", "A4", "A5", "A6")}
    r = {n: table(n) for n in ("R1", "R2", "R3", "R4", "R5", "R6", "S1", "S2", "S3", "S4")}
    ok = {n: (c is not None and c["ok"]) for n, c in {**a, **r}.items()}
    print("\ncheck table: " + "; ".join("%s %s" % (n, "PASS" if v else "FAIL")
                                        for n, v in ok.items()))

    # Task 1 word (FROZEN_CRITERIA section 7)
    if ok["A1"] and ok["A2"] and ok["A3"] and ok["A4"] and ok["A5"] and ok["A6"]:
        w1 = "COVARIANT ENERGY DERIVED"
    elif ok["A1"] and ok["A2"] and ok["A3"] and ok["A4"]:
        w1 = "PARTIAL (the derivation half: A1-A4 exact; A5 and A6 fail)"
    else:
        w1 = "OPEN (exact step: an A1-A4 identity did not close)"
    # Task 2 word
    if all(ok[n] for n in ("R1", "R2", "R3", "R4", "R5", "R6")):
        w2 = "continuation REGULARIZED"
    elif all(ok[n] for n in ("R1", "R2", "R3")):
        w2 = "PARTIAL (the conservation half: R1-R3; R4-R6 fail)"
    else:
        w2 = "OPEN (exact step: a conservation check did not close)"
    # Task 3 word
    if ok["S1"] and ok["S2"] and ok["S3"] and ok["S4"]:
        w3 = "STOP RERUN"
    else:
        w3 = "PARTIAL (stop rerun: S1/S2/S3/S4 see table)"

    print("\nTask 1: %s" % w1)
    print("Task 2: %s" % w2)
    print("Task 3: %s" % w3)
    pos1 = w1.startswith("COVARIANT")
    pos2 = w2.startswith("continuation REGULARIZED")
    if pos1 and pos2 and w3.startswith("STOP"):
        overall = "COVARIANT ENERGY DERIVED + continuation REGULARIZED (numbers)"
    elif pos1 != pos2:
        overall = "PARTIAL (%s)" % ("the energy half only" if pos1 else "the regularization half only")
    elif pos1 and pos2:
        overall = "COVARIANT ENERGY DERIVED + continuation REGULARIZED, STOP PARTIAL"
    else:
        overall = "OPEN (exact step: the derivation half and the regularization half both PARTIAL)"
    print("\nOVERALL: %s" % overall)
    res["words"] = dict(task1=w1, task2=w2, task3=w3, overall=overall,
                        checks_ok={n: bool(v) for n, v in ok.items()})
    out = qc.HERE / "QW5_FORMATION_ENERGY_results.json"
    out.write_text(json.dumps(res, indent=1, default=str) + "\n")
    print("wrote QW5_FORMATION_ENERGY_results.json")
    print(qc.TERMINATION)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
# pooled; adopts nothing; changes no gate word.

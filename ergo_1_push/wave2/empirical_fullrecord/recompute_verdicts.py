#!/usr/bin/env python3
"""Post-run verdict erratum for the W2-C frozen sign-label error.

The frozen prose defined ``Delta AIC = AIC(eps0) - AIC(full)`` but attached
``FULL_PREFERRED`` to the negative side even though AIC is lower-is-better.
The raw AIC values and deltas are untouched.  This script preserves the
as-frozen labels, recomputes labels with the correct sign, and adds the
frozen fragility check that the first implementation omitted.

Usage: python3 -B recompute_verdicts.py [results.json]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fullrecord as FR  # noqa: E402


def main(argv=None):
    path = Path(argv[1]) if argv and len(argv) > 1 else HERE / "results.json"
    res = json.loads(path.read_text())
    erratum = {
        "reason": (
            "The frozen decision prose attached FULL_PREFERRED to negative "
            "AIC(eps0)-AIC(full), but AIC is lower-is-better. Raw AIC values and "
            "deltas are unchanged; labels are corrected and both versions are kept. "
            "The frozen fragility rule is also evaluated."
        ),
        "footings": {},
    }
    for fname, block in res.get("footings", {}).items():
        old = block.get("verdicts", {})
        new = FR.compute_verdicts(block)
        block["verdicts_as_frozen_sign_labels"] = old
        block["verdicts"] = new
        erratum["footings"][fname] = {"as_frozen": old, "corrected": new}
    res["verdict_erratum"] = {
        "file": "verdict_erratum.json",
        "reason": erratum["reason"],
    }
    path.write_text(json.dumps(res, indent=2))
    (HERE / "verdict_erratum.json").write_text(json.dumps(erratum, indent=2))
    for fname, block in res.get("footings", {}).items():
        v = block["verdicts"]
        print(fname, "full_vs_eps0:", v["full_vs_eps0"]["reading"],
              "| absolute:", v["absolute"]["reading"],
              "| fragility:", v["fragility"]["reading"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

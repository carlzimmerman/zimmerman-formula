#!/usr/bin/env python3
"""Post-run verdict erratum for the W2-C frozen sign-label error.

The frozen prose defined ``Delta AIC = AIC(eps0) - AIC(full)`` but attached
``FULL_PREFERRED`` to the negative side even though AIC is lower-is-better.
The raw AIC values and deltas are untouched.  This script preserves the
as-frozen labels, recomputes labels with the correct sign, and adds the
frozen fragility check that the first implementation omitted.

It also reports the statistically consistent likelihood AIC/BIC.  The fit
optimises ``chi2_total + logdet(Sigma)`` but the frozen AIC omitted the
log-determinant, so a model can lower chi2_data by inflating the free error
floor without paying the normalisation cost.  Both are reported; the frozen
numbers remain untouched.

Usage: python3 -B recompute_verdicts.py [results.json]
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fullrecord as FR  # noqa: E402


def add_nll_information(res):
    """Add logdet, likelihood AIC/BIC and their comparison labels."""
    gals = FR.load_sample()
    errv2 = np.concatenate([g["errv"] ** 2 for g in gals])
    n_rows = len(errv2)
    for block in res.get("footings", {}).values():
        for section in ("models", "robustness", "mutations"):
            for key, entry in block.get(section, {}).items():
                if section == "robustness" and key.startswith(
                        ("q1:", "min5:", "outer_domain:")):
                    continue  # different row set; baseline logdet does not apply
                s = float(entry.get("best_fit", {}).get("s_kms", 0.0))
                logdet = float(np.sum(np.log(errv2 + s * s)))
                p = int(entry["n_params"])
                n_rows = int(entry["n_rows"])
                nll = float(entry["chi2_total"]) + logdet
                entry["logdet_sigma"] = logdet
                entry["nll_total"] = nll
                entry["aic_nll"] = nll + 2.0 * p
                entry["bic_nll"] = nll + p * math.log(n_rows)
        f = block["models"]["full"]
        v = block["verdicts"]
        for other in ("eps0", "a0line", "mond_nu", "newton", "nfw"):
            o = block["models"][other]
            d = float(o["aic_nll"] - f["aic_nll"])
            v[f"full_vs_{other}"]["delta_aic_nll"] = d
            v[f"full_vs_{other}"]["reading_nll"] = (
                "FULL_PREFERRED" if d > 9 else
                ("EPS0_PREFERRED" if other == "eps0" else "RIVAL_PREFERRED")
                if d < -9 else "NOT_SEPARATED"
            )
        # Same sign-corrected reading for the frozen AIC, including the
        # eps0-specific name.
        v["full_vs_eps0"]["reading_frozen_aic_corrected"] = v["full_vs_eps0"]["reading"]


def main(argv=None):
    path = Path(argv[1]) if argv and len(argv) > 1 else HERE / "results.json"
    res = json.loads(path.read_text())
    erratum = {
        "reason": (
            "The frozen decision prose attached FULL_PREFERRED to negative "
            "AIC(eps0)-AIC(full), but AIC is lower-is-better. Raw AIC values and "
            "deltas are unchanged; labels are corrected and both versions are kept. "
            "The frozen fragility rule is also evaluated. Likelihood AIC/BIC include "
            "the log-determinant that the frozen AIC omitted."
        ),
        "footings": {},
    }
    for fname, block in res.get("footings", {}).items():
        old = block.get("verdicts", {})
        new = FR.compute_verdicts(block)
        block["verdicts_as_frozen_sign_labels"] = old
        block["verdicts"] = new
        erratum["footings"][fname] = {"as_frozen": old, "corrected": new}
    add_nll_information(res)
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
              "| fragility:", v["fragility"]["reading"],
              "| NLL full_vs_eps0:", v["full_vs_eps0"]["reading_nll"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
"""The three check tools. Each reads its thresholds from the registered claim,
never from the caller, and is deterministic: seeds come from the claim id.

algebra  : does the formula compute, use the constant, and agree with the value?
null     : how often would a random target be matched this well by the family?
mutation : do deliberately wrong versions fail, as they must?
"""
import functools
import json
import re

import numpy as np
import sympy as sp

from .search import F1, Family, raw_values
from .store import canon, sha

DEFAULT_CRITERIA = {
    "n_sigma": 2.0,
    "alpha": 0.01,
    "null_draws": 20000,
    "null_band_decades": 0.5,
    "mutants": 20,
    "mutant_max_survivors": 1,
    "mutant_range": [0.01, 0.2],
    "allowed_sources": ["fetched"],
}
PURE_UNIT_PREFIXES = ("dimensionless", "radians")
PURE_UNITS = ("fraction", "probability of 1", "times expected (factor)",
              "nucleons", "people", "log₁₀ of configurations")
_ALLOWED_WORDS = {"pi", "sqrt", "exp", "log", "E"}
_ALLOWED_CHARS = re.compile(r"^[0-9A-Za-z_+\-*/().,\s]*$")


def is_pure_number(unit: str) -> bool:
    u = (unit or "").strip()
    return u.startswith(PURE_UNIT_PREFIXES) or u in PURE_UNITS


def parse(text: str, names=()):
    """Parse a formula. Only digits, operators, declared names and a few
    functions are allowed, so the text cannot run code."""
    if not _ALLOWED_CHARS.match(text) or "__" in text:
        raise ValueError("formula has characters that are not allowed")
    words = set(re.findall(r"[A-Za-z_]\w*", text))
    extra = words - _ALLOWED_WORDS - set(names)
    if extra:
        raise ValueError(f"undeclared name(s): {sorted(extra)}")
    syms = {n: sp.Symbol(n, positive=True) for n in names}
    return sp.sympify(text, locals=dict(syms, pi=sp.pi, E=sp.E)), syms


def constant_values(constants: dict) -> dict:
    return {n: float(parse(e)[0].evalf(30)) for n, e in constants.items()}


@functools.lru_cache(maxsize=64)
def _family(key: str) -> Family:
    consts, spec = json.loads(key)
    return Family(consts, spec)


def family_for(constants: dict, spec: dict = None) -> Family:
    return _family(canon([constants, spec or F1]))


def _rng(claim_id: str, tag: str):
    return np.random.default_rng(int(sha(claim_id + tag)[:16], 16))


def _window(claim) -> tuple:
    t, s = abs(claim["target"]["value"]), claim["target"]["sigma"]
    return t, s, claim["criteria"]["n_sigma"] * s


def check_algebra(claim: dict) -> dict:
    target, crit = claim["target"], claim["criteria"]
    expr, syms = parse(claim["formula"], claim["constants"])
    consts = {n: parse(e)[0] for n, e in claim["constants"].items()}
    value = float(expr.subs({syms[n]: consts[n] for n in syms}).evalf(30))
    stated = float(claim["prediction"])
    computes = abs(value - stated) <= 1e-9 * max(abs(value), abs(stated), 1e-300)
    used = any(sp.simplify(sp.diff(expr, s)) != 0 for s in syms.values())
    gap = abs(value - target["value"]) / target["sigma"]
    out = {"unit_ok": is_pure_number(target.get("unit", "")), "computes": bool(computes),
           "constant_used": bool(used), "value": value, "sigma_gap": float(gap),
           "agrees": bool(gap <= crit["n_sigma"])}
    out["passed"] = all(out[k] for k in ("unit_ok", "computes", "constant_used", "agrees"))
    return out


def check_null(claim: dict) -> dict:
    crit = claim["criteria"]
    t, s, _ = _window(claim)
    fam = family_for(constant_values(claim["constants"]), claim.get("family"))
    h = crit["null_band_decades"]
    draws = t * 10 ** _rng(claim["claim_id"], "null").uniform(-h, h, crit["null_draws"])
    hits = int(np.sum(fam.min_dist(draws) <= crit["n_sigma"] * (s / t) * draws))
    p = (hits + 1) / (crit["null_draws"] + 1)
    return {"p": p, "hits": hits, "draws": crit["null_draws"], "n_raw": fam.n_raw,
            "n_distinct": fam.n_distinct, "passed": bool(p <= crit["alpha"])}


def check_mutation(claim: dict) -> dict:
    crit = claim["criteria"]
    t, _, w = _window(claim)
    consts = constant_values(claim["constants"])
    fam = family_for(consts, claim.get("family"))
    own = abs(float(claim["prediction"]))
    neighbour = fam.other_min_dist(t, own)
    lo, hi = crit["mutant_range"]
    rng = _rng(claim["claim_id"], "mutation")
    k = crit["mutants"]
    u = rng.uniform(lo, hi, (k, len(consts))) * rng.choice([-1.0, 1.0], (k, len(consts)))
    survivors = 0
    for row in u:
        mutant = raw_values({n: v * float(np.exp(x)) for (n, v), x in zip(consts.items(), row)},
                            claim.get("family") or F1)
        survivors += int(np.min(np.abs(mutant - t)) <= w)
    out = {"neighbour_gap_in_windows": float(neighbour / w), "neighbour_outside": bool(neighbour > w),
           "mutants": k, "survivors": survivors}
    out["passed"] = out["neighbour_outside"] and survivors <= crit["mutant_max_survivors"]
    return out


RUNNERS = {"algebra": check_algebra, "null": check_null, "mutation": check_mutation}


def run_check(store, claim_id: str, check: str) -> dict:
    """Run one check on a registered claim and file its receipt."""
    claim = store.get_claim(claim_id)
    try:
        result = RUNNERS[check](claim)
    except Exception as exc:  # a check that cannot run is recorded, not hidden
        result = {"passed": None, "error": f"{type(exc).__name__}: {exc}"}
    return store.add_receipt(claim_id, check, result)["body"]


def new_claim(target: dict, formula: str, prediction: float, constants: dict,
              source: dict, family: dict = None, criteria: dict = None) -> dict:
    """Build a claim body. Thresholds are fixed here, before any check runs."""
    if not float(target["sigma"]) > 0:
        raise ValueError("target sigma must be positive")
    crit = dict(DEFAULT_CRITERIA, **(criteria or {}))
    return {"target": {"name": target.get("name", ""), "value": float(target["value"]),
                       "sigma": float(target["sigma"]), "unit": target.get("unit", "")},
            "formula": formula, "prediction": float(prediction), "constants": dict(constants),
            "family": family or F1, "source": dict(source or {}), "criteria": crit}

"""OHS1: harness slice 1 on the 50-constant oracle set, per FROZEN_CRITERIA.md.

    python run_oracle.py --mode mutate    # the harness's own mutant, own file
    python run_oracle.py --mode main      # controls, oracle set, the word (run last)

Controls run in a temporary store; only the 50 oracle claims are written to
./store.
"""
import argparse
import decimal
import json
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from harness import CHECKS, Store, decide, family_for, new_claim, route, run_check  # noqa: E402
from harness.checks import constant_values  # noqa: E402
from harness.store import file_sha  # noqa: E402

Z = {"Z2": "32*pi/3"}
CRIT = {"allowed_sources": ["fixture"]}
SEED = 20261208
CRITERIA_COMMIT = "592d6659a4"
FAM = family_for(constant_values(Z))


def sigma_of(value_lit: str, unc_lit: str) -> float:
    """The file's uncertainty; where it is 0, the frozen rule."""
    if float(unc_lit) > 0:
        return float(unc_lit)
    if "." not in value_lit and "e" not in value_lit.lower():
        return max(1e-12 * abs(float(value_lit)), 1e-300)  # integer literal: exact
    return 0.5 * 10.0 ** decimal.Decimal(value_lit).as_tuple().exponent


def claim_for(name, value, sigma, unit, src):
    i = FAM.nearest(abs(value))
    formula, pred = FAM.formula(i), float(FAM.vals[i])
    if value < 0:
        formula, pred = f"-({formula})", -pred
    return new_claim({"name": name, "value": value, "sigma": sigma, "unit": unit},
                     formula, pred, Z, src, criteria=CRIT)


def file_claims(store, fixture: Path, rows):
    """Register one claim per row and run the three checks. rows: (name, value, sigma, unit)."""
    digest, ids = file_sha(fixture), []
    for key, (name, value, sigma, unit) in enumerate(rows):
        src = {"type": "fixture", "path": fixture.name, "sha256": digest, "key": key}
        cid = store.add_claim(claim_for(name, value, sigma, unit, src))
        for check in CHECKS:
            run_check(store, cid, check)
        ids.append(cid)
    return ids


def synthetic(tmp: Path, tag: str, values, sigmas):
    fixture = tmp / f"{tag}.json"
    fixture.write_text(json.dumps({"entries": [{"value": repr(float(v))} for v in values]}))
    store = Store(tmp / f"store_{tag}")
    rows = [(f"{tag}_{k}", float(v), float(s), "dimensionless")
            for k, (v, s) in enumerate(zip(values, sigmas))]
    return store, file_claims(store, fixture, rows)


def k0_draw(rng, n=2000):
    values = 10 ** rng.uniform(-2, 3, n)
    return values, values * 10 ** rng.uniform(-9, -1, n)


def kept_fraction(store, ids, base, disabled=()):
    return float(np.mean([decide(store, c, base, disabled)["lake"] == "mnemosyne" for c in ids]))


def oracle_rows():
    entries = json.loads((HERE / "oracle_50.json").read_text(encoding="utf-8"))["entries"]
    assert not any(e["connection_known"] for e in entries)
    return [(e["name"], float(e["value"]), sigma_of(e["value"], e["uncertainty"]), e["unit"])
            for e in entries]


def run_mutate():
    rng = np.random.default_rng(SEED)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        store, ids = synthetic(tmp, "K0", *k0_draw(rng))
        main = kept_fraction(store, ids, tmp)
        mutant = kept_fraction(store, ids, tmp, disabled=("null", "mutation"))
        ostore = Store(tmp / "store_oracle")
        oids = file_claims(ostore, HERE / "oracle_50.json", oracle_rows())
        oracle_mutant = sum(decide(ostore, c, HERE, ("null", "mutation"))["lake"] == "mnemosyne"
                            for c in oids)
    ok = mutant > 0.015 and (mutant >= 5 * main if main > 0 else mutant > 0)
    out = {"lane": "OHS1", "mode": "MUTATE", "seed": SEED, "criteria_commit": CRITERIA_COMMIT,
           "K0_kept_main_gate": main, "K0_kept_mutant_gate": mutant,
           "oracle_kept_mutant_gate": int(oracle_mutant), "line_passed": bool(ok)}
    (HERE / "results_MUTATE.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def run_main():
    mut_path = HERE / "results_MUTATE.json"
    mutate = json.loads(mut_path.read_text()) if mut_path.exists() else {}
    tests = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"],
                           cwd=HERE.parent, capture_output=True, text=True)
    rng = np.random.default_rng(SEED)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        store, ids = synthetic(tmp, "K0", *k0_draw(rng))
        k0 = kept_fraction(store, ids, tmp)
        n1 = 500
        members = FAM.vals[rng.integers(0, FAM.n_distinct, n1)]
        rel = 10 ** rng.uniform(-9, -2, n1)
        store1, ids1 = synthetic(tmp, "K1", members * (1 + rel * rng.standard_normal(n1)),
                                 members * rel)
        kept1 = np.array([decide(store1, c, tmp)["lake"] == "mnemosyne" for c in ids1])
        right = np.array([abs(store1.get_claim(c)["prediction"] - m) <= 1e-12 * m
                          for c, m in zip(ids1, members)])
    tight, loose = rel <= 1e-8, rel >= 1e-3
    k1 = float(np.mean(kept1[tight] & right[tight]))
    k1b = float(np.mean(kept1[loose]))
    by_decade = {f"1e{d}": [int(np.sum(m)), float(np.mean(kept1[m])) if m.any() else None]
                 for d in range(-9, -2)
                 for m in [(rel >= 10.0 ** d) & (rel < 10.0 ** (d + 1))]}

    store_dir = HERE / "store"
    if store_dir.exists() and any(store_dir.iterdir()):
        sys.exit("./store is not empty: move it away before the main run")
    ostore = Store(store_dir)
    rows = oracle_rows()
    oids = file_claims(ostore, HERE / "oracle_50.json", rows)
    table, counts, expected = [], Counter(), 0.0
    for cid, (name, value, sigma, unit) in zip(oids, rows):
        entry = route(ostore, cid, HERE)
        claim = ostore.get_claim(cid)
        res = {c: ostore.latest_receipt(cid, c)["body"]["result"] for c in CHECKS}
        counts[f"{entry['lake']}/{entry['reason']}"] += 1
        p = res["null"].get("p")
        if res["algebra"].get("unit_ok") and p is not None and p <= 0.01:
            expected += p
        table.append({"name": name, "unit": unit, "value": value, "sigma": sigma,
                      "formula": claim["formula"], "prediction": claim["prediction"],
                      "sigma_gap": res["algebra"].get("sigma_gap"), "null_p": p,
                      "mutants_surviving": res["mutation"].get("survivors"),
                      "lake": entry["lake"], "reason": entry["reason"], "claim_id": cid})
    kept = [t["name"] for t in table if t["lake"] == "mnemosyne"]
    controls = {"unit_tests": tests.returncode == 0, "K0": k0 <= 0.015, "K1": k1 >= 0.90,
                "K1b": k1b <= 0.05,
                "MUTATE": bool(mutate.get("line_passed")) and mutate.get("seed") == SEED}
    if not all(controls.values()):
        word = "NOT EVALUABLE"
    elif kept:
        word = f"KEEPS {len(kept)} OF 50"
    else:
        word = "GATE HOLDS ON THE ORACLE SET"
    out = {"lane": "OHS1", "mode": "MAIN", "seed": SEED, "criteria_commit": CRITERIA_COMMIT,
           "word": word, "controls_passed": controls,
           "family": {"n_raw": FAM.n_raw, "n_distinct": FAM.n_distinct},
           "unit_tests_summary": tests.stdout.strip().splitlines()[-1] if tests.stdout else "",
           "K0_kept": k0, "K1_kept_tight_right_member": k1,
           "K1_kept_tight_any_member": float(np.mean(kept1[tight])),
           "K1_n_tight": int(tight.sum()), "K1b_kept_loose": k1b, "K1b_n_loose": int(loose.sum()),
           "K1_by_decade_n_kept": by_decade,
           "oracle_counts": dict(sorted(counts.items())), "oracle_kept": kept,
           "oracle_expected_chance_keeps": expected,
           "store_intact": ostore.intact(full=True), "oracle_table": table}
    (HERE / "results.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n",
                                       encoding="utf-8")
    print(json.dumps({k: v for k, v in out.items() if k != "oracle_table"}, indent=1,
                     ensure_ascii=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["main", "mutate"], required=True)
    {"main": run_main, "mutate": run_mutate}[ap.parse_args().mode]()

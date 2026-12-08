"""Unit tests for harness slice 1. Run from olympus_harness/:  python -m pytest -q"""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from harness import CHECKS, Store, decide, family_for, new_claim, promote, route, run_check  # noqa: E402
from harness.checks import check_null, constant_values, parse  # noqa: E402
from harness.store import file_sha  # noqa: E402

Z = {"Z2": "32*pi/3"}
PLANTED = 4 * 32 * math.pi / 3 + 3  # a family member with no close neighbour


def make(tmp_path, value, sigma, unit="dimensionless", formula=None, prediction=None,
         source_type="fixture"):
    root = tmp_path / "store"
    store = Store(root)
    fx = root / "fixture.json"
    fx.write_text(json.dumps({"entries": {"t": {"value": value}}}))
    fam = family_for(constant_values(Z))
    if formula is None:
        i = fam.nearest(abs(value))
        formula, prediction = fam.formula(i), float(fam.vals[i])
    src = {"type": source_type, "path": "fixture.json", "sha256": file_sha(fx), "key": "t"}
    claim = new_claim({"name": "t", "value": value, "sigma": sigma, "unit": unit}, formula,
                      prediction, Z, src, criteria={"allowed_sources": ["fixture"]})
    return store, store.add_claim(claim)


def run_all(store, cid):
    for c in CHECKS:
        run_check(store, cid, c)


def ruled(store, cid):
    e = route(store, cid, store.root)
    return e["lake"], e["reason"]


def test_planted_truth_is_kept(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED)
    run_all(store, cid)
    assert ruled(store, cid) == ("mnemosyne", "KEPT")


def test_gate_refuses_without_receipts(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED)
    assert ruled(store, cid) == ("labyrinth", "MISSING_CHECK")
    run_check(store, cid, "algebra")
    assert ruled(store, cid) == ("labyrinth", "MISSING_CHECK")


def test_loose_value_cannot_be_told(tmp_path):
    store, cid = make(tmp_path, 0.41, 0.01)
    run_all(store, cid)
    lake, reason = ruled(store, cid)
    assert lake == "labyrinth" and reason in ("NO_POWER", "CHANCE_LEVEL")


def test_tight_value_off_family_disagrees(tmp_path):
    store, cid = make(tmp_path, 4.669201609, 1e-9)
    run_all(store, cid)
    assert ruled(store, cid) == ("tartarus", "DISAGREES")


def test_unit_dependent_goes_to_lethe(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED, unit="MeV")
    run_all(store, cid)
    assert ruled(store, cid) == ("lethe", "UNIT_DEPENDENT")


def test_recalled_source_goes_to_lethe(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED, source_type="recalled")
    run_all(store, cid)
    assert ruled(store, cid) == ("lethe", "NO_SOURCE")


def test_changed_source_copy_goes_to_lethe(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED)
    run_all(store, cid)
    (store.root / "fixture.json").write_text(json.dumps({"entries": {"t": {"value": 1.0}}}))
    assert ruled(store, cid) == ("lethe", "NO_SOURCE")


def test_wrong_arithmetic_goes_to_lethe(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED, formula="5*Z2 + 3",
                      prediction=PLANTED)
    run_all(store, cid)
    assert ruled(store, cid) == ("lethe", "DOES_NOT_COMPUTE")


@pytest.mark.parametrize("formula", ["13/19", "Z2/Z2*13/19", "(Z2**2 - 1)/(Z2 - 1) - Z2 - 6/19"])
def test_constant_not_used_goes_to_lethe(tmp_path, formula):
    store, cid = make(tmp_path, 13 / 19, 1e-12, formula=formula, prediction=13 / 19)
    run_all(store, cid)
    assert ruled(store, cid) == ("lethe", "CONSTANT_NOT_USED")


def test_edit_to_the_record_is_caught(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED)
    run_all(store, cid)
    path = store.root / "receipts.jsonl"
    path.write_text(path.read_text().replace('"passed":true', '"passed":false', 1))
    fresh = Store(store.root)
    assert not fresh.intact()
    assert decide(fresh, cid, fresh.root)["reason"] == "RECORD_BROKEN"
    with pytest.raises(RuntimeError):
        run_check(fresh, cid, "null")


def test_mutant_gate_keeps_what_the_real_gate_does_not(tmp_path):
    store, cid = make(tmp_path, 0.41, 0.01)
    run_all(store, cid)
    assert decide(store, cid, store.root)["lake"] == "labyrinth"
    assert decide(store, cid, store.root, disabled=("null", "mutation"))["lake"] == "mnemosyne"


def test_promotion_needs_a_decision_file(tmp_path):
    store, cid = make(tmp_path, PLANTED, 1e-10 * PLANTED)
    run_all(store, cid)
    with pytest.raises(PermissionError):
        promote(store, cid, store.root / "DECISION.md")  # nothing ruled yet
    route(store, cid, store.root)
    with pytest.raises(PermissionError):
        promote(store, cid, store.root / "DECISION.md")  # no file
    (store.root / "DECISION.md").write_text("about some other claim")
    with pytest.raises(PermissionError):
        promote(store, cid, store.root / "DECISION.md")  # file does not name it
    (store.root / "DECISION.md").write_text(f"Promote claim {cid}.")
    assert promote(store, cid, store.root / "DECISION.md")["lake"] == "aletheia"
    assert [e["claim_id"] for e in store.lake("aletheia")] == [cid]


def test_checks_are_deterministic(tmp_path):
    store, cid = make(tmp_path, 0.41, 0.001)
    claim = store.get_claim(cid)
    assert check_null(claim) == check_null(claim)


@pytest.mark.parametrize("text", ["__import__('os').system('true')", "os.getcwd()",
                                  "Z2; 1", "open('x')", "lambda: 1"])
def test_formula_text_cannot_run_code(text):
    with pytest.raises(ValueError):
        parse(text, ["Z2"])


def test_family_counts_every_try():
    fam = family_for(constant_values(Z))
    assert fam.n_raw == 6 * (144 + 12 * 24 * 12 + 2 * 144)
    assert 0 < fam.n_distinct <= fam.n_raw


def _call(proc, n, method, params=None):
    proc.stdin.write(json.dumps({"jsonrpc": "2.0", "id": n, "method": method,
                                 "params": params or {}}) + "\n")
    proc.stdin.flush()
    reply = json.loads(proc.stdout.readline())
    assert reply["id"] == n and "error" not in reply, reply
    return reply["result"]


def _tool(proc, n, name, **args):
    res = _call(proc, n, "tools/call", {"name": name, "arguments": args})
    return json.loads(res["content"][0]["text"]), res["isError"]


def test_server_round_trip(tmp_path):
    root = tmp_path / "store"
    root.mkdir()
    quote = f"measured value {PLANTED!r} with small error"
    (root / "page.txt").write_text(f"header\n{quote}\nfooter\n")
    src = {"type": "fetched", "path": "page.txt", "sha256": file_sha(root / "page.txt"),
           "quote": quote, "url": "https://example.org/page"}
    proc = subprocess.Popen([sys.executable, "-m", "harness.server"], cwd=ROOT, text=True,
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            env=dict(os.environ, OLYMPUS_HARNESS_STORE=str(root)))
    try:
        assert _call(proc, 1, "initialize")["serverInfo"]["name"] == "olympus-harness"
        proc.stdin.write(json.dumps({"jsonrpc": "2.0",
                                     "method": "notifications/initialized"}) + "\n")
        names = {t["name"] for t in _call(proc, 2, "tools/list")["tools"]}
        assert {"register_claim", "run_check", "gate", "promote"} <= names
        found, _ = _tool(proc, 3, "search_family", value=PLANTED, constants=Z)
        best = found["best"][0]
        assert found["n_raw"] == 23328 and best["rel_error"] < 1e-12
        reg, bad = _tool(proc, 4, "register_claim", formula=best["formula"],
                         prediction=best["value"], constants=Z, source=src,
                         target={"name": "planted", "value": PLANTED,
                                 "sigma": 1e-10 * PLANTED, "unit": "dimensionless"})
        assert not bad
        cid = reg["claim_id"]
        early, _ = _tool(proc, 5, "gate", claim_id=cid)
        assert early["reason"] == "MISSING_CHECK"
        for n, check in enumerate(CHECKS, start=6):
            _tool(proc, n, "run_check", claim_id=cid, check=check)
        final, _ = _tool(proc, 9, "gate", claim_id=cid)
        assert (final["lake"], final["reason"]) == ("mnemosyne", "KEPT")
        refused, bad = _tool(proc, 10, "promote", claim_id=cid, decision_path="none.md")
        assert bad and "PermissionError" in refused["error"]
        assert _tool(proc, 11, "verify_store")[0] == {"intact": True}
        _, bad = _tool(proc, 12, "register_claim", formula="1", prediction=1, constants=Z,
                       source=src, target={"value": 1, "sigma": 0})
        assert bad  # zero sigma is refused
    finally:
        proc.stdin.close()
        proc.wait(timeout=10)

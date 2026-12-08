"""The gate: reads receipts and the source record, never prose, and routes a
claim to a lake. First matching rule wins.

  lethe      unsupported as stated (no source, unit-dependent, does not
             compute, constant unused)
  labyrinth  cannot tell (missing or errored check, broken record, no power,
             chance level)
  tartarus   data disagree
  mnemosyne  kept
  aletheia   only through promote(), on a decision file written by a person
"""
import json
import re
from pathlib import Path

from .store import CHECKS, file_sha


def verify_source(claim: dict, base_dir) -> tuple:
    """Check the claimed value against a stored copy of where it came from."""
    src, target = claim.get("source") or {}, claim["target"]
    kind = src.get("type")
    if kind not in claim["criteria"]["allowed_sources"]:
        return False, f"source type {kind!r} not allowed"
    path = Path(base_dir) / src.get("path", "")
    if not src.get("path") or not path.is_file():
        return False, "stored copy of the source not found"
    if file_sha(path) != src.get("sha256"):
        return False, "stored copy does not match its recorded hash"
    if kind == "fixture":
        entry = json.loads(path.read_text(encoding="utf-8"))["entries"][src["key"]]
        ok = float(entry["value"]) == target["value"]
        return ok, "" if ok else "value differs from the fixture"
    if kind == "fetched":
        quote = src.get("quote", "")
        if not quote or quote not in path.read_text(encoding="utf-8", errors="ignore"):
            return False, "quote not found in the stored copy"
        nums = re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", quote)
        ok = any(float(n) == target["value"] for n in nums)
        return ok, "" if ok else "quoted text does not contain the value"
    return False, "unknown source type"


def decide(store, claim_id: str, base_dir, disabled=()) -> dict:
    """Apply the gate rule. disabled is for the harness's own mutant runs."""
    claim = store.get_claim(claim_id)
    rec = {c: store.latest_receipt(claim_id, c) for c in CHECKS}
    res = {c: (r["body"]["result"] if r else None) for c, r in rec.items()}
    used = {c: r["hash"] for c, r in rec.items() if r}

    def out(lake, reason, detail=""):
        return {"claim_id": claim_id, "lake": lake, "reason": reason, "detail": detail,
                "receipts": used, "target": claim["target"]["name"]}

    src_ok, why = verify_source(claim, base_dir)
    if not src_ok:
        return out("lethe", "NO_SOURCE", why)
    alg = res["algebra"]
    if alg and alg.get("passed") is not None:
        if not alg["unit_ok"]:
            return out("lethe", "UNIT_DEPENDENT", claim["target"]["unit"])
        if not alg["computes"]:
            return out("lethe", "DOES_NOT_COMPUTE", f"formula gives {alg['value']}")
        if not alg["constant_used"]:
            return out("lethe", "CONSTANT_NOT_USED")
    if not store.intact():
        return out("labyrinth", "RECORD_BROKEN")
    needed = [c for c in CHECKS if c not in disabled]
    for c in needed:
        if res[c] is None:
            return out("labyrinth", "MISSING_CHECK", c)
        if res[c].get("passed") is None:
            return out("labyrinth", "CHECK_ERROR", f"{c}: {res[c].get('error', '')}")
    if not alg["agrees"]:
        return out("tartarus", "DISAGREES", f"{alg['sigma_gap']:.3g} sigma")
    if "mutation" not in disabled and not res["mutation"]["passed"]:
        m = res["mutation"]
        return out("labyrinth", "NO_POWER",
                   f"neighbour outside: {m['neighbour_outside']}, "
                   f"mutants surviving: {m['survivors']}/{m['mutants']}")
    if "null" not in disabled and not res["null"]["passed"]:
        return out("labyrinth", "CHANCE_LEVEL", f"p = {res['null']['p']:.3g}")
    return out("mnemosyne", "KEPT", f"p = {res['null']['p']:.3g}" if res["null"] else "")


def route(store, claim_id: str, base_dir) -> dict:
    """Decide and write the entry to the lakes record."""
    return store.add_entry(decide(store, claim_id, base_dir))["body"]


def promote(store, claim_id: str, decision_path) -> dict:
    """Move a kept claim to aletheia. Needs a decision file naming the claim."""
    entry = store.latest_entry(claim_id)
    if not entry or entry["body"]["lake"] != "mnemosyne":
        raise PermissionError("only a claim currently in mnemosyne can be promoted")
    path = Path(decision_path)
    if not path.is_file() or claim_id not in path.read_text(encoding="utf-8"):
        raise PermissionError("no decision file naming this claim")
    return store.add_entry({"claim_id": claim_id, "lake": "aletheia", "reason": "DECISION",
                            "detail": path.name, "decision_sha256": file_sha(path),
                            "receipts": entry["body"]["receipts"],
                            "target": entry["body"]["target"]})["body"]

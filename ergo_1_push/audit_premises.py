#!/usr/bin/env python3
"""Audit ERGO1's declared premise DAG against the fresh Lean captures."""

import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUN = HERE / "run"


def main():
    graph = json.loads((HERE / "premises.json").read_text())
    build = json.loads((RUN / "lean_build.json").read_text())
    verification = json.loads((RUN / "verification.json").read_text())
    nodes = graph["nodes"]
    by_id = {n["id"]: n for n in nodes}
    assert len(by_id) == len(nodes), "duplicate node id"
    for node in nodes:
        for dep in node["depends_on"]:
            assert dep in by_id, (node["id"], "missing dependency", dep)

    # Kahn topological sort: a cycle is a hard failure.
    indegree = {n["id"]: len(n["depends_on"]) for n in nodes}
    children = {n["id"]: [] for n in nodes}
    for n in nodes:
        for dep in n["depends_on"]:
            children[dep].append(n["id"])
    queue = sorted([k for k, v in indegree.items() if v == 0])
    order = []
    while queue:
        cur = queue.pop(0)
        order.append(cur)
        for child in children[cur]:
            indegree[child] -= 1
            if indegree[child] == 0:
                queue.append(child)
        queue.sort()
    assert len(order) == len(nodes), "premise graph has a cycle"

    captured = set(build["main"]["captured_names"])
    for ext in build.get("extensions", {}).values():
        assert ext["result"] == "PASS", ext
        captured.update(ext["captured_names"])
    for mut in build.get("extension_mutations", {}).values():
        assert mut["result"] == "PASS", mut
    for node in nodes:
        theorem = node.get("lean")
        if node["type"] in {"derived", "nonvacuity"}:
            assert theorem in captured, (node["id"], "uncaptured theorem", theorem)
        else:
            assert theorem is None, (node["id"], "a physical premise cannot cite a proof")

    assert build["result"] == "PASS", build["result"]
    assert len(captured) == build["total_captured_theorems"]
    assert build["main"]["exit"] == 0
    assert build["main"]["captured_theorems"] == build["main"]["expected_theorems"]
    assert not build["main"]["bad_axioms"]
    assert not build["main"]["forbidden_source_tokens"]
    assert build["mutate"]["exit"] != 0
    assert build["mutate"]["error_lines"] >= 10
    assert build["mutate"]["mutant_count"] == 10
    assert not build["mutate"]["mutants_without_errors"]
    assert verification["passed"] == verification["total"]
    current_hash = hashlib.sha256(
        (HERE / "lean" / "GravityFirstPrinciples.lean").read_bytes()).hexdigest()
    assert current_hash == build["main"]["source_sha256"], "stale Lean build"

    report = {
        "nodes": len(nodes),
        "derived": sum(n["type"] == "derived" for n in nodes),
        "nonvacuity": sum(n["type"] == "nonvacuity" for n in nodes),
        "topological_order": order,
        "captured_lean_theorems": len(captured),
        "verification_checks": [verification["passed"], verification["total"]],
        "result": "PASS",
    }
    (RUN / "premise_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"PREMISE AUDIT: PASS ({len(nodes)} nodes, {report['derived']} derived, "
          f"{len(captured)} captured Lean theorems, acyclic)")


if __name__ == "__main__":
    main()
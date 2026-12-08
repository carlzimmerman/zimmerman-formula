"""MCP server over stdio (JSON-RPC 2.0, one message per line), no dependencies.

A model can register a claim, run checks and ask the gate to rule. It cannot
pass a verdict, a threshold or a check result: those come from the record.

    OLYMPUS_HARNESS_STORE=<dir> python -m harness.server

The store directory holds the three record files; source copies and decision
files are looked up relative to it.
"""
import json
import os
import sys
from pathlib import Path

from .checks import constant_values, family_for, new_claim, run_check
from .gate import promote, route
from .store import CHECKS, LAKES, Store

OBJ = {"type": "object"}
TOOLS = {
    "register_claim": ("Register a claim before any check runs. Thresholds are fixed by "
                       "the server at this point. Returns the claim id.",
                       {"target": OBJ, "formula": {"type": "string"},
                        "prediction": {"type": "number"}, "constants": OBJ, "source": OBJ},
                       ["target", "formula", "prediction", "constants", "source"]),
    "search_family": ("Nearest members of the declared formula family to a value, with "
                      "the number of candidates tried.",
                      {"value": {"type": "number"}, "constants": OBJ,
                       "top": {"type": "integer"}}, ["value", "constants"]),
    "run_check": ("Run one check (algebra, null or mutation) on a registered claim and "
                  "file its receipt.",
                  {"claim_id": {"type": "string"},
                   "check": {"type": "string", "enum": list(CHECKS)}}, ["claim_id", "check"]),
    "gate": ("Rule on a claim from its receipts and source record, and write the result "
             "to a lake.", {"claim_id": {"type": "string"}}, ["claim_id"]),
    "query_lake": ("List the claims whose latest entry is in a lake.",
                   {"lake": {"type": "string", "enum": list(LAKES)}}, ["lake"]),
    "get_claim": ("Return a claim, its receipts and its latest lake entry.",
                  {"claim_id": {"type": "string"}}, ["claim_id"]),
    "promote": ("Move a kept claim to aletheia. Needs the path, relative to the store, "
                "of a decision file written by a person that names the claim id.",
                {"claim_id": {"type": "string"}, "decision_path": {"type": "string"}},
                ["claim_id", "decision_path"]),
    "verify_store": ("Re-read the record from disk and verify every hash link.", {}, []),
}


class Harness:
    def __init__(self, root):
        self.root = Path(root)
        self.store = Store(self.root)

    def register_claim(self, target, formula, prediction, constants, source):
        return {"claim_id": self.store.add_claim(
            new_claim(target, formula, prediction, constants, source))}

    def search_family(self, value, constants, top=3):
        fam = family_for(constant_values(constants))
        return {"n_raw": fam.n_raw, "n_distinct": fam.n_distinct,
                "best": fam.best(abs(value), top)}

    def run_check(self, claim_id, check):
        return run_check(self.store, claim_id, check)

    def gate(self, claim_id):
        return route(self.store, claim_id, self.root)

    def query_lake(self, lake):
        return {"lake": lake, "entries": self.store.lake(lake)}

    def get_claim(self, claim_id):
        entry = self.store.latest_entry(claim_id)
        receipts = {c: (r["body"]["result"] if r else None) for c in CHECKS
                    for r in [self.store.latest_receipt(claim_id, c)]}
        return {"claim": self.store.get_claim(claim_id), "receipts": receipts,
                "entry": entry["body"] if entry else None}

    def promote(self, claim_id, decision_path):
        return promote(self.store, claim_id, self.root / decision_path)

    def verify_store(self):
        return {"intact": self.store.intact(full=True)}


def handle(h: Harness, msg: dict):
    method, mid = msg.get("method"), msg.get("id")
    if mid is None:
        return None  # a notification: nothing to send back
    try:
        if method == "initialize":
            result = {"protocolVersion": msg.get("params", {}).get("protocolVersion",
                                                                   "2024-11-05"),
                      "capabilities": {"tools": {}},
                      "serverInfo": {"name": "olympus-harness", "version": "0.1.0"}}
        elif method == "ping":
            result = {}
        elif method == "tools/list":
            result = {"tools": [{"name": n, "description": d,
                                 "inputSchema": {"type": "object", "properties": p,
                                                 "required": r}}
                                for n, (d, p, r) in TOOLS.items()]}
        elif method == "tools/call":
            name = msg["params"]["name"]
            if name not in TOOLS:
                raise KeyError(f"unknown tool {name}")
            try:
                payload, bad = getattr(h, name)(**msg["params"].get("arguments", {})), False
            except Exception as exc:
                payload, bad = {"error": f"{type(exc).__name__}: {exc}"}, True
            result = {"content": [{"type": "text", "text": json.dumps(payload)}],
                      "isError": bad}
        else:
            return {"jsonrpc": "2.0", "id": mid,
                    "error": {"code": -32601, "message": f"unknown method {method}"}}
        return {"jsonrpc": "2.0", "id": mid, "result": result}
    except Exception as exc:
        return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32603, "message": str(exc)}}


def main():
    h = Harness(os.environ.get("OLYMPUS_HARNESS_STORE", "store"))
    for line in sys.stdin:
        if not line.strip():
            continue
        try:
            reply = handle(h, json.loads(line))
        except ValueError:
            reply = {"jsonrpc": "2.0", "id": None,
                     "error": {"code": -32700, "message": "parse error"}}
        if reply is not None:
            sys.stdout.write(json.dumps(reply) + "\n")
            sys.stdout.flush()


if __name__ == "__main__":
    main()

"""Append-only, hash-chained record: claims, check receipts and lake entries.

Every line carries the hash of the line before it, so an edit or a deletion
anywhere in a file breaks the chain from that point on. The gate refuses to
rule while a chain is broken. This makes hand edits visible; it is not a
defence against someone who rewrites a whole file and its hashes.
"""
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

GENESIS = "0" * 64
LAKES = ("aletheia", "mnemosyne", "tartarus", "lethe", "labyrinth")
CHECKS = ("algebra", "null", "mutation")
_FIELDS = ("seq", "prev", "ts", "kind", "body")


def canon(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)


def sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def file_sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class Chain:
    def __init__(self, path):
        self.path = Path(path)
        self.load()

    def load(self):
        """Read the whole file and verify every link."""
        self.records, self.ok, self.bad_line, self.head = [], True, None, GENESIS
        if not self.path.exists():
            return
        for n, line in enumerate(self.path.read_text(encoding="utf-8").splitlines()):
            if not line.strip():
                continue
            try:
                rec = json.loads(line)
                core = {k: rec[k] for k in _FIELDS}
                good = (rec["prev"] == self.head and rec["seq"] == len(self.records)
                        and rec["hash"] == sha(canon(core)))
            except (ValueError, KeyError, TypeError):
                good = False
            if not good:
                self.ok, self.bad_line = False, n
                return
            self.records.append(rec)
            self.head = rec["hash"]

    def append(self, kind: str, body: dict) -> dict:
        if not self.ok:
            raise RuntimeError(f"{self.path.name}: chain broken at line {self.bad_line}")
        rec = {"seq": len(self.records), "prev": self.head,
               "ts": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "kind": kind, "body": body}
        rec["hash"] = sha(canon(rec))
        with open(self.path, "a", encoding="utf-8") as f:
            f.write(canon(rec) + "\n")
        self.records.append(rec)
        self.head = rec["hash"]
        return rec


class Store:
    def __init__(self, root):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        self.claims = Chain(self.root / "claims.jsonl")
        self.receipts = Chain(self.root / "receipts.jsonl")
        self.lakes = Chain(self.root / "lakes.jsonl")
        self._index()

    def _index(self):
        self._claim = {r["body"]["claim_id"]: r for r in self.claims.records}
        self._receipt = {(r["body"]["claim_id"], r["body"]["check"]): r
                         for r in self.receipts.records}
        self._entry = {r["body"]["claim_id"]: r for r in self.lakes.records}

    def intact(self, full: bool = False) -> bool:
        """True if all three chains verify. full=True re-reads them from disk."""
        if full:
            for c in (self.claims, self.receipts, self.lakes):
                c.load()
            self._index()
        return self.claims.ok and self.receipts.ok and self.lakes.ok

    def add_claim(self, claim: dict) -> str:
        claim_id = sha(canon(claim))[:16]
        if claim_id not in self._claim:
            self._claim[claim_id] = self.claims.append("claim", dict(claim, claim_id=claim_id))
        return claim_id

    def get_claim(self, claim_id: str) -> dict:
        if claim_id not in self._claim:
            raise KeyError(f"no claim {claim_id}")
        return self._claim[claim_id]["body"]

    def add_receipt(self, claim_id: str, check: str, result: dict) -> dict:
        rec = self.receipts.append("receipt", {"claim_id": claim_id, "check": check,
                                               "result": result})
        self._receipt[(claim_id, check)] = rec
        return rec

    def latest_receipt(self, claim_id: str, check: str):
        return self._receipt.get((claim_id, check))

    def add_entry(self, entry: dict) -> dict:
        rec = self.lakes.append("entry", entry)
        self._entry[entry["claim_id"]] = rec
        return rec

    def latest_entry(self, claim_id: str):
        return self._entry.get(claim_id)

    def lake(self, name: str) -> list:
        """Claims whose latest entry is in the named lake."""
        return [r["body"] for r in self._entry.values() if r["body"]["lake"] == name]

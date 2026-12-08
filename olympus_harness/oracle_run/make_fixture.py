"""Trim the 50-constant oracle file to the fields OHS1 uses.

    python make_fixture.py <path to oracle_data.json>

The oracle file lives outside this repository. Number literals are kept as
strings so the quoted digits survive (the sigma rule for zero-uncertainty
entries reads them).
"""
import hashlib
import json
import sys
from pathlib import Path

EXPECTED = "319f2ab9b710548d69ddd08596ec8dfe734edb206dff930d006733bbbf45b593"

raw = Path(sys.argv[1]).read_bytes()
got = hashlib.sha256(raw).hexdigest()
if got != EXPECTED:
    sys.exit(f"oracle file hash {got} is not the one frozen in the criteria")
data = json.loads(raw, parse_float=str, parse_int=str)
entries = [{"name": e["name"], "value": e["target_value"], "uncertainty": e["uncertainty"],
            "unit": e["unit"], "connection_known": e["z2_connection_known"],
            "source": e["source"]} for e in data["entries"]]
out = Path(__file__).resolve().parent / "oracle_50.json"
out.write_text(json.dumps({"origin_sha256": EXPECTED, "entries": entries}, indent=1,
                          ensure_ascii=False) + "\n", encoding="utf-8")
print(f"wrote {out.name}: {len(entries)} entries")

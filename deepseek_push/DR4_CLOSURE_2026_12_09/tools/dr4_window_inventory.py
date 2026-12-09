#!/usr/bin/env python3
"""Inventory of the record's lanes and words in the Gaia DR4 window.

The window opens on the DR4 release day (2026-12-02, runbook release_2026_12_02)
and closes at the commit this script is run against.  It reads only committed
history and committed RESULT files; it computes no physics.

Outputs:
  dr4_window_inventory.json  -- machine-readable
  dr4_window_inventory.md    -- the table used in REVIEW_SINCE_DR4.md
"""
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]  # repo root
OUT = Path(__file__).resolve().parent
SINCE = "2026-12-02T00:00:00"
UNTIL = "2026-12-10T23:59:59"

# Lane ids: two-to-four capital letters then digits, optionally a suffix letter.
LANE_RE = re.compile(r"\b([A-Z]{2,5}[0-9]{1,3}[a-z]?)\b")


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True,
                          text=True, check=True).stdout


def commits() -> list[dict]:
    raw = git("log", f"--since={SINCE}", f"--until={UNTIL}",
              "--date=iso-strict", "--pretty=format:%H%x1f%ad%x1f%s")
    out = []
    for line in raw.splitlines():
        if not line.strip():
            continue
        h, d, s = line.split("\x1f", 2)
        out.append({"hash": h, "date": d, "subject": s})
    return out


def result_files() -> list[Path]:
    files = []
    for d in sorted(ROOT.glob("closure_2026_12_0[2-9]")):
        files.extend(d.rglob("RESULT*.md"))
    # release-day results live under dr4_push
    files.extend(ROOT.glob("dr4_push_2026_11_05/**/RESULT*.md"))
    return sorted(set(files))


def headline_word(text: str) -> str:
    """First bolded ALL-CAPS phrase on the first 40 non-empty lines."""
    lines = [l for l in text.splitlines() if l.strip()][:40]
    pat = re.compile(r"\*\*([^*]{4,160})\*\*")
    for line in lines:
        m = pat.search(line)
        if m and re.search(r"[A-Z]{3,}", m.group(1)):
            return m.group(1).strip()
    return ""


def main() -> int:
    cs = commits()
    lanes = {}
    for c in cs:
        for lane in LANE_RE.findall(c["subject"]):
            lanes.setdefault(lane, []).append(c["hash"])

    rows = []
    for f in result_files():
        try:
            text = f.read_text(errors="replace")
        except OSError:
            continue
        head = headline_word(text)
        rel = str(f.relative_to(ROOT))
        d = f.parent
        rows.append({
            "dir": str(d.relative_to(ROOT)),
            "file": rel,
            "word": head,
            "chars": len(text),
        })

    # commit classification
    kinds = {"criteria": 0, "result": 0, "decision": 0, "correction": 0,
             "registration": 0, "code": 0, "other": 0}
    for c in cs:
        s = c["subject"].lower()
        if "criteria" in s or "frozen" in s:
            kinds["criteria"] += 1
        elif "result" in s or " regrade" in s:
            kinds["result"] += 1
        elif "decision" in s or "adopt" in s:
            kinds["decision"] += 1
        elif "correction" in s or "errata" in s or "addendum" in s or "departure" in s:
            kinds["correction"] += 1
        elif "registration" in s or "prereg" in s:
            kinds["registration"] += 1
        elif "code" in s or "script" in s:
            kinds["code"] += 1
        else:
            kinds["other"] += 1

    payload = {
        "window": {"since": SINCE, "until": UNTIL,
                   "n_commits": len(cs), "n_lanes": len(lanes)},
        "commit_kinds": kinds,
        "lanes": {k: {"n": len(v), "commits": v[:4]} for k, v in sorted(lanes.items())},
        "result_files": rows,
    }
    (OUT / "dr4_window_inventory.json").write_text(json.dumps(payload, indent=1))

    md = ["# DR4-window inventory (computed, not transcribed)", "",
          f"- commits in window: **{len(cs)}**",
          f"- distinct lane ids in commit subjects: **{len(lanes)}**",
          f"- RESULT files scanned: **{len(rows)}**", "",
          "| lane dir | headline word |", "|---|---|"]
    for r in rows:
        word = (r["word"] or "").replace("|", "/")
        if len(word) > 220:
            word = word[:217] + "..."
        md.append(f"| `{r['dir']}` | {word} |")
    (OUT / "dr4_window_inventory.md").write_text("\n".join(md) + "\n")

    print(json.dumps({"commits": len(cs), "lanes": len(lanes),
                      "results": len(rows), "kinds": kinds}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

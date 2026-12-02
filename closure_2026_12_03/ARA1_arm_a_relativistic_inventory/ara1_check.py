#!/usr/bin/env python3
"""ARA1 cross-check (FROZEN_CRITERIA.md section 8).

The Gaia DR4 wide-binary fit carried NO registered label when this was written. This script scores no theory
against it; it only checks that the inventory's cells say what their sources say.

Checks
  A1  every table-A evidence cell: the quoted text is a verbatim substring of the cited line (or of the cited line
      joined with the next one, for quotes that wrap) of the cited path at the pinned commit (read with git show).
  A2  polarity (contradiction test): a PASSES cell may not quote a line carrying only fail-family words, and a
      FAILS cell may not quote a line carrying only pass-family words (other words are not polarity-checked).
  A3  every cell word is allowed for its column (FROZEN_CRITERIA section 3).
  B1  every table-B evidence cell: its quote occurs verbatim in the look-up report it names, and its reference id
      occurs in that report.
  B2  polarity, as A2.
  B3  allowed words, as A3.
  M1  the inventory file's detail tables carry exactly the evidence cells (row, column, word, source, quote), and the
      summary grid's word for every (row, column) equals the detail word.

Usage: python3 ara1_check.py [--inventory INVENTORY.md] [--evA evidence_A.json] [--evB evidence_B.json]
Exit 0 iff every check passes.
"""
import argparse
import json
import os
import re
import subprocess
import sys
import unicodedata

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=HERE, capture_output=True,
                      text=True, check=True).stdout.strip()

ALLOWED = {
    "WB": {"REDUCES", "REDUCES ONLY BY CHOICE", "DOES NOT REDUCE", "NOT EVALUATED"},
    "A0": {"BUILT IN", "INPUT ONLY", "EXCLUDED", "NOT EVALUATED"},
    "NP": {"NO PARTICLE", "PARTICLE", "NOT EVALUATED"},
}
for c in ("SS", "MW", "RC", "LG", "GW", "CL", "CM", "HL"):
    ALLOWED[c] = {"PASSES", "FAILS", "NOT DECIDED", "NOT EVALUATED"}
COLS = ["WB", "A0", "NP", "SS", "MW", "RC", "LG", "GW", "CL", "CM", "HL"]

FAIL_WORDS = ["fail", "excluded", "exclude", "ruled out", "rules out", "rule out", "violat", "dies", "die on", "kill",
              "no-go", "inconsistent", "ghost", "unstable", "instabilit", "not viable", "no longer a viable",
              "falsif", "too large", "too small", "breaks", "dead", "superluminal", "acausal", "caustic", "incompatible",
              "cannot", "does not", "tension", "disfavo", "problem", "ill-posed", "blow", "singular", "shortfall",
              "deficit", "rejected", "outside", "exceed", "over-predicted", "fails", "unhealthy", "doubled", "withdrawn",
              "empty", "not constructible", "undershoot", "short by"]
PASS_WORDS = ["pass", "consistent", "satisf", "agree", "within", "allowed", "compatible", "healthy", "stable",
              "viable", "fits", "fit ", "reproduc", "= 1", "= c", "exactly c", "equal", "match", "good", "success",
              "no ghost", "well-posed", "well posed", "evade", "survive", "accommodat", "explain", "in agreement",
              "same as", "identical", "speed of light", "luminal", "c_t = 1", "c_t=1", "unity", "=1"]


def norm(s):
    s = unicodedata.normalize("NFKC", s)
    s = s.replace("**", "").replace("`", "")          # markdown emphasis and code marks are not content
    s = s.replace("−", "-").replace("–", "-").replace("—", "-")
    return re.sub(r"\s+", " ", s).strip()


def polarity_ok(word, quote):
    """Contradiction test: a PASSES cell may not quote a line that carries only fail-family words, and a FAILS cell
    may not quote a line that carries only pass-family words (lines with numbers and no verdict word are allowed)."""
    q = norm(quote).lower()
    has_f = any(w in q for w in FAIL_WORDS)
    has_p = any(w in q for w in PASS_WORDS)
    if word == "FAILS":
        return not (has_p and not has_f)
    if word == "PASSES":
        return not (has_f and not has_p)
    return True


_cache = {}


def file_at(pinned, path):
    key = (pinned, path)
    if key not in _cache:
        r = subprocess.run(["git", "show", f"{pinned}:{path}"], cwd=REPO, capture_output=True, text=True)
        _cache[key] = r.stdout.splitlines() if r.returncode == 0 else None
    return _cache[key]


def parse_inventory(path):
    """Return (grid, details): grid[(row, col)] = word; details[(row, col)] = (word, source, quote)."""
    grid, details = {}, {}
    cur = None
    in_grid = None
    for raw in open(path, encoding="utf-8"):
        line = raw.rstrip("\n").replace("\\|", "\x00")
        m = re.match(r"^### ([AB]\d+[a-z]?) ", line)
        if m:
            cur = m.group(1)
            in_grid = None
            continue
        if line.startswith("| id | candidate |"):
            in_grid = [c.strip() for c in line.strip("|").split("|")]
            continue
        if in_grid and line.startswith("| ") and not line.startswith("|---"):
            cells = [c.strip().replace("\x00", "|") for c in line.strip().strip("|").split("|")]
            if len(cells) == len(in_grid) and re.match(r"^[AB]\d+[a-z]?$", cells[0]):
                for name, val in zip(in_grid[2:], cells[2:]):
                    grid[(cells[0], name)] = val
                continue
        if in_grid and not line.startswith("|"):
            in_grid = None
        if cur and line.startswith("| ") and not line.startswith("|---") and not line.startswith("| col |"):
            cells = [c.strip().replace("\x00", "|") for c in line.strip().strip("|").split("|")]
            if len(cells) >= 4 and cells[0] in COLS:
                word = cells[1]
                src = cells[2]
                quote = "|".join(cells[3:]).strip()
                if quote.startswith('"') and quote.endswith('"'):
                    quote = quote[1:-1]
                details[(cur, cells[0])] = (word, src, quote)
    return grid, details


def src_string(e):
    if e["table"] == "A":
        if e.get("path"):
            return f"`{e['path']}:{e['line']}`"
        return "looked: " + e.get("looked", "")
    return f"{e['ref']}; {e.get('loc', '')}; grade {e.get('grade', '')}; look-up {e['lookup']}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inventory", default=os.path.join(HERE, "INVENTORY.md"))
    ap.add_argument("--evA", default=os.path.join(HERE, "evidence_A.json"))
    ap.add_argument("--evB", default=os.path.join(HERE, "evidence_B.json"))
    a = ap.parse_args()
    fails = []

    evA = json.load(open(a.evA, encoding="utf-8"))
    evB = json.load(open(a.evB, encoding="utf-8"))
    pinned = evA["pinned_commit"]
    cellsA, cellsB = evA["cells"], evB["cells"]

    # A1-A3
    for e in cellsA:
        tag = f"{e['row']}.{e['col']}"
        if e["word"] not in ALLOWED[e["col"]]:
            fails.append(f"A3 {tag}: word '{e['word']}' not allowed for {e['col']}")
        if e.get("path"):
            lines = file_at(pinned, e["path"])
            if lines is None:
                fails.append(f"A1 {tag}: {e['path']} not tracked at {pinned}")
                continue
            i = int(e["line"]) - 1
            if not 0 <= i < len(lines):
                fails.append(f"A1 {tag}: line {e['line']} out of range in {e['path']}")
                continue
            hay = norm(lines[i] + " " + (lines[i + 1] if i + 1 < len(lines) else ""))
            if norm(e["quote"]) not in hay:
                fails.append(f"A1 {tag}: quote not on {e['path']}:{e['line']}")
            if not polarity_ok(e["word"], e["quote"]):
                fails.append(f"A2 {tag}: word {e['word']} contradicts the polarity of its quote")
        elif e["word"] != "NOT EVALUATED":
            fails.append(f"A1 {tag}: word {e['word']} without a cited line")

    # B1-B3
    reports = {}
    for e in cellsB:
        tag = f"{e['row']}.{e['col']}"
        if e["word"] not in ALLOWED[e["col"]]:
            fails.append(f"B3 {tag}: word '{e['word']}' not allowed for {e['col']}")
        if e["word"] == "NOT EVALUATED" and not e.get("quote"):
            continue
        rp = os.path.join(HERE, e["lookup"])
        if rp not in reports:
            reports[rp] = norm(open(rp, encoding="utf-8").read()) if os.path.exists(rp) else None
        txt = reports[rp]
        if txt is None:
            fails.append(f"B1 {tag}: look-up file {e['lookup']} missing")
            continue
        if norm(e["quote"]) not in txt:
            fails.append(f"B1 {tag}: quote not found in {e['lookup']}")
        if norm(e["ref_id"]) not in txt:
            fails.append(f"B1 {tag}: reference id {e['ref_id']} not found in {e['lookup']}")
        if not polarity_ok(e["word"], e["quote"]):
            fails.append(f"B2 {tag}: word {e['word']} contradicts the polarity of its quote")

    # M1
    grid, details = parse_inventory(a.inventory)
    want = {(e["row"], e["col"]): e for e in cellsA + cellsB}
    for key, e in want.items():
        tag = f"{key[0]}.{key[1]}"
        if key not in details:
            fails.append(f"M1 {tag}: evidence cell missing from the inventory's detail table")
            continue
        word, src, quote = details[key]
        if word != e["word"]:
            fails.append(f"M1 {tag}: inventory word '{word}' != evidence word '{e['word']}'")
        if norm(src) != norm(src_string(e)):
            fails.append(f"M1 {tag}: inventory source differs from evidence")
        if norm(quote) != norm(e.get("quote", "")):
            fails.append(f"M1 {tag}: inventory quote differs from evidence")
        g = grid.get(key)
        if g is None:
            fails.append(f"M1 {tag}: missing from the summary grid")
        elif g != e["word"]:
            fails.append(f"M1 {tag}: summary grid word '{g}' != evidence word '{e['word']}'")
    for key in details:
        if key not in want:
            fails.append(f"M1 {key[0]}.{key[1]}: inventory cell with no evidence")

    n = len(cellsA) + len(cellsB)
    print(f"ARA1 check: pinned commit {pinned}; table A cells {len(cellsA)}, table B cells {len(cellsB)}")
    print(f"inventory: {os.path.relpath(a.inventory, REPO)}")
    if fails:
        for f in fails:
            print("FAIL", f)
        print(f"RESULT: FAIL ({len(fails)} finding(s) over {n} cells)")
        return 1
    print(f"RESULT: PASS (all {n} cells: quotes on their cited lines or in their look-up reports, polarity, "
          f"allowed words, inventory = evidence)")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""QW5_VERIFY_NUM compare.py — the frozen comparison (FROZEN_CRITERIA.md sections 1 and 3).

Reads the frozen headline-number table from FROZEN_CRITERIA.md, then for every row:
  1. exact-substring check of the reported string in the fresh rerun capture;
  2. else numeric check at the printed precision (a capture float matches iff it rounds
     to the reported string's significant-figure form);
  3. records the matched line and the corresponding committed-capture line.
Also deep-compares each lane's results JSON (and phase JSONs) modulo timestamps/paths.

Writes compare_results.json and prints a summary. No physics; no lane file is touched.
Run from this folder:
  python3 compare.py --scratch "$HOME/.hermes/cache/scratch/qw5_verify_num/repo/qwen_4_push/AGENTS_2026_12_11"
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import argparse
import json
import os
import re
import sys
from decimal import Decimal

HERE = os.path.dirname(os.path.abspath(__file__))
SIB = os.path.abspath(os.path.join(HERE, "..", "..", "AGENTS_2026_12_11"))

LANES = ["QW4_GRID_RATIONALS", "QW4_FORMATION", "QW4_G0B_FLUX", "QW4_CARRIER_BUILD",
         "QW4_A4_HUD_JOIN", "QW4_LENSING_HALF", "QW4_BOLTZ", "QW4_A1_CENTRES",
         "QW4_HCK1_JUNCTION"]

ROW_RE = re.compile(r"^\|\s*((?:GRID|FORM|G0B|CAR|A4|LENS|BOLTZ|A1|HCK1)-\d+)\s*\|(.*)$")
NUM_RE = re.compile(r"[-+]?\d[\d,]*(?:\.\d*)?(?:[eE][-+]?\d+)?")


def sig_form(x, k):
    """Normalised scientific form of x with k significant digits."""
    if x == 0:
        return "0"
    return f"{float(x):.{k - 1}e}"


def token_specs(rep):
    """Return list of (kind, token) specs for a reported value string."""
    toks = []
    for m in NUM_RE.finditer(rep):
        t = m.group(0).replace(",", "")
        if not t or t in "+-":
            continue
        d = Decimal(t)
        dig = [int(c) for c in d.as_tuple().digits]
        # significant digits actually printed (strip leading zeros)
        while len(dig) > 1 and dig[0] == 0:
            dig.pop(0)
        k = len(dig)
        toks.append(("num", t, k))
    return toks


def _int_form(s):
    """Digit-string integer form (strip sign and leading zeros), no big-int parse."""
    s = s.strip()
    neg = s.startswith("-")
    s = s.lstrip("+-")
    s = s.split(".")[0].lstrip("0") or "0"
    return ("-" if neg and s != "0" else "") + s


def float_token_match(cap_token, spec):
    _, t, k = spec
    try:
        ct = cap_token.replace(",", "")
        if ("e" not in t.lower()) and ("." not in t):
            return _int_form(ct) == _int_form(t)
        return sig_form(float(ct), k) == sig_form(float(t), k)
    except Exception:
        return ct == t


def find_in_capture(lines, rep, specs):
    """Return (kind, evidence_line, missing_token) — kind exact/num/missing."""
    text = "\n".join(lines)
    flat = " ".join(rep.split())
    if flat and flat in text:
        for ln in lines:
            if flat in ln:
                return "exact", ln.strip(), None
    ev = []
    for spec in specs:
        found = None
        for ln in lines:
            for m in NUM_RE.finditer(ln):
                if float_token_match(m.group(0).replace(",", ""), spec):
                    found = ln.strip()
                    break
            if found:
                break
        if not found:
            return "missing", None, spec[1]
        ev.append(found)
    if ev:
        return "num", " || ".join(ev[:3]), None
    return "missing", None, "no numeric token"


def parse_table(path):
    rows = []
    for ln in open(path):
        m = ROW_RE.match(ln.strip())
        if not m:
            continue
        cells = [c.strip() for c in m.group(2).split("|")]
        if len(cells) < 3:
            continue
        rid, quantity, reported, capture = m.group(1), cells[0], cells[1], cells[2]
        rows.append(dict(id=rid, quantity=quantity, reported=reported, capture=capture))
    return rows


DROP_KEY = re.compile(
    r"(^|_)(wall|wall_s|wall_time|time|timestamp|date|python|host|rss|peak_rss|"
    r"peak_rss_mb|duration|elapsed|seconds|commit|sha256_scripts?)($|_)|sha256$", re.I)


def norm_json(obj, key=""):
    if DROP_KEY.search(key or ""):
        return "<dropped>"
    if isinstance(obj, dict):
        return {k: norm_json(v, k) for k, v in obj.items()}
    if isinstance(obj, list):
        return [norm_json(v, key) for v in obj]
    if isinstance(obj, str):
        s = re.sub(r"^.*?/zimmerman-formula/", "", obj)
        return s
    return obj


def deep_diff(a, b, path="", out=None):
    if out is None:
        out = []
    if type(a) != type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))):
        out.append((path, a, b))
        return out
    if isinstance(a, dict):
        ka, kb = set(a), set(b)
        for k in sorted(ka - kb):
            out.append((path + "/" + k, a[k], "<absent>"))
        for k in sorted(kb - ka):
            out.append((path + "/" + k, "<absent>", b[k]))
        for k in sorted(ka & kb):
            deep_diff(a[k], b[k], path + "/" + k, out)
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append((path + "/len", len(a), len(b)))
        for i, (x, y) in enumerate(zip(a, b)):
            deep_diff(x, y, path + f"[{i}]", out)
    else:
        if isinstance(a, float) and isinstance(b, float):
            if not (a == b or (a != a and b != b)):
                out.append((path, a, b))
        elif a != b:
            out.append((path, a, b))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scratch", required=True)
    args = ap.parse_args()
    SCR = args.scratch

    rows = parse_table(os.path.join(HERE, "FROZEN_CRITERIA.md"))
    results = []
    for r in rows:
        lane = None
        for L in LANES:
            files = os.listdir(os.path.join(SIB, L))
            if r["capture"] in files:
                lane = L
                break
        if lane is None:
            results.append(dict(r, lane="?", verdict="DIFF", reason="capture file not found in any lane"))
            continue
        cap_committed = open(os.path.join(SIB, lane, r["capture"]), errors="replace").read().splitlines()
        cap_rerun_path = os.path.join(SCR, lane, r["capture"])
        if not os.path.exists(cap_rerun_path):
            results.append(dict(r, lane=lane, verdict="DIFF", reason="rerun capture missing"))
            continue
        cap_rerun = open(cap_rerun_path, errors="replace").read().splitlines()
        specs = token_specs(r["reported"])
        kind_c, ev_c, miss_c = find_in_capture(cap_committed, r["reported"], specs)
        kind_r, ev_r, miss_r = find_in_capture(cap_rerun, r["reported"], specs)
        verdict = "MATCH"
        reason = ""
        if kind_r == "exact":
            reason = "exact substring in rerun capture"
        elif kind_r == "num":
            reason = "numeric match at printed precision"
        else:
            verdict = "DIFF"
            reason = f"missing token {miss_r} in rerun capture"
        results.append(dict(r, lane=lane, verdict=verdict, reason=reason,
                            evidence_committed=ev_c, evidence_rerun=ev_r))

    # deep JSON comparison
    json_rows = []
    for L in LANES:
        for fn in sorted(os.listdir(os.path.join(SIB, L))):
            if not fn.endswith(".json"):
                continue
            a = os.path.join(SIB, L, fn)
            b = os.path.join(SCR, L, fn)
            if not os.path.exists(b):
                json_rows.append(dict(lane=L, file=fn, verdict="DIFF", diffs=[["<missing>", "", ""]]))
                continue
            ja = norm_json(json.load(open(a)))
            jb = norm_json(json.load(open(b)))
            d = deep_diff(ja, jb)
            json_rows.append(dict(lane=L, file=fn, verdict="MATCH" if not d else "DIFF",
                                  diffs=d[:40], n_diff=len(d)))

    out = dict(protocol="FROZEN_CRITERIA.md sections 1 and 3", rows=results, json=json_rows,
               totals=dict(rows=len(results),
                           match=sum(1 for r in results if r["verdict"] == "MATCH"),
                           diff=sum(1 for r in results if r["verdict"] == "DIFF"),
                           json_files=len(json_rows),
                           json_match=sum(1 for j in json_rows if j["verdict"] == "MATCH"),
                           json_diff=sum(1 for j in json_rows if j["verdict"] == "DIFF")))
    with open(os.path.join(HERE, "compare_results.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out["totals"], indent=1))
    for r in results:
        if r["verdict"] != "MATCH":
            print("DIFF", r["id"], "|", r["quantity"], "| reported", r["reported"], "|", r["reason"])
    for j in json_rows:
        if j["verdict"] != "MATCH":
            print("JSON-DIFF", j["lane"], j["file"], j.get("n_diff"))
            for d in j["diffs"][:8]:
                print("   ", d)
    print("wrote compare_results.json")
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

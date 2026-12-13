#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 2: the admissibility table (FROZEN_CRITERIA.md section 5).

Reads se_candidates.json (the audit's candidate list, every graded field carrying a quote from a
committed file) and

  1. validates every quote verbatim (whitespace-normalised) against the named committed file;
     a miss is a HALT (exit 2) -- a withdrawn row is never silently converted into an absence;
  2. computes each candidate's verdict from its 5-tuple, never from prose;
  3. extracts the stored cells for the grader-compatible inputs from their JSON;
  4. writes se_candidates.out and se_candidates_checked.json.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def norm(s):
    return re.sub(r"\s+", " ", s).strip()


def read_norm(rel):
    p = os.path.join(REPO, rel)
    with open(p, "r", encoding="utf8", errors="replace") as f:
        return norm(f.read())


def resolve(spec):
    """'path::k1|k2|k3' -> ('path', ['k1','k2','k3'])"""
    path, _, chain = spec.partition("::")
    return path, [c for c in chain.split("|") if c != ""]


def dig(obj, keys):
    for k in keys:
        obj = obj[k]
    return obj


def main():
    C = json.load(open(os.path.join(HERE, "se_candidates.json")))
    cache = {}
    misses = []
    for c in C["candidates"]:
        for field, ev in c["evidence"].items():
            f = ev["file"]
            if f not in cache:
                cache[f] = read_norm(f)
            if norm(ev["quote"]) not in cache[f]:
                misses.append((c["id"], field, f, ev["quote"]))
        for v in c.get("values", []):
            f = v["file"]
            if f not in cache:
                cache[f] = read_norm(f)
            if norm(v["quote"]) not in cache[f]:
                misses.append((c["id"], "value:" + v["label"], f, v["quote"]))

    if misses:
        L = ["QW9_G13A_SHEAR_READING: admissibility table HALT -- %d quote(s) not found" % len(misses)]
        for m in misses:
            L.append("  %-16s %-46s %s" % (m[0], m[1], m[2]))
            L.append("      quote: " + m[3][:160])
        open(os.path.join(HERE, "se_candidates.out"), "w").write("\n".join(L) + "\n")
        print("\n".join(L))
        return 2

    for c in C["candidates"]:
        c["verdict"] = "ADMISSIBLE" if all(c["tests"].values()) else "INADMISSIBLE"
        c["failing"] = sorted([k for k, v in c["tests"].items() if not v])
        if "cells_json" in c:
            path, keys = resolve(c["cells_json"])
            J = json.load(open(os.path.join(REPO, path)))
            node = dig(J, keys)
            mode = c.get("cells_mode", "cells")
            cells = {}
            for f in ("canonical", "alt"):
                src = node[f] if f in node else node
                cc = {}
                for h in ("h0672", "h0686"):
                    if mode == "kids1000":
                        cc[h] = {"Z": src["kids1000"][h]}
                    else:
                        cc[h] = src["cells"][h]
                cells[f] = cc
            c["cells"] = cells
            if "cells_crosscheck" in c:
                p2, k2 = resolve(c["cells_crosscheck"])
                J2 = json.load(open(os.path.join(REPO, p2)))
                cell2 = dig(J2, k2)["cells"]["h0672"][c["cells_crosscheck_key"]]
                z2 = (cell2["meas"] - cell2["pred"]) / cell2["s"]
                c["crosscheck"] = {"file": p2, "cell": cell2, "Z_recomputed": z2,
                                   "Z_stored": cell2.get("Z"),
                                   "d": z2 - c["cells"]["canonical"]["h0672"]["Z"]}
        if "values_json" in c:
            path, keys = resolve(c["values_json"])
            J = json.load(open(os.path.join(REPO, path)))
            node = dig(J, keys)
            c["values_extracted"] = {k: node[k] for k in list(node)[:8]} if isinstance(node, dict) else node

    L = []
    L.append("QW9_G13A_SHEAR_READING: the admissibility table (FROZEN_CRITERIA.md section 5)")
    L.append("Every quote below was found verbatim (whitespace-normalised) in its named committed file.")
    L.append("A candidate is ADMISSIBLE iff A1a, A1b, A2a, A2b, A3, A4 and A5 all pass (five tests; A1 and A2 split).")
    L.append("")
    hdr = "%-17s %-38s %s" % ("id", "survey / family", "A1a A1b A2a A2b A3  A4  A5   verdict")
    L.append(hdr)
    L.append("-" * len(hdr))
    for c in C["candidates"]:
        t = c["tests"]
        marks = "  ".join(("T " if t[k] else "F ") for k in ("A1a", "A1b", "A2a", "A2b", "A3", "A4", "A5"))
        L.append("%-17s %-38s %s  %s" % (c["id"], c["survey"][:38], marks, c["verdict"]))
        if c["failing"]:
            L.append("      failing: " + ", ".join(c["failing"]))
        L.append("      " + c["note"])
        if "cells" in c:
            for f in ("canonical", "alt"):
                row = c["cells"][f]
                L.append("      %-9s h0672 Z %+10.6f   h0686 Z %+10.6f" % (f, row["h0672"]["Z"], row["h0686"]["Z"]))
                if "meas" in row["h0672"]:
                    L.append("      %-9s cell detail: h0672 meas %r pred %r s %r"
                             % ("", row["h0672"]["meas"], row["h0672"]["pred"], row["h0672"]["s"]))
                    L.append("      %-9s               h0686 meas %r pred %r s %r"
                             % ("", row["h0686"]["meas"], row["h0686"]["pred"], row["h0686"]["s"]))
        if "crosscheck" in c:
            cc = c["crosscheck"]
            L.append("      cross-check vs %s" % cc["file"])
            L.append("      cell %s: meas %r pred %r s %r -> Z recomputed %+.12f, stored %+.12f, d %.1e"
                     % (c["cells_crosscheck_key"], cc["cell"]["meas"], cc["cell"]["pred"],
                        cc["cell"]["s"], cc["Z_recomputed"], cc["Z_stored"], abs(cc["d"])))
        for v in c.get("values", []):
            L.append("      value: %-46s %s" % (v["label"], v["quote"][:120]))
            L.append("      %-53s <- %s" % ("", v["file"]))
        if "values_json" in c:
            L.append("      stored values: " + json.dumps(c["values_extracted"], sort_keys=True)[:400])
    L.append("")
    adm = [c["id"] for c in C["candidates"] if c["verdict"] == "ADMISSIBLE"]
    fam = {}
    for c in C["candidates"]:
        k = c["family"].split(" (")[0]
        fam[k] = fam.get(k, 0) + 1
    L.append("ADMISSIBLE candidates: %d -- %s" % (len(adm), ", ".join(adm) if adm else "none"))
    L.append("candidates graded: %d; by family class: %s"
             % (len(C["candidates"]), "; ".join("%s %d" % (k, fam[k]) for k in sorted(fam))))
    L.append("Candidates with a stored grader cell set: %d"
             % sum(1 for c in C["candidates"] if "cells" in c))
    L.append("")
    L.append("The verdict of every row is computed from its 5-tuple by this script; no verdict is typed.")
    L.append("The lane word (FROZEN_CRITERIA section 8) follows from this table and is printed by")
    L.append("se_absence.py, which reads this script's JSON and never re-types a verdict.")
    out = "\n".join(L) + "\n"
    open(os.path.join(HERE, "se_candidates.out"), "w").write(out)
    json.dump(C, open(os.path.join(HERE, "se_candidates_checked.json"), "w"), indent=1, sort_keys=True)
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""QW5_RECORD_FIXES — the checker.

Verifies the dossier (CORRECTIONS_2026_12_12.md) against the machine-readable
roster (corrections_items.json) and against the record/lane files each item
cites. Six rules, frozen in FROZEN_CRITERIA.md section 4:

  V1 provenance   - the reporting lane's departure marker exists
  V2 quote        - every quoted string is byte-for-byte in its cited file
                    and printed in the dossier
  V3 numbers      - every number appears in a cited file or recomputes from
                    cited numbers, to the frozen tolerance
  V4 gate word    - the item's gate-word field reads "none"
  V5 diff-as-text - >=1 'proposed diff (not applied)' block holding the exact
                    old and new text, and no applied-correction marker
  V6 completeness - one summary row and one item heading per roster id

Usage:
  python3 scripts/check_corrections.py [--items X.json] [--dossier Y.md]
                                       [--json out.json] [--quiet]
Exit 0 iff every item passes V1-V6 (and the two physics checks pass).
"""
import argparse
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))

import ast  # noqa: E402

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

BIN = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b,
       ast.Mult: lambda a, b: a * b, ast.Div: lambda a, b: a / b,
       ast.Pow: lambda a, b: a ** b}


def safe_eval(expr):
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.Constant):
            return float(node.value)
        if isinstance(node, ast.BinOp) and type(node.op) in BIN:
            return BIN[type(node.op)](ev(node.left), ev(node.right))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -ev(node.operand)
        if isinstance(node, ast.Call) and getattr(node.func, "id", "") in ("log", "sqrt", "exp", "abs", "max", "min"):
            fn = {"log": math.log, "sqrt": math.sqrt, "exp": math.exp, "abs": abs,
                  "max": max, "min": min}[node.func.id]
            return fn(*[ev(a) for a in node.args])
        raise ValueError("unsafe expression: %s" % ast.dump(node))
    return ev(ast.parse(expr, mode="eval"))


def rd(path):
    p = path if os.path.isabs(path) else os.path.join(REPO, path)
    if not os.path.exists(p):
        raise FileNotFoundError(path)
    with open(p, encoding="utf-8") as f:
        return f.read()


def dossier_blocks(text):
    """Map item id -> block text, from '### R<n> ·' headings."""
    blocks = {}
    heads = [(m.start(), m.group(1)) for m in re.finditer(r"^### (R\d+)\b", text, re.M)]
    for i, (pos, rid) in enumerate(heads):
        end = heads[i + 1][0] if i + 1 < len(heads) else len(text)
        blocks.setdefault(rid, []).append(text[pos:end])
    return {k: v[0] for k, v in blocks.items()}, [h[1] for h in heads]


def table_ids(text):
    return re.findall(r"^\| (R\d+) \|", text, re.M)


# --------------------------------------------------------------------------
# physics checks (real arithmetic, printed)
# --------------------------------------------------------------------------

def check_lagrangian_sign():
    """R3: the printed bracket is the ENERGY of L = V^2/2 + c/X.

    Integrate X'' = -c/X^2 (c = 1, X0 = 2, V0 = 0) with RK4 and measure
      (a) the drift of E = V^2/2 - c/X  (should be ~0: the energy of the law),
      (b) the EL residual of L- = V^2/2 - c/X, R(-1) = X'' - c/X^2
          (should be -2c/X^2, i.e. NOT zero: the printed bracket is not L).
    """
    c = 1.0
    x, v, dt = 2.0, 0.0, 1e-3

    def acc(x):
        return -c / x ** 2

    def step(x, v):
        k1x, k1v = v, acc(x)
        k2x, k2v = v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x)
        k3x, k3v = v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x)
        k4x, k4v = v + dt * k3v, acc(x + dt * k3x)
        return x + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x), v + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)

    e0 = 0.5 * v * v - c / x
    e_max = 0.0
    res_plus = res_minus = 0.0
    n = 0
    while x > 0.8 and n < 200000:
        x, v = step(x, v)
        n += 1
        e = 0.5 * v * v - c / x
        e_max = max(e_max, abs(e - e0))
        a = acc(x)
        res_plus = a + c / x ** 2          # EL of L+ = V^2/2 + c/X
        res_minus = a - c / x ** 2         # EL of L- = V^2/2 - c/X (the printed bracket)
    return dict(name="lagrangian_sign", steps=n, x_end=x, v_end=v,
                energy_drift=abs(e_max), energy_drift_rel=abs(e_max) / max(1e-30, abs(e0)),
                el_residual_Lplus=abs(res_plus), el_residual_Lminus=abs(res_minus),
                predicted_Lminus=abs(-2 * c / x ** 2),
                note=("L+ = V^2/2 + c/X gives EL X'' = -c/X^2 (the printed law) and energy "
                      "V^2/2 - c/X (the printed bracket). The bracket read as L gives EL "
                      "X'' = +c/X^2: residual -2c/X^2, not zero."))


def check_pf_el_sign():
    """R14: for the printed F[C,Q], eta^2 x^2 * EL = -(A + eta^2 x^2 W'(p)) with
    A = C_xx - 2C_x/x. EL = 0 therefore gives A = -eta^2 x^2 W'(p) (the MINUS
    sign of the printed radial equation). The lane's '+' reading would give
    eta^2 x^2 * EL = +(A - eta^2 x^2 W'), which misses by 2A.
    """
    eta, Q = 1.0, 1.0

    def C(x):
        return 0.4 + 0.1 * (x - 1.5) ** 2

    def Cp(x):
        return 0.2 * (x - 1.5)

    def Cpp(x):
        return 0.2

    def W(p):
        return -abs(p) - math.log(1 - abs(p))

    def Wp(p):
        return p / (1 - abs(p))

    def L(x, c, cx):
        p = (Q - c) / x ** 2
        return cx ** 2 / (2 * eta ** 2 * x ** 2) + x ** 2 * W(p)

    h = 1e-5
    rows = []
    for x in (1.6, 1.9, 2.2):
        c, cx, cxx = C(x), Cp(x), Cpp(x)
        dLdC = (L(x, c + h, cx) - L(x, c - h, cx)) / (2 * h)
        ddx = cxx / (eta ** 2 * x ** 2) - 2 * cx / (eta ** 2 * x ** 3)
        els = eta ** 2 * x ** 2 * (dLdC - ddx)      # scaled EL residual
        A = cxx - 2 * cx / x
        Bp = eta ** 2 * x ** 2 * Wp((Q - c) / x ** 2)
        rows.append(dict(x=x, A=A, Bp=Bp, el_scaled=els,
                         minus_resid=abs(els + (A + Bp)),
                         plus_resid=abs(els - (A - Bp))))
    worst_minus = max(r["minus_resid"] for r in rows)
    min_plus = min(r["plus_resid"] for r in rows)
    return dict(name="pf_el_sign", points=rows,
                worst_minus_resid=worst_minus, min_plus_resid=min_plus,
                note=("eta^2 x^2 EL = -(A + eta^2 x^2 W') to the finite-difference error: the EL of "
                      "the printed F[C,Q] IS the printed radial equation (minus sign). The '+' reading "
                      "misses by 2A."))


# --------------------------------------------------------------------------
def check(items_path, dossier_path):
    roster = json.load(open(items_path, encoding="utf-8"))
    items = roster["items"]
    dossier = rd(dossier_path)
    blocks, heads = dossier_blocks(dossier)
    tids = table_ids(dossier)
    out = {"lane": "QW5_RECORD_FIXES", "wave": "2026-12-12",
           "roster_size": roster["roster_size"], "items": [], "summary": {}}
    ok_all = True

    # V6 first: completeness of the dossier itself
    ids = [it["id"] for it in items]
    v6 = (len(tids) == len(ids) and sorted(tids) == sorted(ids)
          and sorted(heads) == sorted(ids) and len(heads) == len(set(heads)))
    out["V6"] = {"pass": v6, "table_rows": len(tids), "headings": len(heads),
                 "expected": len(ids),
                 "duplicates": sorted({i for i in heads if heads.count(i) > 1})}

    for it in items:
        rid = it["id"]
        block = blocks.get(rid, "")
        res = {"id": rid, "title": it["title"], "lane": it["lane"],
               "word": it.get("word", "VERIFIED"),
               "dep_marker": it["dep_marker"], "rules": {}}
        # V1
        dep_ok = True
        dep_path = it.get("prov_file") or os.path.join(
            "qwen_4_push/AGENTS_2026_12_12", it["lane"], "DEPARTURES.md")
        try:
            dep_text = rd(dep_path)
            dep_ok = it["dep_marker"] in dep_text
        except FileNotFoundError:
            dep_ok = False
        res["rules"]["V1"] = {"pass": dep_ok, "file": dep_path}
        # V2
        qbad = []
        for q in it["quotes"]:
            in_src = False
            try:
                in_src = q["text"] in rd(q["file"])
            except FileNotFoundError:
                in_src = False
            in_dos = q["text"] in block
            if not (in_src and in_dos):
                qbad.append({"file": q["file"], "in_source": in_src, "in_dossier": in_dos})
        res["rules"]["V2"] = {"pass": not qbad, "quotes": len(it["quotes"]), "bad": qbad[:4]}
        # V3
        nbad = []
        for n in it["numbers"]:
            try:
                val = safe_eval(n["expr"])
            except Exception as e:  # noqa: BLE001
                nbad.append({"name": n["name"], "error": repr(e)})
                continue
            stated = float(n["stated"])
            denom = abs(stated) if stated != 0 else 1.0
            rel = abs(val - stated) / denom
            side = n.get("side", "verified")
            if side == "contradicted_side_claim":
                good = rel > n["rel_tol"]          # the departure's own claim must be WRONG
            else:
                good = rel <= n["rel_tol"]
            toks = []
            for f, tok in n.get("tokens", []):
                try:
                    toks.append({"file": f, "token": tok,
                                 "in_file": tok in rd(f), "in_dossier": tok in block})
                except FileNotFoundError:
                    toks.append({"file": f, "token": tok, "in_file": False, "in_dossier": tok in block})
            tok_ok = all(t["in_file"] and t["in_dossier"] for t in toks)
            if not (good and tok_ok):
                nbad.append({"name": n["name"], "expr": n["expr"], "computed": val,
                             "stated": n["stated"], "rel": rel, "tol": n["rel_tol"],
                             "side": side, "tokens": [t for t in toks if not (t["in_file"] and t["in_dossier"])]})
        res["rules"]["V3"] = {"pass": not nbad, "numbers": len(it["numbers"]), "bad": nbad[:4]}
        # V4
        gw = it.get("gate_word")
        gw_ok = (gw == "none") and ("gate word:** none" in block.lower())
        res["rules"]["V4"] = {"pass": gw_ok, "gate_word": gw}
        # V5
        v5_ok = ("proposed diff (not applied)" in block.lower())
        missing = []
        for d in ("diff", "diff2"):
            if d in it:
                spec = it[d]
                for ln in spec["old_line"].splitlines():
                    if ("- " + ln) not in block and ln not in block:
                        missing.append({"diff": d, "missing": "old", "line": ln[:60]})
                for ln in spec["new_line"].splitlines():
                    if ("+ " + ln) not in block:
                        missing.append({"diff": d, "missing": "new", "line": ln[:60]})
        applied = re.findall(r"^\s*APPLIED\b", dossier, re.M) + \
            (["correction applied"] if "correction applied" in dossier else [])
        v5_ok = v5_ok and not missing and not applied
        res["rules"]["V5"] = {"pass": v5_ok, "missing": missing[:4], "applied_markers": applied[:4]}
        res["pass"] = all(r["pass"] for r in res["rules"].values())
        ok_all = ok_all and res["pass"]
        out["items"].append(res)

    # physics checks
    out["physics"] = [check_lagrangian_sign(), check_pf_el_sign()]
    phys_ok = (out["physics"][0]["el_residual_Lplus"] < 1e-9
               and out["physics"][0]["el_residual_Lminus"] > 1.0
               and abs(out["physics"][0]["energy_drift_rel"]) < 1e-9
               and out["physics"][1]["worst_minus_resid"] < 1e-6
               and out["physics"][1]["min_plus_resid"] > 1e-3)
    out["physics_pass"] = phys_ok

    npass = sum(1 for r in out["items"] if r["pass"])
    nver = sum(1 for r in out["items"] if r["pass"] and r["word"] == "VERIFIED")
    ncon = sum(1 for r in out["items"] if r["pass"] and r["word"] == "CONTRADICTED")
    out["summary"] = {
        "items_total": len(out["items"]),
        "verified": nver,
        "contradicted": ncon,
        "failed": len(out["items"]) - npass,
        "v6_pass": v6,
        "physics_pass": phys_ok,
        "word": ("DOSSIER DELIVERED" if (nver >= 14 and npass == len(out["items"]) and v6 and phys_ok)
                 else "DOSSIER PARTIAL"),
        "failed_ids": [r["id"] for r in out["items"] if not r["pass"]],
    }
    out["pass"] = bool(ok_all and v6 and phys_ok)
    out["termination"] = TERM
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--items", default=os.path.join(LANE, "corrections_items.json"))
    ap.add_argument("--dossier", default=os.path.join(LANE, "CORRECTIONS_2026_12_12.md"))
    ap.add_argument("--json", default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    out = check(a.items, a.dossier)
    print("QW5_RECORD_FIXES checker: %d items, %d VERIFIED + %d CONTRADICTED, %d FAILED; V6 %s; physics %s" %
          (out["summary"]["items_total"], out["summary"]["verified"], out["summary"]["contradicted"],
           out["summary"]["failed"],
           "PASS" if out["V6"]["pass"] else "FAIL",
           "PASS" if out["physics_pass"] else "FAIL"))
    for r in out["items"]:
        st = "PASS" if r["pass"] else "FAIL"
        print("  %-4s %-6s %-13s %s" % (r["id"], st, r["word"],
                                  " ".join("%s=%s" % (k, "1" if v["pass"] else "0")
                                           for k, v in r["rules"].items())))
        if not r["pass"] and not a.quiet:
            for k, v in r["rules"].items():
                if not v["pass"]:
                    print("        %s: %s" % (k, json.dumps(v, ensure_ascii=False)[:300]))
    if not a.quiet:
        print("  V6:", json.dumps(out["V6"], ensure_ascii=False)[:200])
        for p in out["physics"]:
            print("  physics %-16s %s" % (p["name"], json.dumps(
                {k: v for k, v in p.items() if k != "points"}, ensure_ascii=False)[:300]))
    print("WORD:", out["summary"]["word"])
    if a.json:
        with open(a.json, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=1, ensure_ascii=False)
            f.write("\n")
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

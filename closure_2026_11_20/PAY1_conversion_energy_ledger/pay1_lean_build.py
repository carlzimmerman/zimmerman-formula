#!/usr/bin/env python3
"""PAY1: build the mutation twin and the axiom listing from PAY1.lean.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Writes, beside this script:
  PAY1_MUTATE.lean   PAY1.lean unchanged, then one mutant per theorem inside the same namespace. A mutant is
                     the theorem's statement with ONE factor, sign, relation or constant changed, and the
                     theorem's own proof. Each mutant must fail to compile. The unchanged first part must
                     still compile clean, so every error sits inside a mutant.
  PAY1_AXIOMS.lean   PAY1.lean followed by `#print axioms` for every theorem.
  pay1_lean_mutants.json  the line range of every mutant in PAY1_MUTATE.lean, for pay1_lean_audit.py.

Run from any directory: python3 pay1_lean_build.py
"""
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "PAY1.lean")

# theorem name -> (text in the statement, replacement). The text must occur exactly once in the statement.
MUTATIONS = {
    "sq_lt_imp": (") : s < t", ") : t < s"),
    "T1_support_iff_law": ("gh ^ 2 = s * (a0 - gh)", "gh ^ 2 = s * (a0 + gh)"),
    "T2_total_field_is_law": ("s * (a0 + (s + gh))", "s * (a0 - (s + gh))"),
    "T3_net_self_term": ("= gh ^ 2 / (a0 - gh)", "= gh ^ 2 / (a0 + gh)"),
    "T4_u_deriv": ("(g ^ 2 / (K * (a0 - g))) g", "(g ^ 2 / (K * (a0 + g))) g"),
    "T5_integrand_positive": ("w ^ 2 / 2 < -w - log (1 - w)", "w ^ 2 < -w - log (1 - w)"),
    "T6_halo_quadratic": ("= x ^ 2", "= 2 * x ^ 2"),
    "T6_halo_sq_over_sq": ("1 - 2 / (1 + sqrt (1 + 4 * x ^ 2))", "1 - 1 / (1 + sqrt (1 + 4 * x ^ 2))"),
    "T7_arsinh_deriv": ("(2 / sqrt (1 + 4 * x ^ 2)) x", "(1 / sqrt (1 + 4 * x ^ 2)) x"),
    "T8_self_energy_antiderivative": ("(1 - 2 / (1 + sqrt (1 + 4 * x ^ 2))) x", "(1 - 1 / (1 + sqrt (1 + 4 * x ^ 2))) x"),
    "T9_junction_closed_form": ("= 2 * xt - arsinh (2 * xt)", "= xt - arsinh (2 * xt)"),
    "T10_repulsion_antiderivative": ("(Xs ^ 2 / (x ^ 2 * (x ^ 2 - Xs))) x", "(Xs / (x ^ 2 * (x ^ 2 - Xs))) x"),
    "T11_ledger": ("(Ebh - EhhN) / 2 ≤", "(Ebh - 2 * EhhN) / 2 ≤"),
    "T12_bound_at_59_5": ("25.8 <", "26.5 <"),
    "T13_vacuum": ("16 * π / 3 * x ^ 3", "8 * π / 3 * x ^ 3"),
    "T14_support_closed_form": ("(sqrt X * arsinh (1 / sqrt X)) X", "(2 * sqrt X * arsinh (1 / sqrt X)) X"),
    "T15_double_angle": ("= 2 * arsinh (sqrt X)", "= arsinh (sqrt X)"),
    "T16_dvir_from_pieces": ("1 / 3 * (sqrt (X * (1 + X))", "1 / 2 * (sqrt (X * (1 + X))"),
    "T17_sign_change": ("Dvir 2 < 0", "0 < Dvir 2"),
}

DECL = re.compile(r"^(private )?theorem ([A-Za-z0-9_']+)")


def theorem_blocks(lines):
    """Each theorem is a run of non-blank lines starting at its `theorem` line."""
    blocks = []
    i = 0
    while i < len(lines):
        m = DECL.match(lines[i])
        if m:
            j = i
            while j < len(lines) and lines[j].strip() != "":
                j += 1
            blocks.append((m.group(2), bool(m.group(1)), i, j))
            i = j
        else:
            i += 1
    return blocks


def split_statement(text):
    """The statement ends at the first `:= by`, `:=` at a line end, or ` where` at a line end."""
    ends = [k for k in (text.find(":= by\n"), text.find(":=\n"), text.find(" where\n")) if k >= 0]
    if not ends:
        raise SystemExit("no statement end found in:\n" + text[:200])
    k = min(ends)
    return text[:k], text[k:]


def main():
    src = open(SRC, encoding="utf-8").read()
    lines = src.split("\n")
    blocks = theorem_blocks(lines)
    names = [b[0] for b in blocks]
    missing = [n for n in names if n not in MUTATIONS]
    extra = [n for n in MUTATIONS if n not in names]
    if missing or extra or len(set(names)) != len(names):
        raise SystemExit(f"mutation table does not match the theorems: missing {missing}, extra {extra}")
    end_marker = "end PAY1"
    if src.count("\n" + end_marker) != 1:
        raise SystemExit("expected exactly one `end PAY1`")
    head = src[: src.rindex("\n" + end_marker)].rstrip("\n")

    # ---- the twin ----
    out = head.split("\n")
    out += ["", "/-! ## MUTANTS. Each must fail. The text above this line is PAY1.lean, unchanged. -/", ""]
    ranges = {}
    for name, _private, i, j in blocks:
        body = "\n".join(lines[i:j]) + "\n"
        stmt, proof = split_statement(body)
        find, repl = MUTATIONS[name]
        if stmt.count(find) != 1:
            raise SystemExit(f"{name}: the text {find!r} occurs {stmt.count(find)} times in the statement")
        stmt_m = stmt.replace(find, repl)
        stmt_m = re.sub(r"^(private )?theorem " + re.escape(name), "theorem M_" + name, stmt_m, count=1)
        if not stmt_m.startswith("theorem M_" + name):
            raise SystemExit(f"{name}: rename failed")
        mutant = (stmt_m + proof).rstrip("\n").split("\n")
        out.append(f"/-- MUTANT of {name}: `{find}` becomes `{repl}`. Same proof. Must fail. -/")
        first = len(out) + 1
        out += mutant
        ranges["M_" + name] = [first, len(out)]
        out.append("")
    out += [end_marker, ""]
    open(os.path.join(HERE, "PAY1_MUTATE.lean"), "w", encoding="utf-8").write("\n".join(out))
    json.dump({"n_theorems": len(blocks), "n_public": sum(1 for b in blocks if not b[1]),
               "n_private": sum(1 for b in blocks if b[1]),
               "first_mutant_line": min(r[0] for r in ranges.values()), "ranges": ranges},
              open(os.path.join(HERE, "pay1_lean_mutants.json"), "w"), indent=1)

    # ---- the axiom listing ----
    ax = head.split("\n") + ["", "/-! ## Axioms each theorem depends on -/", ""]
    ax += [f"#print axioms {n}" for n in names]
    ax += ["", end_marker, ""]
    open(os.path.join(HERE, "PAY1_AXIOMS.lean"), "w", encoding="utf-8").write("\n".join(ax))
    print(f"theorems {len(blocks)} (public {sum(1 for b in blocks if not b[1])}, "
          f"private helpers {sum(1 for b in blocks if b[1])}); mutants {len(ranges)}")


if __name__ == "__main__":
    sys.exit(main())

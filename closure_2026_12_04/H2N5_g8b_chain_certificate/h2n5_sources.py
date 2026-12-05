#!/usr/bin/env python3
"""H2N5 sources: read pinned files at origin/main 5c27df068b and extract declaration blocks.

A block is the declaration's docstring (the nearest preceding line that starts with "/--", if only docstring lines lie
between) through the last line before the next blank line. Used by the builder of H2N5.lean and by h2n5_audit.py.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, re, subprocess

PIN = "5c27df068b"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
H2N4_PATH = "closure_2026_12_04/H2N4_h2_bound_in_lean/H2N4.lean"
H2N2_PATH = "closure_2026_12_04/H2N2_h2_step2_analytic_bound/H2N2.lean"
H2N3_CHECK = "closure_2026_12_04/H2N3_h2_step2_independent_review/h2n3_check.py"
H2N4_DECLS = ["Ta_MT", "Ta_ML", "Tb_congr", "inv_smul_mat", "Tc_inv_antitone", "Td_assembly", "Td_floor",
              "Td_diag_instance"]
H2N2_DECLS = ["T1_plain", "T2_weighted"]


def pinned(path):
    return subprocess.run(["git", "-C", ROOT, "show", f"{PIN}:{path}"], check=True, capture_output=True).stdout


def block(text, name):
    lines = text.split("\n")
    pat = re.compile(r"^(theorem|lemma|noncomputable def|def) " + re.escape(name) + r"\b")
    idx = [i for i, l in enumerate(lines) if pat.match(l)]
    if len(idx) != 1:
        raise ValueError(f"{name}: {len(idx)} matches")
    i = idx[0]
    s = i
    j = i - 1
    while j >= 0 and lines[j].strip() != "" and not lines[j].startswith("/--"):
        j -= 1
    if j >= 0 and lines[j].startswith("/--"):
        s = j
    e = i
    while e + 1 < len(lines) and lines[e + 1].strip() != "":
        e += 1
    return "\n".join(lines[s:e + 1])

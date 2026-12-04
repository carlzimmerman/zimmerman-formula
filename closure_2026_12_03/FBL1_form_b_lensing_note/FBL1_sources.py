#!/usr/bin/env python3
"""FBL1 sources: every number the form B lensing note quotes, read from the cited lanes' committed RESULT.md files.

Stdlib only. Run as `python3 -I -B FBL1_sources.py` from the repository root; prints a JSON dict {fact_id: value}.
`facts(root)` returns the same dict. No value is typed in: each is read by a regex on a table row or sentence of a
committed RESULT.md (or the P9 decision file) listed in SOURCES. The audit checks those files are committed at HEAD and
unchanged on disk. Bookkeeping only; interprets nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, os, re, sys

C3 = "closure_2026_12_03/"
FBR1 = C3 + "FBR1_form_b_rows_at_p9/RESULT.md"
ISO1 = C3 + "ISO1_g11a_isolation_selection/RESULT.md"
OSK1 = C3 + "OSK1_outskirts_one_parameter/RESULT.md"
CRL1 = C3 + "CRL1_correlated_component_g11a/RESULT.md"
RTG13 = C3 + "RTG13_red_team_cluster_shear/RESULT.md"
P9 = C3 + "OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md"
SOURCES = [FBR1, ISO1, OSK1, CRL1, RTG13, P9]
NUM = r"[+-]?\d+(?:\.\d+)?"


def _clean(s):
    return s.replace("**", "").replace("*", "").strip()


def _row(text, prefix, after=None, nth=0):
    """Cells of the nth table row whose cleaned text starts with `prefix` (after the marker `after`, if given)."""
    if after is not None:
        i = text.index(after); text = text[i:]
    rows = [l for l in text.splitlines() if l.startswith("|") and " ".join(_clean(l).lstrip("| ").split()).startswith(prefix)]
    if len(rows) <= nth:
        raise KeyError(f"row {prefix!r} #{nth} not found")
    return [_clean(c) for c in rows[nth].strip().strip("|").split("|")]


def _vs(cell):
    """'+0.185 (+7.5)' or '+0.185 (7.5 s)' -> (value, sigma)."""
    m = re.match(rf"\s*({NUM})\s*\(\s*({NUM})", cell)
    if not m:
        raise ValueError(f"cannot read value (sigma) from {cell!r}")
    return float(m.group(1)), float(m.group(2))


def _one(text, pat, g=1):
    m = re.search(pat, text, re.S)
    if not m:
        raise KeyError(f"pattern not found: {pat!r}")
    return m.group(g)


def facts(root):
    R = lambda rel: open(os.path.join(root, rel), encoding="utf-8").read()
    F = {}
    groups = ("g008", "g015", "g028", "g05", "g13")

    # ---------------- FBR1: G11a at P9 with rule 6, before the A2 audit (superseded figure) and after it
    t = R(FBR1)
    for ft, lab in (("c", "canonical"), ("a", "alt")):
        cells = _row(t, f"{lab} | CENTRAL", after="## G11a in numbers")
        for g, c in zip(groups, cells[2:7]):
            v, s = _vs(c) if "(" in c else (float(c), None)
            F[f"fbr1.pre.{ft}.{g}"] = v
            if s is not None: F[f"fbr1.pre.{ft}.{g}_sig"] = s
        F[f"fbr1.pre.{ft}.chi2"] = float(cells[7])
        cells = _row(t, f"{lab} | FAVOURABLE", after="## G11a in numbers")
        F[f"fbr1.fav.{ft}.g05"], F[f"fbr1.fav.{ft}.g05_sig"] = _vs(cells[5])
        F[f"fbr1.fav.{ft}.chi2"] = float(cells[7])
        cells = _row(t, f"{lab} |", after="**G11a after the rule's own fix")
        parts = [p.strip() for p in cells[1].split(" / ")]
        F[f"fbr1.aud.{ft}.g05"], F[f"fbr1.aud.{ft}.g05_sig"] = _vs(parts[3])
        F[f"fbr1.aud.{ft}.g13"], F[f"fbr1.aud.{ft}.g13_sig"] = _vs(parts[4])
        F[f"fbr1.aud.{ft}.chi2"] = float(cells[2])
    cells = _row(t, "canonical | FAVOURABLE", after="## G11a in numbers")
    F["fbr1.fav.c.g13"], F["fbr1.fav.c.g13_sig"] = _vs(cells[6])
    cells = _row(t, "canonical | UNCORRECTED", after="## G11a in numbers")
    F["fbr1.unc.c.g05"], F["fbr1.unc.c.g05_sig"] = _vs(cells[5])
    cells = _row(t, "KRR1, truncated halo", after="## G11a in numbers")
    F["fbr1.krr.c.g05"], F["fbr1.krr.c.g05_sig"] = _vs(cells[5])
    F["fbr1.gate.pass"] = float(_one(t, r"- (\d+) PASSES: G1,"))
    F["fbr1.gate.fail"] = float(_one(t, r"- (\d+) FAILS: G0,"))

    # ---------------- ISO1: the current G11a harness (CENTRAL after), and the redshift-window amendment
    t = R(ISO1)
    for ft, marker in (("c", "**Canonical**"), ("a", "**Alt**")):
        cells = _row(t, "CENTRAL | after", after=marker)
        for g, c in zip(groups, cells[2:7]):
            v, s = _vs(c) if "(" in c else (float(c), None)
            F[f"iso1.{ft}.{g}"] = v
            if s is not None: F[f"iso1.{ft}.{g}_sig"] = s
        m = re.match(rf"({NUM}) \(p ([0-9.]+e-\d+)\)", cells[7])
        F[f"iso1.{ft}.chi2"] = float(m.group(1)); F[f"iso1.{ft}.p"] = m.group(2)
        cells = _row(t, "FAVOURABLE | after", after=marker)
        F[f"iso1.fav.{ft}.chi2"] = float(re.match(NUM, cells[7]).group(0))
    for ft, marker in (("c", "**Canonical**"), ("a", "**Alt**")):
        cells = _row(t, "FAVOURABLE | after", after=marker)
        F[f"iso1.fav.{ft}.p"] = _one(cells[7], r"\(p ([0-9.]+e-\d+)\)")
    F["iso1.n_iso"] = float(_one(t, r"W10 isolates ([0-9,]+) lenses").replace(",", ""))
    F["iso1.n_b21"] = float(_one(t, r"The isolated sample holds ([0-9,]+) galaxies").replace(",", ""))
    F["iso1.window_shift_max"] = float(_one(t, r"the window moves the shortfall by at most (" + NUM + r") dex"))

    # ---------------- OSK1: one multiplier m on the cold dark energy outside R_3 (POST HOC)
    t = R(OSK1)
    cells = _row(t, "Step 1, G11a fit")
    for ft, c in (("c", cells[1]), ("a", cells[2])):
        m = re.search(rf"m-hat ({NUM}) \((?:1 sigma )?({NUM})-({NUM})\), chi\^2 ({NUM}) / 48, p ([0-9e.-]+)", c)
        F[f"osk1.{ft}.mhat"], F[f"osk1.{ft}.mlo"], F[f"osk1.{ft}.mhi"] = float(m.group(1)), float(m.group(2)), float(m.group(3))
        F[f"osk1.{ft}.chi2"] = float(m.group(4)); F[f"osk1.{ft}.p"] = m.group(5)
    for ft, lab in (("c", "canonical, m-hat"), ("a", "alt, m-hat")):
        cells = _row(t, lab, after="## Step 1")
        for g, c in zip(groups, cells[1:6]):
            F[f"osk1.{ft}.{g}"], F[f"osk1.{ft}.{g}_sig"] = _vs(c)
    st2 = t[t.index("## Step 2"):t.index("## Step 3")]
    def zrow(lab, mlab):
        cells = _row(st2, f"{lab} | {mlab}")
        a = [float(x) for x in re.findall(NUM, cells[2])]; b = [float(x) for x in re.findall(NUM, cells[3])]
        return a, b
    (F["osk1.z.m1.f034.h672"], F["osk1.z.m1.f034.h686"]), (F["osk1.z.m1.f0615.h672"], F["osk1.z.m1.f0615.h686"]) = zrow("canonical", "1 (ZN4)")
    for ft, lab in (("c", "canonical"), ("a", "alt")):
        (a1, a2), (b1, b2) = zrow(lab, "m-hat")
        F[f"osk1.z.{ft}.f034.h672"], F[f"osk1.z.{ft}.f034.h686"], F[f"osk1.z.{ft}.f0615.h672"], F[f"osk1.z.{ft}.f0615.h686"] = a1, a2, b1, b2
        (a1, a2), (b1, b2) = zrow(lab, "1 sigma high")
        F[f"osk1.zhi.{ft}.f034.h672"], F[f"osk1.zhi.{ft}.f0615.h672"], F[f"osk1.zhi.{ft}.f0615.h686"] = a1, b1, b2
    cells = _row(t, "Step 3, S8")
    m = re.search(rf"\(({NUM}) % TA, ({NUM}) % TB\)", cells[1]); F["osk1.budget.c.TA"], F["osk1.budget.c.TB"] = float(m.group(1)), float(m.group(2))
    m = re.search(rf"\(({NUM}) % / ({NUM}) %\)", cells[2]); F["osk1.budget.a.TA"], F["osk1.budget.a.TB"] = float(m.group(1)), float(m.group(2))
    F["osk1.t1_not_computed"] = 1.0 if "T1 **NOT COMPUTED**" in t else 0.0

    # ---------------- CRL1: form B's own correlated (two-halo) matter
    t = R(CRL1)
    for key, lab in (("U", "U (all of S)"), ("M", "M (primary)")):
        cells = _row(t, lab)
        c, a = cells[1], cells[2]
        g05, g13 = c.split(", ")[0].split(" / ")
        F[f"crl1.{key}.c.g05"], F[f"crl1.{key}.c.g05_sig"] = _vs(g05)
        F[f"crl1.{key}.c.g13"], F[f"crl1.{key}.c.g13_sig"] = _vs(g13)
        F[f"crl1.{key}.c.chi2"] = float(c.split(", ")[-1])
        g05, g13 = a.split(", ")[0].split(" / ")
        F[f"crl1.{key}.a.g05"], F[f"crl1.{key}.a.g13"] = float(g05), float(g13)
        F[f"crl1.{key}.a.chi2"] = float(a.split(", ")[-1])
    cells = _row(t, "fraction of S scanned")
    F["crl1.best.c.chi2"] = float(_one(cells[1], rf"best chi\^2 ({NUM})")); F["crl1.best.a.chi2"] = float(_one(cells[2], rf"best chi\^2 ({NUM})"))
    m = re.search(rf"({NUM})-({NUM}) times the lens's own share", t)
    F["crl1.twohalo_over_own_lo"], F["crl1.twohalo_over_own_hi"] = float(m.group(1)), float(m.group(2))
    F["crl1.g13_move_max"] = float(_one(t, rf"Adding S moves 1\.3-2\.7 Mpc by at most ({NUM}) dex"))

    # ---------------- RTG13: the cluster-shear red team
    t = R(RTG13)
    cells = _row(t, "0.034, 0.672", after="## 2. Re-run")
    F["rtg13.z0.c"] = float(cells[1].split(", ")[-1]); F["rtg13.z0.a"] = float(cells[3].split(", ")[-1])
    for ft, lab in (("c", "canonical"), ("a", "alt")):
        cells = _row(t, f"{lab} |", after="## 4. Combined miss")
        sg = [float(x) for x in re.findall(NUM, cells[3])]; ss = [float(x) for x in re.findall(NUM, cells[2])]
        wg = [float(x) for x in re.findall(NUM, cells[5])]
        for i, cell in enumerate(("f034h672", "f034h686", "f0615h672", "f0615h686")):
            F[f"rtg13.shiftgen.{ft}.{cell}"] = sg[i]; F[f"rtg13.shiftstr.{ft}.{cell}"] = ss[i]; F[f"rtg13.widengen.{ft}.{cell}"] = wg[i]
        F[f"rtg13.word.{ft}"] = cells[6]
    F["rtg13.widengen.c.f0615h686_exact"] = float(_one(t, rf"h 0\.686 sits at \+2\.00 \(canonical, ({NUM})\)"))
    m = re.search(rf"stays over the line by ({NUM}) to ({NUM}) in Z", t)
    F["rtg13.widen_margin_lo"], F["rtg13.widen_margin_hi"] = float(m.group(1)), float(m.group(2))
    F["rtg13.ota1_alt_agree"] = float(_one(t, rf"Canonical and alt agree in Z to ({NUM})"))
    m = re.search(rf"({NUM}) / ({NUM}) times the stated sizes in the\s+headline cell, ({NUM}) to ({NUM}) / ({NUM}) to ({NUM}) in the easiest cell", t)
    F["rtg13.scale.shift.head"], F["rtg13.scale.widen.head"] = float(m.group(1)), float(m.group(2))
    F["rtg13.scale.shift.easy_lo"], F["rtg13.scale.shift.easy_hi"] = float(m.group(3)), float(m.group(4))
    F["rtg13.scale.widen.easy_lo"], F["rtg13.scale.widen.easy_hi"] = float(m.group(5)), float(m.group(6))

    # ---------------- each lane's criteria and result commits on origin/main (git log, the ledger's own definition)
    import subprocess
    for lid, rel in (("FBR1", FBR1), ("ISO1", ISO1), ("OSK1", OSK1), ("CRL1", CRL1), ("RTG13", RTG13)):
        d = os.path.dirname(rel)
        for kind, fn in (("crit", "FROZEN_CRITERIA.md"), ("res", "RESULT.md")):
            out = subprocess.run(["git", "-C", root, "log", "origin/main", "--diff-filter=A", "--format=%h", "--", f"{d}/{fn}"],
                                 capture_output=True, text=True).stdout.split()
            F[f"lane.{lid}.{kind}"] = out[-1][:10] if out else "none"
        out = subprocess.run(["git", "-C", root, "log", "HEAD", "--diff-filter=A", "--format=%h", "--", f"{d}/FROZEN_CRITERIA.md"],
                             capture_output=True, text=True).stdout.split()
        F[f"lane.{lid}.crit_local"] = out[-1][:10] if out else "none"
    for key, rel in (("lane.FBR1.a2", C3 + "FBR1_form_b_rows_at_p9/AMENDMENT_A2_G11A_AUDIT.md"), ("lane.ISO1.a1", C3 + "ISO1_g11a_isolation_selection/AMENDMENT_A1_WINDOW.md")):
        for ref, suf in (("origin/main", ""), ("HEAD", "_local")):
            out = subprocess.run(["git", "-C", root, "log", ref, "--diff-filter=A", "--format=%h", "--", rel], capture_output=True, text=True).stdout.split()
            F[key + suf] = out[-1][:10] if out else "none"

    # ---------------- P9 (context)
    t = R(P9)
    F["p9.muK_exp"] = float(_one(t, r"mu_K = 1e(\d+) per Mpc"))
    return F


if __name__ == "__main__":
    root = os.getcwd()
    print(json.dumps(facts(root), indent=1, sort_keys=True))

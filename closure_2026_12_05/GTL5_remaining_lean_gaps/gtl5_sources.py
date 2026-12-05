#!/usr/bin/env python3
"""GTL5: read every number, frozen line and word this lane uses; write gtl5_facts.json.

Each fact: id, value (a decimal string or a word), unit, footing, path, line, excerpt (a verbatim substring of that
line, at most 20 words, containing the value string), and the file's sha256. Record files are read at the pin
(`git show <pin>:<path>`); the outputs of this lane's own re-run of RGK1's frozen script (item 2) are read from this
folder and carry their sha256 at the time of reading (the audit re-checks it).
For rb2.json facts the script also checks the block: the fact line lies under the named object's "name" line, with no
other "name" between, inside the named footing's block.

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_sources.py      # writes gtl5_facts.json; exit 0 iff every fact checks
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import subprocess
import sys

PIN = "16c4c513617bf6edf68961d8c529e1cccdecbcfe"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
LANE = os.path.relpath(HERE, ROOT)

P = {
    "TAB": "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md",
    "F6": "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
    "RB2C": "closure_2026_11_09/RB2_form_b_hosted_rows/FROZEN_CRITERIA.md",
    "RB2O": "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.out",
    "RB2J": "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json",
    "RB2PY": "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py",
    "HIWC": "closure_2026_11_19/HIW1_udg_hi_width_red_team/FROZEN_CRITERIA.md",
    "HIWO": "closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1.out",
    "CDTR": "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/RESULT.md",
    "CDTO": "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/cdt1.out",
    "RGKC": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/FROZEN_CRITERIA.md",
    "RGKO": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_one1.out",
    "RGKA1": "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/AMENDMENT_A1.md",
    "SC": "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md",
}
# this lane's own run outputs (item 2), read from the working tree in this folder
RUN = {
    "RUNO": LANE + "/work/rgk1_one1.out",   # DEPARTURES D2
}

B, C, A = "both", "canonical", "alt"
# (id, value, unit, footing, file key, line, excerpt)
F = [
    # ---------------- item 1: row 36
    ("word.r36", "FAILS", "word", B, "TAB", 86, "| R36 | DF2, DF4, NGC 147, IC 1613 (row 36) | both | FAILS |"),
    ("line.rb2.low.dsph", "0", "dex", B, "RB2C", 83, "dSphs: Delta_iso,i + 2 s_i < 0, with s_i = sqrt(sd_i^2 + (0.15 k_i)^2)"),
    ("line.rb2.ups", "0.15", "dex", B, "RB2C", 83, "(0.15 k_i)^2), 0.15 dex being X1's Upsilon_V prior and"),
    ("line.rb2.ups.code", "0.15", "dex", B, "RB2PY", 48, "UPS_PRIOR = 0.15"),
    ("line.rb2.low.df", "0", "dex", B, "RB2C", 86, "DF2 / DF4: E_iso + 2 e < 0, e by U1's rule."),
    ("line.rb2.reach", "0", "dex", B, "RB2C", 89, "**TIDES CAN REACH** if at the strong edge B's residual + 2 (its uncertainty) >= 0;"),
    ("line.rb2.notreach", "TIDES CANNOT REACH", "rule", B, "RB2C", 90, "**TIDES CANNOT REACH** otherwise."),
    ("rb2.out.c.lows", "TIDES CANNOT REACH", "word", C, "RB2O", 27, "NGC 147 (M31 dE) TIDES CANNOT REACH; IC 1613 (LG field) TIDES CANNOT REACH"),
    ("rb2.out.a.lows", "TIDES CANNOT REACH", "word", A, "RB2O", 46, "NGC 147 (M31 dE) TIDES CANNOT REACH; IC 1613 (LG field) TIDES CANNOT REACH"),
    # DF2 / DF4 (the same rb2.out lines GTL4 used)
    ("rb2.c.df2.E", "-0.743", "dex", C, "RB2O", 25, "DF2: E_iso -0.743 dex"),
    ("rb2.c.df2.EB", "-0.743", "dex", C, "RB2O", 25, "E_B -0.743 (sigma_pred 19.99; r_J/r12 3.48, d_proj 79.3 kpc)"),
    ("rb2.c.df2.e", "0.235", "dex", C, "RB2O", 25, "e 0.235 dex; LOW True; TIDES CANNOT REACH"),
    ("rb2.c.df4.E", "-0.943", "dex", C, "RB2O", 26, "DF4: E_iso -0.943 dex"),
    ("rb2.c.df4.EB", "-0.943", "dex", C, "RB2O", 26, "E_B -0.943 (sigma_pred 18.65; r_J/r12 8.67, d_proj 165.3 kpc)"),
    ("rb2.c.df4.e", "0.345", "dex", C, "RB2O", 26, "e 0.345 dex; LOW True; TIDES CANNOT REACH"),
    ("rb2.a.df2.E", "-0.781", "dex", A, "RB2O", 44, "DF2: E_iso -0.781 dex"),
    ("rb2.a.df2.EB", "-0.781", "dex", A, "RB2O", 44, "E_B -0.781 (sigma_pred 20.89; r_J/r12 3.49, d_proj 79.3 kpc)"),
    ("rb2.a.df2.e", "0.235", "dex", A, "RB2O", 44, "e 0.235 dex; LOW True; TIDES CANNOT REACH"),
    ("rb2.a.df4.E", "-0.981", "dex", A, "RB2O", 45, "DF4: E_iso -0.981 dex"),
    ("rb2.a.df4.EB", "-0.981", "dex", A, "RB2O", 45, "E_B -0.981 (sigma_pred 19.49; r_J/r12 8.68, d_proj 165.3 kpc)"),
    ("rb2.a.df4.e", "0.345", "dex", A, "RB2O", 45, "e 0.345 dex; LOW True; TIDES CANNOT REACH"),
]

# NGC 147 and IC 1613 per footing, from rb2.json's per-system rows: (footing, object, name line, {key: (line, value)})
RB2J_ROWS = [
    (C, "NGC 147", 3326, {"rJs": (3341, "5.098400495829295"), "D.iso": (3344, "-0.5595745921781189"),
                          "D.strong": (3347, "-0.5595745921781189"), "sd.iso": (3350, "0.05705191180304361"),
                          "k": (3358, "0.6281382124145862"), "s": (3359, "0.11014747819640985"),
                          "s.strong": (3362, "0.11014747819640985")}),
    (C, "IC 1613", 3587, {"rJs": (3602, "null"), "D.iso": (3605, "-0.5367057646834152"),
                          "D.strong": (3608, "-0.5367057646834152"), "sd.iso": (3611, "0.07750183048068869"),
                          "k": (3619, "0.549400890861862"), "s": (3620, "0.11312808604698073"),
                          "s.strong": (3623, "0.11312808604698073")}),
    (A, "NGC 147", 8081, {"rJs": (8096, "5.334357174519344"), "D.iso": (8099, "-0.5903887327329866"),
                          "D.strong": (8102, "-0.5903887327329866"), "sd.iso": (8105, "0.05678587871326627"),
                          "k": (8113, "0.6172272342704066"), "s": (8114, "0.10861145815498673"),
                          "s.strong": (8117, "0.10861145815498673")}),
    (A, "IC 1613", 8342, {"rJs": (8357, "null"), "D.iso": (8360, "-0.5772944376938572"),
                          "D.strong": (8363, "-0.5772944376938572"), "sd.iso": (8366, "0.0755292812407737"),
                          "k": (8374, "0.5449755002318035"), "s": (8375, "0.111297502134766"),
                          "s.strong": (8378, "0.111297502134766")}),
]
JKEY = {"rJs": '"strong": ', "D.iso": '"iso": ', "D.strong": '"strong": ', "sd.iso": '"iso": ', "k": '"k_i": ',
        "s": '"s_i": ', "s.strong": '"s_strong": '}
FOOT_BLOCK = {C: (7, 4759), A: (4760, 9540)}
SHORT = {"NGC 147": "n147", "IC 1613": "ic1613"}
for ft, obj, nl, kv in RB2J_ROWS:
    for k, (ln, v) in kv.items():
        F.append(("rb2j.%s.%s.%s" % (ft[0], SHORT[obj], k), v, "dex" if k != "rJs" else "ratio", ft, "RB2J", ln,
                  JKEY[k] + v, {"name_line": nl, "name": obj}))

F += [
    # ---------------- item 3: G10c, the HUD sub-claim (HIW1)
    ("word.g10c", "FAILS", "word", B, "TAB", 56, "| G10c | low-surface-brightness discs: AGC 114905, Malin 1, and 105 HI-rich UDGs (HUDs) | both | FAILS |"),
    ("tab.hud", "-0.65", "dex", C, "TAB", 56, "AGC 114905 sits -0.73 dex below form B and the HUDs -0.65 (canonical; alt in CDT1's output)"),
    ("line.hiw1.explained", "-0.10", "dex", B, "HIWC", 56, "on the central chain, the upper end of the 95 % interval is >= -0.10 for H AND for F."),
    ("line.hiw1.stands", "-0.10", "dex", B, "HIWC", 58, "95 % interval is still < -0.10 for H AND for F."),
    ("line.hiw1.noverdict", "NO VERDICT", "rule", B, "HIWC", 59, "- NO VERDICT: anything else (including H and F disagreeing)."),
    ("line.hiw1.footings", "form B alt (reported)", "rule", B, "HIWC", 13, "- Laws: form B canonical (word), form B alt (reported)"),
    ("hiw1.c.central.h.med", "-0.647", "dex", C, "HIWO", 10, "form B canonical   HUD -0.647 [-0.732, -0.517] (n 105)"),
    ("hiw1.c.central.h.hi", "-0.517", "dex", C, "HIWO", 10, "form B canonical   HUD -0.647 [-0.732, -0.517] (n 105)"),
    ("hiw1.c.central.f.hi", "-0.216", "dex", C, "HIWO", 10, "FRIDA -0.395 [-0.650, -0.216] (n 9)"),
    ("hiw1.a.central.h.med", "-0.686", "dex", A, "HIWO", 11, "form B alt         HUD -0.686 [-0.769, -0.556] (n 105)"),
    ("hiw1.a.central.h.hi", "-0.556", "dex", A, "HIWO", 11, "form B alt         HUD -0.686 [-0.769, -0.556] (n 105)"),
    ("hiw1.a.central.f.hi", "-0.254", "dex", A, "HIWO", 11, "FRIDA -0.433 [-0.690, -0.254] (n 9)"),
    ("hiw1.c.corner.h.hi", "-0.303", "dex", C, "HIWO", 36, "corner form B canonical   HUD -0.419 [-0.530, -0.303] (n 105)"),
    ("hiw1.c.corner.f.hi", "-0.038", "dex", C, "HIWO", 36, "FRIDA -0.213 [-0.492, -0.038] (n 9)"),
    ("hiw1.a.corner.h.hi", "-0.341", "dex", A, "HIWO", 37, "corner form B alt         HUD -0.458 [-0.567, -0.341] (n 105)"),
    ("hiw1.a.corner.f.hi", "-0.076", "dex", A, "HIWO", 37, "FRIDA -0.251 [-0.530, -0.076] (n 9)"),
    ("hiw1.c.word", "NO VERDICT", "word", C, "HIWO", 42, "WORD [canonical]: NO VERDICT  (no single flip)"),
    ("hiw1.a.word", "NO VERDICT", "word", A, "HIWO", 43, "WORD [alt]: NO VERDICT  (no single flip)"),
    ("cdt1.c.hud105", "-0.647", "dex", C, "CDTO", 6, "HUD (105, HIW1 central)              +0.190   -0.647"),
    ("cdt1.a.hud105", "-0.686", "dex", A, "CDTO", 30, "HUD (105, HIW1 central)              +0.190   -0.686"),
    ("cdtr.hud105", "-0.65", "dex", C, "CDTR", 23, "| HUD (105) | +0.19 | -0.65 |"),
    # ---------------- item 2: G11b row 13 (RGK1, ONE1 chain)
    ("word.g11b", "NOT DECIDED", "word", B, "TAB", 60, "| G11b | KiDS stacks with rule 6 (scorecard rows 12, 13) | both | NOT DECIDED |"),
    ("f6.row13", "NO POWER", "word", B, "F6", 206, "| 13, KiDS host-free lenses | NOT GRADED FOR THIS FORM | NO POWER |"),
    ("line.rgk1.ka", "NO VERDICT", "rule", B, "RGKC", 88, "## 6. Known answers (all must pass; else that row's label is NO VERDICT and no word is printed)"),
    ("rgk1.c.kan.out", "62", "count", C, "RGKO", 7, "KA-N [canonical]: 62 of 300 outside the frozen line"),
    ("rgk1.a.notcompleted", "NOT COMPLETED", "word", A, "RGKO", 9, "[alt] FROZEN READING of row 13: NOT COMPLETED"),
    ("rgk1.a1.budget", "compute budget", "rule", A, "RGKA1", 24, "stopped after the canonical footing's R_3 brackets (compute budget); alt was not reached in the frozen run"),
]


def sha(b):
    return hashlib.sha256(b).hexdigest()


def git_show(path):
    return subprocess.check_output(["git", "show", "%s:%s" % (PIN, path)], cwd=ROOT)


def main(run_facts):
    cache, errs, out = {}, [], []
    for rec in F + run_facts:
        fid, val, unit, ft, key, ln, exc = rec[:7]
        extra = rec[7] if len(rec) > 7 else None
        if key in RUN:
            path = RUN[key]
            if key not in cache:
                cache[key] = open(os.path.join(ROOT, path), "rb").read()
            where = "working tree (this lane's run)"
        else:
            path = P[key]
            if key not in cache:
                cache[key] = git_show(path)
            where = "pin " + PIN[:10]
        b = cache[key]
        lines = b.decode("utf-8").split("\n")
        line = lines[ln - 1].replace("−", "-")
        if exc not in line:
            errs.append("%s: excerpt not in %s:%d" % (fid, path, ln))
        if val not in exc:
            errs.append("%s: value %r not in excerpt" % (fid, val))
        if len(exc.split()) > 20:
            errs.append("%s: excerpt over 20 words" % fid)
        if extra:
            nl = extra["name_line"]
            if ('"name": "%s"' % extra["name"]) not in lines[nl - 1]:
                errs.append("%s: name line %d is not %s" % (fid, nl, extra["name"]))
            if any('"name":' in lines[i - 1] for i in range(nl + 1, ln)):
                errs.append("%s: another name between %d and %d" % (fid, nl, ln))
            lo, hi = FOOT_BLOCK[ft]
            if not (lo <= nl <= hi and lo <= ln <= hi):
                errs.append("%s: outside the %s block" % (fid, ft))
            if '"footings"' not in lines[5] or '"canonical"' not in lines[6] or '"alt"' not in lines[4759]:
                errs.append("rb2.json footing block markers moved")
        out.append(dict(id=fid, value=val, unit=unit, footing=ft, path=path, line=ln, excerpt=exc,
                        sha256=sha(b), read_at=where))
    return out, errs


if __name__ == "__main__":
    run_facts = []
    rf = os.path.join(HERE, "gtl5_run_facts.json")
    if os.path.exists(rf):
        run_facts = [tuple(x) for x in json.load(open(rf))]
    facts, errs = main(run_facts)
    json.dump(dict(pin=PIN, lane="GTL5", n=len(facts), facts=facts,
                   note="A certificate checks the step from the quoted numbers to the word; not the numbers."),
              open(os.path.join(HERE, "gtl5_facts.json"), "w"), indent=1)
    for e in errs:
        print("ERROR", e)
    print("%d facts, %d errors -> %s" % (len(facts), len(errs), "SOURCES PASS" if not errs else "SOURCES FAIL"))
    sys.exit(1 if errs else 0)

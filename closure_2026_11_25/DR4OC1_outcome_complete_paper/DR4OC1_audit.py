#!/usr/bin/env python3
"""DR4OC1 audit: every quoted number and phrase of the note is checked against the committed file it comes from.

Each entry is (fragment that must be in the TeX, file, literal that must be in that file). Files are compared after
removing markdown asterisks and collapsing whitespace. Also: the PDF is newer than the TeX; no home path in the TeX.
  python3 DR4OC1_audit.py            audit (exit 1 on any failure)
  python3 DR4OC1_audit.py --mutate   twin: every file literal altered by one character; every entry must fail
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import re, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TEX = HERE / "DR4OC1_outcome_complete_registration_2026.tex"
PDF = HERE / "DR4OC1_outcome_complete_registration_2026.pdf"
BR = "closure_2026_11_25/DR4BR1_outcome_branch_registry/"
CON = BR + "dr4br1_console.txt"
A3 = BR + "AMENDMENT_A3.md"
RUN1 = BR + "dr4br1_run1.out"
PRE = "prep_2026/gaia_dr4_prep/"
PREREG = PRE + "PREREGISTRATION_DR4.md"
SEAL = PRE + "OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md"
FALL = PRE + "OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md"
MWB1 = "closure_2026_11_24/MWB1_milky_way_dr4_scorer/"
V11 = "closure_2026_11_24/DR4REC1_v1_1_fallback_note/DR4REC1_v1_1.zenodo.json"
V10 = "closure_2026_11_15/DR4REC1_gaia_dr4_predata_record/DR4REC1_gaia_dr4_predata_record_2026.zenodo.json"

E = [
    # companions and dates
    ("10.5281/zenodo.24248715", V10, '"doi": "10.5281/zenodo.24248715"'),
    ("10.5281/zenodo.24517096", V11, '"doi": "10.5281/zenodo.24517096"'),
    ("22 amendments", PRE + "AMENDMENT22_HASH.txt", "22"),
    # the chain (Amendment 14)
    ("ceiling of 1.0725", PREREG, "1.000 ≤ γ_v ≤ 1.0725 (canonical) / 1.0900 (alt)"),
    ("falsification line of 1.157 / 1.174", PREREG, "| ≥ 1.157 (≥ 1.174) |"),
    ("bins of 2, 3, 5, 7, 10, 15, 20, 30 kAU", PREREG, "s_proj = [2, 3, 5, 7, 10, 15, 20, 30] kAU"),
    ("$+0.0020$ in the 2--3 kAU", CON, "2-3: +0.0020"),
    ("rising to $+0.0599$ at 20--30 kAU", CON, "20-30: +0.0599"),
    # the bare law
    ("canonical $+0.0191$ at", CON, "2-3: +0.0191"),
    ("$+0.0482$ at 3--5 kAU", CON, "3-5: +0.0482"),
    ("rising to $+0.1498$ at 20--30 kAU", CON, "20-30: +0.1498"),
    ("$\\hat\\gamma = 1.1925$ (canonical)", CON, "[canonical] L_qumond_mono   : gamma-hat 1.1925"),
    ("and $1.2375$ (alt)", CON, "[alt] L_qumond_mono   : gamma-hat 1.2375"),
    ("1.1875--1.1950 / 1.2375--1.2425", A3, "1.1875-1.1950 canonical, 1.2375-1.2425 alt"),
    ("systematics of about $0.005$", A3, "at N 288, m 12 gamma-hat is 1.1950 / 1.2425"),
    ("systematics of about $0.005$", A3, "moves the canonical gamma-hat to 1.1875"),
    ("the Galactic field converted from observed to Newtonian", BR + "AMENDMENT_A1.md", "It is an observed field."),
    # the rule
    ("(at most 0.05, the reach", A3, "|c| <= 0.05"),
    ("The chain is named if it beats both others", BR + "DR4BR1.lean", "if condS cN cS cL then Branch.BS"),
    # power at N 8000 (canonical)
    ("named BL in 172 of 200 draws", CON, "[canonical] N 8000: synthetic 'L' -> named L: 172"),
    ("from Newton, BN in 50", CON, "[canonical] N 8000: synthetic 'N' -> named N: 50"),
    ("from the chain at its floor,\nBS in 20", CON, "[canonical] N 8000: synthetic 'S' -> named None: 180, S: 20"),
    ("$\\Delta\\chi^2$ = 42.8", CON, "[canonical] power at N 8000 (offsets fitted): noise-free chi^2 separations N_vs_Sfloor 5.4, N_vs_L 42.8, Sfloor_vs_L 15.8"),
    ("Newton is named BN in 177", CON, "[canonical] N 30000: synthetic 'N' -> named N: 177"),
    ("the chain's floor BS in 179 of 200", CON, "[canonical] N 30000: synthetic 'S' -> named None: 21, S: 179"),
    ("half the bare law's\namplitude is named BS in 179 of 200", CON, "[canonical] N 30000: synthetic 'half bare law' -> named L: 1, None: 20, S: 179"),
    ("at most 0.61 at 8,000 pairs", CON, "[canonical] N 8000: mass split L per-bin z (low - high) +0.33, +0.61"),
    ("1.19 at 30,000 (canonical)", CON, "[canonical] N 30000: mass split L per-bin z (low - high) +0.64, +1.19"),
    # against interest
    ("about 0.011 above the top of Arm A's registered band (1.1814 / 1.2267)", A3, "about 0.011 above Arm A's registered band top on both footings (1.1814 / 1.2267)"),
    ("guard edge 1.23", PREREG, "no-verdict edge 1.23"),
    ("Cassini bound by a factor of 4--5", PREREG, "AQUAL-EFE fails the Cassini quadrupole gate by 4–5×"),
    ("which gave the bare law 1.1050 / 1.1200", RUN1, "[canonical] bare law: gamma-hat 1.1050"),
    ("which gave the bare law 1.1050 / 1.1200", RUN1, "[alt] bare law: gamma-hat 1.1200"),
    ("the lane's Lean\ncertificate exhibits the overlap", BR + "DR4BR1.lean", "theorem a1_overlap"),
    # Milky Way
    ("form B\n178.1, NFW 166.5 km/s", "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/PREDICTIONS.md", "| P5_V60 | 178.1 (173.9–182.1)"),
    ("form B\n178.1, NFW 166.5 km/s", "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/PREDICTIONS.md", "166.5 (163.6–170.5)"),
    ("about 2.5 km/s at 60 kpc", "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/PREDICTIONS.md", "| P5_V60 | +0.0038 | NOT SEP / NOT SEP | +11.6 | 2.53 / 2.46 |"),
    ("$Z=-3.63$ / $-3.90$", SEAL, "Z -3.63 / -3.90"),
    ("up to 3.44\\% in the circular speed at 60 kpc", MWB1 + "mwb1_selftest.out", "C7 info canonical r   60 kpc: dipole dV/V -3.44%"),
    ("(lane CFG553, sealed 2026-10-10)", SEAL, "sealed\n2026-10-10"),
    # fallback
    ("the wide-binary label on each footing is UNDECIDED", FALL, "is **UNDECIDED** on each footing"),
]


def norm(s):
    return re.sub(r"\s+", " ", s.replace("*", "")).strip()


def main():
    mut = "--mutate" in sys.argv
    tex = norm(TEX.read_text(encoding="utf-8"))
    fails = 0
    for frag, path, lit in E:
        body = norm((ROOT / path).read_text(encoding="utf-8"))
        L = norm(lit)
        if mut:
            L = L[:-1] + ("X" if L[-1] != "X" else "Y")
        ok_t, ok_f = norm(frag) in tex, L in body
        if not (ok_t and ok_f):
            fails += 1
            if not mut:
                print(f"FAIL  tex:{ok_t} file:{ok_f}  {frag[:60]!r}  <- {path}")
    extra = 0
    if not mut:
        if not PDF.exists() or PDF.stat().st_mtime < TEX.stat().st_mtime:
            print("FAIL  the PDF is missing or older than the TeX"); extra += 1
        home = str(Path.home())
        if "/Users/" in TEX.read_text(encoding="utf-8") or home in TEX.read_text(encoding="utf-8"):
            print("FAIL  a home path is in the TeX"); extra += 1
    n = len(E)
    if mut:
        print(f"MUTATE: {fails} of {n} entries fail (all must)"); sys.exit(1 if fails == n else 0)
    print(f"AUDIT: {n - fails} of {n} entries pass; extra checks failed: {extra}")
    sys.exit(0 if fails == 0 and extra == 0 else 1)


if __name__ == "__main__":
    main()

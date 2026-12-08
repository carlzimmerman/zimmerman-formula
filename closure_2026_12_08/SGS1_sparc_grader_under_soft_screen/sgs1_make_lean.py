#!/usr/bin/env python3
"""SGS1: writes SGS1.lean and SGS1_MUTATE.lean from sgs1_stage2.json (the graded run, run once).
Usage: python3 -I -B sgs1_make_lean.py
Naturals only. rms x 1e6 rounded up (claims are 'at or under the line'); TSS1's stored chi2 and Cassini ratios x 1e3
rounded up; pooled gamma x 1e6 rounded down for the band's lower edge and up for its upper edge.
The mutant flips the canonical window claim and must not check."""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, "sgs1_stage2.json")))
assert J["mode"] == "stage2"
LINE = 66000                                   # 0.0660 dex x 1e6 (PD1 P2's line, gate G10a)
CHI = 14067                                    # floor(14.0671 x 1e3): TSS1's bin line, p >= 0.05 with 7 bins
BAND = {"canonical": (1161400, 1181400), "alt": (1191700, 1226700)}     # Arm A's band as TSS1_CRITERIA.md prints it, x 1e6
RD = ("T_A", "T_P", "T_x3", "T_x10")
up = lambda v, s: int(math.ceil(v * s)); dn = lambda v, s: int(math.floor(v * s))
def lst(v): return "[" + ", ".join(str(int(x)) for x in v) + "]"
def body(mut):
    o = ["-- SGS1: SPARC's own grader (PD1 P2, gate G10a, line 0.0660 dex) with the law's extra field times the soft tidal screen.",
         "-- Written by sgs1_make_lean.py from sgs1_stage2.json. rms x 1e6 rounded up. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.",
         "-- The screen is a field-zeroing template with a fitted T* and a chosen n; it is not derived from an action."]
    for f in ("canonical", "alt"):
        F = J["footings"][f]; W = [p for p in F["points"] if p["window"]]; IB = [p for p in W if p["in_band"]]
        o += [f"-- [{f}] graded word, n = 1/2: the window points of TSS1's map (bins fit, Cassini on Hees's line, planets), in order of T*"]
        for rd in RD:
            v = [up(p["readings"][rd]["rms"], 1e6) for p in W]
            flip = mut and f == "canonical" and rd == "T_A"
            o += [f"def window_{rd}_{f} : List Nat := {lst(v)}",
                  f"theorem window_holds_{rd}_{f} : window_{rd}_{f}.all (fun x => decide ({'%d < x' % LINE if flip else 'x ≤ %d' % LINE})) = true := by decide"]
        o += [f"def windowRefit_{f} : List Nat := {lst([up(p['readings']['T_A']['refit_rms'], 1e6) for p in W])}",
              f"theorem window_holds_refit_{f} : windowRefit_{f}.all (fun x => decide (x ≤ {LINE})) = true := by decide",
              f"-- [{f}] the window points inside Arm A's band on TSS1's four-population pooled estimator: SPARC rms (T_A) and gamma x 1e6",
              f"def inBandRms_{f} : List Nat := {lst([up(p['readings']['T_A']['rms'], 1e6) for p in IB])}",
              f"def inBandGammaDn_{f} : List Nat := {lst([dn(p['tss1']['gamma'], 1e6) for p in IB])}",
              f"def inBandGammaUp_{f} : List Nat := {lst([up(p['tss1']['gamma'], 1e6) for p in IB])}",
              f"theorem in_band_points_exist_{f} : decide (0 < inBandRms_{f}.length) = true := by decide",
              f"theorem all_lines_and_the_band_meet_{f} : inBandRms_{f}.all (fun x => decide (x ≤ {LINE})) = true ∧ "
              f"inBandGammaDn_{f}.all (fun x => decide ({BAND[f][0]} ≤ x)) = true ∧ inBandGammaUp_{f}.all (fun x => decide (x ≤ {BAND[f][1]})) = true := by decide"]
        # information rows, n = 1: the rows of TSS1's map that meet its bins line, Park's Cassini line, the planets and the band
        N1 = [p for p in F["information"] if p["n"] == 1.0 and p["tss1"]["bins_ok"] and p["tss1"]["park_ok"] and p["tss1"]["pl_ok"] and p["tss1"]["in_band"]]
        o += [f"-- [{f}] INFORMATION (not in the graded word), n = 1: rows of TSS1's map with bins p >= 0.05, Park's line met, planets met, gamma in band",
              f"-- T* of these rows: {', '.join('%.4e' % p['Tstar'] for p in N1)}",
              f"def n1Rms_{f} : List Nat := {lst([max(up(p['readings'][rd]['rms'], 1e6) for rd in RD) for p in N1])}",
              f"def n1Chi2_{f} : List Nat := {lst([up(p['tss1']['chi2'], 1e3) for p in N1])}",
              f"def n1Park_{f} : List Nat := {lst([up(p['tss1']['park'], 1e3) for p in N1])}",
              f"def n1GammaDn_{f} : List Nat := {lst([dn(p['tss1']['gamma'], 1e6) for p in N1])}",
              f"def n1GammaUp_{f} : List Nat := {lst([up(p['tss1']['gamma'], 1e6) for p in N1])}",
              f"theorem n1_rows_exist_{f} : decide (0 < n1Rms_{f}.length) = true := by decide",
              f"theorem n1_sparc_holds_on_every_tide_reading_{f} : n1Rms_{f}.all (fun x => decide (x ≤ {LINE})) = true := by decide",
              f"theorem n1_bins_within_line_{f} : n1Chi2_{f}.all (fun x => decide (x ≤ {CHI})) = true := by decide",
              f"theorem n1_park_line_met_{f} : n1Park_{f}.all (fun x => decide (x ≤ 1000)) = true := by decide",
              f"theorem n1_gamma_in_band_{f} : n1GammaDn_{f}.all (fun x => decide ({BAND[f][0]} ≤ x)) = true ∧ n1GammaUp_{f}.all (fun x => decide (x ≤ {BAND[f][1]})) = true := by decide"]
    return "\n".join(o) + "\n"
open(os.path.join(HERE, "SGS1.lean"), "w").write(body(False))
open(os.path.join(HERE, "SGS1_MUTATE.lean"), "w").write(body(True))
print("wrote SGS1.lean and SGS1_MUTATE.lean (mutant: the canonical window claim on T_A flipped)")

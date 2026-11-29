"""JCL1 check: re-read every number and word the joint closure statement quotes from the lane files.

Run from the repo root or anywhere:
    nice -n 19 python3 -I -B jcl1_check.py            -> jcl1_check.out / .json
    nice -n 19 python3 -I -B jcl1_check.py --mutate   -> jcl1_check_MUTATE.out / .json  (two quoted numbers altered; must FAIL)

Reads only. Computes nothing new. Scratch, untracked.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
C28 = REPO / "closure_2026_11_28"
MUTATE = "--mutate" in sys.argv
STEM = "jcl1_check_MUTATE" if MUTATE else "jcl1_check"

ROWS = []
FLOAT = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def add(nid, what, ok, got, want):
    ROWS.append({"id": nid, "what": what, "pass": bool(ok), "got": got, "want": want})


def close(a, b, rel=2e-3):
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-300)


def text(p):
    return Path(p).read_text()


def sha_ok(nid, lane):
    d = C28 / lane
    # the hash file may list INVENTORY.md first: take the line that names the criteria file
    want = next(ln.split()[0] for ln in text(d / "FROZEN_SHA256.txt").splitlines() if "FROZEN_CRITERIA.md" in ln)
    got = hashlib.sha256((d / "FROZEN_CRITERIA.md").read_bytes()).hexdigest()
    add(nid, f"{lane}: criteria sha256 equals FROZEN_SHA256.txt", got == want, got[:12], want[:12])


def footing_ranges(path, pattern, canon_prefix, alt_prefix, carry=False):
    """min/max of group 1 of pattern per footing. carry=True: the footing is set by an earlier line."""
    out = {"canonical": [], "alt": []}
    cur = None
    for line in text(path).splitlines():
        s = line.strip()
        if s.startswith(canon_prefix):
            cur = "canonical"
        elif s.startswith(alt_prefix):
            cur = "alt"
        elif not carry:
            cur = None
        if cur is None:
            continue
        for m in re.finditer(pattern, line):
            out[cur].append(float(m.group(1)))
    return {k: (min(v), max(v), len(v)) if v else None for k, v in out.items()}


def want_range(nid, what, got, lo, hi, n=None):
    ok = got is not None and close(got[0], lo) and close(got[1], hi) and (n is None or got[2] == n)
    add(nid, what, ok, None if got is None else [got[0], got[1], got[2]], [lo, hi, n])


def has(nid, what, path, needle):
    add(nid, what, needle in text(path), needle in text(path), needle)


# ---------------------------------------------------------------- criteria hashes
LANES = ["OUT1_outlet_in_the_action", "CKC1_count_key_carrier", "FLH1_field_law_cold_part_not_gathering",
         "TCM1_tensor_cone_matched"]
if (C28 / "AEK1_aether_kinetic_law_frame" / "RESULT.md").exists():
    LANES.append("AEK1_aether_kinetic_law_frame")
for i, lane in enumerate(LANES, 1):
    sha_ok(f"N0{i}", lane)

# ---------------------------------------------------------------- OUT1
o = C28 / "OUT1_outlet_in_the_action" / "out1_numbers.out"
q_rp = 1.22e-05 if MUTATE else 1.22e-06          # MUTATE 1
r = footing_ranges(o, rf"\(a\).*? R_p ({FLOAT})", "canon ", "alt ", carry=True)
add("N10", "OUT1 (a) largest momentum share R_p, canonical", r["canonical"] and close(r["canonical"][1], q_rp), r["canonical"], q_rp)
add("N11", "OUT1 (a) largest momentum share R_p, alt", r["alt"] and close(r["alt"][1], 1.35e-06), r["alt"], 1.35e-06)
r = footing_ranges(o, rf"\(a\).*? R_E ({FLOAT})", "canon ", "alt ", carry=True)
add("N12", "OUT1 (a) largest energy share R_E, canonical", r["canonical"] and close(r["canonical"][1], 2.58e-08), r["canonical"], 2.58e-08)
add("N13", "OUT1 (a) largest energy share R_E, alt", r["alt"] and close(r["alt"][1], 2.74e-08), r["alt"], 2.74e-08)
r = footing_ranges(o, rf"b3 extra mass ({FLOAT}) M_b", "canon ", "alt ", carry=True)
want_range("N14", "OUT1 (b3) reaction on baryons as extra mass, canonical (line 0.33)", r["canonical"], 0.37, 0.43, 6)
want_range("N15", "OUT1 (b3) reaction on baryons as extra mass, alt (line 0.19)", r["alt"], 0.37, 0.43, 6)
r = footing_ranges(o, rf"dust c_s,need ({FLOAT}) km/s", "canon ", "alt ", carry=True)
want_range("N16", "OUT1 (c3') sound speed needed, canonical, km/s", r["canonical"], 533, 1621, 6)
want_range("N17", "OUT1 (c3') sound speed needed, alt, km/s", r["alt"], 576, 1756, 6)
has("N18", "OUT1 known answers pass", o, "KA1 max rel 2.23e-11 (line 2e-3): PASS; KA2 max rel 2.22e-16 (line 2e-3): PASS")
has("N19", "OUT1 zero energy flux lemma (L2)", C28 / "OUT1_outlet_in_the_action" / "out1_derive.out",
    "L2 identically zero for any F, any n.dF' (front speed), any n.dl: True")

# ---------------------------------------------------------------- CKC1
c = C28 / "CKC1_count_key_carrier" / "ckc1.out"
q_hi = 128.7 if MUTATE else 128.6                 # MUTATE 2 (0.08 % shift, tolerance 0.02 % here)
r = footing_ranges(c, rf"cost/KE ({FLOAT})", "[canonical]", "[alt]")
ok = r["canonical"] and close(r["canonical"][0], 5.653, 2e-4) and close(r["canonical"][1], q_hi, 2e-4) and r["canonical"][2] == 8
add("N20", "CKC1 U1 switch cost over infall budget, canonical", ok, r["canonical"], [5.653, q_hi, 8])
want_range("N21", "CKC1 U1 switch cost over infall budget, alt", r["alt"], 10.62, 241.5, 8)
add("N22", "CKC1 U1: cells payable", text(c).count("-> NOT PAYABLE") == 16, text(c).count("-> NOT PAYABLE"), 16)
r = footing_ranges(c, rf"delta_T2 ({FLOAT})", "[canonical]", "[alt]")
want_range("N23", "CKC1 layout tolerance delta_T2, canonical", r["canonical"], 0.0087, 0.0353, 8)
want_range("N24", "CKC1 layout tolerance delta_T2, alt", r["alt"], 0.0066, 0.0269, 8)
has("N25", "CKC1 lemma U1 and shock identity A1 hold symbolically", c, "p2/(rho2 e2) - 2/(r-1) = 0  -> HOLDS")

# ---------------------------------------------------------------- FLH1
f = C28 / "FLH1_field_law_cold_part_not_gathering" / "flh1_numbers.out"
has("N30", "FLH1 constant-mu caps (turnaround zero point), canonical", f, "[canonical] M1 mu_cap over 12 cells: R_ref r_ta 2.80-21.46")
has("N31", "FLH1 constant-mu caps (turnaround zero point), alt", f, "[alt] M1 mu_cap over 12 cells: R_ref r_ta 2.22-16.98")
has("N32", "FLH1 window gaps, canonical", f, "EMPTY, gap +8.15 dex; forest vs cells +0.78 dex (favourable zero point +0.34); BBN vs cells +6.50")
has("N33", "FLH1 window gaps, alt", f, "EMPTY, gap +8.15 dex; forest vs cells +0.89 dex (favourable zero point +0.44); BBN vs cells +6.60")
has("N34", "FLH1 M0 reference layout, canonical", f, "[canonical] GRADE M0 (dust-like): reference s_k 0.780-1.704, passes the 0.345 line in 0/12")
has("N35", "FLH1 M0 reference layout, alt", f, "[alt] GRADE M0 (dust-like): reference s_k 0.708-1.539, passes the 0.215 line in 0/12")
has("N36", "FLH1 caveat: the frozen in-lane bracket B2 PASSES (uninformative lower bound)", f, "B2 law test field (lower bound) ramp 0.056-0.167 (12/12 pass)")
has("N37", "FLH1 forest line", f, "z2|cs13 17.0")
d = C28 / "FLH1_field_law_cold_part_not_gathering" / "flh1_derive.out"
has("N38", "FLH1 L4 (frame equation homogeneous in P), 3D", d, "homogeneous linear in P: True: PASS")
has("N39", "FLH1 L1 (Jeans wavenumber is mu at Q = 1)", d, "-> mu**2 at Q = 1: PASS")

# ---------------------------------------------------------------- TCM1
t = C28 / "TCM1_tensor_cone_matched" / "tcm1_numbers.out"
has("N40", "TCM1 unmatched delay reproduces DEC1", t, "3.5092e+08 / 3.9160e+08 s (DEC1 3.509e8 / 3.916e8) -> PASS")
has("N41", "TCM1 first-order match (MT2), canonical", t, "[canonical] GW alphaB   3 Mpc: delay k2 3.290e+02 s, k3 3.595e+02 s")
has("N42", "TCM1 first-order match (MT2), alt", t, "[alt] GW alphaB   3 Mpc: delay k2 4.136e+02 s, k3 4.493e+02 s")
has("N43", "TCM1 edge demand, canonical", t, "[canonical] cells edge_demand_fixed_mass: 0.9901 - 0.9955")
has("N44", "TCM1 edge demand, alt", t, "[alt] cells edge_demand_fixed_mass: 0.9918 - 0.9963")
has("N45", "TCM1 field part to turnaround, canonical", t, "[canonical] cells field_mass_to_ta: 76.21 - 217.2")
has("N46", "TCM1 field part to turnaround, alt", t, "[alt] cells field_mass_to_ta: 84.56 - 240.3")
has("N47", "TCM1 matching identity", C28 / "TCM1_tensor_cone_matched" / "tcm1_derive.out",
    "S3_match_identity: residual 0")

# ---------------------------------------------------------------- AEK1
a = C28 / "AEK1_aether_kinetic_law_frame"
an, ad, af = a / "aek1_numbers.out", a / "aek1_derive.out", a / "aek1_front.out"
has("N50", "AEK1 kinetic terms source the law from FRW (L4 lifted)", ad, "(nonzero: the c123 term sources P, L4 lifted)")
has("N51", "AEK1 the law's own term sits at the spin-0 pole", ad, "A2_law_at_degeneracy: residual 0 -> PASS  c14_law(a = 0) = 2")
has("N52", "AEK1 frozen run: the frame's centre folds (finer grid)", af, "[b1_dx0.025] steps 439834 dt 1.59e-03; fold (|p| > design) at sigma tau = 8.624390110814534")
has("N53", "AEK1 fold before the front reaches R_k, canonical", an, "frozen b = 1 run: centre folds at 0.13-0.90 of the time the front needs")
has("N54", "AEK1 fold before the front reaches R_k, alt", an, "frozen b = 1 run: centre folds at 0.12-0.76 of the time the front needs")
has("N55", "AEK1 galaxy-side speed (POST HOC held core), canonical", an, "[canonical] galaxy line (A1 held-core run): s_gal = 184-519 km/s")
has("N56", "AEK1 galaxy-side speed (POST HOC held core), alt", an, "[alt] galaxy line (A1 held-core run): s_gal = 202-572 km/s")
has("N57", "AEK1 web-side speed, primary and strict scale", an, "s_web = 308.6 km/s; strict k 0.3: 102.9")
has("N58", "AEK1 window cells, canonical", an, "[canonical] window s_gal <= s <= s_web: cells open (of 12): primary 6, strict 0")
has("N59", "AEK1 window cells, alt", an, "[alt] window s_gal <= s <= s_web: cells open (of 12): primary 5, strict 0")
has("N60", "AEK1 energy that has left by the age, canonical (line 0.9)", an, "by the age 0.64-0.83 (line 0.9")
has("N61", "AEK1 energy that has left by the age, alt (line 0.9)", an, "by the age 0.61-0.82 (line 0.9")
has("N62", "AEK1 frame-acceleration key: smooth shape, canonical", an, "[canonical] Q4(i) smooth key (M'(0) < 0): g_c AKD1_g_c: R(3400) 3.90e+14, R(1100) 4.48e+11, ghost until z 11.6")
has("N63", "AEK1 frame-acceleration key: smooth shape, alt", an, "[alt] Q4(i) smooth key (M'(0) < 0): g_c AKD1_g_c: R(3400) 4.22e+14, R(1100) 4.86e+11, ghost until z 11.4")
has("N64", "AEK1 frame-acceleration key: flat shape, canonical", an, "W > 1 (negative inertia of u) from z = 1.53")
has("N65", "AEK1 frame-acceleration key: flat shape, alt", an, "W > 1 (negative inertia of u) from z = 1.39")
has("N66", "AEK1 cold mass if the frame stands first, canonical", an, "0.0007-0.0440 of demand vs line 0.345")
has("N67", "AEK1 cold mass if the frame stands first, alt", an, "0.0004-0.0256 of demand vs line 0.215")
has("W05", "AEK1 word", a / "RESULT.md", "| **Lane** | **EMPTY / EMPTY** |")
has("W06", "AEK1 Q2 word", a / "RESULT.md", "| Q2 law switch-on from FRW | **WINDOW (CANDIDATE) / WINDOW (CANDIDATE)** |")

# ---------------------------------------------------------------- lane words (today's lanes)
has("W01", "OUT1 word", C28 / "OUT1_outlet_in_the_action" / "RESULT.md", "| **Lane** | **NO OUTLET IN THE ACTION AS WRITTEN** | **NO OUTLET IN THE ACTION AS WRITTEN** |")
has("W02", "CKC1 word", C28 / "CKC1_count_key_carrier" / "RESULT.md", "| **Lane** | **NO CARRIER IN THE CLASS**")
has("W03", "FLH1 word", C28 / "FLH1_field_law_cold_part_not_gathering" / "RESULT.md", "| **Lane word** | **EMPTY** | **EMPTY** |")
has("W04", "TCM1 word", C28 / "TCM1_tensor_cone_matched" / "RESULT.md", "| **Lane** | **NO CONSTRUCT** |")

# ---------------------------------------------------------------- earlier lanes the statement leans on
nogo = REPO / "closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md"
has("E01", "NOGO1 assembled", nogo, "**ASSEMBLED** (CRITERIA.md items 1-4): nogo1_check.py 62 / 62 PASS")
has("E02", "NOGO1 demand to turnaround", nogo, "84-232 (canonical) / 92-255 (alt) M_b [N03]")
has("E03", "NOGO1 supply", nogo, "59.49 (canonical) / 59.50 (alt) M_b [N12]")
has("E04", "NOGO1 open-door list", nogo, "Open on the record: a cold part that does not gather into galaxies under a field law (H1), a large-radius lensing")
krr = REPO / "closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md"
has("E05", "KRR1 word", krr, "| **Form B, rule-5 truncated halo (T0, CLA2 supply S1, z 0.3, k 2 and 3)** | **STILL FAILS** | **STILL FAILS** |")
has("E06", "KRR1 central shortfall", krr, "0.68-0.77 dex at 0.5-1 Mpc (5-17 sigma)")
has("E07", "KRR1 favourable corner", krr, "0.16-0.18 dex at 0.5-1 Mpc (6.4-7.0 sigma)")
has("E08", "KRR1: the LCDM comparator and form A also fail", krr, "| LCDM comparator (unfitted Moster + Duffy halo) | FAILS | FAILS |")
mse = REPO / "closure_2026_11_24/MSE1_multistream_held_edge/RESULT.md"
has("E09", "MSE1 word and momentum share", mse, "**DOES NOT BALANCE**: 6/6 cells per footing. Streams converting at the edge supply 0.13-0.25 of the tension's momentum")
cl2 = REPO / "closure_2026_11_12/CLOSE2_par1_branch_union/RESULT.md"
has("E10", "CLOSE-2: union closed in the member sense under amendments", cl2, "| under the amendments | **CLOSED, in the member sense** | **CLOSED, in the member sense** |")
has("E11", "CLOSE-2: wave window empty on the record's own Jeans line", cl2, "The overlap is empty; no published")
has("E12", "CLOSE-2: as frozen NOT CLOSED", cl2, "| as frozen | **NOT CLOSED** (B-Ts OPEN, B-Tm-fine NO VERDICT) | **NOT CLOSED** (same) |")
smf = REPO / "closure_2026_11_10/SMF1_smooth_frame_parent/RESULT.md"
has("E13", "SMF1: a collisionless carrier fails the same gates", smf, "A **collisionless** (kinetic, multi-stream, non-wave) carrier in")
par = REPO / "closure_2026_11_10/PAR1_parent_action_spec/RESULT.md"
has("E14", "PAR1: no single-valued parent", par, "**Answer.** No parent action built from one single-valued carrier exists.")
mech = REPO / "closure_2026_11_22/FORMAL_MECHANISM_2026_11_23.md"
has("E15", "coexistence lemma searched terms", mech, "99,938 local terms (SKA1), 858 velocity-coupled (SKV1),")

has("E16", "NOGO1 door H2 closed", nogo, "Creating charge past the fold (D1) fails (SS1-SS4); dark energy to new mass is EXCLUDED BY DESI")
has("E17", "NOGO1 door H5 closed", nogo, "D2 (Gauss-neutral negative layer) fails H9: the exterior is 5-28 % of the law at 100 kpc")
has("E18", "NOGO1 door H6 bounded", nogo, "are OPEN but bounded by the fair share, so they cannot")
has("E19", "NOGO1 door H7 not droppable", nogo, "**H7 (the law's own demand).** Not droppable without changing the law")
has("E20", "NOGO1 door H11 closed by rule", nogo, "CLOSED by the owner's no-particle rule")
has("E21", "NOGO1 tidal key gap", nogo, "+3.92 (canonical) / +3.88 (alt) dex at z 3400")
has("E22", "NOGO1 scope: relativistic completion not computed", nogo, "Relativistic completion: not computed")
has("E23", "CPF1 inventory size", REPO / "closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md", "Size: 24 completions tried")
has("E24", "MSE1 energy needs an outlet", mse, "**ENERGY NEEDS AN OUTLET**")
has("E25", "handoff: registered predictions", REPO / "NEON_HANDOFF_HARDEST_QUESTIONS_2026-11-25.md", "0 of 115 registered predictions have come true (12 failed, 41 untested)")

# ---------------------------------------------------------------- report
npass = sum(r_["pass"] for r_ in ROWS)
lines = [f"JCL1 check ({'MUTATE' if MUTATE else 'main'}): {npass} / {len(ROWS)} PASS"]
for r_ in ROWS:
    lines.append(f"{'PASS' if r_['pass'] else 'FAIL'} {r_['id']} {r_['what']}" + ("" if r_["pass"] else f" | got {r_['got']} want {r_['want']}"))
if MUTATE:
    bites = (len(ROWS) - npass) >= 2
    lines.append(f"MUTATE (two quoted numbers altered): {'BITES' if bites else 'DOES NOT BITE'} ({len(ROWS) - npass} rows fail)")
(HERE / f"{STEM}.out").write_text("\n".join(lines) + "\n")
(HERE / f"{STEM}.json").write_text(json.dumps({"mutate": MUTATE, "pass": npass, "total": len(ROWS), "rows": ROWS}, indent=1, default=str))
print("\n".join(lines))

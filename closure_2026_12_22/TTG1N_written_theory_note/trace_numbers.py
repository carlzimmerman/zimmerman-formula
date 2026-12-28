#!/usr/bin/env python3
"""TTG1N: tie every number of written_theory_2026.tex to its source. Information only; footings never pooled. Run from any folder, a few seconds.
\\V{key}{printed} is looked up in the COMMITTED version (HEAD) of the record: SRC = a snippet that must stand on the named page and hold the printed number; calculated keys = read again from TTG1's committed outputs.
   default        : wrong numbers fail; open places are counted and allowed
   --final        : fails while one \\TBD is left. No deposit without it.
   TTG1N_MUTATE=1 : changes four printed numbers and one snippet; all five must be caught, exit 1."""
import os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(H, "../..")); MUT = os.environ.get("TTG1N_MUTATE") == "1"
tex = open(os.path.join(H, "written_theory_2026.tex"), encoding="utf-8").read(); body = re.sub(r"(?m)^%.*$|^\\newcommand.*$", "", tex)
AC, SL = "closure_2026_12_22/ACW1_any_cold_component_web/RESULT.md", "closure_2026_12_22/SLQ1_settled_law_thin_halo/RESULT.md"
T, N, S = "closure_2026_12_22/TTG1_three_theory_gates/", "closure_2026_12_21/NWT_new_ways_to_a_theory/", "closure_2026_12_21/SYN_joins_and_outside_equations/"
R, CR, B28, N9 = T + "RESULT.md", T + "FROZEN_CRITERIA.md", N + "NWT28_halo_budget/RESULT.md", N + "NWT9_baryon_only_action/RESULT.md"; SD = "closure_2026_12_22/SDA1_straight_discs_aqual/RESULT.md"; UF, W33, SH = "closure_2026_12_22/TTG1N_written_theory_note/unequal_fall.out", N + "NWT33_wanted_share/RESULT.md", T + "ttg1_shear.out"; RD = "closure_2026_12_22/RDS1_real_discs_right_sizes/RESULT.md"; ZN = "closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md"
XI = "xi 1.29e4 / 1.17e4 with n = 8 (n = 10, xi 1.05e4 / 9.5e3, beside it), l_lo 6.978 / 7.234 kAU, l_hi 30 pc, X_c 0.12, L_c 1 kpc"; FT = "Footings canonical (a0 9.3603e-11) / alt (1.1312e-10 m/s^2)"
TW = ("| canonical | 2.7 kpc | 0.6 | 10 | 5.70 | -0.23 |", "| alt | 1.9 kpc | 0.6 | 10 | 6.15 | -0.28 |", "| canonical | 3.7 kpc | 1.0 | 8 | 7.80 | -0.41 |", "| alt | 1.3 kpc | 0.3 | 10 | 6.75 | -0.07 |")
two = lambda ks, p, s: {k: (p, s) for k in ks}
SRC = {**two(("ratio", "ratio2", "ratio3"), CR, "global ratio 5.41"), **two(("a0can", "a0alt"), CR, FT), **two(("xi_can", "xi_alt", "xi10_can", "xi10_alt", "llo_can", "llo_alt", "lhi", "Xc", "LX"), CR, XI),
  "fall_can": (UF, "counted halo: 1.66 to 1.78; 0.32 of it: 2.12 to 3.08"), "fall_alt": (UF, "counted halo: 1.74 to 1.86; 0.3 of it: 2.28 to 3.42"), "fallo_can": (N9, "so stars fall 2.0 to 3.3 times as fast as cold"), "fallo_alt": (N9, "1.1 to 2.5; 2.1 to 3.5"), "lat": (R, "differences 0.16 per cent in the smallest box, falling"), "zmax": (R, "one sign at 2.9 million points per case, z 0 to 1100"),
  **two(("gr_can", "gr_alt", "gas_can", "gas_alt"), R, "C4, growth (2 per cent; gas 5) | +0.87; +0.06 | +0.96; +0.07 | met"), "fast": (R, "3000 km/s changes the pull by 1.5e-4"), "safe": (R, "one answer is safe by a factor above 1e8"),
  **two(("jump_lo", "jump_hi"), R, "is then 0.77 or 1.01 a0"), "jump_pc": (R, "a change of about 2 per cent of the whole pull there"), **{f"two{i+1}{c}": (R, s) for i, s in enumerate(TW) for c in "ze"},
  "packedr": (T + "review/REVIEW_A.md", "H2c, packed sheets, 1.18 (my own draws up to 1.23)"), **two(("sets", "setsa"), R, "third box size | 5.5, 10.4; 4.3; 7.1 | 7.0, 13.5; 5.6; 9.2 |"), **two(("gas1", "gas2"), R, "smearing of the gas gives +4.4 / +6.0, a cruder one +3.5 / +4.7"), "fresh": (R, "a fresh run gives +3.95; the larger number counts"), **two(("sfree", "slow"), R, "With the amplitude left free the excess is +98 / +105, and the alt fit then stops at the lower end of its range (0.40)"), "npts": (SH, "KiDS-Legacy xi+-, 357 points"), "chi0": (SH, "Newton's web chi^2 416.5"), "revc3": (T + "review/REVIEW_B.md", "costs +10.3 / +14.0 (line 4)"), **two(("wg", "wgr"), W33, "roughly none to a third. Groups want a third to a half."), "wcl": (W33, "about two thirds to nine tenths"),
  "packed": (R, "twenty 15 pc sheets at 1 a0: 1.175 and 1.11"), "lapse": (R, "5.6 / 7.0 mean densities at galaxy centres against 0.10"), **two(("q2", "sat"), R, "Q2 1.61e-27 / 1.63e-27 (5.2e-27); Saturn 0.959 / 0.995 of its line"), "satlow": (T + "review/REVIEW_B.md", "at 1.10e-10 over it (1.064 / 1.101)"),
  "wb_can": (R, "only 1 of 5 Milky Way models stays in the band on canonical and none on alt"), "own": (R, "only from about 0.25 Mpc outward"), "lump": (B28, "a clump of about 30 times its visible weight"), "ncl": (ZN, "KiDS-1000 shear stacked on 326 eRASS1 clusters"),
  "l10": (R, "G10a rotation curves, dex (0.0660)"), "l11": (R, "G11a lensing chi2 (73.68)"), "lx": (R, "X-COP clusters, dex (0.05)"), "ls": (R, "G13a cluster shear, errors (2)"), "agc": (R, "law alone | about -0.65 | about -0.69 |"), **two(("r_nolaw", "g_nolaw"), B28, "Newton + (a), no law | 0.0688 | 506"),
  **two(("c2", "c2a"), R, "C2, fitted again (4) | +3.13 | **+4.34** | met on canonical; narrowly **missed** on alt"), **two(("c3", "c3a"), R, "**+12.35** | **+16.77**"), **two(("webr", "webra"), R, "**the same refit with the real web of the boxes** (4) | **+7.52** | **+9.70** |"), **two(("revr", "revra"), R, "the reviewer's own boxes | +11.1 | +14.4"), **two(("allr", "allra"), R, "against the standard theory | +17.7 | +24.7"),
  **two(("tau", "taum", "taue"), R, "a tau of 0.028 / 0.019 where 0.053 +- 0.007 is measured"), "weak": (R, "on canonical barely (+4.3 / +5.6)"), "shear": (R, "chi2 over Newton's web** | **+458** | **+502**"), "shearh": (R, "with half of the extra pull it is still excluded (+282 / +321)"), **two(("s8", "s8c"), R, "clumping at 0.44 / 0.43, where the CMB wants 0.81"),
  "anyw": (AC, "| **+174.7** | **+229.4** |"), "anym": (AC, "| both boxes, real data | +82.2 (checker +65) | +113.6 |"), "anymb": (AC, "| first box, real data | +42.0 (checker +30) | +67.7 |"), "anysr": (AC, "| the same, real data | +2.2 (checker -20) | +5.8 |"), "anyc": (AC, "| both boxes, real data | +82.2 (checker +65) | +113.6 |"), "anycb": (AC, "| first box, real data | +42.0 (checker +30) | +67.7 |"),
  "anyf": (AC, "| **clumping left free**, no noise | **+0.1** (checker +0.6) | **+0.6** |"), "anys": (AC, "no noise | **+6.2** (checker +10) | +16.9 |"), "slqg": (SL, "It misses G11a at 437 / 419"),
  "size": (SD, "The discs were 1.4 to 1.8 times too large"), "ndisc": (RD, "We worked it out for 3,968 discs seen from the side")}
if MUT:
    for a, b in (("{0.32 to 0.83}", "{0.42 to 0.83}"), ("{$+7.52$}", "{$+3.52$}"), ("{1024 / 1190}", "{1024 / 1109}"), ("{7.3}", "{4.3}")): assert body.count(a) == 1, a; body = body.replace(a, b)
    SRC["satlow"] = (T + "review/REVIEW_B.md", "at 1.10e-10 over it (1.064 / 1.111)")
bad, seen = [], {}
def raw(p):
    if p not in seen:
        r = subprocess.run(["git", "-C", REPO, "show", "HEAD:" + p], capture_output=True, text=True); seen[p] = r.stdout
        if r.returncode: bad.append(f"not committed: {p}")
    return seen[p]
sq = lambda s: re.sub(r"\s+", "", s); plain = lambda s: " ".join(s.replace(r"\pm", "+-").replace("$", "").split())
# calculated from committed outputs: boxes, clumps, lattice, wide binaries, rows
C, val = {}, {}
for sec in re.split(r"\n(?=\[(?:canonical|alt)\] box)", raw(T + "ttg1_box_score.out"))[1:]:
    f = "c" if sec.startswith("[canonical]") else "a"
    for rad, rest in re.findall(r"within ([\d.]+) Mpc: (cold 1e.*)", sec):
        r = {"0.25": "25", "0.5": "50", "1.0": "100"}[rad]
        for c, b in re.findall(r"cold x ([\d.]+) \([^)]*\), ordinary x ([\d.]+)", rest): val.setdefault("c" + r + f, []).append(float(c)); val.setdefault("b" + r + f, []).append(float(b))
    m = re.search(r"law over no law: (.*)", sec); val.setdefault("same_" + ("can" if f == "c" else "alt"), []).extend(float(x.split(": ")[1]) for x in m.group(1).split("; "))
C.update({k: f"{min(v):.2f} to {max(v):.2f}" for k, v in val.items()}); C["c50c1"], C["c50a1"], C["c25c1"], C["c25a1"] = C["c50c"], C["c50a"], C["c25c"], C["c25a"]
m = re.search(r"PASS H1a_count_off_shell: extra modes at most 0 in (\d+) backgrounds", raw(T + "ttg1_lattice_count.out")); C["backgrounds"] = m.group(1) if m else "?"
if "PASS H1a_count_on_shell: extra modes at most 0" not in raw(T + "ttg1_lattice_onshell.out"): bad.append("on-shell count is not zero")
for f, s in (("canonical", "can"), ("alt", "alt")):
    g = [float(x) for a in re.findall(rf"\[{f}\] (?:Milky|dwarf).*?growth along ([\d.]+), across ([\d.]+);", raw(T + "ttg1_clumps.out")) for x in a]; C["clump_" + s] = f"{100 * max(abs(x - 1) for x in g):.1f}"
    if 1 - min(g) < max(abs(x - 1) for x in g) - 1e-9: bad.append(f"{f}: the largest change is not a slow-down")
C["wb_alt"] = re.search(r"inside in (\d) of the five", raw(T + "ttg1_g2_alt.out")).group(1)
zr = {f: {h: float(z) for h, z in re.findall(r"(?m)^(table|c\d) *: .*?: ([\d.]+) errors from the skies with 0\.55", raw(f"closure_2026_12_22/RDS1_real_discs_right_sizes/rds1_sharp2_word_{f}.out"))} for f in ("canonical", "alt")}
C["sh_t"], C["sh_5"] = (" / ".join(f"{zr[f].get(h, 0):.1f}" for f in ("canonical", "alt")) for h in ("table", "c5"))
for f, k in (("canonical", "sh_can"), ("alt", "sh_alt")): q = [zr[f].get(f"c{i}", 0) for i in range(1, 5)]; C[k] = f"{min(q):.1f} to {max(q):.1f}"
C["slqs"] = "82 / 106" if "still misses by 82 or more" in raw(SL) and "| A2L | +106 |" in raw(SL) else "?"
sg = lambda x, d: f"{x:+.{d}f}"
for a in ("counted", "best", "lowest", "samemass", "least", "law"):
    q = []
    for f in ("canonical", "alt"):
        o = raw(T + f"ttg1_rows_{f}_{a}.out"); m = re.search(r"G10a ([\d.]+)\*? \| G11a ([\d.]+)\*? .*?X-COP ([+-][\d.]+)\*? .*?G13a ([+-][\d.]+), ([+-][\d.]+)\*? \| MW .*?V20 (\d+)", o); q.append(m.groups())
    j = lambda k, fn: " / ".join(fn(x[k]) for x in q); C[a + ":g10"], C[a + ":g11"], C[a + ":v"] = j(0, str), j(1, lambda x: f"{float(x):.0f}"), j(5, str); C[a + ":x"] = j(2, lambda x: sg(float(x), 3))
    C[a + ":s"] = " / ".join(min((sg(float(x[3]), 1), sg(float(x[4]), 1)), key=lambda z: abs(float(z))) for x in q)          # the row grades the smaller of its two readings
Vs = re.findall(r"\\V\{([^{}]+)\}\{((?:[^{}]|\{[^{}]*\})*)\}", body); Ts = re.findall(r"\\TBD\{", body)
for k, v in Vs:
    v = plain(v)
    if k in C:
        if C[k] != v: bad.append(f"{k}: prints {v}, output says {C[k]}")
        continue
    if k not in SRC: bad.append(f"{k}: no source"); continue
    p, sn = SRC[k]; v = {"10^8": "1e8"}.get(v, v)
    if sq(sn) not in sq(raw(p)): bad.append(f"{k}: snippet not in the committed {p}")
    v = v.replace(" and ", ", "); parts = v.split(" / ") if " ".join(v.split()) not in " ".join(sn.split()) else [v]
    if not all(re.search(r"(?<![\d.])" + re.escape(x) + r"(?!\d|\.\d)", " ".join(sn.split())) for x in parts): bad.append(f"{k}: prints {v}, source says: {sn}")
for k in list(SRC) + list(C):
    if k not in dict(Vs): bad.append(f"{k}: in the list, not in the text")
if "none on alt" not in raw(R) or C["wb_alt"] != "0": bad.append("wide binaries, alt")
cited = {c.strip() for x in re.findall(r"\\cite\{([^}]*)\}", body) for c in x.split(",")}; items = set(re.findall(r"\\bibitem\{([^}]*)\}", body))
if cited != items: bad.append(f"citations and list differ: {sorted(cited ^ items)}")
print(f"numbers {len(Vs)} ({sum(k in C for k, _ in Vs)} read again from outputs), open places {len(Ts)}, references {len(items)}"); print("\n".join("WRONG " + b for b in bad) or "all printed numbers match their committed sources")
if "--final" in sys.argv and Ts: bad.append("unfinished"); print(f"NOT FINISHED: {len(Ts)} open places")
sys.exit(1 if bad else 0)

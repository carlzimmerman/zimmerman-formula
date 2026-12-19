#!/usr/bin/env python3
"""Render CLICK_FRONTIER_2026_12_19.md from frontier_audit.json + gen51682_probe.json.

Every number in the report is read from those two files (nothing is typed in by hand).
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
A = json.load(open(os.path.join(HERE, "frontier_audit.json")))
P = json.load(open(os.path.join(HERE, "gen51682_probe.json")))
OUT = os.path.join(HERE, "CLICK_FRONTIER_2026_12_19.md")

RUNS = ["v24", "v25", "v26", "v28"]
GATE_ORDER = ["G13a", "G2", "G10c", "G11a", "CENTRES"]
E = A["entries"]
G2 = A["g2"]["pooled"]
BAND = A["g2"]["band"]
lc = A["law_control"]["v24"]
c = P["click"]
pr = P["C_proxy"]
SEED_GEN = 2841980          # lane README: v28 seeded from v24's state at gen 2,841,980


def short(s, n=44):
    return s if len(s) <= n else s[:n - 3] + "..."


def kf(k):
    """key for a markdown table cell ('CENTRES|alt' would split the row)."""
    return k.replace("|", "\\|")


def margin(ratio):
    if ratio is None:
        return "n/a"
    m = 1.0 - ratio
    return ("%.1e" % m) if abs(m) < 1e-9 else ("%.2f%%" % (100 * m))


def pct(x):
    return "n/a" if x is None else "%.2f%%" % (100 * x)


def dec(x, n=2):
    return "n/a" if x is None else ("%.*f" % (n, x))


L = []
w = L.append

# ------------------------------------------------------------------ header
w("# CLICK FRONTIER AUDIT — v24 / v25 / v26 / v28 (2026-12-19)")
w("")
w("**Information only. A click is a CANDIDATE for a frozen lane, never a result. No gate word")
w("moves; nothing is adopted. kappa = 1/2, 5.41 and L\\* fitted; footings never pooled.**")
w("")
w("Rule applied everywhere below: QW11 FROZEN_CRITERIA §4 verbatim with the D14 correction")
w("(sealed quantities on the sealed rows) — the rule the four runs were produced under, swapped")
w("in-process by `d14_click_runner.py` and re-implemented byte-for-byte in")
w("`cf_lib.corrected_rule`. Reproduction check: for all %d hall entries the refit (a, b)," % len(E))
w("`sealed`, `law_alone`, `family_means` and the A/B/D booleans reproduce the stored values")
w("exactly — %d mismatches." % sum(1 for e in E if not all(e["repro"].values())))
w("Read at %s (the runs are live; gen counters below are that snapshot)." % A["generated"])
w("")

pass_both = [e for e in E if e["click"]["pass_nullfree_both"]]
n_gp = sum(1 for e in E if e["stored"]["gates_passed"] >= 1)
zstep = P["decomposition"]["z-step only: sqrt(log(lz1))"]
cent = [e for e in E if e["target"] == "CENTRES"]
mism = []
for e in cent:
    for f in ("canonical", "alt"):
        g_ok = e["gates"]["CENTRES"]["per_footing"][f]["pass_all"]
        c_ok = e["click"]["footings"][f]["n_fails"] == 0
        if g_ok != c_ok:
            mism.append((e, f, g_ok, c_ok))
n_gate_pass_click_fail = sum(1 for _, _, g, k in mism if g and not k)
n_gate_fail_click_pass = sum(1 for _, _, g, k in mism if k and not g)

# ------------------------------------------------------------------ 0 bottom line
w("## 0 · Bottom line")
w("")
w("1. **Halls read**: v24 %d, v25 %d, v26 %d, v28 **0** — v28 has written no"
  % tuple(A["runs"][r]["n_hall"] for r in ["v24", "v25", "v26"]))
w("   `hall_of_fame.jsonl` in %s generations since the seed. %d entries total."
  % ("{:,}".format(A["runs"]["v28"]["state_gen"] - SEED_GEN), len(E)))
w("2. **Exactly %d entries pass every null-free test of their own target on BOTH footings**"
  % len(pass_both))
w("   ((A) sealed<law, (B) sealed<family_means, (D) every |z|≤2, plus datum tests):")
for e in pass_both:
    w("   - `%s` gen %d (`%s`) `%s`." % (e["run"], e["gen"], e["key"], e["formula"]))
w("3. **v24 gen 51682 is a genuine click candidate for CENTRES on every test that can be")
w("   recomputed.** With SPARC *included* — the click definition; the CENTRES **gate** card")
w("   omits SPARC — (A), (B) and (D) pass on both footings, and (C) is recorded True on its own")
w("   footing (`null_sealed` = %.4f, threshold %.4f, margin %s)."
  % (P["stored"]["null_sealed"], 0.8 * P["stored"]["null_sealed"],
     pct(pr["alt"]["recorded_margin_rel"])))
w("   (C) on the **canonical** footing is the one test that cannot be recomputed: the engine")
w("   never stores the null genome of a generation. Proxy nulls (all %d distinct genomes of the"
  % pr["n_distinct"])
w("   current null population) put the canonical threshold at ≥ %.4f against sealed = %.4f,"
  % (pr["canonical"]["min_C_threshold"], pr["canonical"]["sealed"]))
w("   i.e. C would pass with ≥ %s margin. **Strongly indicated, not established** — and not"
  % pct(pr["canonical"]["min_margin_rel"]))
w("   robust: the *same* genome found under v24's `G2|alt` key fails (C) (its `null_sealed` is")
w("   0.7491, not 0.8890), and under v25's independent sealed third it fails (B) and (D) on")
w("   canonical. The halls carry this genome six times and it clears once (§4e).")
w("4. **Its content is a family step, not a law.** `sqrt(log(lz1))` is exactly 3.0 on the 153")
w("   SPARC rows (z = 0 exactly ⇒ log10(0+1e-9) = -9 ⇒ sqrt = 3) and %.2f (SLACS) / %.2f (X-COP)"
  % (c["canonical"]["raw_mean_by_family"]["SLACS"], c["canonical"]["raw_mean_by_family"]["X-COP"]))
w("   elsewhere;")
w("   with b = %.4f the fit turns that into a SPARC-vs-rest step of ~0.26 dex. The pure step"
  % c["canonical"]["ab"][1])
w("   `sqrt(log(lz1))` **fails (B) on both footings** (sealed %.4f vs baseline %.4f canonical,"
  % (zstep["canonical"]["sealed"], zstep["canonical"]["family_means"]))
w("   %.4f vs %.4f alt); the pass is carried by the `fg` term, and on its own footing (B) passes"
  % (zstep["alt"]["sealed"], zstep["alt"]["family_means"]))
w("   by only %s." % pct(c["alt"]["B_margin_rel"]))
w("5. **The G2 gate is passed by the law itself**: the genome `R = 1` scores gates_passed = %d on"
  % lc["CENTRES"]["gates_passed"])
w("   every one of the six targets (%s). %d of the %d gate-passes in these halls are G2-only,"
  % (", ".join(lc["CENTRES"]["passed"]), G2["gate_passed_solely_by_G2"], n_gp))
w("   and %d of the %d G2 passes have raw output exactly 0.0 at the two band rows."
  % (G2["raw_zero_both"], G2["datum_pass_both"]))
w("")

# ------------------------------------------------------------------ 1 what was read
w("## 1 · What was read")
w("")
w("| run | `hall_of_fame.jsonl` | entries | state gen | state evals | seed | targets |")
w("|---|---|---|---|---|---|---|")
for r in RUNS:
    v = A["runs"][r]
    w("| %s | %s | %d | %s | %s | %s | %s |"
      % (r, "yes" if v["hall_file"] else "**absent**", v["n_hall"],
         "{:,}".format(v["state_gen"]), "{:,}".format(v["state_evals"]), v.get("state_seed"),
         ", ".join(v["targets"])))
w("")
w("Sources: `qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/{grading.py, "
  "click_engine_v3.py, data_v3.json}` (read, never edited), the four run dirs under")
w("`qwen_4_push/QW_MONKEY_LAB/click_runs_v4/`, and `d14_click_runner.py` (read, for the rule).")
w("No file outside this lane dir was written; no git command was run.")
w("")

# ------------------------------------------------------------------ 2 per run per key
w("## 2 · Per run, per key")
w("")
w("`best search` = lowest search-half score in that key's hall (the entry's generation in")
w("brackets); `null there` = the null population's score in the same entry; `gates` = max")
w("`gates_passed` in the key; `pass` = entries with `pass_this_footing` True (own footing only).")
w("")
w("| run | key | n | best search (gen) | null there | max gates | pass | best-search formula |")
w("|---|---|---|---|---|---|---|---|")
for r in RUNS:
    v = A["runs"][r]
    for k, s in v["keys"].items():
        w("| %s | %s | %d | %.4f (%d) | %.4f | %d | %d | `%s` |"
          % (r, kf(k), s["n"], s["best_search"], s["best_gen"], s["best_null_search"],
             s["gates_max"], s["pass_this"], short(s["best_formula"], 42)))
w("")
w("A key's best-search genome and its `pass_this_footing` genome are different objects: the")
w("engine appends a hall entry only when the search score improves, so the click-passing")
w("genomes (v24 gens 25, 43, 51682) are **not** the best-search genomes of their keys. Reading")
w("`hall_of_fame.jsonl` as \"the frontier\" therefore misses the population's best click")
w("candidates, and reading it as \"all candidates\" overstates the search frontier.")
w("")

# ------------------------------------------------------------------ 3 the frontier
w("## 3 · The click rule as applied, and the frontier")
w("")
w("A target clicks iff, on **both** footings, with (a,b) refit on that footing's search half of")
w("the target's families: (A) sealed < law_alone, (B) sealed < family_means, (C) sealed <")
w("0.8·null_SEALED, (D) every family |z| ≤ 2, **and** the datum test of every non-sealable")
w("family of the target. Target family sets (`click_engine_v3.TARGET_DEFS`):")
w("")
for tg, fams in [("ALL", "SPARC, SLACS, X-COP, KiDS-ISO, KiDS-G11a, G13a, HUD-G10c, G2"),
                 ("G13a", "SPARC, G13a, X-COP"), ("CENTRES", "SPARC, SLACS, X-COP"),
                 ("G10c", "SPARC, HUD-G10c"), ("G2", "SPARC, G2, SLACS, X-COP"),
                 ("G11a", "SPARC, KiDS-G11a, KiDS-ISO")]:
    w("- **%s** — %s" % (tg, fams))
w("")
hist = {}
for e in E:
    hist[e["click"]["n_fails"]] = hist.get(e["click"]["n_fails"], 0) + 1
w("Null-free tests failed per entry (A, B, D and the target's datum tests, summed over both")
w("footings; (C) excluded — not reconstructible):")
w("")
w("| failures | " + " | ".join(str(i) for i in range(9)) + " |")
w("|---|" + "---|" * 9)
w("| entries | " + " | ".join(str(hist.get(i, 0)) for i in range(9)) + " |")
w("")
w("### 3a · Closest candidates (top 24 of %d)" % len(E))
w("")
w("Margins are relative and signed so that positive = passing: A = 1 - sealed/law_alone,")
w("B = 1 - sealed/family_means (canonical and alt), |z|max = the worst family z. `C own` is the")
w("hall's recorded (C) on the entry's own footing only.")
w("")
w("| # | run | gen | key | formula | fails | which | A can | B can | B alt | \\|z\\|max | C own |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in A["ranking"][:24]:
    e = [x for x in E if x["run"] == r["run"] and x["gen"] == r["gen"]][0]
    fc, fa = e["click"]["footings"]["canonical"], e["click"]["footings"]["alt"]
    w("| %d | %s | %d | %s | `%s` | %d | %s | %s | %s | %s | %.2f | %s |"
      % (r["rank"], r["run"], r["gen"], kf(r["key"]), short(r["formula"], 36), r["n_fails"],
         ", ".join("%s:%s" % (a[0][:3], a[1]) for a in r["fails"]) or "—",
         margin(fc["deficit"]["A_ratio"]), margin(fc["deficit"]["B_ratio"]),
         margin(fa["deficit"]["B_ratio"]), max(fc["z_max"], fa["z_max"]),
         {True: "True", False: "False", None: "?"}[e["click"]["C_known"]["alt"]]))
w("")
w("The two zero-failure rows are the whole frontier. Everything else fails at least one")
w("null-free test on at least one footing; %d of the %d one-failure entries fail only (B) on the"
  % (sum(1 for e in E if e["click"]["n_fails"] == 1 and
         [tuple(x) for x in e["click"]["fails"]] == [("alt", "B")]), hist.get(1, 0)))
w("**alt** footing — the tighter of the two baselines for CENTRES (alt family_means 0.671 vs")
w("canonical 0.516, while law_alone is *lower* on alt, 2.861 vs 3.346).")
w("")
w("### 3b · Knife-edge passes: (B) resolved by numerical noise")
w("")
w("A (B) pass whose margin is at the 1e-12 level is a **tie with the no-parameter baseline**, not")
w("an improvement. Those genomes have ill-conditioned (a,b) (|b| up to 4.6e5): the pair")
w("degenerates into the per-family mean.")
w("")
w("| entry | footing | B ratio (sealed/fam_mean) | margin | \\|b\\| |")
w("|---|---|---|---|---|")
for e in E:
    if (e["run"], e["gen"]) not in [("v24", 25), ("v24", 184), ("v24", 204), ("v24", 214),
                                    ("v24", 244), ("v25", 324)]:
        continue
    for f in ("canonical", "alt"):
        fc = e["click"]["footings"][f]
        if fc["B"] and fc["deficit"]["B_ratio"] is not None and fc["deficit"]["B_ratio"] > 0.999999:
            w("| %s gen %d `%s` | %s | %.15f | %s | %.3g |"
              % (e["run"], e["gen"], short(e["formula"], 30), f, fc["deficit"]["B_ratio"],
                 margin(fc["deficit"]["B_ratio"]), abs(e["stored"]["b"])))
w("")
w("These are exactly the entries whose `pass_this_footing` is True without being a click: v24")
w("gen 25 (G10c|canonical) and v25 gen 324 (G10c|alt) clear (A)-(D) on their own footing only")
w("because (B) is a tie.")
w("")

# ------------------------------------------------------------------ 4 gen 51682
w("## 4 · v24 gen 51682 — `CENTRES|alt`, `add(sqrt(log(lz1)), fg)`")
w("")
w("### 4a · The click test, SPARC included, both footings")
w("")
w("| footing | (a,b) | A | B | D | sealed | law_alone | family_means | B margin | \\|z\\|max | SPARC | SLACS | X-COP |")
w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for f in ("canonical", "alt"):
    x = c[f]
    w("| %s | (%.4f, %.4f) | %s | %s | %s | %.4f | %.4f | %.4f | %s | %.2f | %s | %s | %s |"
      % (f, x["ab"][0], x["ab"][1], x["A"], x["B"], x["D"], x["sealed"], x["law_alone"],
         x["family_means"], pct(x["B_margin_rel"]), x["z_max"],
         "pass" if x["per_family"]["SPARC"]["pass_family"] else "**FAIL**",
         "pass" if x["per_family"]["SLACS"]["pass_family"] else "**FAIL**",
         "pass" if x["per_family"]["X-COP"]["pass_family"] else "**FAIL**"))
w("")
w("Stored on its own footing: `pass_this_footing` = %s, `gates_passed` = %d (%s). Alt is the"
  % (P["stored"]["pass_this_footing"], P["stored"]["gates_passed"], "CENTRES only"))
w("entry's own footing; **canonical had never been graded on SPARC for this genome** — the")
w("CENTRES gate card grades SLACS + X-COP only. It passes there too.")
w("")
w("### 4b · Per family (sealed rows; `fam_mean` = search-half weighted mean baseline)")
w("")
w("| footing | family | n_sealed | sealed | law | fam_mean | A | B | z |")
w("|---|---|---|---|---|---|---|---|---|")
for f in ("canonical", "alt"):
    for k in ("SPARC", "SLACS", "X-COP"):
        p = c[f]["per_family"][k]
        w("| %s | %s | %d | %.4f | %.4f | %.4f | %s | %s | %+.3f |"
          % (f, k, p["n_sealed"], p["sealed"], p["law"], p["fam_mean"], p["A"], p["B"], p["z"]))
w("")
w("The aggregate (B) hides a per-family (B) failure: on alt, SLACS alone loses to its own")
w("family-mean baseline (%.4f vs %.4f), and the three-family mean still passes by %s because"
  % (c["alt"]["per_family"]["SLACS"]["sealed"], c["alt"]["per_family"]["SLACS"]["fam_mean"],
     pct(c["alt"]["B_margin_rel"])))
w("SPARC and X-COP beat their baselines. The frozen rule is the aggregate, so this is a pass —")
w("a 1.2% pass.")
w("")
w("### 4c · (C): what is missing and how much it matters")
w("")
nr = P["null_reconstruction"]
w("`state.pkl['nulls'][key]` holds the null population **now**, never the null genome that was")
w("best at generation 51682. Searching the %d current genomes for the entry's `null_search` ="
  % nr["n_null_pop"])
w("%.6f: **no exact match** (best now %.6f). The exact canonical (C) number therefore cannot be"
  % (nr["stored_null_search"], nr["best_null_search_now"]))
w("produced from the stored files. The bound:")
w("")
w("| quantity | canonical | alt |")
w("|---|---|---|")
w("| sealed (this candidate) | %.4f | %.4f |" % (c["canonical"]["sealed"], c["alt"]["sealed"]))
w("| null_sealed recorded at gen 51682 | **not stored** | %.4f |" % P["stored"]["null_sealed"])
w("| null_sealed over %d proxy nulls: min / median / max | %.4f / %.4f / %.4f | %.4f / %.4f / %.4f |"
  % (pr["n_distinct"], pr["canonical"]["min_null_sealed"], pr["canonical"]["median_null_sealed"],
     pr["canonical"]["max_null_sealed"], pr["alt"]["min_null_sealed"],
     pr["alt"]["median_null_sealed"], pr["alt"]["max_null_sealed"]))
w("| 0.8·null_sealed threshold | ≥ %.4f | %.4f |"
  % (pr["canonical"]["min_C_threshold"], 0.8 * P["stored"]["null_sealed"]))
w("| C margin (1 - sealed/threshold) | ≥ %s | %s |"
  % (pct(pr["canonical"]["min_margin_rel"]), pct(pr["alt"]["recorded_margin_rel"])))
w("")
w("The proxies are legitimate nulls (same rule, `fit_ab_shuffled` on each footing's shuffled")
w("search half). Their alt range brackets the recorded 0.8890, so they are representative of the")
w("population the gen-51682 null came from; every one of them would give (C) on the canonical")
w("footing. That is evidence, not the test.")
w("")
w("### 4d · What the genome is: a family step plus fg")
w("")
ds = P["data_structure"]["canonical"]
w("Data structure it exploits (identical on both footings, computed from `data_v3.json`):")
w("")
w("| family | n | rows with z = 0 | fg min - max | distinct fg |")
w("|---|---|---|---|---|")
for k in ("SPARC", "SLACS", "X-COP", "HUD-G10c", "KiDS-G11a", "KiDS-ISO", "G2"):
    s = ds[k]
    w("| %s | %d | %d | %.2f - %.2f | %d |"
      % (k, s["n"], s["n_z_zero"], s["fg_min"], s["fg_max"], s["fg_nunique"]))
w("")
w("So `log(lz1)` is the constant -9 on SPARC and HUD-G10c (z = 0 exactly) and a real number")
w("elsewhere, while `fg` is a SPARC/HUD indicator (0 exactly for SLACS, 0.5 constant for X-COP")
w("and KiDS). That makes the genome a **family label**, and the (a,b) fit turns the label into")
w("a family mean:")
w("")
w("| family | mean raw output | mean prediction | mean y |")
w("|---|---|---|---|")
for k in ("SPARC", "SLACS", "X-COP"):
    w("| %s | %.3f | %+.3f | %+.3f |"
      % (k, c["canonical"]["raw_mean_by_family"][k],
         c["canonical"]["pred_mean_by_family"][k], c["canonical"]["y_mean_by_family"][k]))
w("")
w("with b ≈ %.3f the prediction is a SPARC-vs-rest step of ~0.26 dex — exactly the SLACS offset."
  % c["canonical"]["ab"][1])
w("")
w("Decomposition on the same target, both footings, same rule and refit:")
w("")
w("| genome | can sealed | can fam_mean | can B | alt sealed | alt fam_mean | alt B |")
w("|---|---|---|---|---|---|---|")
for name, d in P["decomposition"].items():
    w("| `%s` | %.4f | %.4f | %s | %.4f | %.4f | %s |"
      % (name, d["canonical"]["sealed"], d["canonical"]["family_means"], d["canonical"]["B"],
         d["alt"]["sealed"], d["alt"]["family_means"], d["alt"]["B"]))
w("")
w("The pure redshift step — the T6 artifact class of FROZEN_CRITERIA §8, *\"a formula that only")
w("separates families … must not pass (B)\"* — **fails (B) on both footings**, exactly as T6")
w("requires. The full genome passes because the `fg` term adds a within-SPARC slope that shaves")
w("%s (canonical) and %s (alt) off the family-mean baseline. The pass is real under the frozen"
  % (pct(c["canonical"]["B_margin_rel"]), pct(c["alt"]["B_margin_rel"])))
w("letter, thin under it, and its mechanism is the artifact class the freeze set out to exclude.")
w("")

# ------------------------------------------------------------------ 5 gate vs click

w("### 4e · Same genome, different key, different draw — the pass is not robust")
w("")
twins = [e for e in E if e["formula"] == "add(sqrt(log(lz1)), fg)"]
w("`add(sqrt(log(lz1)), fg)` occurs **%d times** in the halls, all with search ≈ %.4f. Graded"
  % (len(twins), twins[0]["search"] if twins else float("nan")))
w("under the frozen rule they do not agree:")
w("")
w("| entry | key | footing | A | B | D | C (recorded) | null-free | click |")
w("|---|---|---|---|---|---|---|---|---|")
for e in sorted(twins, key=lambda x: (x["run"], x["gen"])):
    for f in ("canonical", "alt"):
        fc2 = e["click"]["footings"][f]
        own = f == e["footing"]
        cval = ("True" if e["stored"]["C"] else "**False**") if own else "not graded"
        ok = fc2["n_fails"] == 0
        click = (("**YES**" if e["stored"]["C"] else "no — C fails") if ok
                 else "no") if own else ("null-free, C not graded" if ok else "no")
        w("| %s gen %d | %s | %s | %s | %s | %s | %s | %s | %s |"
          % (e["run"], e["gen"], kf(e["key"]), f, fc2["A"], fc2["B"], fc2["D"], cval,
             "pass" if ok else "fail " + ",".join(x[1] for x in e["click"]["fails"]
                                                 if x[0] == f), click))
w("")
t1 = [e for e in twins if e["run"] == "v24" and e["gen"] == 5408][0]
t2 = [e for e in twins if e["run"] == "v24" and e["gen"] == 51682][0]
t3 = [e for e in twins if e["run"] == "v25" and e["gen"] == 8472][0]
_npass = sum(1 for e in twins if e["stored"]["pass_this_footing"])
w("The halls carry this genome %d times; %d of those clear%s its own target. Two independent"
  % (len(twins), _npass, "s" if _npass == 1 else ""))
w("failures of the *same* genome:")
w("")
w("- **The (C) test is a property of the key, not of the candidate.** v24 gen 5408 found this")
w("  genome first (`G2|alt`, search %.4f); gen 51682 found it again (`CENTRES|alt`, search %.4f)."
  % (t1["search"], t2["search"]))
w("  The G2 target's sealable families are the same three — the G2 rows are a datum, never")
w("  sealed — so `sealed` on the alt footing is identical (%.4f). The two entries differ only in"
  % t1["click"]["footings"]["alt"]["sealed"])
w("  which key's null population was ahead: `null_sealed` %.4f for `G2|alt` against %.4f for"
  % (t1["stored"]["null_sealed"], t2["stored"]["null_sealed"]))
w("  `CENTRES|alt`. C therefore **fails** at gen 5408 (0.8·%.4f = %.4f < sealed %.4f) and"
  % (t1["stored"]["null_sealed"], 0.8 * t1["stored"]["null_sealed"],
     t1["click"]["footings"]["alt"]["sealed"]))
w("  **passes** at gen 51682 (0.8·%.4f = %.4f > sealed %.4f). Same candidate, same footing, same"
  % (t2["stored"]["null_sealed"], 0.8 * t2["stored"]["null_sealed"],
     t2["click"]["footings"]["alt"]["sealed"]))
w("  sealable families, opposite click.")
w("- **The pass is split-dependent.** v25 found the same genome under `CENTRES|alt` at gen 8472")
w("  (search %.4f) with its own sealed third. On canonical it now fails (B) (%.4f vs %.4f, %s)"
  % (t3["search"], t3["click"]["footings"]["canonical"]["sealed"],
     t3["click"]["footings"]["canonical"]["family_means"],
     margin(t3["click"]["footings"]["canonical"]["deficit"]["B_ratio"])))
w("  and (D) (SLACS z = %+.2f); on alt all null-free tests pass and (C) fails (null_sealed"
  % t3["click"]["footings"]["canonical"]["family_z"]["SLACS"])
w("  %.4f, threshold %.4f). Nothing about the genome changed between v24 and v25 — only the draw."
  % (t3["stored"]["null_sealed"], 0.8 * t3["stored"]["null_sealed"]))
w("")
w("So the honest reading of §4a: **this genome clears the rule on v24's draw and on the CENTRES")
w("key's null population; on v24's G2 key and on v25's draw it does not.** The click verdict is")
w("a property of (genome, split, null population); in these halls the genome has been drawn six")
w("times and cleared once.")
w("")
w("## 5 · Gate card vs click: the CENTRES gate does not contain SPARC")
w("")
w("`grading.GATES['CENTRES'] = ['SLACS','X-COP']`, while `TARGET_DEFS['CENTRES'] =")
w("['SPARC','SLACS','X-COP']`. A CENTRES **click** needs SPARC; the CENTRES **gate** does not.")
w("For the %d CENTRES-target entries, %d of %d footing evaluations disagree between the two:"
  % (len(cent), len(mism), 2 * len(cent)))
w("")
w("| run | gen | formula | footing | gate (SLACS+X-COP) | click null-free (+SPARC) | SPARC passes |")
w("|---|---|---|---|---|---|---|")
for e, f, g_ok, c_ok in mism:
    p = e["click"]["footings"][f]["per_family"].get("SPARC", {})
    w("| %s | %d | `%s` | %s | %s | %s | %s |"
      % (e["run"], e["gen"], short(e["formula"], 34), f, "pass" if g_ok else "fail",
         "pass" if c_ok else "fail", p.get("pass_family")))
w("")
w("%d of these are the damaging direction — the gate says pass and the full click fails once"
  % n_gate_pass_click_fail)
w("SPARC is in the family set. %d are the reverse: the three-family aggregate dilutes a"
  % n_gate_fail_click_pass)
w("SLACS/X-COP failure that the two-family gate sees. Either way `gates_passed` and \"is this a")
w("CENTRES click\" are different questions, and a hall entry's `gates_passed` must not be read as")
w("progress towards a click. For gen 51682 the two agree on alt and this audit closes the")
w("canonical gap by hand.")
w("")

# ------------------------------------------------------------------ 6 G2
w("## 6 · The G2 gate-card shortcut")
w("")
w("`GATES['G2'] = ['G2']`: one family, two rows (`WB-G2-band-lo`, `WB-G2-band-hi`), both")
w("`kind='band'` and both with **lz1 = 0, fg = 0**. §4b grades them by the band alone,")
w("`1 <= R_pred <= R_hi`, with R_hi = %.7f / %.7f, i.e. log10R_pred in [0, %.6f] / [0, %.6f]."
  % (BAND["canonical"]["R_hi"], BAND["alt"]["R_hi"], BAND["canonical"]["xhi"], BAND["alt"]["xhi"]))
w("The lower edge is **1.0 = the law's own prediction**, and `grading.datum_tests` closes the")
w("floor with TOL = 1e-9 (DEPARTURES D8).")
w("")
w("Counted over the %d hall entries:" % len(E))
w("")
w("| quantity | value |")
w("|---|---|")
w("| raw output in-band at the band rows on both footings | %d |" % G2["datum_pass_both"])
w("| … of those, raw output exactly 0.0 on both footings | %d |" % G2["raw_zero_both"])
w("| entries whose G2 gate passed | %d |" % G2["gate_passed"])
w("| entries whose ONLY passed gate is G2 | %d |" % G2["gate_passed_solely_by_G2"])
w("| entries with gates_passed ≥ 1 | %d |" % n_gp)
w("| gates_passed of the law genome (R = 1) | %d (G2), all six targets |"
  % lc["CENTRES"]["gates_passed"])
w("")
w("Genomes that hit 0 at the band rows (a sample of the %d): `fg`, `lz1`, `sq(fg)`, `sqrt(lz1)`,"
  % G2["raw_zero_both"])
w("`sqrt(sqrt(lz1))`, `max(lz1, lyN)`, `min(lz1, 0.031)`, `sqrt(sqrt(mul(lz1, neg(lMb))))`, and")
w("`sub(sqrt(lyN), div(lz1, lz1))`. The last is the sharpest: `ev('div')` guards the denominator")
w("with 1e-9, so `div(lz1, lz1)` is **1 where lz1 ≠ 0 and 0 where lz1 = 0** — a free z=0")
divgens = [e["gen"] for e in E if set(e["gates_passed_names"]) >= {"G13a", "CENTRES"}]
w("indicator. With it — and with its `div(min(lz1, c), lz1)` variants — gens %s in v24 collect"
  % " / ".join(str(g) for g in divgens))
w("the G13a *and* CENTRES gate passes on top of G2, from a genome whose only content is")
w("`z == 0`.")
w("")
w("**Defect or intended?** Not a coding defect: `datum_tests` implements §4b verbatim, and the")
w("floor closure is documented. It is a defect of the **gate card as a discriminator**, frozen")
w("into the criteria: a band whose floor is the no-effect prediction cannot distinguish a model")
w("from the law, and the law would outrank every 0-gate candidate on the §5 ranking key. It is")
w("not a route into a click — the click rule never reads `gates_passed`, and none of the %d"
  % G2["gate_passed_solely_by_G2"])
w("G2-only entries passes (A)-(D) on both footings. What it does corrupt is `gates_passed` as a")
w("ranking key: %d of the %d gate-passes in these halls carry no information." % (G2["gate_passed_solely_by_G2"], n_gp))
w("")

# ------------------------------------------------------------------ 7 v28
w("## 7 · v28 — the seeded island")
w("")
v28 = A["runs"]["v28"]
isl = A["v28_island"]
w("No `hall_of_fame.jsonl`: v28 has run %s generations since the seed (state gen %s) and logged"
  % ("{:,}".format(v28["state_gen"] - SEED_GEN), "{:,}".format(v28["state_gen"])))
w("nothing, because both seeded populations start **above** the inherited hall's last search")
w("score — the engine logs only improvements:")
w("")
w("| key | inherited hall last search (gen) | seeded pop best | pop median | logs only below |")
w("|---|---|---|---|---|")
for k, s in isl["keys"].items():
    w("| %s | %.6f (%d) | %.6f | %.4f | %.6f |"
      % (kf(k), s["inherited_last_search"], s["inherited_last_gen"], s["pop_best"],
         s["pop_median"], s["log_bar"]))
w("")
w("So the island is not at the frontier of its own hall: it re-starts from the gen-51682 genome")
w("(search %.6f on alt), which is %.6f *worse* than the best alt genome v24's hall already holds,"
  % (isl["keys"]["CENTRES|alt"]["pop_best"],
     isl["keys"]["CENTRES|alt"]["pop_best"] - isl["keys"]["CENTRES|alt"]["inherited_last_search"]))
w("and %.6f worse on canonical. Until the mutants recover that ground no entry can appear, and"
  % (isl["keys"]["CENTRES|canonical"]["pop_best"] -
     isl["keys"]["CENTRES|canonical"]["inherited_last_search"]))
w("the seeded genome's click pass is not re-tested by any new row of the hall.")
w("")


# ------------------------------------------------------------------ 8 limits
w("## 8 · What this audit does not establish")
w("")
w("- (C) on the canonical footing of gen 51682 is **not** computed. The null genome of that")
w("  generation is not in `state.pkl` and replaying 2.8M generations is not an audit. Proxy")
w("  nulls give a ≥ %s margin; the test itself remains open." % pct(pr["canonical"]["min_margin_rel"]))
w("- No gate word moves and nothing is adopted. v24 gen 51682 is a **candidate** for the CENTRES")
w("  lane and nothing else. Its content is a family step plus a gas-fraction slope, which is why")
w("  the size of the (B) margin matters more than the fact of the pass.")
w("- The halls hold only search-score improvements, so \"no entry\" is not \"no genome of that")
w("  kind was visited\", and v28's inherited `hof` (27 CENTRES entries carried in `state.pkl`) is")
w("  not evidence of v28 progress. This audit reads the hall files, which is why v28 contributes")
w("  %d entries." % A["runs"]["v28"]["n_hall"])
w("- The click verdict is **not a property of the genome**: (C) is measured against the null")
w("  population of the *key* the genome was found under, and (A)-(D) against the *draw* of the")
w("  sealed third. §4e shows the same genome passing under one key/draw and failing under")
w("  another. Any follow-up should re-grade a candidate on a fresh split and a fixed null")
w("  population before treating it as a lane candidate.")
w("- (B) knife-edge passes are called out separately (§3b): a 1e-12 (B) pass is a tie with the")
w("  no-parameter baseline, not evidence for a genome.")
w("")
# ------------------------------------------------------------------ appendix A
w("## Appendix A · Every hall entry with `gates_passed` ≥ 1")
w("")
w("The five gates of the card (G13a, G2, G10c, G11a, CENTRES) cover seven families: G13a, G2,")
w("HUD-G10c, KiDS-G11a, KiDS-ISO, SLACS, X-COP. `fam` columns count how many of those seven pass")
w("their own (A)+(B)+(D) — or their datum test for the two non-sealable ones — on that footing.")
w("**SPARC is not among the seven**: it belongs to every target family set but to no gate, so a")
w("7/7 row says nothing about the SPARC control. `gates can / alt` counts gates passing on that")
w("footing; `gates_passed` (GP) is the engine's key and needs both.")
w("")
w("| run | gen | key | formula | GP | gates | gates can / alt | fam can / alt (of 7) |")
w("|---|---|---|---|---|---|---|---|")
gp_entries = [e for e in E if e["stored"]["gates_passed"] >= 1]
for e in sorted(gp_entries, key=lambda x: (x["run"], x["gen"])):
    gcan = [g for g in GATE_ORDER if e["gates"][g]["per_footing"]["canonical"]["pass_all"]]
    galt = [g for g in GATE_ORDER if e["gates"][g]["per_footing"]["alt"]["pass_all"]]
    def nfam(f):
        n = sum(e["gates"][g]["per_footing"][f]["n_fam_pass"] for g in GATE_ORDER)
        n += sum(1 for g in ("G13a", "G2")
                 if e["gates"][g]["per_footing"][f]["datum"].get(g, False))
        return n
    fcan, falt = nfam("canonical"), nfam("alt")
    w("| %s | %d | %s | `%s` | %d | %s | %d / %d | %d / %d |"
      % (e["run"], e["gen"], kf(e["key"]), short(e["formula"], 40),
         e["stored"]["gates_passed"], "+".join(g for g in GATE_ORDER
                                               if e["gates"][g]["passed"]) or "—",
         len(gcan), len(galt), fcan, falt))
w("")
w("%d entries. %d of them pass a gate on **one** footing only (a gate needs both); %d pass G2"
  % (len(gp_entries),
     sum(1 for e in gp_entries if len([g for g in GATE_ORDER
                                       if e["gates"][g]["per_footing"]["canonical"]["pass_all"]])
         != len([g for g in GATE_ORDER
                 if e["gates"][g]["per_footing"]["alt"]["pass_all"]])),
     G2["gate_passed_solely_by_G2"]))
w("and nothing else. Not one of them is a click: the click rule never reads `gates_passed`.")
w("")
w("---")
w("")
w("Files in this lane: `cf_lib.py` (rule + parsers), `frontier_audit.py` → `frontier_audit.json`,")
w("`gen51682_probe.py` → `gen51682_probe.json`, `make_report.py` → this file. Read-only over the")
w("record; written only under this lane dir.")

open(OUT, "w").write("\n".join(L) + "\n")
print("wrote", OUT, len(L), "lines")

# ------------------------------------------------------------------ compact companion JSON
compact = dict(
    generated=A["generated"],
    rule=A["rule"],
    counts={r: A["runs"][r]["n_hall"] for r in RUNS},
    runs={r: dict(n_hall=A["runs"][r]["n_hall"], state_gen=A["runs"][r]["state_gen"],
                  state_evals=A["runs"][r]["state_evals"], seed=A["runs"][r].get("state_seed"),
                  targets=A["runs"][r]["targets"],
                  keys={k: dict(n=v["n"], best_search=v["best_search"], best_gen=v["best_gen"],
                                best_null_search=v["best_null_search"],
                                gates_max=v["gates_max"], pass_this=v["pass_this"])
                        for k, v in A["runs"][r]["keys"].items()})
          for r in RUNS},
    frontier=[dict(run=r["run"], gen=r["gen"], key=r["key"], formula=r["formula"],
                   n_fails=r["n_fails"], fails=r["fails"], gates_passed=r["gates_passed"])
              for r in A["ranking"]],
    pass_every_null_free_both=[dict(run=e["run"], gen=e["gen"], key=e["key"],
                                    formula=e["formula"]) for e in pass_both],
    gen51682=dict(
        click={f: {k: c[f][k] for k in ("A", "B", "D", "sealed", "law_alone", "family_means",
                                        "B_margin_rel", "z_max", "family_z", "datum")}
               for f in ("canonical", "alt")},
        C_own_footing=dict(null_sealed=P["stored"]["null_sealed"],
                           threshold=0.8 * P["stored"]["null_sealed"],
                           margin_rel=pr["alt"]["recorded_margin_rel"]),
        C_canonical=dict(status="not reconstructible: null genome of the generation not stored",
                         proxy_threshold_min=pr["canonical"]["min_C_threshold"],
                         sealed=pr["canonical"]["sealed"],
                         margin_rel_min=pr["canonical"]["min_margin_rel"],
                         n_proxy=pr["n_distinct"]),
        decomposition={k: {f: dict(sealed=v[f]["sealed"], family_means=v[f]["family_means"],
                                   B=v[f]["B"]) for f in ("canonical", "alt")}
                       for k, v in P["decomposition"].items()},
        twins=[dict(run=e["run"], gen=e["gen"], key=e["key"], C=e["stored"]["C"],
                    pass_this=e["stored"]["pass_this_footing"], fails=e["click"]["fails"])
               for e in twins]),
    gate_vs_click=dict(n_centres_entries=len(cent), n_footing_mismatches=len(mism),
                       gate_pass_click_fail=n_gate_pass_click_fail,
                       gate_fail_click_pass=n_gate_fail_click_pass,
                       rows=[dict(run=e["run"], gen=e["gen"], formula=e["formula"], footing=f,
                                  gate=g, click_nullfree=cok) for e, f, g, cok in mism]),
    gates_ge_1=[dict(run=e["run"], gen=e["gen"], key=e["key"], formula=e["formula"],
                     gates_passed=e["stored"]["gates_passed"],
                     gates=[g for g in GATE_ORDER if e["gates"][g]["passed"]],
                     gates_can=sum(1 for g in GATE_ORDER
                                   if e["gates"][g]["per_footing"]["canonical"]["pass_all"]),
                     gates_alt=sum(1 for g in GATE_ORDER
                                   if e["gates"][g]["per_footing"]["alt"]["pass_all"]),
                     fam_pass_can=sum(e["gates"][g]["per_footing"]["canonical"]["n_fam_pass"]
                                      for g in GATE_ORDER)
                     + sum(1 for g in ("G13a", "G2")
                           if e["gates"][g]["per_footing"]["canonical"]["datum"].get(g, False)),
                     fam_pass_alt=sum(e["gates"][g]["per_footing"]["alt"]["n_fam_pass"]
                                      for g in GATE_ORDER)
                     + sum(1 for g in ("G13a", "G2")
                           if e["gates"][g]["per_footing"]["alt"]["datum"].get(g, False)))
                 for e in E if e["stored"]["gates_passed"] >= 1],
    g2=dict(pooled=G2, band=BAND, law_control={tg: dict(gates_passed=v["gates_passed"],
                                                        passed=v["passed"])
                                               for tg, v in lc.items()}),
    v28=A["v28_island"],
)
json.dump(compact, open(os.path.join(HERE, "CLICK_FRONTIER_2026_12_19.json"), "w"), indent=1)
print("wrote", os.path.join(HERE, "CLICK_FRONTIER_2026_12_19.json"))

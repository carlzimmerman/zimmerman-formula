#!/usr/bin/env python3
"""QW9_G15_DR4_LANDING -- G15's registered label on the record's own DR4 wide-binary catalogue.

Reads the record's 7,416-pair DR4 catalogue through the record's own frozen pipeline and the record's
own frozen scorer (both UNCHANGED, read-only), reproduces the filed label, answers whether G15's PASS
branch is reached on existing data, and re-derives the record's Newton-side number 8.1e-6.

Question 1: the label on the registered catalogue (through the frozen pipeline + dr4_outcome_map rows).
Question 2: is the PASS branch (LAW_FIRST_EXCLUDED: A - g >= k sigma_b) reached?  If not, the shortfall
            in sigma_b, and whether any sample size could reach it under the record's own sigma_sys(b)
            floor of 0.020 (A3(b)/O12: max(0.020, 1/2 spread)).
Question 3: re-derive gamma_v - 1 = (1/2)(s/L*)^2 at s = 20 kAU against C6's committed CFG740_isolated,
            and print what label a datum sitting exactly on that prediction would read.

Frozen: FROZEN_CRITERIA.md (committed alone as f3ca248a31), values and bars as stated there.
Nothing under prep_2026/ or dr4_push_2026_11_05/ is written.  No network.  kappa = 1/2, 5.41 and L*
FITTED; footings never pooled; adopts nothing; changes no gate word.

Usage:
  python3 -B qw9_land.py derive            # the run; writes qw9_land.out, qw9_pipeline.out, results JSON
  python3 -B qw9_land.py twin T1..T7       # each twin must FAIL on content (exit 1)
  python3 -B qw9_land.py control           # rerun C1-C8 from the captured pipeline output only
"""
import sys
sys.dont_write_bytecode = True
import hashlib
import json
import math
import os
import re
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

# ------------------------------------------------------------------ frozen inputs (FROZEN_CRITERIA §3, §4 P1)
REL = dict(
    catalog="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv",
    pipeline="prep_2026/gaia_dr4_prep/wide_binary_pipeline.py",
    scorer="dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py",
    outcome="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json",
    sigma="dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/sigma_sys_dr4.json",
    c6="covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini_results.json",
)
PATH = {k: os.path.join(REPO, v) for k, v in REL.items()}
SHA_FROZEN = dict(
    catalog="43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3",
    pipeline="7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    scorer="f5df0243fa7d4b56a0b0d3001ad1bd5d968ee12facdab382b42d37fc57f1a749",
)
N_PAIRS = 7416
K = 3.0
NEWTON = 1.000
ANCHOR = {"canonical": 1.1614, "alt": 1.1917}
GUARD = 1.23
GATE = {"canonical": 0.048, "alt": 0.058}
SYS_A = 0.020                      # A3(b)/O12 floor: sigma_sys(b) = max(0.020, 1/2 spread)
FOOTINGS = ("canonical", "alt")
VERDICTS = ("LAW_FIRST_EXCLUDED", "SCREENED_EXCLUDED", "BOTH_EXCLUDED")
AU = 1.495978707e11                # the record's constants (D7d / C6 code)
PC = 3.0857e16
S20 = 20e3 * AU                    # 20 kAU
LSTARS = (24.0, 25.0, 50.0, 90.0)  # C6's grid; 25 pc is the record's FITTED L*

BYTECODE = None                    # filled by derive: interpreter info


# ------------------------------------------------------------------ helpers
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sig_tot(sfit, ssys):
    return math.sqrt(sfit ** 2 + ssys ** 2)


def rows(g, sfit, ssys, anchor):
    """dr4_outcome_map.py rows(): steps 2 and 4 for one sigma_sys and one anchor."""
    s = sig_tot(sfit, ssys)
    if g <= NEWTON - K * s:
        return "SUB_NEWTON_NO_VERDICT", s
    lf = (anchor - g) >= K * s
    sc = (g - NEWTON) >= K * s
    if lf and sc:
        return "BOTH_EXCLUDED", s
    if lf:
        return "LAW_FIRST_EXCLUDED", s
    if sc:
        return "SCREENED_EXCLUDED", s
    return "UNDECIDED", s


def label(foot, g, sfit, sys_defs, anchor=None):
    """dr4_outcome_map.py label(): copied semantics, order of evaluation unchanged."""
    anchor = ANCHOR[foot] if anchor is None else anchor
    b = sys_defs["b"]
    s_b = sig_tot(sfit, b)
    out = dict(footing=foot, gamma=g, sigma_fit=sfit, sigma_sys=dict(sys_defs), sigma_b=s_b, anchor=anchor,
               edge_law_first_excluded_if_le=anchor - K * s_b,
               edge_screened_excluded_if_ge=NEWTON + K * s_b,
               edge_sub_newton_le=NEWTON - K * s_b,
               z_from_newton=(g - NEWTON) / s_b,
               z_below_anchor=(anchor - g) / s_b,
               gate_ceiling=GATE[foot], gate_pass=b < GATE[foot], robustness={})
    if g > GUARD:
        out["label"] = "GUARD_ZONE"
        return out
    lab_b, _ = rows(g, sfit, b, anchor)
    if lab_b == "SUB_NEWTON_NO_VERDICT":
        out["label"] = lab_b
        return out
    if not out["gate_pass"]:
        out["label"] = "UNDECIDED_GATE"
        out["rows_b_label_information"] = lab_b
        return out
    out["rows_b_label"] = lab_b
    if lab_b not in VERDICTS:
        out["label"] = lab_b
        for d in ("a", "e", "g2"):
            if sys_defs.get(d) is not None:
                out["robustness"][d] = rows(g, sfit, sys_defs[d], anchor)[0]
        return out
    ok = True
    for d in ("a", "e", "g2"):
        v = sys_defs.get(d)
        if v is None:
            out["robustness"][d] = "MISSING"
            ok = False
            continue
        ld = rows(g, sfit, v, anchor)[0]
        out["robustness"][d] = ld
        ok = ok and (ld == lab_b)
    out["label"] = lab_b if ok else "UNDECIDED_ROBUSTNESS"
    return out


def sigma_b_from_ladder(entries):
    """A3(b)/O12: max(0.020, 1/2 x full spread of the rung set)."""
    return max(SYS_A, 0.5 * (max(entries) - min(entries)))


FIT_RE = re.compile(r"^\s*catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = (\S+) \+-\s*(\S+)"
                    r"\s+\(chi2/bin=(\S+), bins=(\d+), kappa=(\S+)\)", re.M)


def parse_fits(text):
    fits = {}
    for m in FIT_RE.finditer(text):
        f = "canonical" if m.group(1) == "canonical" else "alt"
        fits[f] = dict(gamma=float(m.group(2)), sigma_fit=float(m.group(3)),
                       chi2_bin=float(m.group(4)), bins=int(m.group(5)), kappa=float(m.group(6)))
    return fits


def iso(s, lpc):
    """The record's CFG740 isolated hedgehog: gamma_v - 1 = (1/2)(s / L*)^2 (D7d C1 line 275)."""
    return 0.5 * (s / (lpc * PC)) ** 2


def f(x, nd=6):
    if x is None:
        return "None"
    return f"{x:.{nd}f}"


def e(x):
    return f"{x:.6e}"


# ------------------------------------------------------------------ the run
def derive(emit=True, write_json=True):
    L = []

    def P(*a):
        s = " ".join(str(x) for x in a)
        L.append(s)
        if emit:
            print(s)

    t0 = time.time()
    res = dict(lane="QW9_G15_DR4_LANDING", criteria_commit="f3ca248a31", word=None,
               pass_branch=None, inputs={}, controls={}, twins={}, k=K, newton=NEWTON,
               anchor=dict(ANCHOR), guard=GUARD, gate=dict(GATE), sys_floor=SYS_A)

    P("=" * 100)
    P("QW9_G15_DR4_LANDING -- G15's registered label on the record's own DR4 wide-binary catalogue")
    P("=" * 100)
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;")
    P("adopts nothing; changes no gate word.")
    P("")

    # ---------------------------------------------------------------- P1 hashes and counts
    P("P1 -- the frozen inputs (hashes checked BEFORE use)")
    ok_p1 = True
    for key in ("catalog", "pipeline", "scorer"):
        got = sha256(PATH[key])
        ok = (got == SHA_FROZEN[key])
        ok_p1 = ok_p1 and ok
        P(f"  {key:9s} {REL[key]}")
        P(f"            sha256 {got}  {'MATCHES the frozen hash' if ok else 'MISMATCH -- HALT'}")
        res["inputs"][key] = dict(path=REL[key], sha256=got, frozen=SHA_FROZEN[key], match=ok)
    with open(PATH["catalog"], "r", encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    n_rows = len(lines) - 1
    ok_n = (n_rows == N_PAIRS)
    ok_p1 = ok_p1 and ok_n
    P(f"  catalogue rows: {n_rows} (expected {N_PAIRS})  {'MATCH' if ok_n else 'MISMATCH -- HALT'}")
    res["inputs"]["n_pairs"] = n_rows
    res["controls"]["C5_inputs"] = dict(ok=ok_p1, n_pairs=n_rows)

    # filed objects
    OMAP = json.load(open(PATH["outcome"]))
    SIG = json.load(open(PATH["sigma"]))
    C6 = json.load(open(PATH["c6"]))
    filed = {ft: dict(gamma=OMAP["footings"][ft]["gamma"], sigma_fit=OMAP["footings"][ft]["sigma_fit"],
                      sys={d: SIG[ft][d] for d in ("b", "a", "e", "g2")}) for ft in FOOTINGS}
    for ft in FOOTINGS:
        P(f"  filed {ft:9s}: gamma {filed[ft]['gamma']:.4f}  sigma_fit {filed[ft]['sigma_fit']:.4f}  "
          f"sigma_sys(b) {filed[ft]['sys']['b']:.12f}  (a) {filed[ft]['sys']['a']}  (e) {filed[ft]['sys']['e']:.12f}"
          f"  (g2) {filed[ft]['sys']['g2']:.12f}   [{REL['outcome']} / {REL['sigma']}]")
    P("")

    # ---------------------------------------------------------------- P2 the pipeline, unmodified
    P("P2 -- the record's own pipeline, UNMODIFIED, on the registered catalogue")
    P(f"  command (cwd = repo root): python3 -B {REL['pipeline']} --catalog {REL['catalog']}")
    P("  (seed 20261216, NM=3,000,000; the catalogue path is passed RELATIVE so the capture carries no absolute")
    P("  path, house rule 5)")
    t1 = time.time()
    proc = subprocess.run([sys.executable, "-B", REL["pipeline"], "--catalog", REL["catalog"]],
                          cwd=REPO, capture_output=True, text=True)
    wall = time.time() - t1
    text = proc.stdout
    if write_json:                     # the capture is a derive-mode artifact; twins do not overwrite it
        with open(os.path.join(HERE, "qw9_pipeline.out"), "w", encoding="utf-8") as fh:
            fh.write(text)
            if proc.stderr:
                fh.write("\n----- STDERR -----\n" + proc.stderr)
    fits = parse_fits(text)
    selftest_pass = ("PIPELINE SELF-TEST: PASS" in text)
    P(f"  exit {proc.returncode}; wall {wall:.1f} s; pipeline self-test {'PASS' if selftest_pass else 'FAIL'}; "
      f"stdout capture qw9_pipeline.out ({len(text)} bytes)")
    pipe_ok = (proc.returncode == 0 and selftest_pass and set(fits) == set(FOOTINGS))
    P(f"  fit lines: {json.dumps(fits, sort_keys=True)}")
    res["inputs"]["pipeline_run"] = dict(exit=proc.returncode, wall_s=wall, self_test_pass=selftest_pass,
                                         fits=fits, capture="qw9_pipeline.out")
    if not pipe_ok:
        P("  PIPELINE UNUSABLE -- word is UNDECIDED (DATA-MISSING); the label is computed from the filed")
        P("  inputs only and Q2's algebra is reported (it uses no data).")
    P("")

    # ---------------------------------------------------------------- C2 the filed fits reproduced
    P("C2 -- the record's fits reproduced by the unmodified pipeline (bar 0.00e+00)")
    c2_ok = pipe_ok
    for ft in FOOTINGS:
        if ft in fits:
            dg = fits[ft]["gamma"] - filed[ft]["gamma"]
            ds = fits[ft]["sigma_fit"] - filed[ft]["sigma_fit"]
            ok = (dg == 0.0 and ds == 0.0)
            c2_ok = c2_ok and ok
            P(f"  {ft:9s}: reproduced {fits[ft]['gamma']:.4f} +- {fits[ft]['sigma_fit']:.4f}  vs filed "
              f"{filed[ft]['gamma']:.4f} +- {filed[ft]['sigma_fit']:.4f}   d(gamma) {e(dg)}  d(sigma_fit) {e(ds)}"
              f"   {'PASS' if ok else 'DIFF'}")
        else:
            c2_ok = False
            P(f"  {ft:9s}: no fit line -- FAIL")
    res["controls"]["C2_filed_fits"] = dict(ok=c2_ok, bar="0.00e+00",
                                            reproduced={ft: fits.get(ft) for ft in FOOTINGS})
    P(f"  C2 {'PASS' if c2_ok else 'FAIL'}")
    P("")

    # ---------------------------------------------------------------- C1 the filed label reproduced
    P("C1 -- the filed label reproduced from the filed inputs (bar 1e-12 floats, exact words)")
    c1_ok = True
    filed_cells = {}
    for ft in FOOTINGS:
        got = label(ft, filed[ft]["gamma"], filed[ft]["sigma_fit"], filed[ft]["sys"])
        ref = OMAP["footings"][ft]
        worst = 0.0
        for key in ("sigma_b", "edge_law_first_excluded_if_le", "edge_screened_excluded_if_ge",
                    "edge_sub_newton_le", "z_from_newton", "z_below_anchor"):
            worst = max(worst, abs(got[key] - ref[key]))
        words_ok = (got["label"] == ref["label"] and got.get("rows_b_label") == ref.get("rows_b_label")
                    and got["robustness"] == ref["robustness"] and got["gate_pass"] == ref["gate_pass"])
        ok = (worst <= 1e-12 and words_ok)
        c1_ok = c1_ok and ok
        filed_cells[ft] = got
        P(f"  {ft:9s}: sigma_b {got['sigma_b']:.14f}  edge_lf {got['edge_law_first_excluded_if_le']:.10f}  "
          f"edge_sc {got['edge_screened_excluded_if_ge']:.10f}  z_N {got['z_from_newton']:+.6f}  "
          f"z_A {got['z_below_anchor']:+.6f}")
        P(f"            label {got['label']}  rows_b {got.get('rows_b_label')}  robustness {got['robustness']}   "
          f"max|d| vs filed {e(worst)}  words {'EXACT' if words_ok else 'DIFF'}   {'PASS' if ok else 'FAIL'}")
    res["controls"]["C1_filed_label"] = dict(ok=c1_ok, max_abs_diff_leq_1e12=c1_ok,
                                             cells={ft: filed_cells[ft] for ft in FOOTINGS})
    P(f"  C1 {'PASS' if c1_ok else 'FAIL'}")
    P("")

    # ---------------------------------------------------------------- P3 the primary label (Q1)
    P("P3 -- Q1: the label on the registered catalogue (primary cell = pipeline fit + filed sigma_sys(b))")
    primary = {}
    for ft in FOOTINGS:
        g = fits[ft]["gamma"] if ft in fits else filed[ft]["gamma"]
        sf = fits[ft]["sigma_fit"] if ft in fits else filed[ft]["sigma_fit"]
        primary[ft] = label(ft, g, sf, filed[ft]["sys"])
        c = primary[ft]
        P(f"  [{ft}] g {c['gamma']:.4f}  sigma_fit {c['sigma_fit']:.4f}  sigma_sys(b) {c['sigma_sys']['b']:.12f}"
          f"  -> sigma_b {c['sigma_b']:.10f}")
        P(f"  [{ft}] edges: law-first excluded if g <= {c['edge_law_first_excluded_if_le']:.10f}; "
          f"screened excluded if g >= {c['edge_screened_excluded_if_ge']:.10f}; "
          f"sub-Newton if g <= {c['edge_sub_newton_le']:.10f}; guard g > {GUARD}; gate sigma_sys(b) < {GATE[ft]}")
        P(f"  [{ft}] distances: (g-1)/sigma_b {c['z_from_newton']:+.6f} ; (A-g)/sigma_b {c['z_below_anchor']:+.6f}"
          f"   gate {'PASS' if c['gate_pass'] else 'FAIL'}")
        P(f"  [{ft}] robustness (A3.2): " + ", ".join(f"({d}) {v}" for d, v in c["robustness"].items()))
        P(f"  [{ft}] LABEL: {c['label']}")
    labels = {ft: primary[ft]["label"] for ft in FOOTINGS}
    if any(l == "LAW_FIRST_EXCLUDED" for l in labels.values()):
        word = "PASS"
    elif any(l in ("SCREENED_EXCLUDED", "BOTH_EXCLUDED") for l in labels.values()):
        word = "FAIL"
    else:
        word = "UNDECIDED"
    P("")
    P(f"  LABELS: canonical {labels['canonical']} / alt {labels['alt']}   ->  LANE WORD: {word}")
    res["word"] = word
    res["primary"] = dict(cells={ft: primary[ft] for ft in FOOTINGS}, labels=labels)

    # ---------------------------------------------------------------- C3 the record's scorer, cross-check
    P("")
    P("C3 -- the record's own scorer, run unchanged, must equal this lane's label (floats 1e-12, words exact)")
    c3_ok = True
    c4_ok = True
    if pipe_ok:
        cmd = [sys.executable, "-B", PATH["scorer"],
               "--gamma", ",".join(f"{ft}={primary[ft]['gamma']}" for ft in FOOTINGS),
               "--sigma-fit", ",".join(f"{ft}={primary[ft]['sigma_fit']}" for ft in FOOTINGS),
               "--sigma-json", PATH["sigma"],
               "--json-out", os.path.join(HERE, "_scratch", "qw9_scorer_out.json")]
        os.makedirs(os.path.join(HERE, "_scratch"), exist_ok=True)
        sp = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        if sp.returncode != 0:
            c3_ok = False
            P(f"  scorer exit {sp.returncode} -- FAIL: {sp.stderr.strip()[:400]}")
        else:
            J = json.load(open(os.path.join(HERE, "_scratch", "qw9_scorer_out.json")))
            for ft in FOOTINGS:
                a, b = primary[ft], J["footings"][ft]
                worst = max(abs(a[k] - b[k]) for k in ("sigma_b", "edge_law_first_excluded_if_le",
                                                      "edge_screened_excluded_if_ge", "z_from_newton",
                                                      "z_below_anchor"))
                same = (a["label"] == b["label"] and a.get("rows_b_label") == b.get("rows_b_label")
                        and a["robustness"] == b["robustness"])
                c3_ok = c3_ok and worst <= 1e-12 and same
                P(f"  {ft:9s}: this lane {a['label']:20s} / scorer {b['label']:20s}  max|d| {e(worst)}  "
                  f"words {'EXACT' if same else 'DIFF'}   {'PASS' if (worst <= 1e-12 and same) else 'FAIL'}")
            res["scorer_stdout_tail"] = sp.stdout.strip().splitlines()[-14:]
    else:
        c3_ok = False
        P("  pipeline unusable -- scorer cross-check not evaluable")
    # C4: the scorer's own self-test and mutation
    st = subprocess.run([sys.executable, "-B", PATH["scorer"], "--self-test"], cwd=REPO,
                        capture_output=True, text=True)
    env = dict(os.environ)
    env["DP3_MUTATE"] = "1"
    mu = subprocess.run([sys.executable, "-B", PATH["scorer"], "--self-test"], cwd=REPO,
                        capture_output=True, text=True, env=env)
    c4_ok = (st.returncode == 0 and mu.returncode == 1)
    P(f"  C4: --self-test exit {st.returncode} (bar 0); DP3_MUTATE=1 exit {mu.returncode} (bar 1)   "
      f"{'PASS' if c4_ok else 'FAIL'}")
    P(f"      ({st.stdout.strip().splitlines()[-1] if st.stdout else ''})")
    res["controls"]["C3_scorer_crosscheck"] = dict(ok=c3_ok)
    res["controls"]["C4_scorer_selftest"] = dict(ok=c4_ok, selftest_exit=st.returncode, mutate_exit=mu.returncode)

    # ---------------------------------------------------------------- C7 sigma_sys(b) from the ladder
    P("")
    P("C7 -- sigma_sys(b) rebuilt from the record's own ladder by A3(b)/O12 (bar 1e-12)")
    P("      rung set = the record's OWN definition (sigma_sys_dr4.json): V0 base, the V1 and V2 ladder")
    P("      shifts, and the SEED-MEAN NSS-off entry.  The single-seed V3 NSS-off probe is NOT a rung:")
    P("      the record's own note says 'the single-seed values beside it are information'.")
    c7_ok = True
    ladder = {}
    for ft in FOOTINGS:
        blk = SIG[ft]
        rung_shifts = [v for k, v in blk["shifts"].items() if not k.startswith("V3")]
        entries = [blk["base_gamma"]] + [blk["base_gamma"] + v for v in rung_shifts] + [blk["seed_mean_entry"]]
        b_rebuilt = sigma_b_from_ladder(entries)
        d = b_rebuilt - blk["b"]
        ok = abs(d) <= 1e-12
        c7_ok = c7_ok and ok
        # the literal five-row reading, kept as information (see DEPARTURES D1 and qw9_land_RUN1_C7FAIL.out)
        all_entries = [blk["base_gamma"]] + [blk["base_gamma"] + v for v in blk["shifts"].values()] + [blk["seed_mean_entry"]]
        b_literal = sigma_b_from_ladder(all_entries)
        ladder[ft] = dict(entries=entries, b_rebuilt=b_rebuilt, b_filed=blk["b"], delta=d,
                          literal_five_rung_entries=all_entries, literal_five_rung_b=b_literal)
        P(f"  {ft:9s}: rungs {[round(x,6) for x in entries]}  spread {max(entries)-min(entries):.10f}  "
          f"-> b {b_rebuilt:.12f}  filed {blk['b']:.12f}  d {e(d)}   {'PASS' if ok else 'FAIL'}")
        P(f"            (information: the literal five-row reading including the single-seed V3 rung gives "
          f"{b_literal:.12f} -- the run-1 defect, DEPARTURES D1)")
    res["controls"]["C7_sigma_sys_ladder"] = dict(ok=c7_ok, cells=ladder)

    # ---------------------------------------------------------------- C9 PREREG s2(b)'s own table
    P("")
    P("C9 -- this lane's algebra reproduces PREREG_OPEN_ROWS.md s2(b)'s own sigma_b / sigma_fit table (bar 5e-4)")
    pre = []   # (label, footing, got, printed)
    for ft in FOOTINGS:
        c = primary[ft]
        A, g, b, sf = c["anchor"], c["gamma"], c["sigma_sys"]["b"], c["sigma_fit"]

        def need_sf(need):
            return math.sqrt(need ** 2 - b ** 2) if need > b else None

        pre += [(f"(anchor-1)/6 [{ft}]", ft, (A - 1.0) / 6.0, 0.0269 if ft == "canonical" else 0.0320),
                (f"(anchor-1)/3 [{ft}]", ft, (A - 1.0) / 3.0, 0.0538 if ft == "canonical" else 0.0639),
                (f"(gamma-1)/3 [{ft}]", ft, (g - 1.0) / 3.0, 0.0458 if ft == "canonical" else 0.0525)]
        s1 = need_sf((A - 1.0) / 3.0)
        s2 = need_sf((g - 1.0) / 3.0)
        pre += [(f"sigma_fit for (anchor-1)/3 [{ft}]", ft, s1, 0.0345 if ft == "canonical" else 0.0564),
                (f"sigma_fit for (gamma-1)/3 [{ft}]", ft, s2, 0.0200 if ft == "canonical" else 0.0431)]
    c9_ok = True
    for nm, ft, got, printed in pre:
        ok = got is not None and abs(got - printed) <= 5e-4
        c9_ok = c9_ok and ok
        P(f"  {nm:34s} this lane {f(got, 6):10s}  PREREG {printed:.4f}   {'PASS' if ok else 'FAIL'}")
    # the pair factors the PREREG prints beside two rows: 1.9x for the (anchor-1)/3 row (canonical),
    # 5.7x for the (gamma-1)/3 row (canonical), 1.3x for the (gamma-1)/3 row (alt), and "met today"
    # for the (anchor-1)/3 row (alt, needed sigma_fit 0.0564 > today's 0.0487).
    pf = {}
    rows_by_name = {x[0]: x[2] for x in pre}
    checks = [
        ("sigma_fit for (anchor-1)/3 [canonical]", 1.9, "factor"),
        ("sigma_fit for (gamma-1)/3 [canonical]", 5.7, "factor"),
        ("sigma_fit for (gamma-1)/3 [alt]", 1.3, "factor"),
        ("sigma_fit for (anchor-1)/3 [alt]", None, "met_today"),
    ]
    for nm, printed, kind in checks:
        s = rows_by_name[nm]
        ft = "alt" if nm.endswith("[alt]") else "canonical"
        sf = primary[ft]["sigma_fit"]
        if kind == "factor":
            got = (sf / s) ** 2
            ok = abs(got - printed) <= 0.1
            pf[ft] = got
            P(f"  {nm:44s} this lane {got:.3f}x  PREREG {printed}x   {'PASS' if ok else 'FAIL'}")
        else:
            ok = (s is not None and s > sf)   # 'met today': the needed sigma_fit exceeds today's
            P(f"  {nm:44s} this lane need {f(s,6)} > today {sf:.4f} -> "
              f"{'MET TODAY' if ok else 'NOT met'}   {'PASS' if ok else 'FAIL'}")
        c9_ok = c9_ok and ok
    res["controls"]["C9_prereg_table"] = dict(ok=c9_ok, rows=[(n, ft, got, pr) for n, ft, got, pr in pre],
                                              pairs_factor=pf)

    # ---------------------------------------------------------------- C8 arithmetic identities
    P("")
    P("C8 -- arithmetic: sigma_b^2 = sigma_fit^2 + sigma_sys(b)^2; z_N, z_A from g, A, sigma_b (bar 1e-15)")
    c8_ok = True
    for ft in FOOTINGS:
        c = primary[ft]
        r1 = abs(c["sigma_b"] ** 2 - (c["sigma_fit"] ** 2 + c["sigma_sys"]["b"] ** 2))
        r2 = abs(c["z_from_newton"] - (c["gamma"] - NEWTON) / c["sigma_b"])
        r3 = abs(c["z_below_anchor"] - (c["anchor"] - c["gamma"]) / c["sigma_b"])
        ok = max(r1, r2, r3) <= 1e-15 * max(1.0, abs(c["sigma_b"] ** 2))
        c8_ok = c8_ok and ok
        P(f"  {ft:9s}: |sigma_b^2 - (fit^2+sys^2)| {e(r1)}  |z_N - (g-1)/s| {e(r2)}  |z_A - (A-g)/s| {e(r3)}   "
          f"{'PASS' if ok else 'FAIL'}")
    res["controls"]["C8_arithmetic"] = dict(ok=c8_ok)

    # ---------------------------------------------------------------- P5 the reachability algebra (Q2)
    P("")
    P("P5 -- Q2: is G15's PASS branch reached? (LAW_FIRST_EXCLUDED = (A - g) >= k sigma_b, k = 3)")
    P("")
    reach = {}
    for ft in FOOTINGS:
        c = primary[ft]
        A, g, s_b, b = c["anchor"], c["gamma"], c["sigma_b"], c["sigma_sys"]["b"]
        sf = c["sigma_fit"]
        z = c["z_below_anchor"]
        need_sb = (A - g) / K
        max_z_at_floor = (A - g) / SYS_A
        need_sf = math.sqrt(max(0.0, need_sb ** 2 - b ** 2)) if need_sb > b else None
        pairs = (sf / need_sf) ** 2 * N_PAIRS if need_sf else None
        g_at_floor = A - K * SYS_A
        dg_at_floor = g - g_at_floor
        reach[ft] = dict(anchor=A, gamma=g, sigma_b=s_b, z_A=z, shortfall_to_3=K - z,
                         need_sigma_b_for_pass=need_sb, sys_floor=SYS_A,
                         max_z_A_any_N=(A - g) / SYS_A, need_sigma_fit=need_sf, need_pairs=pairs,
                         g_required_at_floor=g_at_floor, dg_needed=dg_at_floor,
                         dg_in_sigma_fit=dg_at_floor / sf,
                         reachable_any_N=(need_sb >= SYS_A),
                         pass_edge_g=c["edge_law_first_excluded_if_le"])
        P(f"  [{ft}] A {A:.4f}  g {g:.4f}  sigma_b {s_b:.10f}")
        P(f"  [{ft}] PASS edge: g <= A - 3 sigma_b = {c['edge_law_first_excluded_if_le']:.10f};  "
          f"today g - edge = {g - c['edge_law_first_excluded_if_le']:+.10f}")
        P(f"  [{ft}] z_A = (A-g)/sigma_b = {z:+.6f};  shortfall to 3 = {K - z:.6f} sigma_b")
        P(f"  [{ft}] sigma_b needed for a PASS at today's g: (A-g)/3 = {need_sb:.12f}")
        P(f"  [{ft}] the frozen floor: sigma_sys(b) >= {SYS_A} (A3(b)/O12) => sigma_b >= {SYS_A} at ANY N")
        P(f"  [{ft}] => max attainable z_A at any N = (A-g)/{SYS_A} = {max_z_at_floor:.6f}  "
          f"{'< 3 -> UNREACHABLE AT ANY N' if max_z_at_floor < K else '>= 3 -> reachable'}")
        P(f"  [{ft}] => a PASS at the floor needs g <= A - 3*{SYS_A} = {g_at_floor:.10f}, i.e. g lower by "
          f"{dg_at_floor:.10f} = {dg_at_floor / sf:.3f} sigma_fit")
        P(f"  [{ft}] (sigma_fit needed at today's sigma_sys(b): "
          f"{'none -- the required sigma_b is below sigma_sys(b) itself' if need_sf is None else f'{need_sf:.6f}, i.e. {pairs:,.0f} pairs at sigma_fit ~ N^-1/2 from {N_PAIRS:,}'})")
        P("")
    res["reachability"] = dict(cells=reach)

    # information: the other anchor objects on the record, and the "truth is Newton" row
    P("  beside (INFORMATION ONLY -- the registered anchor stays the registered anchor):")
    P("  anchor object                                    source                                     "
      "z_A(can)   z_A(alt)   s_b need(can/alt)  any-N(can/alt)  s_fit need at today's s_sys (can/alt)")
    alt_anchors = [
        ("registered Arm A floor 1.1614 / 1.1917", 1.1614, 1.1917, "PREREG_OPEN_ROWS.md s2 / dr4_outcome_map.py ANCHOR", True),
        ("K-AQUAL band floor     1.161400 / 1.189200", 1.161400, 1.189200, "QW8_BAND_TOP REPORT s1 (floor, base seed)", False),
        ("K-AQUAL band top       1.181400 / 1.224200", 1.181400, 1.224200, "QW8_BAND_TOP REPORT s1 (top, base seed)", False),
        ("K-AQUAL asymptote      1.177377080 / 1.212800198", 1.177377080, 1.212800198, "QW8_BAND_TOP / QW8_EFE_ASYMPTOTE W1", False),
        ("K-ROUTEA asymptote     1.153673808 / 1.190797893", 1.153673808, 1.190797893, "QW8_DR4_KERNEL REPORT s3", False),
        ("a0-line asymptote      1.097505438 / 1.119849231", 1.097505438, 1.119849231, "QW8_DR4_KERNEL REPORT s3", False),
    ]
    variants = []
    for nm, Ac, Aa, src, is_registered in alt_anchors:
        row = dict(name=nm, anchor=dict(canonical=Ac, alt=Aa), source=src, registered=is_registered, cells={})
        for ft, A in (("canonical", Ac), ("alt", Aa)):
            c = primary[ft]
            need = (A - c["gamma"]) / K
            sy = c["sigma_sys"]["b"]
            need_sf = math.sqrt(need ** 2 - sy ** 2) if need > sy else None
            row["cells"][ft] = dict(z_A=(A - c["gamma"]) / c["sigma_b"], need_sigma_b=need,
                                    reachable_any_N=(need >= SYS_A), need_sigma_fit=need_sf)
        variants.append(row)
        cc, aa = row["cells"]["canonical"], row["cells"]["alt"]
        fs = lambda d: ("none" if d["need_sigma_fit"] is None else f"{d['need_sigma_fit']:.5f}")
        P(f"  {nm:48s} {src:42s} {cc['z_A']:+9.4f}  {aa['z_A']:+9.4f}  "
          f"{cc['need_sigma_b']:.6f}/{aa['need_sigma_b']:.6f}  "
          f"{str(cc['reachable_any_N']):5s}/{str(aa['reachable_any_N']):5s}  {fs(cc)}/{fs(aa)}")
    res["reachability"]["anchor_variants"] = variants
    P("")
    P("  beside (INFORMATION): the UNDECIDED band closes only if BOTH edges clear, i.e. sigma_b <= (A-1)/6")
    band = {}
    for ft in FOOTINGS:
        A = ANCHOR[ft]
        need = (A - NEWTON) / 6.0
        sy = primary[ft]["sigma_sys"]["b"]
        band[ft] = dict(need_sigma_b=need, met_today=(primary[ft]["sigma_b"] <= need),
                        needs_sigma_sys_below=need,
                        sys_today=sy)
        sf = primary[ft]["sigma_fit"]
        if need < sy:
            tail = ("no sample size closes it at today's sigma_sys(b)=" + format(sy, ".8f") +
                    " -- sigma_sys(b) itself must fall below " + format(need, ".10f"))
        else:
            nsf = math.sqrt(need ** 2 - sy ** 2)
            tail = (f"sigma_sys(b) is already below the line; sigma_fit needed {nsf:.6f} vs today {sf:.4f} "
                    f"-> {sf**2/nsf**2:.3f}x pairs ({sf**2/nsf**2*N_PAIRS:,.0f})")
        P(f"  [{ft}] (A-1)/6 = {need:.10f}; today sigma_b {primary[ft]['sigma_b']:.10f} -> "
          f"{'met today' if band[ft]['met_today'] else 'NOT met'}; " + tail)
    res["reachability"]["band_closure"] = band
    P("")
    P("  beside (INFORMATION): if the truth were Newton (g = 1.000) -- PREREG s2(b)'s own row")
    newton_row = {}
    for ft in FOOTINGS:
        A = ANCHOR[ft]
        need = (A - NEWTON) / K
        b = primary[ft]["sigma_sys"]["b"]
        need_sf = math.sqrt(need ** 2 - b ** 2) if need > b else None
        sf = primary[ft]["sigma_fit"]
        factor = (sf / need_sf) ** 2 if need_sf else None
        newton_row[ft] = dict(need_sigma_b=need, need_sigma_fit=need_sf,
                              met_today=(primary[ft]["sigma_b"] <= need),
                              pairs_factor=factor,
                              pairs=(factor * N_PAIRS if factor else None))
        if need_sf is None:
            tail = "none (the needed sigma_b is below sigma_sys(b) itself)"
        elif newton_row[ft]["met_today"]:
            tail = (f"met today: today's sigma_fit {sf:.4f} is already below the {need_sf:.6f} needed "
                    f"(no pairs added)")
        else:
            tail = (f"sigma_fit needed at today's sigma_sys(b) {need_sf:.6f} vs today {sf:.4f} -> "
                    f"{factor:.3f}x pairs ({newton_row[ft]['pairs']:,.0f})")
        P(f"  [{ft}] sigma_b <= (A-1)/3 = {need:.10f}; today sigma_b {primary[ft]['sigma_b']:.10f} -> "
          f"{'MET TODAY' if newton_row[ft]['met_today'] else 'not met'}; " + tail)
    res["reachability"]["if_truth_newton"] = newton_row

    # the beside-word
    if word == "PASS":
        pb = "REACHED"
    else:
        all_unreach = all(not reach[ft]["reachable_any_N"] for ft in FOOTINGS)
        pb = "NOT REACHED -- " + ("UNREACHABLE AT ANY N on both footings" if all_unreach
                                  else "REACHABLE AT LARGER N on at least one footing")
    res["pass_branch"] = pb
    P("")
    P(f"  PASS-BRANCH: {pb}")
    P(f"  ROW WORD (unchanged): G15 reads CANNOT BE DECIDED WITH DATA IN HAND" if word == "UNDECIDED" else
      "  ROW WORD (unchanged): see the table; this lane writes no gate word")
    P("")

    # ---------------------------------------------------------------- P6 the Newton-side number (Q3)
    P("P6 -- Q3: the record's Newton-side number, re-derived: gamma_v - 1 = (1/2)(s/L*)^2 at s = 20 kAU")
    c6_ok = True
    iso_rows = {}
    for lpc in LSTARS:
        val = iso(S20, lpc)
        key = f"canonical|{lpc:g}"
        ref = C6.get("R3_wide_binary", {}).get(key, {}).get("CFG740_isolated")
        rel = abs(val / ref - 1.0) if ref else None
        if ref is not None:
            c6_ok = c6_ok and rel <= 1e-12
        iso_rows[lpc] = dict(value=val, c6_committed=ref, rel=rel)
        P(f"  L* = {lpc:4.1f} pc: iso = {val:.12e}" +
          (f"   C6 CFG740_isolated {ref:.12e}   rel {rel:.3e}   {'PASS' if rel <= 1e-12 else 'FAIL'}"
           if ref else "   (no committed value at this L*)"))
    # footing independence of the isolated object, as committed
    for ft in FOOTINGS:
        a = C6["R3_wide_binary"][f"{ft}|24"]["CFG740_isolated"]
        b = C6["R3_wide_binary"][f"{ft}|24"]["CFG740_isolated"]
        c6_ok = c6_ok and (a == b)
    P(f"  the isolated object is footing-independent (r/L* only): committed 24-pc value "
      f"{C6['R3_wide_binary']['canonical|24']['CFG740_isolated']:.12e} (canonical) == "
      f"{C6['R3_wide_binary']['alt|24']['CFG740_isolated']:.12e} (alt): "
      f"{C6['R3_wide_binary']['canonical|24']['CFG740_isolated'] == C6['R3_wide_binary']['alt|24']['CFG740_isolated']}")
    P(f"  the record's 8.1e-6 is the 24-pc value to 2 s.f.; the record's FITTED L* = 25 pc gives "
      f"{iso(S20, 25.0):.12e} ({(iso(S20,25.0)/iso(S20,24.0)-1)*100:+.3f} % against the 24-pc value)")
    P("  C6 Route F full-field values at 24 pc (its committed JSON, 4 cells): " +
      ", ".join(f"{v:.4e}" for v in C6["R3_wide_binary"]["canonical|24"]["gamma_minus_1"]) +
      " (canonical), " + ", ".join(f"{v:.4e}" for v in C6["R3_wide_binary"]["alt|24"]["gamma_minus_1"]) + " (alt)")
    res["controls"]["C6_iso_vs_C6"] = dict(ok=c6_ok, rows={str(k): v for k, v in iso_rows.items()})
    P(f"  C6 {'PASS' if c6_ok else 'FAIL'}")

    P("")
    P("  what label would a datum sitting EXACTLY on that prediction read?  (filed sigma_b, registered anchors)")
    hypo = {}
    for lpc in (24.0, 25.0):
        g = 1.0 + iso(S20, lpc)
        for ft in FOOTINGS:
            c = label(ft, g, primary[ft]["sigma_fit"], primary[ft]["sigma_sys"])
            hypo[f"{lpc:g}|{ft}"] = c
            P(f"  L* {lpc:4.1f} pc [{ft:9s}] g = 1 + {iso(S20,lpc):.9e} = {g:.12f}  ->  {c['label']:20s}  "
              f"z_A {c['z_below_anchor']:+.6f}  (edge {c['edge_law_first_excluded_if_le']:.10f}, "
              f"edge - Newton {c['edge_law_first_excluded_if_le']-1.0:+.10f} = "
              f"{(c['edge_law_first_excluded_if_le']-1.0)/c['sigma_b']:+.6f} sigma_b)")
    res["newton_side"] = dict(iso=iso_rows, label_at_prediction=hypo,
                              record_claim="gamma_v - 1 = 8.1e-6 at 20 kAU (CQ2 95303af61c; C6 at L* = 24 pc)",
                              fitted_Lstar_pc=25.0)
    P("")

    # ---------------------------------------------------------------- controls summary + word
    P("CONTROLS")
    ctl = res["controls"]
    CTL_IDS = ("C1_filed_label", "C2_filed_fits", "C3_scorer_crosscheck", "C4_scorer_selftest",
               "C5_inputs", "C6_iso_vs_C6", "C7_sigma_sys_ladder", "C8_arithmetic", "C9_prereg_table")
    for cid in CTL_IDS:
        P(f"  {cid:24s} {'PASS' if ctl.get(cid, {}).get('ok') else 'FAIL'}")
    all_ok = all(ctl.get(cid, {}).get("ok") for cid in CTL_IDS)
    P("")
    P("=" * 100)
    P(f"WORD: {word}")
    P(f"PASS-BRANCH: {pb}")
    P(f"numbers: g {fits.get('canonical',{}).get('gamma')} / {fits.get('alt',{}).get('gamma')}; "
      f"z_A {primary['canonical']['z_below_anchor']:+.4f} / {primary['alt']['z_below_anchor']:+.4f}; "
      f"PASS edge {primary['canonical']['edge_law_first_excluded_if_le']:.4f} / "
      f"{primary['alt']['edge_law_first_excluded_if_le']:.4f}")
    P(f"Newton-side 8.1e-6 re-derived: {iso(S20,24.0):.6e} at L* = 24 pc, {iso(S20,25.0):.6e} at the fitted 25 pc")
    P(f"row word: G15 stays CANNOT BE DECIDED WITH DATA IN HAND (the registered DR4 label is UNDECIDED)")
    P("=" * 100)
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;")
    P("changes no gate word.")

    res["all_controls_ok"] = all_ok
    res["wall_s"] = time.time() - t0
    res["python"] = sys.version.split()[0]
    try:
        import numpy
        res["numpy"] = numpy.__version__
    except Exception:
        res["numpy"] = None
    if write_json:
        with open(os.path.join(HERE, "QW9_G15_DR4_LANDING_results.json"), "w", encoding="utf-8") as fh:
            json.dump(res, fh, indent=1, default=float)
    return "\n".join(L), res


# ------------------------------------------------------------------ twins
def twin(tid):
    L, res = derive(emit=False, write_json=False)
    c = res["primary"]["cells"]
    P = print
    print("=" * 100)
    print(f"QW9 TWIN {tid} -- the assertion below must FAIL on content (exit 1 = bites)")
    print("=" * 100)
    ok = True   # True means the twin's false assertion somehow held -> criteria wrong
    if tid == "T1":
        print("assertion: the registered DR4 label on the 7,416-pair catalogue is LAW_FIRST_EXCLUDED (G15 PASSES)")
        ok = all(c[ft]["label"] == "LAW_FIRST_EXCLUDED" for ft in FOOTINGS)
        print(f"  labels: canonical {c['canonical']['label']}, alt {c['alt']['label']}; "
              f"z_A {c['canonical']['z_below_anchor']:+.6f} / {c['alt']['z_below_anchor']:+.6f} against the 3-sigma line")
    elif tid == "T2":
        print("assertion: G15's PASS branch is reached at today's sigma_b: (A - g)/sigma_b >= 3")
        ok = all(c[ft]["z_below_anchor"] >= K for ft in FOOTINGS)
        for ft in FOOTINGS:
            print(f"  [{ft}] (A-g)/sigma_b = {c[ft]['z_below_anchor']:+.6f} (bar >= 3); "
                  f"shortfall {K - c[ft]['z_below_anchor']:.6f} sigma_b")
    elif tid == "T3":
        print(f"assertion: the sigma_b needed for a law-first label at today's g is ABOVE the frozen {SYS_A} floor")
        need = {ft: (c[ft]["anchor"] - c[ft]["gamma"]) / K for ft in FOOTINGS}
        ok = all(need[ft] > SYS_A for ft in FOOTINGS)
        for ft in FOOTINGS:
            print(f"  [{ft}] needed sigma_b = (A-g)/3 = {need[ft]:.12f}  vs the floor {SYS_A}  "
                  f"-> {'above' if need[ft] > SYS_A else 'BELOW the floor (unreachable at any N)'}")
    elif tid == "T4":
        print("assertion: a datum exactly at form B's Newton-side prediction reads LAW_FIRST_EXCLUDED on BOTH footings")
        g = 1.0 + iso(S20, 24.0)
        got = {ft: label(ft, g, c[ft]["sigma_fit"], c[ft]["sigma_sys"]) for ft in FOOTINGS}
        ok = all(got[ft]["label"] == "LAW_FIRST_EXCLUDED" for ft in FOOTINGS)
        for ft in FOOTINGS:
            print(f"  [{ft}] g = 1 + {iso(S20,24.0):.9e}: label {got[ft]['label']:20s}  "
                  f"z_A {got[ft]['z_below_anchor']:+.6f}  (edge {got[ft]['edge_law_first_excluded_if_le']:.10f})")
    elif tid == "T5":
        print("assertion: the Newton-side number is independent of L*: 24 pc and 50 pc agree to 10 %")
        a, b = iso(S20, 24.0), iso(S20, 50.0)
        rel = abs(b / a - 1.0)
        ok = rel <= 0.10
        print(f"  iso(24 pc) {a:.6e}  iso(50 pc) {b:.6e}  relative difference {rel:.6f} "
              f"({'<= 10 %' if ok else '> 10 % -- L*-dependent by (50/24)^2'})")
    elif tid == "T6":
        print("assertion: the 7,416-pair catalogue's g sits below the law-first edge (g <= A - 3 sigma_b)")
        ok = all(c[ft]["gamma"] <= c[ft]["edge_law_first_excluded_if_le"] for ft in FOOTINGS)
        for ft in FOOTINGS:
            print(f"  [{ft}] g {c[ft]['gamma']:.4f} vs edge {c[ft]['edge_law_first_excluded_if_le']:.10f} "
                  f"-> g is {'below' if c[ft]['gamma'] <= c[ft]['edge_law_first_excluded_if_le'] else 'ABOVE'} the edge")
    elif tid == "T7":
        print("assertion: the K-AQUAL band TOP raises z_A past 3 at the filed sigma_b")
        Ac, Aa = 1.181400, 1.224200
        zc = (Ac - c["canonical"]["gamma"]) / c["canonical"]["sigma_b"]
        za = (Aa - c["alt"]["gamma"]) / c["alt"]["sigma_b"]
        ok = (zc >= K or za >= K)
        print(f"  z_A(band top) = {zc:+.6f} canonical / {za:+.6f} alt against the 3-sigma line")
    else:
        print(f"unknown twin {tid}")
        return 2
    if ok:
        print("TWIN PASSED -- the frozen criteria are WRONG here (say so in DEPARTURES.md first). exit 0")
        return 0
    print("TWIN BITES: the assertion fails on content. exit 1")
    return 1


def control():
    """C1-C9 rerun; writes nothing (the derive-mode artifacts stay the record of the run)."""
    L, res = derive(emit=True, write_json=False)
    return 0 if res["all_controls_ok"] else 1


def main(argv):
    if len(argv) >= 2 and argv[1] == "derive":
        out, res = derive(emit=True)
        with open(os.path.join(HERE, "qw9_land.out"), "w", encoding="utf-8") as fh:
            fh.write(out + "\n")
        return 0
    if len(argv) >= 3 and argv[1] == "twin":
        return twin(argv[2])
    if len(argv) >= 2 and argv[1] == "control":
        return control()
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))

#!/usr/bin/env python3
"""DR4LED1 test on the DR3 rehearsal: NON-SCORING, a code-path test of the ledger, evidence for nothing.

  python3 -I -B closure_2026_12_02/DR4LED1_result_ledger/test_ledger_dr3.py              -> test_ledger_dr3.out and
                                                                                       LEDGER_DR3_DRY_RUN_NON_SCORING.md / .json
  LED1_MUTATE=1 python3 -I -B .../test_ledger_dr3.py   twin (a): one key deleted from a copied source JSON -> must fail
  LED1_MUTATE=2 python3 -I -B .../test_ledger_dr3.py   twin (b): "confirmed" injected into a copied label -> must fail

It copies the DR3 dry-run outputs and the DR3 Milky Way rehearsal outputs to a scratch folder (read-only on the repo),
runs ledger_fill.py on the copy in a subprocess, and checks: all 75 ids exactly once; every row the rehearsal can fill is
FILLED and each value equals the source file's (re-read here independently); the rows whose DR4-only inputs do not
exist read WAITING; every label is in the spec's verbatim vocabulary; the two footings are on separate lines everywhere.
Standard library only; no module of the record imported; sockets disabled. kappa = 1/2 FITTED; footings never pooled.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("DR4LED1 test: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network

import json, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("LED1_MUTATE", "0").strip() or "0"
DRY = "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3"
RESULTS = ["outcome_map_dr3_dryrun_seedmean.out", "pipeline_dr3_extract_builder_fitlines.out", "pipeline_dr3_extract_builder.log",
           "amdt14_dr3_extract_builder.out", "arm_c_dr3_extract_builder.out", "sigma_sys_dr3_releasepath_seedmean.json",
           "sigma_sys_dr3_releasepath_seedmean.out", "sigma_sys_dr3_releasepath_ruwe_info.json", "nss_off_fallback_counts_dr3.out",
           "D4_seed_label_g50.out", "sepbins_dr3.out"]
ARGFILES = {
    "--r-json": "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr3_results.json",
    "--g14-out": "campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r_dr3.out",
    "--branch-out": "closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name_selftest.out",
    "--stopped-out": "closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped_selftest.out",
    "--mwb1-out": "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_dr3_rehearsal.out",
    "--lfl1-out": "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_dr3_rehearsal.out",
    "--sb1-json": "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr3.json",
    "--sb1-out": "closure_2026_11_25/SB1_self_built_dr4_curve/sb1_dr3.out",
    "--spm1-report": "closure_2026_12_01/SPM1_sb1_dr4_pm_fetch/rehearsal_dr3/spm1_dr3_report.out",
    "--smf1-json": "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/rehearsal_dr3/sb1_dr3_mwb1.json",
}
# DR4-only inputs with no DR3 rehearsal output of their form: VET1 on DR4, the A2.7 variant, the random-only scoring
EXPECT_WAITING = {"W7", "MW17", "MW18"}
TAG = "DR3_DRY_RUN_NON_SCORING" + ("" if MUT == "0" else f"_MUTATE{MUT}")
LOG, OK = [], []


def P(s=""):
    print(s, flush=True); LOG.append(str(s))


def check(c, msg):
    OK.append(bool(c)); P(("PASS  " if c else "FAIL  ") + msg)
    return bool(c)


def own_leaves(v):
    if isinstance(v, str):
        return [v]
    if isinstance(v, list):
        out = []
        for x in v:
            out += own_leaves(x)
        return out
    if isinstance(v, dict):
        if "value" in v and set(v) <= {"value", "analysis"}:
            return own_leaves(v["value"])
        out = []
        for x in v.values():
            out += own_leaves(x)
        return out
    return [str(v)]


def where(shown, res, srcpath):
    """map a path as the ledger shows it back to the scratch file (the ledger never shows absolute paths)."""
    if shown.startswith("<results>/"):
        return os.path.join(res, shown[len("<results>/"):])
    m = re.match(r"^<(--[a-z0-9-]+)>/(.+)$", shown)
    if m:
        return srcpath[m.group(1)]
    return os.path.join(ROOT, shown)


SYN = "SYNTHETIC FORMAT TEST, NOT DATA"


def synthetic_dr4_format(scratch):
    """C10: the DR4-only print formats (mwb1_score.py --score lines 370-371, lfl1_score.py --score lines 279-280 with
    show() lines 158-165, dr4br1_name.py line 140, the Amendment 20 gate) on synthetic captures with zero numbers. Not data;
    nothing of this run is kept."""
    P("C10 synthetic captures in the DR4 print formats (zero numbers, id '" + SYN + "'); the ledger of this run is not kept")
    d = os.path.join(scratch, "syn"); res = os.path.join(d, "results"); os.makedirs(res)
    lab = {q: "NOT DIAGNOSTIC" for q in ("P2_V20", "P2_Vc_R0", "P2_slope_15_22", "P2_slope_15_27.5", "P2_vector")}
    labs = json.dumps({"canonical": lab, "alt": lab})
    open(os.path.join(d, "mwb1.out"), "w").write(f"MWB1 scorer. sealed CFG553 000000000000, decision 000000000000. kappa = 1/2 FITTED; footings never pooled; not theory closed.\n{SYN}: {labs}\nCOMMON: {labs}\n")
    ll = {"vector": "LEVEL", "P2_Vc_R0": "LEVEL", "P2_V20": "LEVEL"}
    lines = ["LFL1 like-for-like Milky Way test (criteria a191b4f001). Sealed CFG553 000000000000; halo inputs 000000000000.", f"== {SYN} =="]
    for f in ("canonical", "alt"):
        lines.append(f"  [{f}] vector: N 0; chi2 form B 0.00 (s 0.000); predicted halo 0.00 / 0.00 / 0.00 / 0.00 for M200 0.85 / 1.01 / 1.17 / 1.38e12 (best 0.00); Delta +0.00; p 0 / 0 -> LEVEL   [information: NFW with two parameters fitted to DR3, chi2 0.00]")
        for q in ("P2_Vc_R0", "P2_V20"):
            lines.append(f"  [{f}]   {q}: 0.0 +- 0.0; form B 0.0..0.0 (d 0.00); predicted halo 0.0..0.0 (d 0.00) -> LEVEL")
    lines.append("COMMON: " + json.dumps({"canonical": ll, "alt": ll}))
    open(os.path.join(d, "lfl1.out"), "w").write("\n".join(lines) + "\n")
    open(os.path.join(d, "branch.out"), "w").write("DR4BR1 branch naming, SYNTHETIC. A branch name is not a verdict and never a success for the framework.\n"
        + "".join(f"[{f}] frozen label UNDECIDED, gamma-hat 0.0000: branch - (profile unresolved); chi2 N 0.0, S 0.0, Sfloor 0.0, L 0.0; xi-hat 0 pc; xi lower None\n" for f in ("canonical", "alt")))
    open(os.path.join(res, "amdt14_dr4.out"), "w").write(
        "[A14] canonical: raw gamma_hat = 0.0000, sigma_fit = 0.0000 (synthetic)\n[A14] alt: raw gamma_hat = 0.0000, sigma_fit = 0.0000 (synthetic)\n"
        "[A14] distances only; no verdict word (Amendment 7(e)); the stability requirements of the >= row are not evaluated here\n"
        "[A20] canonical: anisotropy split MEASURABLE (neither orientation fit on a grid edge) -- report the pipeline's [aniso] line as registered (Amendments 2(f), 3(c), 8(f), 11(d2))\n"
        "[A20] alt: anisotropy split NOT MEASURABLE -- NOT QUOTED; cannot falsify, support or be read (proj-PARALLEL 0.9000 on the frozen grid edge)\n")
    aniso_c = "  [aniso] catalog [a0 canonical]: gamma_perp - gamma_par = +0.0000 +- 0.0000 (+0.00 sigma).  PRE-DECLARED SIGN: POSITIVE (perpendicular larger)."
    open(os.path.join(res, "pipeline_dr4.log"), "w").write(aniso_c + "\n" + aniso_c.replace("a0 canonical", "a0 alt footing") + "\n")
    nowhere = os.path.join(d, "absent")
    cmd = [sys.executable, "-I", "-B", os.path.join(HERE, "ledger_fill.py"), "--spec", os.path.join(HERE, "ledger_spec.json"),
           "--results", res, "--rel", "dr4", "--tag", "SYNTHETIC_FORMAT_TEST_NOT_DATA", "--out-dir", os.path.join(d, "ledger"),
           "--mwb1-out", os.path.join(d, "mwb1.out"), "--lfl1-out", os.path.join(d, "lfl1.out"), "--branch-out", os.path.join(d, "branch.out"),
           "--r-json", nowhere + ".json", "--sb1-json", nowhere + ".json", "--sb1-out", nowhere + ".out"]
    pr = subprocess.run(cmd, capture_output=True, text=True)
    check(pr.returncode == 0, f"C10 the filler exits 0 on the synthetic DR4-format captures (exit {pr.returncode})")
    Ls = json.load(open(os.path.join(d, "ledger", "LEDGER_SYNTHETIC_FORMAT_TEST_NOT_DATA.json")))
    by = {r["id"]: r for r in Ls["rows"]}
    def fv(i, name):
        return next(x for x in by[i]["fields"] if x["name"] == name)
    ok = all(fv(i, f"per-analysis label {q} ({f})")["value"] == [{"analysis": SYN, "value": "NOT DIAGNOSTIC"}]
             and fv(i, f"COMMON label {q} ({f})")["value"] == "NOT DIAGNOSTIC"
             for i, q in (("MW1", "P2_vector"), ("MW2", "P2_Vc_R0"), ("MW3", "P2_V20"), ("MW4", "P2_slope_15_22"), ("MW5", "P2_slope_15_27.5"))
             for f in ("canonical", "alt"))
    check(ok and all(by[i]["state"] == "FILLED" for i in ("MW1", "MW2", "MW3", "MW4", "MW5")),
          "C10a MW1-MW5: mwb1_score.py --score lines read per analysis and COMMON, per footing (the data-value fields are not in this mode)")
    ok = fv("MW21", "COMMON vector label (canonical)")["value"] == "LEVEL" and fv("MW22", "COMMON scalar labels (alt)")["value"] == {"P2_Vc_R0": "LEVEL", "P2_V20": "LEVEL"}
    check(ok and by["MW21"]["state"] == "FILLED" and by["MW22"]["state"] == "FILLED", "C10b MW21 / MW22: lfl1_score.py --score lines and 'COMMON:' read")
    check(fv("W4", "branch (canonical)")["value"] == "-" and by["W4"]["state"] == "FILLED", "C10c W4: dr4br1_name.py normal-mode line read (branch '-')")
    a_c, a_a = fv("P7", "[aniso] line (canonical)"), fv("P7", "[aniso] line (alt)")
    check(a_c["state"] == "FILLED" and a_c["value"] == aniso_c and a_a["state"] == "GATED" and a_a["value"] == "NOT QUOTED",
          "C10d P7 Amendment 20 gate: the [aniso] line is quoted where [A20] reads MEASURABLE (canonical) and reads NOT QUOTED where it does not (alt)")
    check(by["S1"]["state"] == "WAITING" and by["P9"]["state"] == "WAITING" and by["MW15"]["state"] == "WAITING",
          "C10e rows whose DR4 outputs are absent read WAITING (S1, P9, MW15)")


def main():
    P("DR4LED1 ledger test on the DR3 rehearsal. NON-SCORING: a code-path test of the ledger, evidence for nothing.")
    P("kappa = 1/2 FITTED; footings never pooled; DR3 numbers are code-path tests, never results.")
    P(f"LED1_MUTATE = {MUT}")
    scratch = tempfile.mkdtemp(prefix="dr4led1_")
    res, ext, out = os.path.join(scratch, "results"), os.path.join(scratch, "inputs"), os.path.join(scratch, "ledger")
    os.makedirs(res); os.makedirs(ext); os.makedirs(out)
    for f in RESULTS:
        shutil.copy2(os.path.join(ROOT, DRY, f), os.path.join(res, f))
    args = []
    for k, rel in ARGFILES.items():
        dst = os.path.join(ext, k[2:] + "__" + os.path.basename(rel))
        shutil.copy2(os.path.join(ROOT, rel), dst); args += [k, dst]
    P(f"scratch copy: {len(RESULTS)} dry-run files and {len(ARGFILES)} rehearsal files (read-only on the repo)")

    if MUT == "1":      # twin (a): delete a key from a copied source JSON
        p = os.path.join(res, "sigma_sys_dr3_releasepath_seedmean.json")
        d = json.load(open(p)); del d["canonical"]["delta_bar"]; json.dump(d, open(p, "w"), indent=1)
        P("MUTATE 1: key canonical.delta_bar deleted from the copied sigma_sys_dr3_releasepath_seedmean.json")
    if MUT == "2":      # twin (b): inject the word "confirmed" into a copied label
        p = os.path.join(res, "outcome_map_dr3_dryrun_seedmean.out")
        t = open(p).read(); t2 = t.replace("[canonical] LABEL: UNDECIDED  --", "[canonical] LABEL: confirmed  --", 1)
        assert t2 != t; open(p, "w").write(t2)
        P("MUTATE 2: '[canonical] LABEL: UNDECIDED' replaced by '[canonical] LABEL: confirmed' in the copied outcome map")

    cmd = [sys.executable, "-I", "-B", os.path.join(HERE, "ledger_fill.py"), "--spec", os.path.join(HERE, "ledger_spec.json"),
           "--results", res, "--rel", "dr3", "--tag", TAG, "--out-dir", out] + args
    pr = subprocess.run(cmd, capture_output=True, text=True)
    P("filler stdout:")
    for l in pr.stdout.splitlines():
        P("  | " + l.replace(scratch, "<scratch>"))
    if pr.stderr.strip():
        P("filler stderr:")
        for l in pr.stderr.splitlines()[-15:]:
            P("  | " + l.replace(scratch, "<scratch>"))
    P(f"filler exit code {pr.returncode}")
    check(pr.returncode == 0, "C0 the filler exits 0 (no PARSE FAILED, no VOCAB FAIL)")

    spec = json.load(open(os.path.join(HERE, "ledger_spec.json")))
    tasks = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4TL1_master_task_list/tasks.json")))["rows"]
    L = json.load(open(os.path.join(out, f"LEDGER_{TAG}.json")))
    md = open(os.path.join(out, f"LEDGER_{TAG}.md")).read()
    rows = L["rows"]

    # C1: ids exactly once, in TASKS.md order, in the JSON and in the markdown headings
    ids = [r["id"] for r in rows]
    check(ids == [t["id"] for t in sorted(tasks, key=lambda t: t["rank"])] and len(set(ids)) == 75,
          f"C1 all 75 ids exactly once, in ranked order (JSON); {len(ids)} rows")
    heads = re.findall(r"^## \d+\. (\S+) \(", md, re.M)
    check(sorted(heads) == sorted(ids) and len(heads) == 75 and all(heads.count(i) == 1 for i in ids),
          "C1b every id has exactly one heading in the markdown ledger")

    # C2: states
    byid = {r["id"]: r for r in rows}
    want_filled = [r["id"] for r in spec["rows"] if r["kind"] == "computed" and r["id"] not in EXPECT_WAITING]
    bad = [(i, byid[i]["state"]) for i in want_filled if byid[i]["state"] != "FILLED"]
    check(not bad, f"C2 every computed row the DR3 rehearsal can fill is FILLED ({len(want_filled)} rows); not: {bad}")
    badw = [(i, byid[i]["state"]) for i in sorted(EXPECT_WAITING) if byid[i]["state"] != "WAITING"]
    check(not badw, f"C3 rows whose DR4-only inputs do not exist read WAITING ({sorted(EXPECT_WAITING)}); not: {badw}")
    kinds = {r["id"]: r["kind"] for r in spec["rows"]}
    badk = [i for i in ids if (kinds[i] == "status_only") != (byid[i]["state"] == "STATUS ONLY")
            or (kinds[i] == "by_hand" and byid[i]["state"] not in ("BY HAND",))]
    check(not badk, f"C4 status-only rows read STATUS ONLY and by-hand rows BY HAND; mismatches: {badk}")

    # C5: every FILLED value equals the source, re-read here independently
    srcpath = {}
    for k, rel in ARGFILES.items():
        srcpath[k] = os.path.join(ext, k[2:] + "__" + os.path.basename(rel))
    nchk, mism = 0, []
    for r in rows:
        for x in r["fields"]:
            if x["state"] not in ("FILLED", "VOCAB FAIL"):
                continue
            f = where(x["file"], res, srcpath)
            src = spec["sources"][x["source"]]
            if src["format"] == "json":
                spec_f = next(ff for ff in next(rr for rr in spec["rows"] if rr["id"] == r["id"])["fields"] if ff["name"] == x["name"])
                cur = json.loads(open(f).read(), parse_float=str, parse_int=str, parse_constant=str)
                try:
                    for p in spec_f["extract"]["path"]:
                        cur = cur[p]
                    same = cur == x["value"]
                except (KeyError, TypeError):
                    same = False
                nchk += 1
                if not same:
                    mism.append((r["id"], x["name"]))
            else:
                text = open(f, encoding="utf-8", errors="replace").read()
                lines = text.splitlines()
                for s in own_leaves(x["value"]):
                    nchk += 1
                    whole = s in lines
                    part = any(s in l for l in lines)
                    if not (whole or part or json.dumps(s) in text):
                        mism.append((r["id"], x["name"], s[:50]))
    check(not mism, f"C5 every FILLED value equals the source file's text ({nchk} values re-read from the scratch copies); mismatches: {mism[:5]}")

    # C5b: spot checks by a different method (str.split on the source lines)
    om = open(os.path.join(res, "outcome_map_dr3_dryrun_seedmean.out")).read().splitlines()
    for foot in ("canonical", "alt"):
        lab = next(l for l in om if l.startswith(f"[{foot}] LABEL: ")).split("LABEL: ", 1)[1].split("  --  ", 1)[0]
        got = next(x["value"] for x in byid["S1"]["fields"] if x["name"] == f"LABEL ({foot})")
        check(got == lab, f"C5b S1 {foot} label equals the outcome map's printed token ({lab!r})")
    sj = json.load(open(os.path.join(res, "sigma_sys_dr3_releasepath_seedmean.json")), parse_float=str)
    if "delta_bar" in sj["canonical"]:
        got = next(x["value"] for x in byid["W1"]["fields"] if x["name"] == "sigma_sys delta_bar (canonical)")
        check(got == sj["canonical"]["delta_bar"], f"C5b W1 canonical delta_bar equals the JSON text ({got})")
    rj = json.load(open(srcpath["--r-json"]), parse_float=str)
    got = next(x["value"] for x in byid["P9"]["fields"] if x["name"].startswith("CFG816's own label"))
    check(got == rj["primary_label"], f"C5b P9 CFG816's own label equals primary_label ({got})")
    lf = open(srcpath["--lfl1-out"]).read().splitlines()
    want = [l.rsplit(" -> ", 1)[1].split("   [information", 1)[0] for l in lf if l.startswith("  [alt] vector: ")]
    got = [h["value"] for h in next(x["value"] for x in byid["MW21"]["fields"] if x["name"] == "vector labels (alt)")]
    check(got == want, f"C5b MW21 alt vector labels equal the LFL1 lines ({want})")

    # C6: vocabulary (own check, against the spec's verbatim lists)
    vbad = []
    for r in rows:
        for x in r["fields"]:
            if x["role"] == "label" and x["state"] in ("FILLED", "VOCAB FAIL"):
                words = spec["vocab"][x["vocab"]]["words"]
                vbad += [(r["id"], x["name"], w) for w in own_leaves(x["value"]) if w not in words]
    check(not vbad, f"C6 no word outside the allowed vocabulary appears in a label field; outside: {vbad[:5]}")
    forbidden = [w for w in ("confirmed",) if any(w in str(x.get("value")) for r in rows for x in r["fields"] if x["role"] == "label")]
    check(not forbidden, "C6b no label field holds the word 'confirmed'")

    # C7: footings on separate lines everywhere
    fbad = []
    for r in rows:
        names = {(x["name"], x["footing"]) for x in r["fields"]}
        for x in r["fields"]:
            if x["footing"] not in ("canonical", "alt", "none"):
                fbad.append((r["id"], x["name"], "footing"))
            other = {"canonical": "alt", "alt": "canonical"}.get(x["footing"])
            if other:
                if (x["name"].replace(f"({x['footing']}", f"({other}"), other) not in names:
                    fbad.append((r["id"], x["name"], "no twin footing field"))
                s = json.dumps(x.get("value"))
                if f"[{other}]" in s or f"catalog [a0 {other}" in s or f"{other}: " in s[:12]:
                    fbad.append((r["id"], x["name"], "other footing inside"))
    tbl = [l for l in md.splitlines() if l.startswith("| canonical |") or l.startswith("| alt |")]
    both = [l[:60] for l in tbl if "[canonical]" in l and "[alt]" in l]
    check(not fbad and not both, f"C7 each footing on its own field and table line; every canonical field has its alt twin; {len(tbl)} footing lines; problems: {fbad[:5]} {both[:2]}")

    check("NON-SCORING" in md.splitlines()[2] and "Evidence for nothing" in md.splitlines()[2],
          "C8 the ledger is headed as a code-path rehearsal, NON-SCORING, evidence for nothing")
    home = re.search(r"/(?:Users|home)/[^/\s]+", md + json.dumps(L))
    check(home is None, "C9 no home-directory path in the ledger files")

    synthetic_dr4_format(scratch)

    good = all(OK)
    P(f"counts: {L['counts']}")
    if MUT == "0":
        for ext_ in (".md", ".json"):
            shutil.copy2(os.path.join(out, f"LEDGER_{TAG}{ext_}"), os.path.join(HERE, f"LEDGER_{TAG}{ext_}"))
        P(f"kept LEDGER_{TAG}.md / .json in the lane folder")
    shutil.rmtree(scratch, ignore_errors=True)
    P("TEST " + ("ALL PASS" if good else "FAILED") + (" (a MUTATE run: FAILED means the twin bites)" if MUT != "0" else ""))
    name = "test_ledger_dr3" + ("" if MUT == "0" else f"_MUTATE{MUT}") + ".out"
    open(os.path.join(HERE, name), "w").write("\n".join(LOG) + "\n")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())

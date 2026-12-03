#!/usr/bin/env python3
"""DR4CS1 planted-error twins of the scoring script cs1_score.py (MOCK catalogues only; no shell data exist).

A mock shell catalogue (cs1_shell_popmocks, 30,000 pairs, seed 20261203900; random C1 (26 %) / C2 (40 % of C1) flags and a random
RUWE_max column) is sealed with cs1_seal.py; its per-pair predictions come from cs1_mocks.py's own CLI (R = 16: test artefacts,
not the criteria's R = 64); G-pos uses a second mock of 2,000 "removed" pairs.  Fake sealed velocity files are made for several
velocity truths on the SAME pairs (T_can declared shape, Newton, a guard-zone boost 1.45, a sub-Newton 0.75).  Each case runs the
real scoring script (subprocess; the frozen pipeline CLI and DP8's CLI inside) and must be caught:
  base        T_can truth, everything in order                        -> runs, G-pos PASS, words printed (information)
  swap        predictions with the footings swapped (re-pinned)        -> exit 5, footing identity FAILED, nothing unsealed
  recipe      sigma_sys (b) 0.10 vs (b') 0.020 (NSS shift 0.20, SD 0.20) -> the canonical gamma rule word UNDECIDED (sigma_sys recipe)
  guard       velocities at 1.45                                      -> NO VERDICT (guard zone), both footings
  fault       velocities at 0.75                                      -> PIPELINE OR SAMPLE FAULT, NO VERDICT (r_b rule word), both footings
  gpos        removed pairs Newtonian                                 -> G-pos FAIL, every word UNDECIDED (control failed)
  rung        V2 rung missing (canonical)                             -> canonical gamma capped UNDECIDED (sigma_sys incomplete) (if decisive)
  hash        a pinned hash wrong                                     -> exit 3, nothing unsealed, no marker
  second      the base command again                                  -> exit 4 REFUSED; with --second-run-after-crash -> SECOND RUN printed
  twinB       G-twin-B failed for alt                                 -> alt words UNDECIDED (no power); canonical unaffected
  gcount      G-count failed                                          -> exit 7 before unsealing
  python3 -B cs1_score_twins.py          (writes cs1_score_twins.out / .json)
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, copy, hashlib, json, os, shutil, subprocess, tempfile, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_harness as H  # noqa: E402
import cs1_mocks as M  # noqa: E402
import cs1_shell_popmocks as S  # noqa: E402
import cs1_seal as SEAL  # noqa: E402
import cs1_score as SC  # noqa: E402
wbp = H.wbp
WORK = os.path.join(H.SCR, "score_twins")
N_SC, NDRAW_SC, SEED_SC = 30000, 170_000, 20261203900
N_RM, NDRAW_RM, SEED_RM = 2000, 30_000, 20261203901
R_PRED = 16
FOOTS = M.FOOTS


def sha(p):
    return H.sha256(p)


def write_full(cat, extra, path):
    S.write_catalogue(cat, path, extra=extra)


def build(force=False):
    os.makedirs(WORK, exist_ok=True)
    stamp = os.path.join(WORK, "built.json")
    if os.path.exists(stamp) and not force:
        return json.load(open(stamp))
    t0 = time.time()
    T = S.shell_draw(NDRAW_SC, np.random.default_rng(SEED_SC))
    ob = S.observe(T, "T_canonical", n_target=N_SC)
    sel = (ob["cat"]["source_id1"] - 1) // 2
    r7 = np.random.default_rng(7)
    c1 = r7.uniform(0, 1, N_SC) < 0.26
    extra = {"in_C1": c1.astype(float), "in_C2": (c1 & (r7.uniform(0, 1, N_SC) < 0.40)).astype(float), "ruwe_max": r7.uniform(0.8, 1.4, N_SC)}
    files = {}
    full = os.path.join(WORK, "full_Tcan.csv"); write_full(ob["cat"], extra, full)
    files["open"] = os.path.join(WORK, "open.csv"); files["sealed_Tcan"] = os.path.join(WORK, "sealed_Tcan.csv")
    SEAL.seal(full, files["sealed_Tcan"], files["open"])
    a0 = H.FOOT["canonical"]; yE = wbp.y_extN(a0)
    r3d = np.linalg.norm(T["r3"], axis=0); gt = H.G * T["Mt"] * H.MSUN / r3d ** 2
    for nm, bst in (("H0", None), ("guard", wbp.gamma_of_y(gt / a0, 1.45, yE)), ("fault", wbp.gamma_of_y(gt / a0, 0.75, yE))):
        obv = S.observe(T, "H0_f1.0", boost=bst, sel=sel)
        assert np.array_equal(obv["cat"]["source_id1"], ob["cat"]["source_id1"]) and np.allclose(obv["cat"]["sep_kAU"], ob["cat"]["sep_kAU"])
        fv = os.path.join(WORK, f"full_{nm}.csv"); write_full(obv["cat"], extra, fv)
        files[f"sealed_{nm}"] = os.path.join(WORK, f"sealed_{nm}.csv")
        op = os.path.join(WORK, f"open_{nm}.csv")
        SEAL.seal(fv, files[f"sealed_{nm}"], op)
        assert sha(op) == sha(files["open"]), "variant changed a non-velocity column"
        os.remove(op); os.remove(fv)
    os.remove(full)
    S.write_star_npz(ob["star"], ob["cat"], os.path.join(WORK, "stars_A.npz"), os.path.join(WORK, "stars_C.npz"))
    # removed pairs (G-pos): a second mock, positive (velocity x 1.3) and Newtonian truths on the same pairs
    T2 = S.shell_draw(NDRAW_RM, np.random.default_rng(SEED_RM))
    obr = S.observe(T2, "H0_f1.0", n_target=N_RM)
    selr = (obr["cat"]["source_id1"] - 1) // 2
    obp = S.observe(T2, "H0_f1.0", boost=np.full(NDRAW_RM, 1.3), sel=selr)
    for nm, o in (("neg", obr), ("pos", obp)):
        o["cat"]["source_id1"] = o["cat"]["source_id1"] + 10 ** 12; o["cat"]["source_id2"] = o["cat"]["source_id2"] + 10 ** 12
        fv = os.path.join(WORK, f"full_removed_{nm}.csv"); write_full(o["cat"], None, fv)
        files[f"removed_sealed_{nm}"] = os.path.join(WORK, f"removed_sealed_{nm}.csv")
        files["removed_open"] = os.path.join(WORK, "removed_open.csv")
        SEAL.seal(fv, files[f"removed_sealed_{nm}"], files["removed_open"]); os.remove(fv)
    S.write_star_npz(obr["star"], obr["cat"], os.path.join(WORK, "removed_A.npz"), os.path.join(WORK, "removed_C.npz"))
    # predictions through cs1_mocks.py's own CLI
    env = dict(os.environ, OMP_NUM_THREADS="1")
    files["pred"] = os.path.join(WORK, "pred.json"); files["removed_pred"] = os.path.join(WORK, "removed_pred.json")
    for cat_, a_, c_, out_, extra_args in ((files["open"], "stars_A.npz", "stars_C.npz", files["pred"], ["--subset-cols", "in_C1,in_C2", "--ruwe-col", "ruwe_max"]),
                                           (files["removed_open"], "removed_A.npz", "removed_C.npz", files["removed_pred"], [])):
        r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "cs1_mocks.py"), "--catalog", cat_, "--stage-a", os.path.join(WORK, a_),
                            "--corr", os.path.join(WORK, c_), "--out", out_, "--R", str(R_PRED), "--nproc", "4"] + extra_args,
                           capture_output=True, text=True, env=env)
        if r.returncode != 0:
            raise SystemExit(f"cs1_mocks CLI failed: {r.stderr[-800:]}")
    files["build_s"] = time.time() - t0
    json.dump(files, open(stamp, "w"), indent=1)
    return files


def inputs(F, case_dir, rungs=None, s8=None, twins=None, pred=None, removed="pos", pins_mutate=None, sealed="sealed_Tcan"):
    os.makedirs(case_dir, exist_ok=True)
    rg = rungs or {sn: {"canonical": {"V1": 0.010, "V2": -0.010, "NSS": 0.0}, "alt": {"V1": 0.010, "V2": -0.010, "NSS": 0.0},
                        "rb": {"NSS": 0.0}} for sn in ("R", "C1", "C2")}
    p = {k: os.path.join(case_dir, k + ".json") for k in ("rungs", "s8", "twins", "gpos", "pins")}
    json.dump(rg, open(p["rungs"], "w"))
    json.dump(s8 or {"G_count": {"pass": True, "detail": "MOCK twin: counts not checked"}, "G_veto_twin": {"outcome": "not run (mock)"},
                     "leak_audit": "MOCK twin", "cut13_missing_frac": 0.0, "cut13_missing_n": 0}, open(p["s8"], "w"))
    json.dump(twins or {"gates": {f: {"G_twin_N_pass": True, "G_twin_B_pass": True} for f in FOOTS}}, open(p["twins"], "w"))
    predp = pred or F["pred"]
    json.dump({"removed_catalog": F["removed_open"], "removed_sealed": F[f"removed_sealed_{removed}"], "removed_predictions": F["removed_pred"],
               "ruwe_col": "ruwe_max"}, open(p["gpos"], "w"))
    pins = {predp: sha(predp), p["twins"]: sha(p["twins"]), F[sealed]: sha(F[sealed]), F["open"]: sha(F["open"]), F["removed_pred"]: sha(F["removed_pred"])}
    if pins_mutate:
        pins[predp] = "0" * 64
    json.dump(pins, open(p["pins"], "w"))
    return p, predp


def run_case(name, F, p, predp, sealed="sealed_Tcan", state=None, extra=()):
    case_dir = os.path.dirname(p["rungs"])
    out = os.path.join(case_dir, "result.json")
    cmd = [sys.executable, "-B", os.path.join(HERE, "cs1_score.py"), "--catalog", F["open"], "--sealed", F[sealed], "--predictions", predp,
           "--rungs", p["rungs"], "--twins", p["twins"], "--s8-inputs", p["s8"], "--gpos", p["gpos"], "--pins", p["pins"],
           "--state-dir", state or case_dir, "--out-json", out, "--tag", f"MOCK score twin: {name}"] + list(extra)
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    open(os.path.join(case_dir, "stdout.log"), "w").write(r.stdout + r.stderr)
    res = json.load(open(out)) if os.path.exists(out) else {}
    return r.returncode, r.stdout, res


def W(res, f, sn="R", stat="gamma"):
    return res["words"][f][sn][stat]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--rebuild", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    lines, OUT = [], {}
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    P("DR4CS1 planted-error twins of the scoring script (MOCK catalogues only; no shell star exists or is read). " + H.HDR)
    F = build(a.rebuild)
    P(f"  mock catalogue {N_SC:,d} pairs (T_can truth; H0 / guard 1.45 / fault 0.75 velocity files on the same pairs), removed-pairs mock "
      f"{N_RM:,d}; predictions by cs1_mocks.py CLI with R = {R_PRED} (test artefacts)")
    cases_dir = tempfile.mkdtemp(prefix="cs1_score_twins_")
    checks = {}

    def rec(name, ok, detail):
        checks[name] = dict(caught=bool(ok), detail=detail)
        P(f"  [{name:7s}] {'CAUGHT' if ok else 'NOT CAUGHT'}: {detail}")

    # base
    p, pr = inputs(F, os.path.join(cases_dir, "base"))
    rc, so, res = run_case("base", F, p, pr)
    base = res
    okb = rc == 0 and res.get("G_pos", {}).get("pass") is True
    wb = {f: W(res, f) for f in FOOTS} if okb else {}
    rec("base", okb, f"exit {rc}; G-pos {res.get('G_pos', {}).get('pass')}; " + "; ".join(
        f"{f} gamma x {wb[f]['x']:.4f} N {wb[f]['ref_N']:.4f} T' {wb[f]['ref_T']:.4f} -> (b) {wb[f]['recipes']['b']['word']} / (b') {wb[f]['recipes'][chr(98) + chr(39)]['word']} -> {wb[f]['final_word']}"
        for f in FOOTS) if okb else so[-600:])
    # second run refused, then allowed after a crash
    rc2, so2, _ = run_case("second", F, p, pr, state=os.path.join(cases_dir, "base"))
    rc3, so3, res3 = run_case("second", F, p, pr, state=os.path.join(cases_dir, "base"), extra=["--second-run-after-crash"])
    rec("second", rc2 == 4 and "REFUSED" in so2 and rc3 == 0 and "SECOND RUN" in so3, f"plain rerun exit {rc2} ({'REFUSED' if 'REFUSED' in so2 else 'no refusal'}); "
        f"with --second-run-after-crash exit {rc3}, 'SECOND RUN' printed: {'SECOND RUN' in so3}")
    # footing swap
    pj = json.load(open(F["pred"])); sw = copy.deepcopy(pj)
    for sn in sw["derived"]:
        sw["derived"][sn]["canonical"], sw["derived"][sn]["alt"] = pj["derived"][sn]["alt"], pj["derived"][sn]["canonical"]
    swp = os.path.join(cases_dir, "pred_swapped.json"); json.dump(sw, open(swp, "w"))
    p, pr = inputs(F, os.path.join(cases_dir, "swap"), pred=swp)
    rc, so, res = run_case("swap", F, p, pr)
    rec("swap", rc == 5 and "footing identity FAILED" in so and "[unseal]" not in so and not os.path.exists(os.path.join(cases_dir, "swap", "cs1_score_UNSEALED.json")),
        f"exit {rc}; {'footing identity FAILED' if 'footing identity FAILED' in so else 'no identity failure'}; unsealed: {'[unseal]' in so}")
    # recipe disagreement: (b) 0.10 from an NSS-off shift of 0.20, (b') 0.020 because that shift's H0 SD (supplied) is 0.20
    rd = copy.deepcopy(pj); rd["nss_off_rung_sd"] = {sn: {"canonical": 0.20, "alt": 0.20, "rb": None} for sn in ("R", "C1", "C2")}
    rdp = os.path.join(cases_dir, "pred_recipe.json"); json.dump(rd, open(rdp, "w"))
    rg = {sn: {"canonical": {"V1": 0.0, "V2": 0.0, "NSS": 0.20}, "alt": {"V1": 0.0, "V2": 0.0, "NSS": 0.20}, "rb": {"NSS": 0.0}} for sn in ("R", "C1", "C2")}
    b_bp = {f: (wb[f]["recipes"]["b'"]["word"] if okb else None) for f in FOOTS}
    use = "sealed_Tcan" if b_bp.get("canonical") == SC.REPL else "sealed_H0"
    p, pr = inputs(F, os.path.join(cases_dir, "recipe"), rungs=rg, pred=rdp, sealed=use)
    rc, so, res = run_case("recipe", F, p, pr, sealed=use)
    w = W(res, "canonical") if rc == 0 else {}
    rec("recipe", rc == 0 and w.get("word") == "UNDECIDED (sigma_sys recipe)" and "UNDECIDED (sigma_sys recipe)" in so,
        f"truth {use}; sigma_sys (b) {w.get('recipes', {}).get('b', {}).get('sigma_sys', float('nan')):.4f} -> {w.get('recipes', {}).get('b', {}).get('word')}; "
        f"(b') {w.get('recipes', {}).get(chr(98) + chr(39), {}).get('sigma_sys', float('nan')):.4f} -> {w.get('recipes', {}).get(chr(98) + chr(39), {}).get('word')}; "
        f"combined {w.get('word')}; final {w.get('final_word')}")
    # guard zone
    p, pr = inputs(F, os.path.join(cases_dir, "guard"), sealed="sealed_guard")
    rc, so, res = run_case("guard", F, p, pr, sealed="sealed_guard")
    ok = rc == 0 and all(W(res, f)["rule_word"] == SC.GUARDW and W(res, f)["final_word"] == SC.GUARDW for f in FOOTS)
    rec("guard", ok, f"exit {rc}; " + ("; ".join(f"{f} x {W(res, f)['x']:.4f} -> {W(res, f)['final_word']}" for f in FOOTS) if rc == 0 else so[-400:]))
    # sub-Newton fault
    p, pr = inputs(F, os.path.join(cases_dir, "fault"), sealed="sealed_fault")
    rc, so, res = run_case("fault", F, p, pr, sealed="sealed_fault")
    # the frozen GRID starts at 0.900, so a sub-Newton gamma-hat sits on the floor and reaches the fault row only when
    # gamma_N - 3 sigma_tot >= 0.900 (DEPARTURES D-CS1-27); the r_b fault row has no floor: it is the one that must catch this
    ok = rc == 0 and all(W(res, f, stat="rb")["rule_word"] == SC.FAULTW for f in FOOTS) and SC.FAULTW in so
    rec("fault", ok, f"exit {rc}; " + ("; ".join(f"{f} r_b x {W(res, f, stat='rb')['x']:+.4f} (rb_N {W(res, f, stat='rb')['ref_N']:+.4f}) rule word "
                                                f"{W(res, f, stat='rb')['rule_word']}; gamma x {W(res, f)['x']:.4f} (grid floor 0.900; gamma_N {W(res, f)['ref_N']:.4f}) rule word "
                                                f"{W(res, f)['rule_word']}; final {W(res, f)['final_word']}" for f in FOOTS) if rc == 0 else so[-400:]))
    # G-pos failure
    p, pr = inputs(F, os.path.join(cases_dir, "gpos"), removed="neg")
    rc, so, res = run_case("gpos", F, p, pr)
    finals = [res["words"][f][sn][st]["final_word"] for f in FOOTS for sn in res.get("words", {}).get(f, {}) for st in ("gamma", "rb")] if rc == 0 else []
    ok = rc == 0 and res["G_pos"]["pass"] is False and finals and all(x == "UNDECIDED (control failed)" or x == SC.GUARDW or x.startswith("NO WORD") for x in finals) \
        and all(x == "UNDECIDED (control failed)" for x in finals)
    rec("gpos", ok, f"exit {rc}; G-pos {res.get('G_pos', {}).get('pass')} (removed pairs z {res.get('G_pos', {}).get('detail', {}).get('removed_by_cut11_12', {}).get('z', float('nan')):+.2f}); "
        f"final words {sorted(set(finals))}")
    # missing rung
    rg = {sn: {"canonical": {"V1": 0.010, "NSS": 0.0}, "alt": {"V1": 0.010, "V2": -0.010, "NSS": 0.0}, "rb": {"NSS": 0.0}} for sn in ("R", "C1", "C2")}
    p, pr = inputs(F, os.path.join(cases_dir, "rung"), rungs=rg)
    rc, so, res = run_case("rung", F, p, pr)
    if rc == 0:
        wc, wa = W(res, "canonical"), W(res, "alt")
        exp = "UNDECIDED (sigma_sys incomplete)" if wc["rule_word"] in SC.DECISIVE_R else wc["rule_word"]
        ok = res["sigma_sys"]["R"]["canonical"]["missing"] == ["V2"] and wc["final_word"] == exp and res["sigma_sys"]["R"]["alt"]["missing"] == [] \
            and (wa["final_word"] == wa["rule_word"])
        det = f"canonical missing {res['sigma_sys']['R']['canonical']['missing']}; rule word {wc['rule_word']} -> final {wc['final_word']} (expected {exp}); alt {wa['final_word']} (not capped)"
    else:
        ok, det = False, f"exit {rc}: {so[-400:]}"
    rec("rung", ok, det)
    # hash mismatch
    p, pr = inputs(F, os.path.join(cases_dir, "hash"), pins_mutate=True)
    rc, so, res = run_case("hash", F, p, pr)
    rec("hash", rc == 3 and "MISMATCH" in so and "[unseal]" not in so and not os.path.exists(os.path.join(cases_dir, "hash", "cs1_score_UNSEALED.json")),
        f"exit {rc}; mismatch reported {'MISMATCH' in so}; unsealed {'[unseal]' in so}; marker written {os.path.exists(os.path.join(cases_dir, 'hash', 'cs1_score_UNSEALED.json'))}")
    # G-twin-B failed for alt
    tw = {"gates": {"canonical": {"G_twin_N_pass": True, "G_twin_B_pass": True}, "alt": {"G_twin_N_pass": True, "G_twin_B_pass": False}}}
    p, pr = inputs(F, os.path.join(cases_dir, "twinB"), twins=tw)
    rc, so, res = run_case("twinB", F, p, pr)
    if rc == 0:
        fa = [res["words"]["alt"][sn][st]["final_word"] for sn in res["words"]["alt"] for st in ("gamma", "rb")]
        fc = W(res, "canonical")
        ok = all(x.startswith("UNDECIDED (no power") for x in fa) and fc["final_word"] == base["words"]["canonical"]["R"]["gamma"]["final_word"]
        det = f"alt final words {sorted(set(fa))}; canonical R gamma {fc['final_word']} (base {base['words']['canonical']['R']['gamma']['final_word']})"
    else:
        ok, det = False, f"exit {rc}: {so[-300:]}"
    rec("twinB", ok, det)
    # G-count failed
    p, pr = inputs(F, os.path.join(cases_dir, "gcount"), s8={"G_count": {"pass": False, "detail": "MOCK: shell count 3x the prediction"}})
    rc, so, res = run_case("gcount", F, p, pr)
    rec("gcount", rc == 7 and "[unseal]" not in so, f"exit {rc}; unsealed {'[unseal]' in so}")
    n_c = sum(v["caught"] for v in checks.values())
    P(f"\nscore twins caught: {n_c} of {len(checks)} ({', '.join(k for k, v in checks.items() if not v['caught']) or 'none missed'}); wall {time.time() - t0:.0f} s. "
      "MOCK catalogues only. " + H.HDR)
    OUT.update(checks=checks, caught=n_c, total=len(checks),
               build={k: (os.path.basename(v) if isinstance(v, str) else v) for k, v in F.items()})
    json.dump(OUT, open(os.path.join(HERE, "cs1_score_twins.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "cs1_score_twins.out"), "w").write("\n".join(lines) + "\n")
    shutil.rmtree(cases_dir, ignore_errors=True)
    return 0 if n_c == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())

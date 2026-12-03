"""DR4EA1 phase B scorer: the shell's screened sets E (R pairs whose two stars pass the screen) and E1 (C1 + E), registered
secondaries printed beside DR4CS1's words (frozen criteria section 0 item 3; draft section 3.3; D-EA1-B01..).

Registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed. E and E1 never change DR4CS1's words
(R, C1, C2). The screen cannot separate Newton from a 10 % boost at 3 sigma.

Two steps, each committed before the next:
  predict   (velocity-free) after the S5B / S6B outputs are committed: E / E1 membership from phase B's star and flag tables
            (a star passes if it is evaluable and not flagged at FAR 3 %; a pair passes if both stars pass); phase A's P1-P4
            results (its committed s5_controls.json); H4-EA from s6b_h4ea.json (x 1.0 central; x 0.5 / x 1.5 printed);
            references from DR4CS1's conditioned per-pair mocks (cs1_mocks.run on the R catalogue's non-velocity columns,
            subsets E and E1, R = 64, seeds 20261203000 + k, window 250-500 pc); the footing-identity check; the planned
            separation H1a - (H0 + H4-EA) against 3 sigma_tot from mock quantities only; G-twin-B on E (DR4CS1's G-twin-B
            procedure with E's own pairs: 16 mock skies at T_f per footing, seeds 20261205000 + j, the harness's fast fit,
            cs1_score.score_r with DR4CS1's twin sigma_sys); -> s8b_predictions.json, s8b_predict.out
  score     after the predictions are committed: joins the sealed velocity file (DR4CS1's, pinned) to the non-velocity
            catalogue; the frozen pipeline CLI (gamma-hat, both footings) and DP8's CLI (r_b) on E and E1; DR4CS1's word logic
            (cs1_score.score_c, the draft 3.3 table with DR4CS1's renamed words and order) with H4-EA in place of H4;
            -> s8b_result.json, s8b_score.out, RESULT_PHASE_B.md
Word precedence for E / E1 (each footing, each statistic; as phase A's S7): UNDECIDED (screen control failed) if any of
phase A's P1-P4 failed; NOT EVALUABLE if E holds fewer than 1,000 pairs; UNDECIDED (no power) if G-twin-B on E failed for
the footing or the planned separation is below 3 sigma_tot; otherwise the rule word ((b) and (b') combined; different words
-> UNDECIDED (sigma_sys recipe)); then DR4CS1's own gate outcomes as cs1_score applies them (G-pos, G-twin-N).
sigma_sys (D-EA1-B01): E takes DR4CS1's registered R values, E1 takes DR4CS1's registered C1 values ((b) and (b') per
footing; r_b recipes floored at 0.020 x (rb_T - rb_N) / (T' - gamma_N) of the set's own mocks, owner decision 2026-12-03b).

    python3 -B ea1b_score.py predict [--R 64] [--twin-n 16] [--nproc 2]
    python3 -B ea1b_score.py score   [--nproc 2]
    --dry-run (with EA1B_DATA / EA1B_OUT pointing at the dry-run folders): mock epoch data and mock velocities; nothing is
    committed or required to be committed; every output is labelled DRY RUN.
kappa = 1/2 FITTED; footings never pooled; nothing adopted. No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, json, math, os, subprocess, tempfile, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
LANE = "closure_2026_12_03/DR4EA1_epoch_screen"
CS1 = REPO / "closure_2026_12_03" / "DR4CS1_shell_250_500pc"
WB = REPO / "real_research" / "data" / "widebinaries"
PHB = Path(os.environ.get("EA1B_DATA", str(WB / "dr4ea1" / "phaseB")))
OUT = Path(os.environ.get("EA1B_OUT", str(HERE)))
CAT_AUG = WB / "dr4cs1_post" / "aug" / "wide_binaries_cs1_shell_aug.csv"
SEALED = WB / "dr4cs1_shell" / "sealed" / "wide_binaries_cs1_shell_sealed_velocity.csv"
PINS = {str(CAT_AUG.relative_to(REPO)): "eb6a2a87e49974eb888dbbab40e3766d99db73721f5d5e84655b5cab3d36c955",
        str(SEALED.relative_to(REPO)): "276373badb5d0570213ee9065c3769ed47bc7bc054572c51146f88236ea6e5f7"}   # DR4CS1 s8_pins.json
SEXT = WB / "dr4cs1_shell" / "side" / "real_research" / "data" / "widebinaries" / "dr4_extract"
CS1_RESULT = "closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/out/S8/cs1_score_result.json"
CTRL_A = f"{LANE}/s5_controls.json"
S5B = [f"{LANE}/{n}" for n in ("s5b_calibration.json", "s5b_kchecks.json", "s5b_injection.json", "s5b_hashes.json", "S5B_SUMMARY.md",
                                "s6b_h4ea.json", "s6b_h4ea.out")]
PRED = [f"{LANE}/{n}" for n in ("s8b_predictions.json", "s8b_predict.out", "s8b_twins.json", "s8b_twins.out")]
FAR = 0.03
N_MIN_E = 1000
FOOTS = ("canonical", "alt")
SETS = ("E", "E1")
PARENT = {"E": "R", "E1": "C1"}
HYPS = ["H0_f1.0", "H0_f1.3", "H0_f1.5", "T_canonical", "T_alt", "H1a_canonical", "H1a_alt", "H2_canonical", "H2_alt"]
TWIN_SEED0, TWIN_FIT_SEED0 = 20261205000, 20261205500
SYS_TWIN = {"canonical": {"b": 0.0412, "b'": 0.020}, "alt": {"b": 0.0300, "b'": 0.020}}     # DR4CS1 cs1_twins.SYS_FIXED
REGLINE = "registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed"
TOP = ("The screen cannot separate Newton from a 10 % boost at 3 sigma (draft section 5; frozen criteria): companions at 30-1,000 AU, "
       "which carry most of the modelled velocity bias, are invisible to 66 months of astrometry at 250-500 pc.")
NEVER = "E and E1 are registered secondaries; they never change DR4CS1's words (R primary, C1 / C2 secondaries)."
W_CTRL, W_NE, W_NOPOW = "UNDECIDED (screen control failed)", "NOT EVALUABLE", "UNDECIDED (no power)"

_CS = {}


def cs1():
    """DR4CS1's harness, mocks and scorer, imported read-only (the harness hash-checks the frozen pipeline and DP8)."""
    if not _CS:
        sys.path.insert(0, str(CS1))
        import cs1_harness as H            # noqa: E402
        import cs1_mocks as M              # noqa: E402
        import cs1_score as SC             # noqa: E402
        sys.path.pop(0)
        _CS.update(H=H, M=M, SC=SC)
    return _CS["H"], _CS["M"], _CS["SC"]


class Stop(Exception):
    def __init__(self, code, msg):
        super().__init__(msg); self.code = code


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def committed_ok(paths):
    for p in paths:
        r = subprocess.run(["git", "log", "-1", "--format=%H", "--", p], cwd=REPO, capture_output=True, text=True)
        if not r.stdout.strip():
            return False, f"{p} not committed"
        d = subprocess.run(["git", "diff", "--quiet", "HEAD", "--", p], cwd=REPO)
        if d.returncode != 0:
            return False, f"{p} differs from its committed version"
    return True, "ok"


def commit_of(p):
    r = subprocess.run(["git", "log", "-1", "--format=%H", "--", p], cwd=REPO, capture_output=True, text=True)
    return r.stdout.strip() or None


# ---------------------------------------------------------------- pure rules (also used by ea1b_twins.py)
def star_pass(ok, flagged):
    """a star passes if it is evaluable and not flagged at FAR 3 % (draft 1.4)."""
    return np.asarray(ok, bool) & ~np.asarray(flagged, bool)


def build_sets(sid, passed, ok, id1, id2, in_c1):
    """E = pairs whose two stars pass; E1 = C1 + E. sid sorted; a star without epoch rows cannot pass (draft 1.1 / K2)."""
    sid = np.asarray(sid)

    def look(x):
        i = np.clip(np.searchsorted(sid, x), 0, len(sid) - 1)
        have = sid[i] == x
        return have, have & np.asarray(ok)[i], have & np.asarray(passed)[i]
    h1, e1, p1 = look(np.asarray(id1)); h2, e2, p2 = look(np.asarray(id2))
    E = p1 & p2
    E1 = E & (np.asarray(in_c1) > 0.5)
    counts = dict(pairs=int(len(id1)), both_delivered=int((h1 & h2).sum()), a_star_without_epoch_rows=int((~h1 | ~h2).sum()),
                  a_star_not_evaluable=int(((h1 & ~e1) | (h2 & ~e2)).sum()), E=int(E.sum()), C1=int((np.asarray(in_c1) > 0.5).sum()),
                  E1=int(E1.sum()), lost_to_screen=int((e1 & e2 & ~E).sum()))
    return E, E1, counts


def check_footing_identity(D, H):
    """each footing's predictions carry its own a0 and T (cs1_score's check); a swap or mislabel raises."""
    for sn, blk in D.items():
        for f in FOOTS:
            d = blk[f]
            if d.get("foot") != f or abs(d.get("a0", 0) - H.FOOT[f]) > 1e-20 or abs(d.get("T_inf", 0) - H.T_F[f]) > 1e-9:
                raise Stop(5, f"footing identity FAILED in set {sn}, key {f}: foot {d.get('foot')}, a0 {d.get('a0')}, T {d.get('T_inf')} "
                              f"(expected {f}, {H.FOOT[f]}, {H.T_F[f]}): footings swapped or mislabelled")
    return True


def planned_power(pred, h4, sys_b, stat, rmock):
    """the planned separation H1a - (H0 + H4-EA) in units of a sigma_tot built from mock quantities only (predicted
    sigma_fit = the H0 realisation SD; sigma_sys recipe (b), the larger; sigma_noise; SD_mock / sqrt(R))."""
    if stat == "gamma":
        n, h1a, sd = pred["gamma_N"], pred.get("H1a"), pred["gamma_N_sd"]
        sn = pred["sigma_noise_gamma"]; sds = [pred["gamma_N_sd"], pred["T_prime_sd"], pred.get("H1a_sd", 0), pred.get("H2_sd", 0)]
    else:
        n, h1a, sd = pred["rb_N"], pred.get("rb_H1a"), pred["rb_N_sd"]
        sn = pred["sigma_noise_rb"]; sds = [pred["rb_N_sd"], pred["rb_T_sd"], pred.get("rb_H1a_sd", 0), pred.get("rb_H2_sd", 0)]
    sdm = max(sds) / math.sqrt(rmock)
    st = math.sqrt(sd ** 2 + sys_b ** 2 + sn ** 2 + sdm ** 2)
    sep = (h1a - (n + (h4 or 0.0))) if h1a is not None else float("nan")
    return dict(separation=sep, planned_sigma_tot=st, z=sep / st if st > 0 else float("nan"),
                has_power=bool(np.isfinite(sep) and sep >= 3 * st))


def final_word(rule_word, n_E, controls_pass, has_power, twin_b_pass, gpos_pass=True, twin_n_pass=True):
    """the phase B word for one set, footing and statistic (precedence in the module docstring)."""
    if not controls_pass:
        w = W_CTRL
    elif n_E < N_MIN_E:
        w = W_NE
    elif not (has_power and twin_b_pass):
        w = W_NOPOW
    else:
        w = rule_word
    if not gpos_pass:
        w = "UNDECIDED (control failed)" if w != W_NOPOW else "UNDECIDED (no power; control failed)"
    if not twin_n_pass:
        w = "NO WORD (G-twin-N failed)"
    return w


def rb_floor(pred, floor=0.020):
    return floor * (pred["rb_T"] - pred["rb_N"]) / (pred["T_prime"] - pred["gamma_N"])


# ---------------------------------------------------------------- inputs
def load_star_tables():
    T = np.load(PHB / "stars.npz"); Fl = np.load(PHB / "flags.npz")
    if not np.array_equal(T["source_id"], Fl["source_id"]):
        raise Stop(6, "stars.npz and flags.npz disagree on source_id")
    return T["source_id"], T["ok"], Fl[f"flag_{FAR}"]


def load_sets():
    H, M, SC = cs1()
    c = M.read_cols(str(CAT_AUG), M.NONVEL_COLS, extra=("in_C1", "ruwe_max"))
    sid, ok, fl = load_star_tables()
    passed = star_pass(ok, fl)
    E, E1, counts = build_sets(sid, passed, ok, c["source_id1"], c["source_id2"], c["in_C1"])
    return c, E, E1, counts


def pair_hash(c, m):
    a = np.stack([c["source_id1"][m], c["source_id2"][m]], 1).astype(np.int64)
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def read_controls(path, dry):
    if not dry:
        ok, why = committed_ok([path])
        if not ok:
            raise Stop(4, f"phase A's control results are not committed ({why}); E / E1 cannot be scored before them")
    p = REPO / path if not os.path.isabs(path) else Path(path)
    J = json.load(open(p))
    return controls_from_json(J, path if not os.path.isabs(path) else p.name, sha256_file(p),
                              commit_of(path) if not os.path.isabs(path) else None)


def controls_from_json(J, source, sha, commit):
    """phase A's P1-P4: all pass only if the file says so AND each of P1-P4 reads PASS (a failure anywhere propagates)."""
    each = {k: J.get(k, {}).get("result") == "PASS" for k in ("P1", "P2", "P3", "P4")}
    return dict(all_P1_P4_pass=bool(J.get("all_P1_P4_pass")) and all(each.values()), source=source, sha256=sha, commit=commit,
                per_control={k: dict(result=J.get(k, {}).get("result", "MISSING"), flagged_fraction=J.get(k, {}).get("flagged_fraction"),
                                     n=J.get(k, {}).get("n_evaluable")) for k in ("P1", "P2", "P3", "P4")})


def dr4cs1_inputs():
    J = json.load(open(REPO / CS1_RESULT))
    sysv = {}
    for sn in ("R", "C1"):
        sysv[sn] = {f: dict(b=J["sigma_sys"][sn][f]["b"], bprime=J["sigma_sys"][sn][f]["bprime"]) for f in FOOTS}
        sysv[sn]["rb"] = dict(b=J["sigma_sys"][sn]["rb"]["b"], bprime=J["sigma_sys"][sn]["rb"]["bprime"])
    words = {f: {sn: dict(gamma=J["words"][f][sn]["gamma"]["final_word"], rb=J["words"][f][sn]["rb"]["final_word"])
                 for sn in J["words"][f]} for f in FOOTS}
    return dict(sigma_sys=sysv, twins={f: dict(N=bool(J["twins"][f]["N"]), B=bool(J["twins"][f]["B"])) for f in FOOTS},
                G_pos=bool(J["G_pos"]["pass"]), words=words, x={sn: J["x"][sn] for sn in J["x"]}, source=CS1_RESULT,
                commit=commit_of(CS1_RESULT), sha256=sha256_file(REPO / CS1_RESULT))


# ---------------------------------------------------------------- predict (velocity-free)
def predict(a, P):
    t0 = time.time()
    H, M, SC = cs1()
    dry = a.dry_run
    if not dry:
        ok, why = committed_ok(S5B)
        if not ok:
            raise Stop(4, f"S5B / S6B outputs must be committed before E / E1 are built: {why}")
    lab = " [DRY RUN ON MOCK EPOCH DATA: not a result]" if dry else ""
    P(f"# DR4EA1 phase B: predictions for E and E1 (velocity-free){lab}")
    P(TOP); P(f"{REGLINE}. {NEVER} kappa = 1/2 FITTED; footings never pooled; nothing adopted.")
    c, E, E1, counts = load_sets()
    P(f"\n[sets] {json.dumps(counts)}")
    ctrl = read_controls(a.controls, dry)
    P(f"[controls] phase A's P1-P4 ({ctrl['source']}, commit {ctrl['commit']}): all pass {ctrl['all_P1_P4_pass']}; "
      + "; ".join(f"{k} {v['result']}" for k, v in ctrl["per_control"].items()))
    s6 = json.load(open(OUT / "s6b_h4ea.json"))
    h4 = {sn: s6["H4_EA"][sn] for sn in SETS}
    P("[H4-EA] " + "; ".join(f"{sn}: r_b {h4[sn]['central_x1.0']['rb']:+.4f}, gamma {h4[sn]['central_x1.0']['gamma']:+.4f} (x 1.0)" for sn in SETS))
    C = dr4cs1_inputs()
    P(f"[DR4CS1] {C['source']} (commit {C['commit']}): G-pos {C['G_pos']}; twins " + json.dumps(C["twins"]) +
      "; sigma_sys parent values: " + json.dumps({sn: C['sigma_sys'][PARENT[sn]] for sn in SETS}))
    star = M.load_star_errors(str(SEXT / "stage_A.npz"), str(SEXT / "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    zw = M.plx_z_width(star)
    P(f"\n[mocks] cs1_mocks.run, conditioned on the builder's cuts, window 250-500 pc, R = {a.R}, seeds {M.SEED0} + k; subsets E, E1; "
      f"parallax-pair z width {zw:.3f} ...")
    agg, _ = M.run(c, star, {"E": E, "E1": E1}, HYPS, R=a.R, nproc=a.nproc, rungs=False, log=P, select=True, dwin=(250.0, 500.0))
    D = {sn: {f: M.derived(agg[sn], f, zw) for f in FOOTS} for sn in SETS}
    check_footing_identity(D, H)
    P("[footing identity] ok (each footing's a0 and T match DR4CS1's criteria)")
    power = {}
    for sn in SETS:
        power[sn] = {}
        for f in FOOTS:
            pr = D[sn][f]
            sb_g = C["sigma_sys"][PARENT[sn]][f]["b"]
            sb_r = max(C["sigma_sys"][PARENT[sn]]["rb"]["b"], rb_floor(pr))
            power[sn][f] = {"gamma": planned_power(pr, h4[sn]["central_x1.0"]["gamma"], sb_g, "gamma", a.R),
                            "rb": planned_power(pr, h4[sn]["central_x1.0"]["rb"], sb_r, "rb", a.R)}
            for st in ("gamma", "rb"):
                q = power[sn][f][st]
                P(f"  [{sn} {f} {st}] H0 {pr['gamma_N' if st == 'gamma' else 'rb_N']:+.4f} H1a {pr['H1a' if st == 'gamma' else 'rb_H1a']:+.4f} "
                  f"T' {pr['T_prime' if st == 'gamma' else 'rb_T']:+.4f} H2 {pr['H2' if st == 'gamma' else 'rb_H2']:+.4f}; planned separation "
                  f"H1a - (H0 + H4-EA) {q['separation']:+.4f} = {q['z']:+.2f} planned sigma_tot ({q['planned_sigma_tot']:.4f}) -> "
                  f"{'power' if q['has_power'] else 'UNDECIDED (no power)'}")
    # G-twin-B on E
    P(f"\n[G-twin-B on E] {a.twin_n} mock skies of E's pairs at T_f per footing (seeds {TWIN_SEED0} + j), the harness's fast fit "
      f"(seeds {TWIN_FIT_SEED0} + j), cs1_score.score_r with DR4CS1's twin sigma_sys ...")
    _, rawt = M.run(c, star, {"E": E}, ["T_canonical", "T_alt"], R=a.twin_n, nproc=a.nproc, seed0=TWIN_SEED0, fit_seed0=TWIN_FIT_SEED0,
                    rungs=False, log=P, select=True, dwin=(250.0, 500.0))
    twin = {}
    for f in FOOTS:
        pr = D["E"][f]
        xs = [r[f"T_{f}"]["E"]["gamma"][f] for r in rawt]
        rows = [SC.score_r(x[0], x[1], pr, SYS_TWIN[f]["b"], SYS_TWIN[f]["b'"], "gamma", a.R) for x in xs if np.isfinite(x[0])]
        dx = np.array([x[0] - pr["T_prime"] for x in xs if np.isfinite(x[0])])
        sfm = float(np.mean([x[1] for x in xs if np.isfinite(x[0])])) if len(dx) else float("nan")
        cnt = {k: sum(1 for r in rows if (r["recipes"][k]["word"] if k != "combined" else r["word"]) == SC.NREPL) for k in ("b", "b'", "combined")}
        mean_ok = bool(len(dx) and abs(dx.mean()) < sfm)
        twin[f] = dict(n=len(rows), n_fit_failed=len(xs) - len(rows), mean_x_minus_Tprime=float(dx.mean()) if len(dx) else None,
                       mean_sigma_fit=sfm, mean_ok=mean_ok, not_replicated=cnt,
                       pass_=bool(mean_ok and len(rows) == len(xs) and all(v <= 1 for v in cnt.values())))
        P(f"  [{f}] mean (x - T'_f) {twin[f]['mean_x_minus_Tprime']} vs mean sigma_fit {sfm:.4f}; NOT REPLICATED {cnt} -> "
          f"{'PASS' if twin[f]['pass_'] else 'FAIL'}")
    out = dict(label=("DRY RUN ON MOCK DATA" if dry else "phase B predictions"), regline=REGLINE, top=TOP, never=NEVER,
               counts=counts, pairs_sha256={"E": pair_hash(c, E), "E1": pair_hash(c, E1)}, controls=ctrl,
               H4_EA=h4, H4_EA_source="s6b_h4ea.json", dr4cs1=C, R=a.R, parallax_z_width=zw, selection=agg.get("_selection"),
               derived=D, power=power, G_twin_B_on_E=twin, hyps=HYPS, seeds=dict(mocks=f"{M.SEED0} + k", twins=f"{TWIN_SEED0} + j",
                                                                                   twin_fits=f"{TWIN_FIT_SEED0} + j"),
               inputs={"catalogue": str(CAT_AUG.relative_to(REPO)), "catalogue_sha256": sha256_file(CAT_AUG),
                       "stars": sha256_file(PHB / "stars.npz"), "flags": sha256_file(PHB / "flags.npz"),
                       "s6b_h4ea": sha256_file(OUT / "s6b_h4ea.json")},
               wall_s=round(time.time() - t0, 1))
    (OUT / "s8b_predictions.json").write_text(json.dumps(out, indent=1, default=float))
    P(f"\npredictions written ({time.time() - t0:.0f} s); no velocity read.")
    return 0


# ---------------------------------------------------------------- score
def score(a, P):
    t0 = time.time()
    H, M, SC = cs1()
    dry = a.dry_run
    if not dry:
        ok, why = committed_ok(S5B + PRED)
        if not ok:
            raise Stop(4, f"S5B / S6B outputs, the predictions and the scorer twins must be committed before any velocity is joined: {why}")
        for rel, h in PINS.items():
            g = sha256_file(REPO / rel)
            if g != h:
                raise Stop(3, f"G-hash FAILED: {rel} sha256 {g[:16]} != pinned {h[:16]}")
        TW = json.load(open(OUT / "s8b_twins.json"))
        if not TW.get("all_caught"):
            raise Stop(4, "a scorer twin did not bite (s8b_twins.json): no word is printed")
    PRd = json.load(open(OUT / "s8b_predictions.json"))
    lab = " [DRY RUN ON MOCK EPOCH DATA AND MOCK VELOCITIES: nothing here is a result]" if dry else ""
    P(f"# DR4EA1 phase B: the shell's screened sets E and E1{lab}")
    P(TOP); P(f"{REGLINE}. {NEVER}")
    P("kappa = 1/2 FITTED; footings never pooled; nothing adopted. No line here says data confirm, support or rule out a theory.")
    c, E, E1, counts = load_sets()
    if pair_hash(c, E) != PRd["pairs_sha256"]["E"] or pair_hash(c, E1) != PRd["pairs_sha256"]["E1"]:
        raise Stop(6, "E / E1 rebuilt from the star tables differ from the committed predictions")
    D = PRd["derived"]
    check_footing_identity(D, H)
    sealed = Path(a.sealed) if a.sealed else SEALED
    rows = list(csv.DictReader(open(CAT_AUG)))
    sv = list(csv.DictReader(open(sealed)))
    vmap = {(r["source_id1"], r["source_id2"]): r["v_perp_kms"] for r in sv}
    if len(vmap) != len(sv) or len(sv) != len(rows):
        raise Stop(6, f"sealed / catalogue mismatch: {len(sv)} sealed rows, {len(vmap)} keys, {len(rows)} catalogue rows")
    for r in rows:
        k = (r["source_id1"], r["source_id2"])
        if k not in vmap:
            raise Stop(6, f"pair {k} has no velocity")
        r["v_perp_kms"] = vmap[k]
    P(f"[velocities] {'MOCK velocity file ' + sealed.name if dry else 'sealed file ' + str(sealed.relative_to(REPO))} sha256 {sha256_file(sealed)[:16]}; "
      f"joined one to one ({len(rows)} pairs)")
    masks = {"E": E, "E1": E1}
    tmp = Path(tempfile.mkdtemp(prefix="ea1b_score_"))
    X, procs = {}, {}
    for sn in SETS:
        sub = [r for r, m in zip(rows, masks[sn]) if m]
        cp = tmp / f"{sn}.csv"; SC.write_sample(sub, str(cp))
        if len(sub) >= 50:
            procs[sn] = (SC.run_pipeline_cli(str(cp), str(tmp / f"{sn}_pipeline.log")), cp)
        if len(procs) >= a.nproc:
            for k_, (pp, _) in list(procs.items()):
                pp.wait()
    for sn in SETS:
        if sn not in procs:
            X[sn] = None; P(f"  [{sn}] N {int(masks[sn].sum())}: too few pairs for a fit"); continue
        pp, cp = procs[sn]; rc = pp.wait()
        fit = SC.parse_cli(str(tmp / f"{sn}_pipeline.log"))
        try:
            rb = SC.run_dp8_cli(str(cp), str(tmp / f"{sn}_dp8.json"))
        except Exception as e:  # noqa: BLE001  (the DP8 CLI failing on one set leaves that set's r_b without a value)
            rb = None; P(f"  [{sn}] DP8 CLI failed: {str(e)[:200]}")
        X[sn] = dict(gamma=fit, rb=rb, cli_exit=rc, n=int(masks[sn].sum()))
        if set(fit) != set(FOOTS):
            P(f"  [{sn}] N {int(masks[sn].sum())}: the frozen pipeline CLI gave no fit line for both footings (exit {rc}; "
              f"footings fitted: {sorted(fit)})" + (f"; weighted r_b {rb['wmean']:+.4f} +- {rb['werr']:.4f}" if rb else ""))
            X[sn]["gamma"] = None; continue
        P(f"  [{sn}] N {int(masks[sn].sum())}: gamma-hat canonical {fit['canonical']['gamma']:.4f} +- {fit['canonical']['sigma_fit']:.4f} "
          f"(kappa {fit['canonical']['kappa']:.4f}); alt {fit['alt']['gamma']:.4f} +- {fit['alt']['sigma_fit']:.4f} (kappa {fit['alt']['kappa']:.4f}); "
          f"weighted r_b {rb['wmean']:+.4f} +- {rb['werr']:.4f}; pipeline self-test exit {rc}")
    C = PRd["dr4cs1"]; ctrl = PRd["controls"]; h4 = PRd["H4_EA"]; power = PRd["power"]; twin = PRd["G_twin_B_on_E"]
    W = {}
    hdr = (f"{'set':4s} {'foot':9s} {'stat':5s} {'N':>5s} {'x':>8s} {'s_fit':>7s} {'H0':>8s} {'H4-EA':>7s} {'x-H0-H4':>8s} {'H1a':>7s} {'H1b':>7s} "
           f"{'H2':>7s} {'s_tot(b)':>8s} {'d_N(b)':>7s}  word")
    P("\n" + "=" * 130); P(f"WORDS for E and E1 (per footing, per statistic). {REGLINE}."); P("=" * 130); P(hdr)
    for sn in SETS:
        W[sn] = {}
        for f in FOOTS:
            pr = D[sn][f]; W[sn][f] = {}
            for st in ("gamma", "rb"):
                h = h4[sn]["central_x1.0"]["gamma" if st == "gamma" else "rb"]
                if st == "gamma":
                    sb, sbp = C["sigma_sys"][PARENT[sn]][f]["b"], C["sigma_sys"][PARENT[sn]][f]["bprime"]
                else:
                    fl = rb_floor(pr)
                    sb, sbp = max(fl, C["sigma_sys"][PARENT[sn]]["rb"]["b"]), max(fl, C["sigma_sys"][PARENT[sn]]["rb"]["bprime"])
                xd = X.get(sn)
                have = xd is not None and (xd["gamma"] is not None if st == "gamma" else xd.get("rb") is not None)
                if have:
                    x, sfit = (xd["gamma"][f]["gamma"], xd["gamma"][f]["sigma_fit"]) if st == "gamma" else (xd["rb"]["wmean"], xd["rb"]["werr"])
                    sc = SC.score_c(x, sfit, pr, h, True, sb, sbp, stat=st, rmock=PRd["R"])
                    rule = sc["word"]
                else:
                    sc = dict(x=None, recipes={}); rule = "NO FIT"
                fw = final_word(rule, int(E.sum()), ctrl["all_P1_P4_pass"], power[sn][f][st]["has_power"], twin[f]["pass_"],
                                C["G_pos"], C["twins"][f]["N"])
                if not have and fw == rule:
                    fw = W_NE + " (no fit)"
                sc.update(rule_word=rule, final_word=fw, n_pairs=int(masks[sn].sum()), sigma_sys_parent=PARENT[sn], sigma_sys_b=sb,
                          sigma_sys_bprime=sbp, H4_EA_band={k: h4[sn][k]["gamma" if st == "gamma" else "rb"] for k in h4[sn]},
                          planned_power=power[sn][f][st])
                W[sn][f][st] = sc
                if have:
                    rb_ = sc["recipes"]["b"]
                    P(f"{sn:4s} {f:9s} {st:5s} {int(masks[sn].sum()):5d} {x:8.4f} {sfit:7.4f} {sc['H0']:+8.4f} {sc['H4']:+7.4f} "
                      f"{x - sc['H0_plus_H4']:+8.4f} {sc['H1a']:+7.4f} {sc['H1b']:+7.4f} {sc['H2']:+7.4f} {rb_['sigma_tot']:8.4f} "
                      f"{rb_['d_newton']:+7.2f}  {fw}" + (f"   [rule word: {rule}]" if fw != rule else ""))
                else:
                    P(f"{sn:4s} {f:9s} {st:5s} {int(masks[sn].sum()):5d} {'-':>8s}  {fw}")
            W[sn][f]["overall"] = SC.overall_c(W[sn][f]["gamma"]["final_word"], W[sn][f]["rb"]["final_word"])
    P("\nOverall word per set and footing (DR4CS1 section 4.2: statistics disagreeing as cs1_score.overall_c; footings never pooled):")
    for sn in SETS:
        P(f"  {sn}: canonical: {W[sn]['canonical']['overall']} | alt: {W[sn]['alt']['overall']}")
    P(f"\nBeside them, unchanged (DR4CS1, {C['source']}): " + "; ".join(
        f"{f}: R {C['words'][f]['R']['gamma']} (r_b {C['words'][f]['R']['rb']}), C1 {C['words'][f]['C1']['gamma']} (r_b {C['words'][f]['C1']['rb']})"
        for f in FOOTS))
    P(f"Screen controls (phase A P1-P4, {ctrl['source']}): all pass {ctrl['all_P1_P4_pass']}. G-twin-B on E: "
      + ", ".join(f"{f} {'PASS' if twin[f]['pass_'] else 'FAIL'}" for f in FOOTS) + f". Counts: {json.dumps(counts)}")
    P("H4-EA band (x 0.5 / x 1.0 / x 1.5): " + "; ".join(
        f"{sn} r_b {h4[sn]['x0.5']['rb']:+.4f} / {h4[sn]['central_x1.0']['rb']:+.4f} / {h4[sn]['x1.5']['rb']:+.4f}, gamma "
        f"{h4[sn]['x0.5']['gamma']:+.4f} / {h4[sn]['central_x1.0']['gamma']:+.4f} / {h4[sn]['x1.5']['gamma']:+.4f}" for sn in SETS))
    P(f"\n{REGLINE}. {TOP}")
    res = dict(label=("DRY RUN ON MOCK DATA" if dry else "phase B result"), regline=REGLINE, top=TOP, never=NEVER, counts=counts, x=X,
               words=W, controls=ctrl, G_twin_B_on_E=twin, H4_EA=h4, dr4cs1_words_unchanged=C["words"],
               velocity_file=(sealed.name if dry else str(sealed.relative_to(REPO))), velocity_sha256=sha256_file(sealed),
               predictions_sha256=sha256_file(OUT / "s8b_predictions.json"), wall_s=round(time.time() - t0, 1))
    (OUT / "s8b_result.json").write_text(json.dumps(res, indent=1, default=float))
    # RESULT_PHASE_B.md: first lines are the words, then what the screen cannot do
    wl = [f"**{sn}** canonical: {W[sn]['canonical']['overall']}; alt: {W[sn]['alt']['overall']}" for sn in SETS]
    head = "# DR4EA1 phase B RESULT (the DR4CS1 shell, screened sets E and E1)" + (" -- DRY RUN ON MOCK DATA, NOT A RESULT" if dry else "")
    md = [head, "", "Words (registered secondaries; " + REGLINE + "): " + " | ".join(wl), "",
          f"**{TOP}**", "", NEVER + " kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, "
          "support or rule out a theory.", "",
          "## The words, per statistic (" + REGLINE + ")", "", "```"] + [ln for ln in LINES_SCORE[next(i for i, x in enumerate(LINES_SCORE) if x == hdr):]
                                                                           if not ln.startswith("=")] + ["```", "",
          "## Inputs", "",
          f"- Screen: phase B S5B / S6B (s5b_*.json, S5B_SUMMARY.md, s6b_h4ea.json), committed before E / E1 were built; predictions "
          f"s8b_predictions.json and scorer twins s8b_twins.json committed before the velocities were joined.",
          f"- Controls: phase A's P1-P4 ({ctrl['source']}, commit {ctrl['commit']}): all pass {ctrl['all_P1_P4_pass']}.",
          f"- sigma_sys: E takes DR4CS1's registered R values, E1 DR4CS1's registered C1 values (D-EA1-B01).",
          f"- References: DR4CS1's conditioned per-pair mocks of E / E1's own pairs (R = {PRd['R']}); H4-EA in place of H4.",
          f"- Counts: {json.dumps(counts)}", "",
          "Files: s8b_result.json, s8b_score.out, s8b_predictions.json, s8b_predict.out, s8b_twins.json, s5b_*.json, s6b_h4ea.json."]
    (OUT / "RESULT_PHASE_B.md").write_text("\n".join(md) + "\n")
    P(f"\nscoring done ({time.time() - t0:.0f} s).")
    return 0


LINES_SCORE = []


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("predict", "score"))
    ap.add_argument("--R", type=int, default=64); ap.add_argument("--twin-n", type=int, default=16)
    ap.add_argument("--nproc", type=int, default=2)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--controls", default=CTRL_A, help="phase A's control results (repo-relative; dry run: any path)")
    ap.add_argument("--sealed", default="", help="dry run only: a MOCK velocity file")
    a = ap.parse_args(argv)
    if a.dry_run and OUT.resolve() == HERE.resolve():
        ap.error("--dry-run needs EA1B_OUT pointing at a dry-run folder (never the lane folder)")
    if not a.dry_run and (a.sealed or a.R != 64 or a.twin_n != 16 or a.controls != CTRL_A):
        ap.error("--sealed, --R, --twin-n and --controls are for the dry run only")
    OUT.mkdir(parents=True, exist_ok=True)
    name = "s8b_predict.out" if a.cmd == "predict" else "s8b_score.out"
    lines = LINES_SCORE if a.cmd == "score" else []
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    try:
        code = (predict if a.cmd == "predict" else score)(a, P)
    except Stop as e:
        P(f"STOP (exit {e.code}): {e}"); code = e.code
    (OUT / name).write_text("\n".join(lines) + "\n")
    return code


if __name__ == "__main__":
    sys.exit(main())

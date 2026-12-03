#!/usr/bin/env python3
"""DR4CS1 scoring script for step S8 (criteria FROZEN_CRITERIA.md sections 2-7; readings in DEPARTURES.md).  NEW CODE.

Order of work (fail closed at every check):
  1. G-hash: sha256 of every pinned file (built-in pins: frozen pipeline, builder, cut13, dp8_sepbins, dp3_sigma_sys, the frozen
     criteria; plus --pins: predictions, field tables, twins file, sealed files, ...).  Any mismatch or missing file: exit 3, no
     sealed file is read.
  2. Velocity-free checks: predictions' footing identity (a0 and T of each footing), G-twin-N (no word for a footing whose G-twin-N
     failed), G-twin-B, G-count (outside: stop before unsealing), the S8 inputs (cut 12 / cut 13 completeness, Q3 / Q4, cut flow,
     clean fractions, leak audit), rung inputs.
  3. Run-once guard: a marker in --state-dir; a second run refuses unless --second-run-after-crash, and then says it is the second.
  4. Unseal: join the sealed velocity file to the non-velocity catalogue by (source_id1, source_id2), one to one.
  5. The frozen pipeline CLI itself (`python3 -B prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog <tmp csv>`, its default
     seed) for gamma-hat on R, C1, C2; DP8's CLI (`dp8_sepbins.py --catalog ... --out-json ...`) for r_b.
  6. Words: section 2 (R; guard -> fault -> REPLICATED -> NOT REPLICATED -> UNDECIDED; recipes (b) and (b'); disagreement ->
     UNDECIDED (sigma_sys recipe)); r_b secondary and STATISTICS DISAGREE; section 3 for C1 / C2; section 6 caps; G-pos; G-twin-B.
  7. Print every number the criteria say must be printed, the 250 pc cleanest third (POST HOC) beside the result; JSON result.
Footings are never pooled.  kappa = 1/2 FITTED; adopts nothing.  No line here says data confirm, support or rule out a theory.

  python3 -B cs1_score.py --catalog NONVEL.csv --sealed SEALED.csv --predictions PRED.json --rungs RUNGS.json --twins TWINS.json
         --s8-inputs S8.json [--gpos GPOS.json] [--pins PINS.json] [--state-dir DIR] [--out-json OUT.json]
         [--second-run-after-crash]
  ... or, in place of --rungs, --ladder-inputs LADDER.json (post_build lane, DEPARTURES D-CS1-PB01): the ladder rungs are FITTED
  inside this one run, after the single unsealing: the NSS-off rung (k = 0) and the K = 50 seed builds (base_k, rung_k), each an
  open + sealed file pair, all pinned; per sample (R, C1, C2 by the in_C1 / in_C2 columns) the frozen pipeline CLI at seed 20261216
  on every base_k / rung_k (DP7's fit path 'pipeline'), Delta_bar = mean_k (rung_k - base_k) in DP7's layout, then
  dp3_sigma_sys.py's own CLI (--base, --nss-off, --nss-off-seed-mean) for V1, V2 and the seed-mean NSS-off entry; the r_b NSS-off
  entry is the same seed mean of DP8's weighted r_b (bins with < 20 pairs left out, D-CS1-20).
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, datetime, hashlib, json, math, os, re, subprocess, tempfile, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_harness as H  # noqa: E402  (socket guard; hash-checks pipeline and DP8 at import)
ROOT = H.ROOT
FOOTS = ("canonical", "alt")
GUARD = 1.23
SYS_FLOOR = 0.020
LANE = "closure_2026_12_03/DR4CS1_shell_250_500pc"
PINS_BUILTIN = {
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py": "46452daf1f2e2521b6e5a892a7a234e6ad063f2fd4f1c7392664f63f99a507ad",
    "prep_2026/gaia_dr4_prep/catalog_builder_dr4/cut13.py": "ad89d23873ddb523a158ab333f79b8c90f1870f65a3fdb050cfebb2501ea0643",
    "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py": "4a38669c9ac7d3767be681e63e8011a16dbd33b3da2b7726427a0d63bb31fe2a",
    "dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py": "5fc753c0e24d502b4ab463437d438edd0cbd00d9439f489e9b0b4da06b9a5f13",
    LANE + "/FROZEN_CRITERIA.md": "a6c9ee79da7afdcdcc4cd4f3e6ace8100e752f3a7019750d9cfeebbd54165f26",
}
CLEANEST_THIRD_250 = {"gamma": {"canonical": (1.065, 0.065), "alt": (1.0775, 0.059)}, "rb": (0.010, 0.015)}
RUNG_KEYS = ("V1", "V2", "NSS")
UND = "UNDECIDED"
REPL, NREPL = "REPLICATED", "NOT REPLICATED"
GUARDW, FAULTW = "NO VERDICT (guard zone)", "PIPELINE OR SAMPLE FAULT, NO VERDICT"
C_NEWT, C_BELOW, C_ABOVE = "NEWTONIAN IN THE SHELL", "BELOW THE SMALL BOOST", "ABOVE NEWTON"
C_REPL, C_SMALL, C_BARE = "THE 250 PC SIZE REPLICATED", "SMALL BOOST, SMALLER THAN THE 250 PC SIZE", "BARE-LAW SIZE"
C_ABOVE_ROWS = (C_ABOVE, C_REPL, C_SMALL, C_BARE)


class Stop(Exception):
    def __init__(self, code, msg):
        super().__init__(msg); self.code = code


# ---------------------------------------------------------------- the rules (pure functions; also used by cs1_twins.py)
def sig_tot(*terms):
    return math.sqrt(sum(t * t for t in terms if t is not None))


def word_r(x, st, ref_n, ref_t, guard=True):
    """criteria section 2 table, in its order."""
    if guard and x > GUARD:
        return GUARDW
    if x <= ref_n - 3 * st:
        return FAULTW
    if x - ref_n >= 3 * st and abs(x - ref_t) < 2 * st:
        return REPL
    if abs(x - ref_t) >= 3 * st:
        return NREPL
    return UND


def combine(wb, wbp):
    return wb if wb == wbp else "UNDECIDED (sigma_sys recipe)"


def sys_b(shifts, floor=SYS_FLOOR):
    """dp3_sigma_sys.py's (b) with the seed-mean NSS-off entry: max(floor, 1/2 full spread of {0} + shifts)."""
    v = [0.0] + [float(s) for s in shifts.values() if s is not None]
    return max(floor, 0.5 * (max(v) - min(v)))


def sys_bprime(shifts, sds, floor=SYS_FLOOR):
    """(b'): each shift reduced in quadrature by its H0 realisation SD (None -> unreduced), then as (b) (DEPARTURES D-CS1-08)."""
    red = {}
    for k, s in shifts.items():
        if s is None:
            continue
        sd = sds.get(k)
        red[k] = s if sd is None else math.copysign(math.sqrt(max(0.0, s * s - sd * sd)), s)
    return sys_b(red, floor), red


def score_r(x, sfit, pred, sb, sbp, stat="gamma", rmock=64):
    """the section 2 word for one footing and statistic, both recipes; pred = cs1_mocks.derived() of the R sample."""
    if stat == "gamma":
        n, t, nsd, tsd, sn = pred["gamma_N"], pred["T_prime"], pred["gamma_N_sd"], pred["T_prime_sd"], pred["sigma_noise_gamma"]
    else:
        n, t, nsd, tsd, sn = pred["rb_N"], pred["rb_T"], pred["rb_N_sd"], pred["rb_T_sd"], pred["sigma_noise_rb"]
    sdm = max(nsd, tsd) / math.sqrt(rmock)
    out = {"x": x, "sigma_fit": sfit, "sigma_noise": sn, "sd_mock_over_8": sdm, "ref_N": n, "ref_T": t, "recipes": {}}
    for nm, ss in (("b", sb), ("b'", sbp)):
        st = sig_tot(sfit, ss, sn, sdm)
        w = word_r(x, st, n, t, guard=(stat == "gamma"))
        out["recipes"][nm] = dict(sigma_sys=ss, sigma_tot=st, word=w, z_N=(x - n) / st, z_T=(x - t) / st)
    out["word"] = combine(out["recipes"]["b"]["word"], out["recipes"]["b'"]["word"])
    return out


def word_c(x, st, st_n, h0h4, h1a, h1b, h2, gN, guard=True):
    """draft 4.2 rows with the criteria's renamed words, order as DEPARTURES D-CS1-13; st_n carries sigma_comp (Newton side)."""
    if guard and x > GUARD:
        return GUARDW
    if x <= gN - 3 * st:
        return FAULTW
    if x - h0h4 < 2 * st_n and h1a - x >= 3 * st:
        return C_NEWT
    if x - h0h4 >= 3 * st_n:
        if abs(x - h1b) < 2 * st and h2 - x >= 3 * st:
            return C_REPL
        if h1b - x >= 3 * st:
            return C_SMALL
        if abs(x - h2) < 2 * st and x - h1b >= 3 * st:
            return C_BARE
        return C_ABOVE
    if h1b - x >= 3 * st:
        return C_BELOW
    return UND


def score_c(x, sfit, pred, h4, h4_valid, sb, sbp, stat="gamma", rmock=64):
    k = "" if stat == "gamma" else "rb_"
    if stat == "gamma":
        n, nsd, t, sn = pred["gamma_N"], pred["gamma_N_sd"], pred["T_prime"], pred["sigma_noise_gamma"]
        h1a, h2 = pred.get("H1a"), pred.get("H2")
        sds = [nsd, pred["T_prime_sd"], pred.get("H1a_sd", 0), pred.get("H2_sd", 0)]
    else:
        n, nsd, t, sn = pred["rb_N"], pred["rb_N_sd"], pred["rb_T"], pred["sigma_noise_rb"]
        h1a, h2 = pred.get("rb_H1a"), pred.get("rb_H2")
        sds = [nsd, pred["rb_T_sd"], pred.get("rb_H1a_sd", 0), pred.get("rb_H2_sd", 0)]
    h4v = h4 if (h4_valid and h4 is not None) else 0.0
    scomp = 0.5 * h4v
    sdm = max(sds) / math.sqrt(rmock)
    out = {"x": x, "sigma_fit": sfit, "sigma_noise": sn, "sd_mock_over_8": sdm, "H0": n, "H4": h4v, "H4_validated": bool(h4_valid),
           "H0_plus_H4": n + h4v, "H1a": h1a, "H1b": t, "H2": h2, "sigma_comp": scomp, "recipes": {}}
    for nm, ss in (("b", sb), ("b'", sbp)):
        st = sig_tot(sfit, ss, sn, sdm); stn = sig_tot(st, scomp)
        w = word_c(x, st, stn, n + h4v, h1a, t, h2, n, guard=(stat == "gamma"))
        if not h4_valid and w in C_ABOVE_ROWS:
            w = "UNDECIDED (companion template not validated)"
        out["recipes"][nm] = dict(sigma_sys=ss, sigma_tot=st, sigma_tot_newton_side=stn, word=w,
                                  d_newton=(x - n - h4v) / stn, d_H1a=(x - h1a) / st, d_H1b=(x - t) / st, d_H2=(x - h2) / st)
    out["word"] = combine(out["recipes"]["b"]["word"], out["recipes"]["b'"]["word"])
    return out


def statistics_disagree_r(wg, wr):
    return (wg == REPL and wr == NREPL) or (wg == NREPL and wr == REPL)


def overall_c(wg, wr):
    if wg == wr:
        return wg
    if (wg == C_NEWT and wr in C_ABOVE_ROWS) or (wr == C_NEWT and wg in C_ABOVE_ROWS):
        return "STATISTICS DISAGREE: UNDECIDED"
    return f"gamma-hat: {wg} | r_b: {wr}"


DECISIVE_R = (REPL, NREPL)


def cap(word, reason, decisive):
    """section 6 cap (DEPARTURES D-CS1-10): decisive words become UNDECIDED (reason); others stand."""
    return f"UNDECIDED ({reason})" if word in decisive else word


# ---------------------------------------------------------------- helpers
def sha256(p):
    return H.sha256(p)


def show(p):
    """a path for printing: repo-relative inside the repository, else the file name only (no home paths in any output)."""
    ap_ = os.path.realpath(p if os.path.isabs(p) else os.path.join(ROOT, p))
    return os.path.relpath(ap_, os.path.realpath(ROOT)) if ap_.startswith(os.path.realpath(ROOT) + os.sep) else os.path.basename(ap_)


def check_pins(extra):
    rows, ok = [], True
    for rel, h in list(PINS_BUILTIN.items()) + list((extra or {}).items()):
        p = rel if os.path.isabs(rel) else os.path.join(ROOT, rel)
        if not os.path.exists(p):
            rows.append((show(rel), h, "MISSING", False)); ok = False; continue
        g = sha256(p)
        good = g == h
        rows.append((show(rel), h, g, good)); ok &= good
    return ok, rows


def read_csv(path):
    return list(csv.DictReader(open(path)))


def run_pipeline_cli(csv_path, log_path):
    cmd = [sys.executable, "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", csv_path]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    return subprocess.Popen(cmd, cwd=ROOT, stdout=open(log_path, "w"), stderr=subprocess.STDOUT, env=env)


FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)\s+\(chi2/bin=([0-9.]+), bins=(\d+), kappa=([0-9.]+)\)")


def parse_cli(log_path):
    out = {}
    for line in open(log_path):
        m = FIT_RE.match(line)
        if m:
            f = "canonical" if m.group(1) == "canonical" else "alt"
            if f not in out:
                out[f] = dict(gamma=float(m.group(2)), sigma_fit=float(m.group(3)), chi2_bin=float(m.group(4)), bins=int(m.group(5)),
                              kappa=float(m.group(6)))
    return out


def run_dp8_cli(csv_path, out_json):
    cmd = [sys.executable, "-B", "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py", "--catalog", csv_path, "--out-json", out_json, "--tag", "DR4CS1 S8"]
    r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1"))
    if r.returncode != 0:
        raise Stop(6, f"DP8 CLI failed on {os.path.basename(csv_path)}: {r.stderr[-400:]}")
    rows = json.load(open(out_json))["rows"]
    rb = [x["ratio"] for x in rows]; sg = [x["sig_med"] for x in rows]
    wm, we = H.wmean(rb, sg)
    return dict(rb=rb, sig=sg, n=[x["n"] for x in rows], wmean=wm, werr=we)


CLI_COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")


def write_sample(rows, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(CLI_COLS)
        for r in rows:
            w.writerow([r[c] for c in CLI_COLS])


def arrays(rows):
    s = np.array([float(r["sep_kAU"]) for r in rows])
    vp = np.array([float(r["v_perp_kms"]) for r in rows]) * 1e3
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    sm = s * H.KAU
    return s, H.G * Mt * H.MSUN / sm ** 2, vp / np.sqrt(H.G * Mt * H.MSUN / sm)


LADDER_K = 50                     # criteria section 2: NSS-off seed mean K = 50 (DP7 on 12-02)
SEED_FIT = 20261216               # DP7's fit path 'pipeline': the frozen CLI at its registered seed (seed_sweep.fit_via_pipeline_cli argv)
DP3 = "dr4_push_2026_11_05/DP3_release_day/dp3_sigma_sys.py"


def unseal_pair_file(open_path, sealed_path, what):
    """join one sealed velocity file to its open file by (source_id1, source_id2), one to one (inside the single scoring run)."""
    rows = read_csv(open_path)
    sealed = read_csv(sealed_path)
    vmap = {(r["source_id1"], r["source_id2"]): r["v_perp_kms"] for r in sealed}
    if len(vmap) != len(sealed) or len(sealed) != len(rows):
        raise Stop(6, f"ladder file {what}: {len(sealed)} sealed rows, {len(vmap)} keys, {len(rows)} open rows")
    for r in rows:
        k = (r["source_id1"], r["source_id2"])
        if k not in vmap:
            raise Stop(6, f"ladder file {what}: pair {k} has no sealed velocity")
        r["v_perp_kms"] = vmap[k]
    return rows


def in_sample(r, sn):
    if sn == "R":
        return True
    v = r.get("in_" + sn)
    return v is not None and v not in ("", "nan") and float(v) > 0.5


def run_jobs(jobs, nproc):
    """jobs: list of (key, argv, log_path); at most nproc subprocesses at once (cwd ROOT, OMP_NUM_THREADS 1).  Returns
    {key: (returncode, wall_s)}."""
    pending, running, done = list(jobs), {}, {}
    env = dict(os.environ, OMP_NUM_THREADS="1")
    while pending or running:
        while pending and len(running) < max(1, nproc):
            key, argv, lp = pending.pop(0)
            running[key] = (subprocess.Popen(argv, cwd=ROOT, stdout=open(lp, "w"), stderr=subprocess.STDOUT, env=env), time.time())
        time.sleep(0.5)
        for key in list(running):
            pr, t0_ = running[key]
            if pr.poll() is not None:
                done[key] = (pr.returncode, time.time() - t0_)
                del running[key]
    return done


def ladder_fit(LD, samples, tmp, P):
    """DEPARTURES D-CS1-PB01: every ladder rung fitted after the single unsealing, in this run.  Returns the rungs dict in
    load_rungs()'s layout ({sample: {canonical: {V1, V2, NSS}, alt: {...}, rb: {NSS}}}) and the details."""
    t0 = time.time()
    K_exp = int(LD["K_expected"])
    nproc = int(LD.get("nproc", 3))
    det = {"K_expected": K_exp, "dry_run_mock": bool(LD.get("dry_run_mock")), "samples": {}}
    rung0 = unseal_pair_file(LD["nss_off"]["open"], LD["nss_off"]["sealed"], "NSS-off rung k = 0") if LD.get("nss_off") else None
    seeds = []
    for e in sorted(LD.get("seeds", []), key=lambda x: int(x["k"])):
        seeds.append(dict(k=int(e["k"]), base=unseal_pair_file(e["base_open"], e["base_sealed"], f"base k = {e['k']}"),
                          rung=unseal_pair_file(e["rung_open"], e["rung_sealed"], f"NSS-off rung k = {e['k']}")))
    ks = [s["k"] for s in seeds]
    complete = ks == list(range(1, K_exp + 1))
    P(f"  [ladder] unsealed in this run: NSS-off rung k = 0 ({len(rung0) if rung0 is not None else 'ABSENT'} pairs), {len(seeds)} seed builds "
      f"(k = {min(ks) if ks else '-'}..{max(ks) if ks else '-'}; expected 1..{K_exp}: {'complete' if complete else 'INCOMPLETE'})"
      + ("  [DRY RUN ON MOCK DATA: K below the registered 50]" if LD.get("dry_run_mock") and K_exp != LADDER_K else ""))
    ldir = os.path.join(tmp, "ladder"); os.makedirs(ldir, exist_ok=True)
    jobs, have_col = [], {}
    for sn in samples:
        col = "in_" + sn
        have_col[sn] = sn == "R" or (all(col in s["base"][0] and col in s["rung"][0] for s in seeds if s["base"] and s["rung"])
                                     and (rung0 is None or (rung0 and col in rung0[0])))
        if not have_col[sn]:
            continue
        for s in seeds:
            for kind in ("base", "rung"):
                rows = [r for r in s[kind] if in_sample(r, sn) and (kind == "base" or float(r["sep_kAU"]) < 30.0)]
                cp = os.path.join(ldir, f"{sn}_{kind}_k{s['k']:02d}.csv"); write_sample(rows, cp)
                jobs.append(((sn, s["k"], kind), [sys.executable, "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", cp,
                                                  "--seed", str(SEED_FIT)], cp[:-4] + "_pipeline.log"))
    P(f"  [ladder] {len(jobs)} frozen-pipeline fits (DP7 fit path 'pipeline', seed {SEED_FIT}) on {nproc} processes ...")
    t1 = time.time()
    res = run_jobs(jobs, nproc)
    fits = {}
    for (key, argv, lp) in jobs:
        rc, w = res[key]
        f = parse_cli(lp) if rc in (0, 1) else {}
        fits[key] = dict(fit=f if set(f) == set(FOOTS) else None, exit=rc, wall_s=w, self_test_passed=(rc == 0))
    walls = [v["wall_s"] for v in fits.values()]
    P(f"  [ladder] fits done ({time.time() - t1:.0f} s; per fit median {np.median(walls) if walls else float('nan'):.0f} s); "
      f"failed: {[k for k, v in fits.items() if v['fit'] is None]}")
    RG, djobs = {}, []
    for sn in samples:
        d = {"have_columns": have_col[sn]}
        RG[sn] = {f: {} for f in FOOTS}; RG[sn]["rb"] = {}
        if not have_col[sn]:
            P(f"  [ladder {sn}] the ladder files carry no in_{sn} column: V1 / V2 from the catalogue only, NSS-off rung NOT BUILT for {sn}")
        # seed mean (DP7 layout) for gamma; the same seed mean for r_b
        sm = {"K": K_exp, "fit_path": "pipeline", "fit_seed": SEED_FIT, "complete": False, "sample": sn}
        ok_k = [s["k"] for s in seeds if have_col[sn] and fits.get((sn, s["k"], "base"), {}).get("fit") and fits.get((sn, s["k"], "rung"), {}).get("fit")]
        sm["complete"] = bool(have_col[sn] and complete and ok_k == list(range(1, K_exp + 1)))
        for f in FOOTS:
            dl = {k: fits[(sn, k, "rung")]["fit"][f]["gamma"] - fits[(sn, k, "base")]["fit"][f]["gamma"] for k in ok_k}
            v = np.array(list(dl.values()), float)
            sm[f] = dict(K_done=len(v), delta_bar=float(v.mean()) if len(v) else None, sd=float(v.std(ddof=1)) if len(v) > 1 else None,
                         se=float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else None, deltas=dl)
        rbd = {}
        for s in seeds:
            if not have_col[sn]:
                break
            b_ = [r for r in s["base"] if in_sample(r, sn)]
            u_ = [r for r in s["rung"] if in_sample(r, sn) and float(r["sep_kAU"]) < 30.0]
            if len(b_) and len(u_):
                sb_, _, vb_ = arrays(b_); su_, _, vu_ = arrays(u_)
                rbd[s["k"]] = H.rb_stat(su_, vu_, nmin=20)["wmean"] - H.rb_stat(sb_, vb_, nmin=20)["wmean"]
        rv = np.array(list(rbd.values()), float)
        sm["rb"] = dict(K_done=len(rv), delta_bar=float(rv.mean()) if len(rv) else None, sd=float(rv.std(ddof=1)) if len(rv) > 1 else None, deltas=rbd)
        smp = os.path.join(ldir, f"dp7_seed_mean_{sn}.json"); json.dump(sm, open(smp, "w"), indent=1, default=float)
        d["seed_mean"] = sm
        # dp3_sigma_sys.py's own CLI: V1, V2 post-filters of the sample, the NSS-off rung (k = 0) and the seed-mean entry
        bcsv = os.path.join(ldir, f"{sn}_V0.csv"); write_sample(samples[sn], bcsv)
        argv = [sys.executable, "-B", DP3, "--base", bcsv, "--out-json", os.path.join(ldir, f"dp3_{sn}.json"), "--tag", f"DR4CS1 S8 {sn}"]
        if rung0 is not None and have_col[sn]:
            rcsv = os.path.join(ldir, f"{sn}_nss_off_k00.csv"); write_sample([r for r in rung0 if in_sample(r, sn)], rcsv)
            argv += ["--nss-off", rcsv]
            if sm["complete"]:
                argv += ["--nss-off-seed-mean", smp]
        djobs.append((sn, argv, os.path.join(ldir, f"dp3_{sn}.log")))
        det["samples"][sn] = d
    t2 = time.time()
    dres = run_jobs(djobs, nproc)
    for sn, argv, lp in djobs:
        rc, w = dres[sn]
        d = det["samples"][sn]
        jp = os.path.join(ldir, f"dp3_{sn}.json")
        if rc != 0 or not os.path.exists(jp):
            raise Stop(6, f"dp3_sigma_sys.py failed on {sn} (exit {rc}): {open(lp).read()[-400:]}")
        J = json.load(open(jp))
        sm = d["seed_mean"]
        for f in FOOTS:
            sh = J[f]["shifts"]
            RG[sn][f] = {"V1": sh.get("V1 ladder: R_chance < 0.001"), "V2": sh.get("V2 ladder: sep 3-20 kAU"),
                         "NSS": J[f].get("delta_bar") if "seed_mean_entry" in J[f] else None}
        RG[sn]["rb"] = {"NSS": sm["rb"]["delta_bar"] if sm["complete"] else None}
        d["dp3"] = {f: {k: J[f].get(k) for k in ("b", "shifts", "base_gamma", "base_sigma_fit", "seed_mean_entry", "delta_bar", "delta_bar_se",
                                                   "single_seed_nss_off_shift", "b_single_seed")} for f in FOOTS}
        d["dp3"]["fits"] = J.get("fits"); d["dp3_wall_s"] = w
        P(f"  [ladder {sn}] dp3_sigma_sys.py: " + "; ".join(
            f"{f} V1 {RG[sn][f]['V1']:+.4f}, V2 {RG[sn][f]['V2']:+.4f}, NSS-off seed mean "
            + (f"{RG[sn][f]['NSS']:+.4f} (K {sm[f]['K_done']}, SE {sm[f]['se'] or float('nan'):.4f}; single seed "
               f"{J[f].get('single_seed_nss_off_shift') if J[f].get('single_seed_nss_off_shift') is not None else float('nan'):+.4f})"
               if RG[sn][f]["NSS"] is not None else f"NOT BUILT (K done {sm[f]['K_done']} of {K_exp})") for f in FOOTS)
          + f"; r_b NSS-off seed mean " + (f"{RG[sn]['rb']['NSS']:+.5f} (K {sm['rb']['K_done']})" if RG[sn]["rb"]["NSS"] is not None else "NOT BUILT"))
    det["wall_s"] = dict(total=time.time() - t0, fits=t2 - t1, dp3=time.time() - t2, n_fits=len(jobs), per_fit_median=float(np.median(walls)) if walls else None)
    det["fits"] = {f"{k[0]}|k{k[1]:02d}|{k[2]}": v for k, v in fits.items()}
    return RG, det


def load_rungs(path):
    """rung shifts: {"R": {"canonical": {"V1": s, "V2": s, "NSS": s}, "alt": {...}, "rb": {...}}, "C1": ..., "C2": ...};
    a dp3_sigma_sys.py output (with the DP7 seed-mean entry) is accepted for the R sample."""
    J = json.load(open(path))
    if "fits" in J and "canonical" in J:                   # dp3_sigma_sys.py output
        R = {}
        for f in FOOTS:
            sh = J[f]["shifts"]
            d = {"V1": sh.get("V1 ladder: R_chance < 0.001"), "V2": sh.get("V2 ladder: sep 3-20 kAU")}
            d["NSS"] = J[f].get("delta_bar") if "seed_mean_entry" in J[f] else None
            R[f] = d
        return {"R": R}
    return J


# ---------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--sealed", required=True); ap.add_argument("--predictions", required=True)
    ap.add_argument("--rungs", default=None); ap.add_argument("--twins", required=True); ap.add_argument("--s8-inputs", required=True)
    ap.add_argument("--ladder-inputs", default=None, help="in place of --rungs (D-CS1-PB01): the NSS-off rung and seed builds (open + sealed "
                    "file pairs, all pinned); the rungs are fitted inside this run after the single unsealing")
    ap.add_argument("--gpos", default=None); ap.add_argument("--pins", default=None)
    ap.add_argument("--h4", default=None, help="the companion-template lane's JSON (cs1_h4.json layout) as PATH:LABEL, LABEL the key under "
                    "'H4' holding the shell catalogue's rows; its 'validation' word must read PASS; otherwise H4 = 0 (criteria section 3)")
    ap.add_argument("--state-dir", default=os.path.join(HERE)); ap.add_argument("--out-json", default=os.path.join(HERE, "cs1_score_result.json"))
    ap.add_argument("--second-run-after-crash", action="store_true")
    ap.add_argument("--tag", default="")
    a = ap.parse_args(argv)
    if (a.rungs is None) == (a.ladder_inputs is None):
        ap.error("give exactly one of --rungs and --ladder-inputs")
    lines = []
    P = lambda s_="": (print(s_, flush=True), lines.append(s_))
    RES = {"tag": a.tag, "started_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")}
    try:
        code = _score(a, P, RES)
    except Stop as e:
        P(f"STOP (exit {e.code}): {e}")
        RES["stop"] = dict(code=e.code, reason=str(e)); code = e.code
    RES["lines"] = lines
    try:
        json.dump(RES, open(a.out_json, "w"), indent=1, default=float)
    except Exception:
        pass
    return code


def _score(a, P, RES):
    t0 = time.time()
    P(f"DR4CS1 S8 scoring{(' [' + a.tag + ']') if a.tag else ''}. " + H.HDR)
    # ------------------------------------------------ 1. G-hash (fail closed before anything else)
    extra = json.load(open(a.pins)) if a.pins else {}
    ok, rows = check_pins(extra)
    RES["G_hash"] = [dict(path=r[0], expected=r[1], got=r[2], ok=r[3]) for r in rows]
    for r in rows:
        P(f"  [G-hash] {r[0]}: {'ok' if r[3] else 'MISMATCH (expected ' + r[1][:16] + ', got ' + str(r[2])[:16] + ')'}")
    if not ok:
        raise Stop(3, "G-hash FAILED: a pinned file is missing or differs; nothing unsealed, no word")
    pinned = {os.path.realpath(k if os.path.isabs(k) else os.path.join(ROOT, k)) for k in extra}
    need = [("sealed velocity file", a.sealed), ("predictions", a.predictions), ("twins file", a.twins)] + ([("H4 file", a.h4.partition(":")[0])] if a.h4 else [])
    unpinned = [nm for nm, pth in need if os.path.realpath(pth) not in pinned]
    LD = None
    if a.ladder_inputs:
        LD = json.load(open(a.ladder_inputs))
        lf = ([("NSS-off rung open", LD["nss_off"]["open"]), ("NSS-off rung sealed", LD["nss_off"]["sealed"])] if LD.get("nss_off") else []) + \
             [(f"seed k = {e['k']} {nm}", e[nm]) for e in LD.get("seeds", []) for nm in ("base_open", "base_sealed", "rung_open", "rung_sealed")]
        unpinned += [nm for nm, pth in lf if os.path.realpath(pth) not in pinned]
        if int(LD.get("K_expected", -1)) != LADDER_K and not LD.get("dry_run_mock"):
            raise Stop(3, f"ladder inputs: K_expected {LD.get('K_expected')} is not the registered {LADDER_K} (allowed only on mock data); nothing unsealed")
    if unpinned:
        raise Stop(3, f"G-hash FAILED: not pinned in --pins: {unpinned} (each must carry its committed sha256); nothing unsealed, no word")
    P("  [G-hash] PASS (sealed file, predictions and twins file pinned" + (", every ladder file pinned" if LD else "") + ")")
    # ------------------------------------------------ 2. velocity-free checks
    PR = json.load(open(a.predictions))
    D = PR["derived"]
    for sn, blk in D.items():
        for f in FOOTS:
            d = blk[f]
            if d.get("foot") != f or abs(d.get("a0", 0) - H.FOOT[f]) > 1e-20 or abs(d.get("T_inf", 0) - H.T_F[f]) > 1e-9:
                raise Stop(5, f"predictions footing identity FAILED in sample {sn}, key {f}: foot {d.get('foot')}, a0 {d.get('a0')}, "
                              f"T {d.get('T_inf')} (expected {f}, {H.FOOT[f]}, {H.T_F[f]}); footings swapped or mislabelled")
    P("  [predictions] footing identity ok (each footing's a0 and T match the criteria); samples: " + ", ".join(D) +
      f"; R = {PR.get('R')}; mock skies conditioned on the builder's cuts: {PR.get('selection_conditioned')}")
    if a.h4:
        path, _, label = a.h4.partition(":")
        J4 = json.load(open(path))
        blk = J4["H4"][label]
        PR["H4"] = {"validated": (J4.get("validation") or {}).get("word") == "PASS", "source": os.path.basename(path) + ":" + label}
        for sn in blk:
            if isinstance(blk[sn], dict) and "gamma" in blk[sn]:
                PR["H4"][sn] = {f: {"gamma": blk[sn]["gamma"][f]["mean"], "rb": blk[sn]["rb"]["mean"]} for f in FOOTS}
    h4i = PR.get("H4") or {}
    P(f"  [H4] companion template: {'source ' + h4i.get('source', 'predictions file') + ', ' if h4i else ''}validated {bool(h4i.get('validated'))}"
      + ("" if h4i.get("validated") else " -> H4 = 0 and every C1 / C2 word above Newton reads UNDECIDED (companion template not validated)"))
    TW = json.load(open(a.twins))
    tw = {f: dict(N=bool(TW["gates"][f]["G_twin_N_pass"]), B=bool(TW["gates"][f]["G_twin_B_pass"])) for f in FOOTS}
    RES["twins"] = tw
    P("  [G-twin] " + "; ".join(f"{f}: G-twin-N {'PASS' if tw[f]['N'] else 'FAIL'}, G-twin-B {'PASS' if tw[f]['B'] else 'FAIL'}" for f in FOOTS))
    S8 = json.load(open(a.s8_inputs))
    RES["s8_inputs"] = S8
    gc = S8.get("G_count", {})
    P(f"  [G-count] {gc.get('detail', '(no detail given)')} -> {'PASS' if gc.get('pass') else 'FAIL'}")
    if not gc.get("pass"):
        raise Stop(7, "G-count FAILED or not given: stop before unsealing (a transport or selection fault, not a result)")
    for k in ("G_veto_twin", "leak_audit", "cut_flow", "clean_fractions"):
        if k in S8:
            P(f"  [{k}] {json.dumps(S8[k])[:600]}")
    caps = []
    if S8.get("cut12_missing_tables"):
        caps.append("cut 12 incomplete"); P(f"  [cut 12] tables not read: {S8['cut12_missing_tables']} -> every word capped (cut 12 incomplete)")
    c13 = float(S8.get("cut13_missing_frac", 0.0))
    P(f"  [cut 13] pairs without cones dropped: {S8.get('cut13_missing_n', 0)} ({100 * c13:.2f} % of R)")
    if c13 > 0.05:
        caps.append("cut 13 incomplete")
    RG = load_rungs(a.rungs) if a.rungs else None
    # ------------------------------------------------ 3. run-once guard
    os.makedirs(a.state_dir, exist_ok=True)
    marker = os.path.join(a.state_dir, "cs1_score_UNSEALED.json")
    if os.path.exists(marker):
        prev = json.load(open(marker))
        if not a.second_run_after_crash:
            raise Stop(4, f"REFUSED: the sealed file was already unsealed by a scoring run started {prev.get('started_utc')}; a second run is "
                          "allowed only after a crash, with --second-run-after-crash")
        P(f"  *** SECOND RUN (after a crash): the first unsealing began {prev.get('started_utc')}; this run prints that it is the second ***")
        RES["second_run"] = True; prev["second_run_utc"] = RES["started_utc"]
        json.dump(prev, open(marker, "w"), indent=1)
    else:
        if a.second_run_after_crash:
            P("  [run-once] --second-run-after-crash given but no earlier unsealing is recorded: this is the FIRST run")
        json.dump(dict(started_utc=RES["started_utc"], sealed=show(a.sealed),
                       sealed_sha256=sha256(a.sealed)), open(marker, "w"), indent=1)
        RES["second_run"] = False
    # ------------------------------------------------ 4. unseal (once)
    P(f"  [unseal] sealed file sha256 {sha256(a.sealed)}; unsealed at {datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')}")
    cat = read_csv(a.catalog)
    sealed = read_csv(a.sealed)
    vmap = {(r["source_id1"], r["source_id2"]): r for r in sealed}
    if len(vmap) != len(sealed) or len(sealed) != len(cat):
        raise Stop(6, f"sealed / catalogue mismatch: {len(sealed)} sealed rows, {len(vmap)} keys, {len(cat)} catalogue rows")
    for r in cat:
        k = (r["source_id1"], r["source_id2"])
        if k not in vmap:
            raise Stop(6, f"pair {k} has no sealed velocity")
        r["v_perp_kms"] = vmap[k]["v_perp_kms"]
    for r in cat:
        if not (250.0 <= float(r["d_pc"]) < 500.0):
            raise Stop(6, "a catalogue pair lies outside 250 <= d < 500 pc")
    samples = {"R": cat}
    notbuilt = {}
    for sn, col in (("C1", "in_C1"), ("C2", "in_C2")):
        if cat and col in cat[0] and sn in D:
            if sn == "C2" and S8.get("C2_not_built_reason"):
                notbuilt[sn] = S8["C2_not_built_reason"]; continue
            samples[sn] = [r for r in cat if float(r[col]) > 0.5]
        else:
            notbuilt[sn] = S8.get(f"{sn}_not_built_reason") or f"column {col} or its predictions absent"
    for sn, why in notbuilt.items():
        P(f"  [{sn}] NOT BUILT: {why}")
    # ------------------------------------------------ 5. the frozen CLIs
    tmp = tempfile.mkdtemp(prefix="cs1_score_")
    procs, X = {}, {}
    for sn, rows in samples.items():
        cp = os.path.join(tmp, f"{sn}.csv"); write_sample(rows, cp)
        procs[sn] = (run_pipeline_cli(cp, os.path.join(tmp, f"{sn}_pipeline.log")), cp)
    for sn, (pr, cp) in procs.items():
        rc = pr.wait()
        fit = parse_cli(os.path.join(tmp, f"{sn}_pipeline.log"))
        if set(fit) != set(FOOTS):
            raise Stop(6, f"frozen pipeline CLI gave no fit line for {sn} (exit {rc})")
        X[sn] = {"gamma": fit, "cli_exit": rc, "n": len(samples[sn]), "rb": run_dp8_cli(cp, os.path.join(tmp, f"{sn}_dp8.json"))}
        P(f"  [{sn}] N {len(samples[sn])}: gamma-hat canonical {fit['canonical']['gamma']:.4f} +- {fit['canonical']['sigma_fit']:.4f} (kappa "
          f"{fit['canonical']['kappa']:.4f}); alt {fit['alt']['gamma']:.4f} +- {fit['alt']['sigma_fit']:.4f} (kappa {fit['alt']['kappa']:.4f}); "
          f"weighted r_b {X[sn]['rb']['wmean']:+.4f} +- {X[sn]['rb']['werr']:.4f}; pipeline self-test exit {rc}")
        P(f"        r_b bins " + " ".join(f"{v:+.4f}+-{e:.4f}" for v, e in zip(X[sn]["rb"]["rb"], X[sn]["rb"]["sig"])))
    RES["x"] = X; RES["not_built"] = notbuilt
    if LD is not None:                                  # D-CS1-PB01: the ladder rungs fitted here, after the single unsealing
        RG, RES["ladder"] = ladder_fit(LD, samples, tmp, P)
    # ------------------------------------------------ sigma_sys per sample and footing
    s_all, gN_all, vt_all = arrays(cat)
    SYS = {}
    for sn in samples:
        rg = RG.get(sn, {})
        m = np.array([float(r.get("in_" + sn, 1)) > 0.5 for r in cat]) if sn != "R" else np.ones(len(cat), bool)
        rch = np.array([float(r["R_chance"]) for r in cat]); sep = s_all
        rbv = dict(rg.get("rb", {}))
        if "V1" not in rbv or "V2" not in rbv:
            base = H.rb_stat(s_all, vt_all, m, nmin=20)["wmean"]
            rbv.setdefault("V1", H.rb_stat(s_all, vt_all, m & (rch < 0.001), nmin=20)["wmean"] - base)
            rbv.setdefault("V2", H.rb_stat(s_all, vt_all, m & (sep >= 3) & (sep < 20), nmin=20)["wmean"] - base)
        SYS[sn] = {}
        for stat in ("gamma", "rb"):
            for f in (FOOTS if stat == "gamma" else ("rb",)):
                sh = {k: (rg.get(f, {}) or {}).get(k) for k in RUNG_KEYS} if stat == "gamma" else {k: rbv.get(k) for k in RUNG_KEYS}
                missing = [k for k in RUNG_KEYS if sh.get(k) is None]
                ff = f if stat == "gamma" else "canonical"
                rsd = D[sn][ff].get("rung_sd", {})
                sds = {"V1": (rsd.get("V1 R_chance < 0.001") or {}).get(stat), "V2": (rsd.get("V2 sep 3-20 kAU") or {}).get(stat),
                       "NSS": (PR.get("nss_off_rung_sd", {}).get(sn, {}) or {}).get(f if stat == "gamma" else "rb")}
                floor = SYS_FLOOR if stat == "gamma" else 0.0
                b = sys_b(sh, floor); bp, red = sys_bprime(sh, sds, floor)
                info = {}
                if stat == "rb":
                    info = dict(b_literal_floor=sys_b(sh, SYS_FLOOR), bprime_literal_floor=sys_bprime(sh, sds, SYS_FLOOR)[0])
                SYS[sn][f] = dict(shifts=sh, sds=sds, reduced=red, b=b, bprime=bp, missing=missing, nss_sd_supplied=sds["NSS"] is not None, **info)
                P(f"  [sigma_sys {sn} {f}] shifts " + ", ".join(f"{k} {('%+.4f' % v) if v is not None else 'MISSING'}" for k, v in sh.items()) +
                  f"; H0 SDs " + ", ".join(f"{k} {('%.4f' % v) if v is not None else 'none'}" for k, v in sds.items()) +
                  f" -> (b) {b:.4f}, (b') {bp:.4f}" + (f"  [information, literal 0.020 floor on r_b: (b) {info['b_literal_floor']:.4f}, (b') {info['bprime_literal_floor']:.4f}]" if info else "") +
                  ("" if sds["NSS"] is not None else "  [NSS-off realisation SD not supplied: NSS shift unreduced in (b')]") +
                  (f"  [rungs missing: {missing}]" if missing else ""))
    RES["sigma_sys"] = SYS
    # ------------------------------------------------ G-pos (after unsealing, before any word)
    gpos = {"pass": False, "detail": "inputs not given"}
    if a.gpos:
        G = json.load(open(a.gpos))
        det = {}
        okg = True
        # (i) pairs removed by cut 11/12
        rc = read_csv(G["removed_catalog"]); rs = {(r["source_id1"], r["source_id2"]): r for r in read_csv(G["removed_sealed"])}
        for r in rc:
            r["v_perp_kms"] = rs[(r["source_id1"], r["source_id2"])]["v_perp_kms"]
        s_r, _, vt_r = arrays(rc)
        rbr = H.rb_stat(s_r, vt_r)
        pr_rm = json.load(open(G["removed_predictions"]))["derived"]["R"]["canonical"]
        sg = sig_tot(rbr["werr"], pr_rm["rb_N_sd"] / 8)
        z1 = (rbr["wmean"] - pr_rm["rb_N"]) / sg
        det["removed_by_cut11_12"] = dict(n=len(rc), rb=rbr["wmean"], err=rbr["werr"], rb_N=pr_rm["rb_N"], sigma=sg, z=z1, ok=z1 >= 2)
        okg &= z1 >= 2
        # (ii) the shell's top-RUWE third (of R)
        col = G.get("ruwe_col", "ruwe_max")
        ru = np.array([float(r[col]) for r in cat])
        mt = ru > np.quantile(ru, 2 / 3)
        rbt = H.rb_stat(s_all, vt_all, mt)
        pt = D.get("ruwe_top_third", {}).get("canonical")
        if pt is None:
            det["ruwe_top_third"] = dict(error="no prediction for the top-RUWE third"); okg = False
        else:
            sg2 = sig_tot(rbt["werr"], pt["rb_N_sd"] / 8)
            z2 = (rbt["wmean"] - pt["rb_N"]) / sg2
            det["ruwe_top_third"] = dict(n=int(mt.sum()), rb=rbt["wmean"], err=rbt["werr"], rb_N=pt["rb_N"], sigma=sg2, z=z2, ok=z2 >= 2)
            okg &= z2 >= 2
        gpos = {"pass": bool(okg), "detail": det}
    RES["G_pos"] = gpos
    P(f"  [G-pos] {json.dumps(gpos['detail'], default=float)[:700]} -> {'PASS' if gpos['pass'] else 'FAIL'}")
    # ------------------------------------------------ 6. words
    W = {}
    P("\n" + "=" * 120)
    P("WORDS (one per footing per sigma_sys recipe; footings never pooled; the R sample is primary, C1 / C2 are registered secondaries)")
    P("=" * 120)
    for f in FOOTS:
        W[f] = {}
        for sn in samples:
            pred = D[sn][f]
            xg, sfg = X[sn]["gamma"][f]["gamma"], X[sn]["gamma"][f]["sigma_fit"]
            xr, sfr = X[sn]["rb"]["wmean"], X[sn]["rb"]["werr"]
            sg_, sr_ = SYS[sn][f], SYS[sn]["rb"]
            # owner decision 2026-12-03b item 2: the r_b recipes are floored at 0.020 x (rb_T - rb_N) / (T' - gamma_N) of this
            # footing's conditioned mocks (both (b) and (b'), as the gamma recipes are floored at 0.020); r_b's SYS entry was
            # computed without a floor, so the floor is applied here per footing.
            rb_floor = SYS_FLOOR * (pred["rb_T"] - pred["rb_N"]) / (pred["T_prime"] - pred["gamma_N"])
            sr_ = dict(sr_, b=max(rb_floor, sr_["b"]), bprime=max(rb_floor, sr_["bprime"]), b_nofloor=sr_["b"],
                       bprime_nofloor=sr_["bprime"], rb_floor=rb_floor)
            P(f"  [r_b floor {sn} {f}] 0.020 x ({pred['rb_T']:+.4f} - {pred['rb_N']:+.4f}) / ({pred['T_prime']:.4f} - "
              f"{pred['gamma_N']:.4f}) = {rb_floor:.4f} -> r_b (b) {sr_['b']:.4f} (no floor {sr_['b_nofloor']:.4f}), "
              f"(b') {sr_['bprime']:.4f} (no floor {sr_['bprime_nofloor']:.4f})")
            if sn == "R":
                rg = score_r(xg, sfg, pred, sg_["b"], sg_["bprime"], "gamma", PR.get("R", 64))
                rr = score_r(xr, sfr, pred, sr_["b"], sr_["bprime"], "rb", PR.get("R", 64))
                decisive = DECISIVE_R
            else:
                h4 = PR.get("H4", {}); hv = bool(h4.get("validated")); h4s = (h4.get(sn) or {}).get(f, {})
                rg = score_c(xg, sfg, pred, h4s.get("gamma"), hv, sg_["b"], sg_["bprime"], "gamma", PR.get("R", 64))
                rr = score_c(xr, sfr, pred, h4s.get("rb"), hv, sr_["b"], sr_["bprime"], "rb", PR.get("R", 64))
                decisive = (C_NEWT, C_BELOW) + C_ABOVE_ROWS
            for blk, s_sys in ((rg, sg_), (rr, sr_)):
                blk["rule_word"] = blk["word"]
                fw = blk["word"]
                if s_sys["missing"]:
                    fw = cap(fw, "sigma_sys incomplete", decisive)
                for c_ in caps:
                    fw = cap(fw, c_, decisive)
                if not tw[f]["B"]:
                    fw = "UNDECIDED (no power)"
                if not gpos["pass"]:
                    fw = "UNDECIDED (control failed)" if fw != "UNDECIDED (no power)" else "UNDECIDED (no power; control failed)"
                if not tw[f]["N"]:
                    fw = "NO WORD (G-twin-N failed)"
                blk["final_word"] = fw
            W[f][sn] = {"gamma": rg, "rb": rr}
            if sn == "R":
                W[f][sn]["statistics_disagree"] = statistics_disagree_r(rg["final_word"], rr["final_word"])
            else:
                W[f][sn]["overall"] = overall_c(rg["final_word"], rr["final_word"])
            # print
            P(f"\n[{f}] sample {sn} (N {X[sn]['n']})" + ("  <- PRIMARY" if sn == "R" else "  (registered secondary; never changes the R word)"))
            for stat, blk in (("gamma-hat", rg), ("r_b", rr)):
                if sn == "R":
                    sb_, sbp_ = blk["recipes"]["b"]["sigma_sys"], blk["recipes"]["b'"]["sigma_sys"]
                    P(f"  {stat:9s}: x {blk['x']:+.4f}  sigma_fit {blk['sigma_fit']:.4f}  sigma_sys (b) {sb_:.4f} / (b') "
                      f"{sbp_:.4f}  sigma_noise {blk['sigma_noise']:.4f}  SD_mock/sqrt(R) {blk['sd_mock_over_8']:.4f}  "
                      f"{'gamma_N' if stat == 'gamma-hat' else 'rb_N'} {blk['ref_N']:+.4f}  {'T_prime_f' if stat == 'gamma-hat' else 'rb_T,f'} {blk['ref_T']:+.4f}")
                    for nm in ("b", "b'"):
                        rc_ = blk["recipes"][nm]
                        P(f"      recipe ({nm}): sigma_tot {rc_['sigma_tot']:.4f}; (x - ref_N)/sigma_tot {rc_['z_N']:+.2f}; (x - ref_T)/sigma_tot {rc_['z_T']:+.2f} -> {rc_['word']}")
                    if stat == "gamma-hat":
                        P(f"      x - T_f (raw 250 pc value {H.T_F[f]}; information only) = {blk['x'] - H.T_F[f]:+.4f}")
                else:
                    P(f"  {stat:9s}: x {blk['x']:+.4f}  sigma_fit {blk['sigma_fit']:.4f}  sigma_noise {blk['sigma_noise']:.4f}  H0 {blk['H0']:+.4f}  H4 {blk['H4']:+.4f}"
                      f" (validated {blk['H4_validated']})  H1a {blk['H1a']:+.4f}  H1b=T'_f {blk['H1b']:+.4f}  H2 {blk['H2']:+.4f}")
                    for nm in ("b", "b'"):
                        rc_ = blk["recipes"][nm]
                        P(f"      recipe ({nm}): sigma_sys {rc_['sigma_sys']:.4f} sigma_tot {rc_['sigma_tot']:.4f} (Newton side {rc_['sigma_tot_newton_side']:.4f}); distances "
                          f"Newton {rc_['d_newton']:+.2f}, H1a {rc_['d_H1a']:+.2f}, H1b {rc_['d_H1b']:+.2f}, H2 {rc_['d_H2']:+.2f} -> {rc_['word']}")
                P(f"    WORD ({stat}): {blk['final_word']}" + (f"   [rule word before caps / gates: {blk['rule_word']}]" if blk['final_word'] != blk['rule_word'] else ""))
            if sn == "R" and W[f][sn]["statistics_disagree"]:
                P("    STATISTICS DISAGREE (the primary word is not changed)")
            if sn != "R":
                P(f"    overall {sn} word: {W[f][sn]['overall']}")
    RES["words"] = W
    # ------------------------------------------------ 7. always printed (no verdict weight)
    P("\nALWAYS PRINTED, NO VERDICT WEIGHT")
    info = {}
    for sn in samples:
        if sn == "R":
            continue
        for f in FOOTS:
            dd = X["R"]["gamma"][f]["gamma"] - X[sn]["gamma"][f]["gamma"]
            de = math.sqrt(abs(X[sn]["gamma"][f]["sigma_fit"] ** 2 - X["R"]["gamma"][f]["sigma_fit"] ** 2))
            pT = D["R"][f]["T_prime"] - D[sn][f]["T_prime"]
            h4 = PR.get("H4", {}); h4r = ((h4.get("R") or {}).get(f) or {}).get("gamma"); h4c = ((h4.get(sn) or {}).get(f) or {}).get("gamma")
            pH4 = (h4r - h4c) if (h4r is not None and h4c is not None) else None
            info[f"DD_{sn}_{f}"] = dict(DD=dd, err=de, pred_H1b=pT, pred_H4=pH4)
            P(f"  DD gamma x(R) - x({sn}) [{f}] {dd:+.4f} +- {de:.4f} (nested); predicted under H1b {pT:+.4f}; under H4 "
              + (f"{pH4:+.4f}" if pH4 is not None else "n/a (H4 not supplied)"))
        ddr = X["R"]["rb"]["wmean"] - X[sn]["rb"]["wmean"]
        der = math.sqrt(abs(X[sn]["rb"]["werr"] ** 2 - X["R"]["rb"]["werr"] ** 2))
        P(f"  DD r_b x(R) - x({sn}) {ddr:+.4f} +- {der:.4f}; predicted under H1b (canonical) {D['R']['canonical']['rb_T'] - D[sn]['canonical']['rb_T']:+.4f}")
    d_all = np.array([float(r["d_pc"]) for r in cat])
    for hn, hm in (("near 250-375", d_all < 375), ("far 375-500", d_all >= 375)):
        rr_ = H.rb_stat(s_all, vt_all, hm)
        gg = {f: H.gamma_fit(gN_all, vt_all, f, np.random.default_rng(20261203), hm)[:2] for f in FOOTS}
        key = "near" if hn.startswith("near") else "far"
        pn = D.get(key)
        info[hn] = dict(n=int(hm.sum()), gamma=gg, rb=rr_["wmean"], rb_err=rr_["werr"],
                        pred={f: dict(gamma_N=pn[f]["gamma_N"], T_prime=pn[f]["T_prime"], rb_N=pn[f]["rb_N"], rb_T=pn[f]["rb_T"]) for f in FOOTS} if pn else None)
        P(f"  half {hn} pc (N {int(hm.sum())}; harness fast fit, information): gamma canonical {gg['canonical'][0]:.4f} +- {gg['canonical'][1]:.4f}, alt "
          f"{gg['alt'][0]:.4f} +- {gg['alt'][1]:.4f}; r_b {rr_['wmean']:+.4f} +- {rr_['werr']:.4f}" +
          (f"; predicted gamma_N {pn['canonical']['gamma_N']:.4f} / {pn['alt']['gamma_N']:.4f}, T'_f {pn['canonical']['T_prime']:.4f} / {pn['alt']['T_prime']:.4f}, "
           f"rb_N {pn['canonical']['rb_N']:+.4f}" if pn else ""))
    # mass-matched reweighting (D-CS1-19)
    c250 = read_csv(H.CAT250)
    m250 = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in c250]); s250 = np.array([float(r["sep_kAU"]) for r in c250])
    qm, qs = np.quantile(m250, [0.2, 0.4, 0.6, 0.8]), np.quantile(s250, [0.2, 0.4, 0.6, 0.8])
    cell = lambda mm, ss: np.digitize(mm, qm) * 5 + np.digitize(ss, qs)
    c_ref = np.bincount(cell(m250, s250), minlength=25) / len(m250)
    mt_all = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in cat])
    cs_ = cell(mt_all, s_all); c_sh = np.bincount(cs_, minlength=25) / len(cat)
    wts = np.where(c_sh[cs_] > 0, c_ref[cs_] / np.maximum(c_sh[cs_], 1e-12), 0.0)
    keep = np.random.default_rng(20261203).uniform(0, 1, len(cat)) < wts / wts.max()      # rejection subsample, no duplicates
    nk = int(keep.sum())
    if nk >= 500:
        gmm = {f: H.gamma_fit(gN_all, vt_all, f, np.random.default_rng(20261203), keep)[:2] for f in FOOTS}
        rmm = H.rb_stat(s_all, vt_all, keep)
        info["mass_matched"] = dict(n=nk, gamma=gmm, rb=rmm["wmean"], rb_err=rmm["werr"])
        P(f"  mass-matched subsample with the 250 pc (M_tot, s) cell fractions (information; D-CS1-19): N {nk}; gamma canonical {gmm['canonical'][0]:.4f} +- "
          f"{gmm['canonical'][1]:.4f}, alt {gmm['alt'][0]:.4f} +- {gmm['alt'][1]:.4f}; r_b {rmm['wmean']:+.4f} +- {rmm['werr']:.4f}")
    else:
        info["mass_matched"] = dict(n=nk, note="fewer than 500 pairs; not fitted")
        P(f"  mass-matched subsample (information; D-CS1-19): only {nk} pairs; not fitted")
    # data-weight version of rb_N (D-CS1-07)
    bins_N = PR["samples"]["R"]["rb_bins"]["H0_f1.0"]
    wN, _ = H.wmean(bins_N, X["R"]["rb"]["sig"])
    P(f"  rb_N with the data's own bin weights applied to the mean predicted bins (information, D-CS1-07): {wN:+.4f} (registered reading {D['R']['canonical']['rb_N']:+.4f})")
    ct = CLEANEST_THIRD_250
    P(f"  POST HOC, never pooled, never in a word: the 250 pc cleanest-RUWE third (DR4BT1 / DR4HC1): gamma {ct['gamma']['canonical'][0]} +- {ct['gamma']['canonical'][1]} "
      f"canonical / {ct['gamma']['alt'][0]} +- {ct['gamma']['alt'][1]} alt; r_b {ct['rb'][0]:+.3f} +- {ct['rb'][1]}")
    P(f"  parallax-pair z width of the shell (from the predictions file) {PR.get('parallax_z_width', float('nan')):.3f} -> sigma_noise variant "
      f"{D['R']['canonical']['noise_variant']}")
    dep = os.path.join(HERE, "DEPARTURES.md")
    P(f"  departures: {os.path.relpath(dep, ROOT)} sha256 {sha256(dep)[:16]} (every entry applies)")
    P("  gates: G-hash PASS; G-count PASS; " + "; ".join(f"G-twin-N {f} {'PASS' if tw[f]['N'] else 'FAIL'}, G-twin-B {f} {'PASS' if tw[f]['B'] else 'FAIL'}" for f in FOOTS)
      + f"; G-pos {'PASS' if gpos['pass'] else 'FAIL'}; G-veto twin {S8.get('G_veto_twin', {}).get('outcome', 'not given')}")
    RES["information"] = info
    P(f"\nscoring done ({time.time() - t0:.0f} s). Footings never pooled. " + H.HDR)
    return 0


if __name__ == "__main__":
    sys.exit(main())

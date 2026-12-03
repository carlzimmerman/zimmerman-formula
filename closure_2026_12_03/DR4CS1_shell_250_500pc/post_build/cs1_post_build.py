#!/usr/bin/env python3
"""DR4CS1 post-build driver: steps S5-S8 of FROZEN_CRITERIA.md section 8 on the fetch lane's sealed shell catalogue, one command
to the commit point and one command after it.  NEW CODE (post_build lane).  Readings: DEPARTURES.md D-CS1-PB01..PB08.

  S5  field-calibration tables of the shell (cs1_field.build_field_tables on the base extract's field stars, cells over 250-500 pc,
      q_R from cs1_qR.json), Q1-Q4 per star and C1 / C2 per pair for EVERY pair file (catalogue, NSS-off rung, seed builds);
      C2 NOT BUILT (criteria section 6) without the DR3 proper motions (--dr3-pm) or the VET1 columns (--vet1-csv).
  S6  checks without velocities: G-count (count and clean fractions within a factor 2 of 16,509 / 0.267 / 0.067), cut flow,
      cut-12 tables, cut-13 cones, leak audit, G-veto twin -> the S8 inputs; outside the G-count band the driver stops (exit 7).
  S7  per-pair conditioned mocks (cs1_mocks.py CLI, R = 64) of R, near, far, C1, C2 and the top-RUWE third; the pairs removed by
      cut 11/12 (G-pos); the NSS-off rung's realisation SD per sample (cs1_mocks' hook, D-CS1-08); the unconditioned references
      (information); H4 on the shell catalogue (cs1_h4.py --catalog, R = 64) merged into the predictions JSON; the S8 input files;
      manifest_S5_S7.json; then the COMMIT POINT: the driver prints the exact git command and stops.
  S8  refuses unless the predictions' sha256 equals the one in the COMMITTED manifest_S5_S7.json; then ONE run of cs1_score.py
      (--ladder-inputs: the ladder rungs, the NSS-off rung and the K = 50 seed builds are unsealed and fitted inside that run).

  python3 -B post_build/cs1_post_build.py [--dr3-pm PATH] [--vet1-csv PATH] all        (S5 -> S7, stops at the commit point)
  python3 -B post_build/cs1_post_build.py s8                                          (after the lead's commit)
  python3 -B post_build/cs1_post_build.py status
Dry run on a mock shell (nothing written into the real-result paths; the commit is simulated by a local copy):
  python3 -B post_build/cs1_post_build.py --dry-run-mock --data-root <mock>/T --fetch-records <mock>/T/records
         --work <mock>/work --scratch <mock>/scratch --dr3-pm <mock>/T/extra/dr3_pm.npz --vet1-csv <mock>/T/extra/vet1_columns.csv --seed-k 4 all
Every step writes a done marker (.done_<step>) and its inputs' and outputs' sha256 into manifest.json; a rerun skips a step whose
recorded inputs and outputs still hash the same (resumable).  Velocities are never read before S8; the only sealed-file operation
before S8 is hashing.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule
out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, datetime, hashlib, json, math, os, shutil, socket, subprocess, time


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1 post-build)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
sys.path.insert(0, LANE)
DATA_REAL = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell")
MOCK_ROOT = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_mockshell")
SCR_REAL = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_post")
OUT_REAL = os.path.join(HERE, "out")
SUB = "side/real_research/data/widebinaries/dr4_extract"
CAT_NAME, RUNG_NAME = "wide_binaries_cs1_shell", "nss_off_rung_cs1_shell"
PLAN = dict(count=16509, C1=0.267, C2=0.067)                 # cut-5-corrected plan (LEAK_AUDIT / BUILD_PLAN), 250 pc clean rates
DRANGE = (250.0, 500.0)
K_REG = 50                                                   # criteria section 2: NSS-off seed mean K = 50
TWINS = os.path.join(LANE, "cs1_twins_R32.json")             # G-twin-N / G-twin-B record (committed a555387486)
VETOTWIN = os.path.join(LANE, "cs1_vetotwin.json")
LEAK = os.path.join(LANE, "LEAK_AUDIT.md")
QR_JSON = os.path.join(LANE, "cs1_qR.json")
TABLES250 = os.path.join(LANE, "cs1_field_250pc_tables.npz")
PLX_BRACKET = os.path.join(HERE, "cs1_plx_bracket.json")      # information row (D-CS1-PB09; OCR1's parallax offset on the mock shell)
NSS_TABLES = ("nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_multiple_orbits", "nss_multiple_orbits_supp",
              "nss_non_linear_spectro", "nss_resolved_pair", "nss_resolved_pair_supp", "nss_two_body_orbit", "nss_two_body_orbit_supp",
              "nss_vim_fl", "nss_masses", "nss_multiplicity", "optical_pair", "bh_two_body_orbit", "resolved_pair_orbit",
              "rv_combined_orbital_solutions", "rv_constrained_multiple_systems", "rv_constrained_single_systems", "rvs_two_body_orbit")
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
STEPS = ("S5", "S6", "S7", "S8")


# ================================================================ small helpers
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def rel(p):
    ap_ = os.path.realpath(p)
    r = os.path.realpath(ROOT)
    return os.path.relpath(ap_, r) if ap_.startswith(r + os.sep) else os.path.basename(ap_)


def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


class Ctx:
    """paths and options of one run."""

    def __init__(self, a):
        self.a = a
        self.dry = bool(a.dry_run_mock)
        self.data = os.path.abspath(a.data_root or DATA_REAL)
        self.records = os.path.abspath(a.fetch_records or os.path.join(LANE, "fetch_build"))
        self.work = os.path.abspath(a.work or OUT_REAL)
        self.scr = os.path.abspath(a.scratch or SCR_REAL)
        mock = os.path.realpath(MOCK_ROOT) + os.sep
        if self.dry:
            for nm, p in (("--data-root", self.data), ("--fetch-records", self.records), ("--work", self.work), ("--scratch", self.scr)):
                if not os.path.realpath(p).startswith(mock):
                    raise SystemExit(f"--dry-run-mock: {nm} must lie under {rel(MOCK_ROOT)} (got {rel(p)}); refusing to touch real paths")
        else:
            for nm, p in (("--data-root", self.data), ("--work", self.work), ("--scratch", self.scr)):
                if os.path.realpath(p).startswith(mock):
                    raise SystemExit(f"{nm} points into the mock folder without --dry-run-mock; refusing")
            if a.seed_k is not None and a.seed_k != K_REG:
                raise SystemExit(f"--seed-k {a.seed_k}: the registered K is {K_REG}; other values only with --dry-run-mock")
        self.K = K_REG if a.seed_k is None else int(a.seed_k)
        st = os.path.join(self.data, "driver", "STATUS")
        if not self.dry and a.step in ("all", "s5") and not a.force_incomplete:
            if not os.path.exists(st) or open(st).read().strip() != "DONE":
                raise SystemExit(f"the fetch lane's driver has not finished ({rel(st)}: "
                                 f"{open(st).read().strip() if os.path.exists(st) else 'absent'}); S5 waits for DONE "
                                 "(the seed builds come last); --force-incomplete overrides (a missing ladder file caps the words)")
        ext = os.path.join(self.data, SUB)
        self.stage_a = os.path.abspath(a.stage_a or os.path.join(ext, "stage_A.npz"))
        self.corr = os.path.abspath(a.corr or os.path.join(ext, "stage_G_corr_primary.npz"))
        sf = a.stage_f or os.path.join(self.data, "stage_F", "stage_F.npz")
        if not os.path.exists(sf) and not a.stage_f:
            alt = os.path.join(self.data, "stage_F", "real_research/data/widebinaries/dr4_extract", "stage_F.npz")
            sf = alt if os.path.exists(alt) else sf
        self.stage_f = os.path.abspath(sf)
        self.manifest_nss = os.path.join(self.data, "manifest_cs1_shell.json")
        self.dr3 = os.path.abspath(a.dr3_pm) if a.dr3_pm else None
        self.vet1 = os.path.abspath(a.vet1_csv) if a.vet1_csv else None
        self.tag = os.path.basename(self.data.rstrip(os.sep)) if self.dry else ""
        self.s8dir = os.path.join(self.work, f"S8_{self.tag}" if self.dry else "S8")
        os.makedirs(self.work, exist_ok=True); os.makedirs(self.scr, exist_ok=True)
        gi = os.path.join(self.scr, ".gitignore")
        if not os.path.exists(gi):
            open(gi, "w").write("*\n")
        if self.dry and not os.path.exists(os.path.join(MOCK_ROOT, ".gitignore")):
            open(os.path.join(MOCK_ROOT, ".gitignore"), "w").write("*\n")

    # the fetch lane's pair files
    def pair(self, name):
        return (os.path.join(self.data, "catalogue", f"{name}_open.csv"), os.path.join(self.data, "sealed", f"{name}_sealed_velocity.csv"))

    def seed_names(self):
        return [(k, f"{CAT_NAME}_seed_k{k}", f"{RUNG_NAME}_seed_k{k}") for k in range(1, self.K + 1)]

    def pair_files(self):
        """every open pair file that exists: (label, name, open path)."""
        out = [("catalogue", CAT_NAME, self.pair(CAT_NAME)[0])]
        if os.path.exists(self.pair(RUNG_NAME)[0]):
            out.append(("rung0", RUNG_NAME, self.pair(RUNG_NAME)[0]))
        for k, nb, nr in self.seed_names():
            for lab, nm in ((f"base_k{k}", nb), (f"rung_k{k}", nr)):
                if os.path.exists(self.pair(nm)[0]):
                    out.append((lab, nm, self.pair(nm)[0]))
        return out

    def aug(self, name):
        return os.path.join(self.scr, "aug", f"{name}_aug.csv")

    def out(self, name):
        return os.path.join(self.work, name)


# ================================================================ manifest (resumable steps)
def man_path(cx):
    return cx.out("manifest.json")


def man_load(cx):
    p = man_path(cx)
    return json.load(open(p)) if os.path.exists(p) else {"lane": "DR4CS1 post_build", "note": HDR, "steps": {}}


def man_save(cx, M):
    tmp = man_path(cx) + ".tmp"
    json.dump(M, open(tmp, "w"), indent=1)
    os.replace(tmp, man_path(cx))


def hashes(paths):
    return {rel(p): (sha(p) if os.path.exists(p) else None) for p in paths}


def step_done(cx, name, inputs):
    """True if the step's record exists, its inputs hash as recorded and every recorded output still exists with its hash."""
    M = man_load(cx)
    r = M["steps"].get(name)
    if not r or not os.path.exists(cx.out(f".done_{name}")):
        return False
    cur = hashes(inputs)
    if None in cur.values() or sorted(r["inputs"].values()) != sorted(cur.values()):      # by content (paths are recorded for information)
        return False
    for k, v in r["outputs"].items():
        p = os.path.join(ROOT, k)
        if not os.path.exists(p) or sha(p) != v:
            return False
    return True


def step_record(cx, name, inputs, outputs, t0, extra=None):
    M = man_load(cx)
    M["steps"][name] = dict(done_utc=utc(), wall_s=round(time.time() - t0, 1), inputs=hashes(inputs), outputs=hashes(outputs), **(extra or {}))
    man_save(cx, M)
    open(cx.out(f".done_{name}"), "w").write(utc() + "\n")


def logger(path):
    lines = []

    def P(s=""):
        print(s, flush=True); lines.append(s)
        open(path, "w").write("\n".join(lines) + "\n")
    return P


def run_cmd(argv, log_path, P, what):
    t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with open(log_path, "w") as f:
        r = subprocess.run(argv, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, env=env)
    P(f"  [{what}] exit {r.returncode} ({time.time() - t0:.0f} s); log {rel(log_path)}")
    if r.returncode != 0:
        raise SystemExit(f"{what} failed (exit {r.returncode}); see {rel(log_path)}:\n" + open(log_path).read()[-1500:])
    return time.time() - t0


# ================================================================ S5: field tables, Q flags, C1 / C2 per pair
def load_dr3(path):
    import numpy as np
    if path.endswith(".npz"):
        z = np.load(path)
        d = {k: np.asarray(z[k]) for k in z.files}
    else:
        from astropy.table import Table
        t = Table.read(path)
        d = {c: np.asarray(t[c]) for c in t.colnames}
    if "source_id" not in d and "dr3_source_id" in d:
        d["source_id"] = d.pop("dr3_source_id")
    need = ("source_id", "ra", "dec", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag")
    miss = [c for c in need if c not in d]
    if miss:
        raise SystemExit(f"DR3 proper-motion file lacks columns {miss}")
    d["source_id"] = d["source_id"].astype(np.int64)
    for c in need[1:]:
        d[c] = np.asarray(d[c], float)
    return d


def s5(cx):
    import numpy as np
    import cs1_field as CF
    files = cx.pair_files()
    inputs = [cx.stage_a, cx.stage_f, QR_JSON, os.path.join(LANE, "cs1_field.py")] + [p for _, _, p in files] + \
             ([cx.dr3] if cx.dr3 else []) + ([cx.vet1] if cx.vet1 else [])
    tab = cx.out("cs1_field_shell_tables.npz"); tab_h4 = cx.out("cs1_field_shell_tables_for_h4.npz")
    js = cx.out("s5_field.json")
    if step_done(cx, "S5", inputs):
        print("S5 done (resumed: inputs and outputs hash as recorded)", flush=True); return 0
    P = logger(cx.out("s5_field.out"))
    if not cx.dry and len(cx.pair_files()) < 2 + 2 * cx.K:
        P(f"  WARNING: only {len(files)} of {2 + 2 * cx.K} pair files (catalogue, NSS-off rung, {cx.K} seed pairs) exist; a missing ladder file caps the words")
    t0 = time.time()
    P(f"DR4CS1 post-build S5: field-calibration tables of the shell and Q1-Q4 / C1 / C2 flags (no velocity read). {HDR}" + (" [DRY RUN, MOCK DATA]" if cx.dry else ""))
    q_R = float(json.load(open(QR_JSON))["q_R"])
    B4 = CF.load_base(cx.stage_a, CF.BASE_COLS)
    nB = len(B4["source_id"])
    P(f"  base extract {rel(cx.stage_a)}: {nB:,d} stars; q_R {q_R:.3f} (cs1_qR.json)")
    F = np.load(cx.stage_f)
    a_, b_ = F["a"], F["b"]                                       # indices into stage A; the feature matrix is not read
    keep6, flow6 = CF.candidate_cut_flow(B4, a_, b_, dist_range=None)
    cand = np.unique(np.concatenate([B4["source_id"][a_[keep6]], B4["source_id"][b_[keep6]]]))
    P(f"  [candidates] stage F {len(a_):,d} pairs; cuts 1, 2, 4, 5, 6 (cut 3 dropped): {int(keep6.sum()):,d} survivors, {len(cand):,d} stars")
    ids = {}
    for lab, nm, p in files:
        rows = list(csv.DictReader(open(p)))
        ids[nm] = (np.array([int(r["source_id1"]) for r in rows], np.int64), np.array([int(r["source_id2"]) for r in rows], np.int64), rows)
    cs1, cs2, _ = ids[CAT_NAME]
    cat_ids = np.unique(np.concatenate([cs1, cs2]))
    B3, why3 = None, None
    if cx.dr3 and os.path.exists(cx.dr3):
        B3 = load_dr3(cx.dr3)
        P(f"  DR3 proper motions: {rel(cx.dr3)} ({len(B3['source_id']):,d} stars)")
    else:
        why3 = "DR3 proper motions not supplied (--dr3-pm absent): Q3 cannot be built"
        P(f"  {why3}")
    T = CF.build_field_tables(B4, cand, cat_ids, DRANGE, B3=B3)
    cl = T["cell_log"]
    P(f"  [field] stars with 250 <= 1000/plx < 500 pc: {T['n_inrange']:,d}; passing cuts 1, 2, 4, 7, 8 alone {T['n_starcuts_inrange']:,d}; "
      f"field {T['n_field']:,d}; cells {cl['n_cells']} (raw {cl['n_raw']}, below 200: {cl['cells_below_nmin']}, empty {cl['empty_cells']}; "
      f"colour merges {cl['colour_merges']}, NaN merges {cl['nan_merges']}, G-row merges {cl['g_row_merges']})")
    if B3 is not None:
        P(f"  [Q3] DR3 match {T['match']['n_matched']:,d} ({T['match']['by_position']:,d} by position); field stars with S {T['n_field_withS']:,d}; "
          f"cells {T['cell_log3']['n_cells']} (below 200: {T['cell_log3']['cells_below_nmin']})")
    h_tab = CF.save_tables(T, tab, q_level=q_R)
    if B3 is None:                                                # D-CS1-PB05: H4's model needs a Q3 block; 250 pc stand-in, C2 not built
        z = dict(np.load(tab)); z250 = np.load(TABLES250)
        for k in z250.files:
            if k in ("cmap3", "ccnt3", "Q3T", "Q3C", "dr3_spm_gbin", "dr3_spm_med") or k.startswith(("frame_", "k_")):
                z[k] = z250[k]
        assert z["cmap3"].shape == z["cmap"].shape, "250 pc Q3 cell map shape differs from the shell's"
        np.savez_compressed(tab_h4, **z)
    else:
        shutil.copyfile(tab, tab_h4)
    vet, why4 = None, None
    if cx.vet1 and os.path.exists(cx.vet1):
        P(f"  VET1 columns: {rel(cx.vet1)}")
    else:
        why4 = "VET1 columns (astro_scanangle_sig35, rv_chisq_pvalue) not supplied (--vet1-csv absent): Q4 cannot be built"
        P(f"  {why4}")
    c2_reason = "; ".join(x for x in (why3, why4) if x) or None
    # per-star flags for every star of every pair file
    allsid = np.unique(np.concatenate([np.concatenate([v[0], v[1]]) for v in ids.values()]))
    sidB = B4["source_id"]; o = np.argsort(sidB)
    j = np.clip(np.searchsorted(sidB[o], allsid), 0, nB - 1)
    if not np.all(sidB[o][j] == allsid):
        raise SystemExit(f"{int(np.sum(sidB[o][j] != allsid))} pair stars missing from the base extract")
    idx = o[j]
    if cx.vet1:
        vet = CF.vet1_flags(allsid, path=cx.vet1)
    Q = CF.query_cuts(T, B4, idx, q_R, vet=vet)
    star_q = {"Q1": Q["Q1"], "Q2": Q["Q2"], "Q3": Q["Q3"] if Q["Q3"] is not None else None, "Q4": Q["Q4"] if Q["Q4"] is not None else None}
    ruwe = B4["ruwe"][idx].astype(float)
    np.savez_compressed(os.path.join(cx.scr, "s5_star_flags.npz"), source_id=allsid, ruwe=ruwe, Q1=Q["Q1"], Q2=Q["Q2"],
                        Q3=(Q["Q3"] if Q["Q3"] is not None else np.zeros(0, bool)), Q4=(Q["Q4"] if Q["Q4"] is not None else np.zeros(0, bool)),
                        ridge_level=Q["ridge_level"])
    pos = {int(s): i for i, s in enumerate(allsid.tolist())}
    os.makedirs(os.path.join(cx.scr, "aug"), exist_ok=True)
    frac, outs = {}, [tab, tab_h4, js, cx.out("s5_field.out")]
    for lab, nm, p in files:
        s1, s2, rows = ids[nm]
        i1 = np.array([pos[int(x)] for x in s1.tolist()], np.int64); i2 = np.array([pos[int(x)] for x in s2.tolist()], np.int64)
        pq = {k: (v[i1] & v[i2]) if v is not None else None for k, v in star_q.items()}
        c1 = pq["Q1"] & pq["Q2"]
        c2 = (c1 & pq["Q3"] & pq["Q4"]) if c2_reason is None else None
        rmax = np.fmax(ruwe[i1], ruwe[i2])
        if lab == "catalogue":
            if np.any(~np.isfinite(rmax)):
                raise SystemExit(f"{int(np.sum(~np.isfinite(rmax)))} catalogue pairs without RUWE (cut 7 should exclude them)")
            frac = {k: (float(v.mean()) if v is not None else None) for k, v in dict(pq, C1=c1, C2=c2).items()}
            cnt = {k: (int(v.sum()) if v is not None else None) for k, v in dict(pq, C1=c1, C2=c2).items()}
            P(f"  [catalogue] {len(rows):,d} pairs; both stars pass: " + ", ".join(f"{k} {frac[k]:.4f} ({cnt[k]:,d})" if frac[k] is not None else f"{k} NOT BUILT"
                                                                            for k in ("Q1", "Q2", "C1", "Q3", "Q4", "C2"))
              + f"; ridge level used (L2/L1/L0/sky/all/none) " + " ".join(str(int(np.sum(Q['ridge_level'][np.concatenate([i1, i2])] == v))) for v in (0, 1, 2, 3, 4, -1)))
        cols = list(rows[0].keys()) if rows else []
        ap_ = cx.aug(nm)
        with open(ap_, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(cols + ["in_C1"] + (["in_C2"] if c2 is not None else []) + ["ruwe_max"])
            for i, r in enumerate(rows):
                w.writerow([r[c] for c in cols] + [int(c1[i])] + ([int(c2[i])] if c2 is not None else []) + [repr(float(rmax[i]))])
        outs.append(ap_)
    res = dict(step="S5", dry_run_mock=cx.dry, q_R=q_R, n_base=nB, n_candidate_stars=int(len(cand)), candidate_flow=flow6,
               field=dict(n_field=T["n_field"], n_inrange=T["n_inrange"], n_starcuts=T["n_starcuts_inrange"], cells=cl,
                          q3=(dict(match=T["match"], n_field_withS=T["n_field_withS"], cells=T["cell_log3"]) if B3 is not None else None)),
               tables=dict(path=rel(tab), sha256=h_tab, for_h4=rel(tab_h4), for_h4_sha256=sha(tab_h4),
                           for_h4_note=("identical to the shell tables" if B3 is not None else "shell tables + the 250 pc Q3 block (D-CS1-PB05; C2 not built)")),
               catalogue_fractions=frac, planning=dict(C1=PLAN["C1"], C2=PLAN["C2"]), C2_not_built_reason=c2_reason,
               pair_files={nm: dict(label=lab, open=rel(p), open_sha256=sha(p), aug=rel(cx.aug(nm)), aug_sha256=sha(cx.aug(nm)), n_pairs=len(ids[nm][2]))
                           for lab, nm, p in files})
    json.dump(res, open(js, "w"), indent=1, default=float)
    P(f"S5 done ({time.time() - t0:.0f} s): tables {rel(tab)} sha256 {h_tab[:16]}; {len(files)} pair files flagged")
    step_record(cx, "S5", inputs, outs, t0, extra=dict(C2_not_built_reason=c2_reason))
    return 0


# ================================================================ S6: checks without velocities
def s6(cx):
    s5j = cx.out("s5_field.json")
    rec_cat = os.path.join(cx.records, f"{CAT_NAME}.json")
    inputs = [s5j, LEAK, VETOTWIN] + [p for p in (rec_cat, cx.manifest_nss) if os.path.exists(p)]
    out = cx.out("s8_inputs.json")
    if step_done(cx, "S6", inputs):
        J = json.load(open(out))
        print("S6 done (resumed)", flush=True)
        return 0 if J["G_count"]["pass"] else 7
    P = logger(cx.out("s6_checks.out"))
    t0 = time.time()
    P(f"DR4CS1 post-build S6: checks without velocities (counts only). {HDR}" + (" [DRY RUN, MOCK DATA]" if cx.dry else ""))
    S5 = json.load(open(s5j))
    n = S5["pair_files"][CAT_NAME]["n_pairs"]
    fr = S5["catalogue_fractions"]
    rows = [("count", n, PLAN["count"])] + [(k, fr.get(k), PLAN[k]) for k in ("C1", "C2")]
    ok, det = True, []
    for k, v, p in rows:
        if v is None:
            det.append(f"{k} NOT BUILT (not checked)"); continue
        r = v / p
        inb = 0.5 <= r <= 2.0
        ok &= inb
        det.append(f"{k} {v:,.4f} vs planning {p} (ratio {r:.3f}) {'within' if inb else 'OUTSIDE'} a factor 2" if k != "count" else
                   f"shell count {v:,d} vs planning {p:,d} (ratio {r:.3f}) {'within' if inb else 'OUTSIDE'} a factor 2")
    for d_ in det:
        P(f"  [G-count] {d_}")
    P(f"  [G-count] {'PASS' if ok else 'FAIL: stop before unsealing (a transport or selection fault, not a result)'}")
    R = json.load(open(rec_cat)) if os.path.exists(rec_cat) else {}
    rep = R.get("report", {})
    flow = rep.get("cut_flow")
    if flow:
        P("  [cut flow] " + "; ".join(f"{x[0]} {x[1]:,d}" for x in flow))
    else:
        P(f"  [cut flow] not found in {rel(rec_cat)}")
    if R.get("G_count"):
        P(f"  [fetch record G-count] {R['G_count']}")
    c13 = rep.get("cut13_cones") or {}
    n13 = int(c13.get("n_missing", 0) or 0)
    P(f"  [cut 13] cones missing {n13} (policy {c13.get('missing_policy')}) of {c13.get('n_pairs')} pairs reaching cut 13")
    miss12 = None
    if os.path.exists(cx.manifest_nss):
        mf = json.load(open(cx.manifest_nss)).get("cut12_nss", {}).get("id_files", {})
        miss12 = [t for t in NSS_TABLES if t not in mf]
        P(f"  [cut 12] multiple-star id files: {len(mf)} of {len(NSS_TABLES)} tables; missing {miss12 or 'none'}")
    else:
        miss12 = list(NSS_TABLES)
        P(f"  [cut 12] {rel(cx.manifest_nss)} not found: every table listed as not read")
    leak_ok = "NO LEAK FOUND" in open(LEAK).read()
    vt = json.load(open(VETOTWIN)).get("word")
    P(f"  [leak audit] {rel(LEAK)} sha256 {sha(LEAK)[:16]}: {'NO LEAK FOUND' if leak_ok else 'see file'}; [G-veto twin] {rel(VETOTWIN)}: {vt}")
    S8 = dict(G_count=dict(pass_=None, detail="; ".join(det)), G_veto_twin=dict(outcome=f"{vt} ({rel(VETOTWIN)})"),
              leak_audit=dict(file=rel(LEAK), sha256=sha(LEAK), word="NO LEAK FOUND" if leak_ok else "see file"),
              cut_flow=flow, clean_fractions=dict(measured={k: fr.get(k) for k in ("Q1", "Q2", "C1", "Q3", "Q4", "C2")}, planning=dict(C1=PLAN["C1"], C2=PLAN["C2"])),
              cut12_missing_tables=miss12, cut13_missing_n=n13, cut13_missing_frac=n13 / max(n, 1), cut13_policy=c13.get("missing_policy"),
              n_catalogue=n, dry_run_mock=cx.dry)
    S8["G_count"] = {"pass": bool(ok), "detail": "; ".join(det)}
    if S5.get("C2_not_built_reason"):
        S8["C2_not_built_reason"] = S5["C2_not_built_reason"]
        P(f"  [C2] NOT BUILT: {S5['C2_not_built_reason']}")
    json.dump(S8, open(out, "w"), indent=1, default=float)
    step_record(cx, "S6", inputs, [out, cx.out("s6_checks.out")], t0, extra=dict(G_count_pass=bool(ok)))
    P(f"S6 done ({time.time() - t0:.0f} s)")
    return 0 if ok else 7


# ================================================================ S7: predictions, H4, the S8 input files, the commit point
def s7_nss_sd(cx, P, R, nproc, samples):
    """the NSS-off rung's H0 realisation SD per sample (cs1_mocks.nss_off_shift_sd's definition, D-CS1-08 / PB03)."""
    import numpy as np
    import cs1_mocks as Mk
    import cs1_harness as H
    rung = cx.aug(RUNG_NAME)
    extra = [c for c in ("in_C1", "in_C2") if c in open(rung).readline()]
    c = Mk.read_cols(rung, Mk.NONVEL_COLS, extra)
    keep = c["sep_kAU"] < 30.0
    c = {k: v[keep] for k, v in c.items()}
    cat = Mk.read_cols(cx.aug(CAT_NAME), ("source_id1", "source_id2"))
    base = set(zip(cat["source_id1"].tolist(), cat["source_id2"].tolist()))
    inb = np.array([(x, y) in base for x, y in zip(c["source_id1"].tolist(), c["source_id2"].tolist())])
    star = Mk.load_star_errors(cx.stage_a, cx.corr, c["source_id1"], c["source_id2"])
    subsets = {}
    for sn in samples:
        m = np.ones(len(inb), bool) if sn == "R" else (c["in_" + sn] > 0.5)
        subsets[f"union_{sn}"] = m; subsets[f"base_{sn}"] = m & inb
    P(f"  [NSS-off SD] rung k = 0: {len(inb):,d} pairs with s < 30 kAU ({int(inb.sum()):,d} also in the catalogue); R = {R}, H0 f = 1.0, conditioned skies")
    agg, raw = Mk.run(c, star, subsets, ["H0_f1.0"], R=R, nproc=nproc, rungs=False, log=P, dwin=DRANGE)

    def wm20(rb):
        r_, s_, n_ = (np.array(rb[k], float) for k in ("rb", "sig", "n"))
        use = n_ >= 20
        return H.wmean(np.where(use, r_, np.nan), np.where(use, s_, np.nan))[0]
    out = {}
    for sn in samples:
        d = {}
        for f in ("canonical", "alt"):
            v = [r["H0_f1.0"][f"union_{sn}"]["gamma"][f][0] - r["H0_f1.0"][f"base_{sn}"]["gamma"][f][0] for r in raw]
            d[f] = float(np.std(v, ddof=1)); d[f + "_mean"] = float(np.mean(v))
        v = [wm20(r["H0_f1.0"][f"union_{sn}"]["rb"]) - wm20(r["H0_f1.0"][f"base_{sn}"]["rb"]) for r in raw]
        d["rb"] = float(np.std(v, ddof=1)); d["rb_mean"] = float(np.mean(v))
        d["n_union"] = int(subsets[f"union_{sn}"].sum()); d["n_base"] = int(subsets[f"base_{sn}"].sum())
        out[sn] = d
        P(f"  [NSS-off SD {sn}] H0 shift SD canonical {d['canonical']:.4f}, alt {d['alt']:.4f}, r_b {d['rb']:.5f} (means {d['canonical_mean']:+.4f} / "
          f"{d['alt_mean']:+.4f} / {d['rb_mean']:+.5f}); union {d['n_union']:,d}, base {d['n_base']:,d}")
    return out


def s7_unconditioned(cx, P, R, nproc):
    """information (owner decision 2026-12-03b item 1): DR4NZ1-style unconditioned references of the R sample."""
    import numpy as np
    import cs1_mocks as Mk
    c = Mk.read_cols(cx.aug(CAT_NAME), Mk.NONVEL_COLS)
    star = Mk.load_star_errors(cx.stage_a, cx.corr, c["source_id1"], c["source_id2"])
    agg, _ = Mk.run(c, star, {"R": np.ones(len(c["sep_kAU"]), bool)}, ["H0_f1.0", "T_canonical", "T_alt"], R=R, nproc=nproc, rungs=False,
                    log=P, select=False, dwin=DRANGE)
    S = agg["R"]
    out = {f: dict(gamma_N=S["gamma"]["H0_f1.0"][f]["mean"], gamma_N_sd=S["gamma"]["H0_f1.0"][f]["sd"], T_prime=S["gamma"][f"T_{f}"][f]["mean"],
                   T_prime_sd=S["gamma"][f"T_{f}"][f]["sd"], rb_T=S["rb"][f"T_{f}"]["mean"]) for f in ("canonical", "alt")}
    out.update(rb_N=S["rb"]["H0_f1.0"]["mean"], rb_N_sd=S["rb"]["H0_f1.0"]["sd"], R=R, note="unconditioned (DR4NZ1-style) per-pair mocks, "
               "information only (owner decision 2026-12-03b item 1); the words use the conditioned references")
    P("  [unconditioned, information] " + "; ".join(f"{f} gamma_N {out[f]['gamma_N']:.4f}, T'_f {out[f]['T_prime']:.4f}" for f in ("canonical", "alt"))
      + f"; rb_N {out['rb_N']:+.4f}")
    return out


def s7_final_inputs(cx, have_rung):
    return [cx.out(x) for x in ("cs1_predictions_mocks.json", "cs1_h4_shell.json", "cs1_unconditioned_information.json", "s5_field.json",
                                "s8_inputs.json")] + ([cx.out("cs1_predictions_removed.json"), cx.out("cs1_nss_off_sd.json")] if have_rung else [])


def s7(cx):
    import numpy as np
    S5 = json.load(open(cx.out("s5_field.json")))
    if step_done(cx, "S7", s7_final_inputs(cx, RUNG_NAME in S5["pair_files"])):
        print("S7 done (resumed: the predictions and manifest_S5_S7.json are unchanged). COMMIT POINT command:\n" + open(cx.out("COMMIT_POINT.txt")).read(), flush=True)
        if cx.dry and not os.path.exists(cx.out("DRYRUN_COMMITTED_manifest_S5_S7.json")):
            shutil.copyfile(cx.out("manifest_S5_S7.json"), cx.out("DRYRUN_COMMITTED_manifest_S5_S7.json"))
        return 0
    P = logger(cx.out("s7_predictions.out"))
    S8i = json.load(open(cx.out("s8_inputs.json")))
    if not S8i["G_count"]["pass"]:
        raise SystemExit("S7 refused: G-count failed at S6 (stop before unsealing)")
    R, nproc, Rh4 = cx.a.R, cx.a.nproc, cx.a.h4_R
    c2 = S5.get("C2_not_built_reason") is None
    samples = ["R", "C1"] + (["C2"] if c2 else [])
    have_rung = RUNG_NAME in S5["pair_files"]
    t00 = time.time()
    P(f"DR4CS1 post-build S7: per-pair predictions (non-velocity columns only), H4, the S8 inputs, the commit point. {HDR}"
      + (" [DRY RUN, MOCK DATA]" if cx.dry else ""))
    P(f"  samples {samples}; R = {R}; H4 R = {Rh4}; {nproc} processes; NSS-off rung non-velocity catalogue {'present' if have_rung else 'ABSENT'}")
    catA = cx.aug(CAT_NAME)
    code = [os.path.join(LANE, f) for f in ("cs1_mocks.py", "cs1_harness.py", "cs1_h4.py", "cs1_field.py", "cs1_gpos.py", "cs1_h4_calib.json",
                                            "cs1_h4_validation.json")]
    base_in = [catA, cx.stage_a, cx.corr] + code
    walls = {}
    # (a) per-pair predictions of the catalogue
    pr_raw = cx.out("cs1_predictions_mocks.json")
    if step_done(cx, "S7a", base_in):
        P("  S7a done (resumed)")
    else:
        t0 = time.time()
        argv = [sys.executable, "-B", os.path.join(LANE, "cs1_mocks.py"), "--catalog", rel(catA), "--stage-a", rel(cx.stage_a), "--corr", rel(cx.corr),
                "--out", rel(pr_raw), "--subset-cols", ",".join("in_" + s for s in samples[1:]), "--ruwe-col", "ruwe_max", "--R", str(R), "--nproc", str(nproc)]
        run_cmd(argv, os.path.join(cx.scr, "s7a_cs1_mocks.log"), P, "S7a cs1_mocks.py (catalogue: R, near, far, " + ", ".join(samples[1:]) + ", top-RUWE third)")
        step_record(cx, "S7a", base_in, [pr_raw], t0)
    walls["S7a"] = man_load(cx)["steps"]["S7a"]["wall_s"]
    # (b) the pairs removed by cut 11/12 (G-pos) and their predictions
    pr_rm = cx.out("cs1_predictions_removed.json"); rm_csv = os.path.join(cx.scr, "aug", "removed_by_cut11_12_aug.csv")
    if have_rung:
        rin = [catA, cx.aug(RUNG_NAME), cx.stage_a, cx.corr] + code
        if step_done(cx, "S7b", rin):
            P("  S7b done (resumed)")
        else:
            t0 = time.time()
            import cs1_gpos as GP
            import cs1_field as CF
            cat = CF.read_pair_ids(catA, cols=("source_id1", "source_id2")); rung = CF.read_pair_ids(cx.aug(RUNG_NAME), cols=("source_id1", "source_id2"))
            g = GP.gpos_subsets(cat, rung, GP.ruwe_lookup(cx.stage_a))
            m = g["cut12_removed"]["rung_mask"]
            rows = list(csv.DictReader(open(cx.aug(RUNG_NAME))))
            with open(rm_csv, "w", newline="") as f:
                w = csv.writer(f); cols = list(rows[0].keys()); w.writerow(cols)
                for i in np.flatnonzero(m):
                    w.writerow([rows[i][c] for c in cols])
            P(f"  [G-pos hook] pairs removed by cut 11/12 (rung pairs absent from the catalogue): {int(m.sum()):,d}; catalogue pairs absent from the rung "
              f"{g['n_catalogue_pairs_missing_from_rung']}; top RUWE third edge {g['top_ruwe_third']['edge']:.6f} ({int(g['top_ruwe_third']['mask'].sum()):,d} pairs)")
            argv = [sys.executable, "-B", os.path.join(LANE, "cs1_mocks.py"), "--catalog", rel(rm_csv), "--stage-a", rel(cx.stage_a), "--corr", rel(cx.corr),
                    "--out", rel(pr_rm), "--R", str(R), "--nproc", str(nproc)]
            run_cmd(argv, os.path.join(cx.scr, "s7b_cs1_mocks_removed.log"), P, "S7b cs1_mocks.py (pairs removed by cut 11/12)")
            step_record(cx, "S7b", rin, [pr_rm, rm_csv], t0, extra=dict(n_removed=int(m.sum())))
        walls["S7b"] = man_load(cx)["steps"]["S7b"]["wall_s"]
    # (c) NSS-off rung realisation SD per sample
    nss_js = cx.out("cs1_nss_off_sd.json")
    if have_rung:
        nin = [catA, cx.aug(RUNG_NAME), cx.stage_a, cx.corr] + code
        if step_done(cx, "S7c", nin):
            P("  S7c done (resumed)")
        else:
            t0 = time.time()
            sd = s7_nss_sd(cx, P, R, nproc, samples)
            json.dump(dict(nss_off_rung_sd=sd, R=R, definition="cs1_mocks.nss_off_shift_sd hook (D-CS1-08): SD over the realisations of "
                           "gamma(union) - gamma(base) on the shell's NSS-off rung (k = 0, s < 30 kAU), H0 f = 1.0, conditioned skies; r_b with "
                           "bins < 20 pairs left out (D-CS1-20); per sample by the rung pairs' own C1 / C2 flags (D-CS1-PB03)"), open(nss_js, "w"), indent=1)
            step_record(cx, "S7c", nin, [nss_js], t0)
        walls["S7c"] = man_load(cx)["steps"]["S7c"]["wall_s"]
    # (d) unconditioned references (information)
    unc_js = cx.out("cs1_unconditioned_information.json")
    if step_done(cx, "S7d", base_in):
        P("  S7d done (resumed)")
    else:
        t0 = time.time()
        json.dump(s7_unconditioned(cx, P, R, nproc), open(unc_js, "w"), indent=1)
        step_record(cx, "S7d", base_in, [unc_js], t0)
    walls["S7d"] = man_load(cx)["steps"]["S7d"]["wall_s"]
    # (e) H4 on the shell catalogue
    h4_js = cx.out("cs1_h4_shell.json"); tab_h4 = cx.out("cs1_field_shell_tables_for_h4.npz")
    hin = base_in + [tab_h4]
    if step_done(cx, "S7e", hin):
        P("  S7e done (resumed)")
    else:
        t0 = time.time()
        argv = [sys.executable, "-I", "-B", os.path.join(LANE, "cs1_h4.py"), "--catalog", rel(catA), "--stage-a", rel(cx.stage_a), "--corr", rel(cx.corr),
                "--tables", rel(tab_h4), "--out", rel(h4_js), "--R", str(Rh4), "--nproc", str(nproc)]
        run_cmd(argv, os.path.join(cx.scr, "s7e_cs1_h4.log"), P, "S7e cs1_h4.py --catalog (shell, own field tables)")
        step_record(cx, "S7e", hin, [h4_js], t0)
    walls["S7e"] = man_load(cx)["steps"]["S7e"]["wall_s"]
    # (f) merge into the predictions JSON; the S8 input files; manifest_S5_S7.json
    t0 = time.time()
    PR = json.load(open(pr_raw))
    J4 = json.load(open(h4_js))
    PR["H4"] = dict(J4["H4"], source=f"{rel(h4_js)} (cs1_h4.py --catalog; validation word {J4.get('validation_word')}; R = {J4.get('R')})")
    if have_rung:
        PR["nss_off_rung_sd"] = json.load(open(nss_js))["nss_off_rung_sd"]
    PR["unconditioned_information"] = json.load(open(unc_js))
    PR["post_build"] = dict(lane="DR4CS1 post_build (cs1_post_build.py S7)", dry_run_mock=cx.dry, catalogue_aug=rel(catA), catalogue_aug_sha256=sha(catA),
                            samples=samples, C2_not_built_reason=S5.get("C2_not_built_reason"), field_tables=rel(cx.out("cs1_field_shell_tables.npz")),
                            note=HDR)
    pred = cx.out("cs1_predictions.json")
    json.dump(PR, open(pred, "w"), indent=1, default=float)
    d = PR["derived"]["R"]
    P("  [predictions R] " + "; ".join(f"{f}: gamma_N {d[f]['gamma_N']:.4f} (SD {d[f]['gamma_N_sd']:.4f}), T'_f {d[f]['T_prime']:.4f} (SD {d[f]['T_prime_sd']:.4f}), "
                                        f"sigma_noise {d[f]['sigma_noise_gamma']:.4f} ({d[f]['noise_variant']})" for f in ("canonical", "alt"))
      + f"; rb_N {d['canonical']['rb_N']:+.4f}, rb_T {d['canonical']['rb_T']:+.4f} / {d['alt']['rb_T']:+.4f}; z width {PR['parallax_z_width']:.3f}")
    P(f"  [H4] validated {PR['H4']['validated']}; R excess gamma " + ", ".join(f"{f} {PR['H4']['R'][f]['gamma']:+.4f}" for f in ("canonical", "alt"))
      + f", r_b {PR['H4']['R']['canonical']['rb']:+.4f}")
    outs = [pred, pr_raw, h4_js, unc_js, cx.out("cs1_field_shell_tables.npz"), tab_h4, cx.out("s5_field.json"), cx.out("s5_field.out"),
            cx.out("s8_inputs.json"), cx.out("s6_checks.out")] + ([pr_rm, nss_js] if have_rung else [])
    sealed = {}
    for lab, nm, p in [(x, y, z) for x, y, z in cx.pair_files()]:
        sp = cx.pair(nm)[1]
        sealed[nm] = dict(sealed=rel(sp), sealed_sha256=sha(sp) if os.path.exists(sp) else None, open=rel(p), open_sha256=sha(p),
                          aug=rel(cx.aug(nm)), aug_sha256=sha(cx.aug(nm)))
    MF = dict(lane="DR4CS1 post_build", what="S5-S7 outputs committed before S8 (criteria section 8: all committed with hashes before S8)",
              created_utc=utc(), dry_run_mock=cx.dry, outputs={rel(p): sha(p) for p in outs}, predictions=rel(pred), predictions_sha256=sha(pred),
              pair_files=sealed, K_seed_builds=sum(1 for k, nb, nr in cx.seed_names() if os.path.exists(cx.pair(nb)[0]) and os.path.exists(cx.pair(nr)[0])),
              K_registered=K_REG, samples=samples, twins=dict(path=rel(TWINS), sha256=sha(TWINS)), step_wall_s=walls,
              information_files={rel(PLX_BRACKET): sha(PLX_BRACKET)} if os.path.exists(PLX_BRACKET) else {}, note=HDR)
    mfp = cx.out("manifest_S5_S7.json")
    json.dump(MF, open(mfp, "w"), indent=1)
    commit_paths = [rel(p) for p in outs + [mfp, man_path(cx), cx.out("s7_predictions.out"), cx.out("COMMIT_POINT.txt")]]
    msg = ("DR4CS1 S5-S7 (post_build): shell field tables, Q1-Q4 / C1 / C2 flags, G-count, per-pair conditioned predictions (R = 64), H4 on "
           "the shell, NSS-off rung SD, S8 inputs; committed before any velocity is unsealed. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.")
    cmd = "git add " + " ".join(commit_paths) + " && git commit -m '" + msg + "\n\nCo-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>' -- " + " ".join(commit_paths)
    open(cx.out("COMMIT_POINT.txt"), "w").write(cmd + "\n")
    step_record(cx, "S7", s7_final_inputs(cx, have_rung), [pred, mfp, cx.out("COMMIT_POINT.txt")], t00, extra=dict(sub_walls=walls))
    P("\n" + "=" * 100)
    P("COMMIT POINT (criteria section 8: predictions, tables and manifests committed with hashes before S8). Run from the repository root:")
    P(cmd)
    P("then: python3 -B closure_2026_12_03/DR4CS1_shell_250_500pc/post_build/cs1_post_build.py [same options] s8")
    P("=" * 100)
    P(f"S7 done ({time.time() - t00:.0f} s; sub-steps {json.dumps(walls)})")
    if cx.dry:                                                     # the commit simulated by a local copy (dry run only)
        shutil.copyfile(mfp, cx.out("DRYRUN_COMMITTED_manifest_S5_S7.json"))
        P("  [DRY RUN] commit simulated: manifest_S5_S7.json copied to DRYRUN_COMMITTED_manifest_S5_S7.json")
    return 0


# ================================================================ S8: the commit check, then ONE scoring run
def committed_manifest(cx):
    mfp = cx.out("manifest_S5_S7.json")
    if cx.dry:
        p = cx.out("DRYRUN_COMMITTED_manifest_S5_S7.json")
        if not os.path.exists(p):
            raise SystemExit("S8 refused [DRY RUN]: no simulated commit of manifest_S5_S7.json")
        return open(p, "rb").read(), "simulated commit (dry run)"
    r = subprocess.run(["git", "show", f"HEAD:{rel(mfp)}"], cwd=ROOT, capture_output=True)
    if r.returncode != 0:
        raise SystemExit(f"S8 refused: {rel(mfp)} is not committed (git show HEAD:{rel(mfp)} failed); run the commit point's command first")
    h = subprocess.run(["git", "log", "-1", "--format=%H", "--", rel(mfp)], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return r.stdout, f"commit {h[:10]}"


def bracket_row(P):
    """D-CS1-PB09: the parallax zero-point bracket (OCR1's 0.044 mas on the MOCK shell), printed as information, never in a word."""
    if not os.path.exists(PLX_BRACKET):
        P(f"  [information] parallax zero-point bracket file {rel(PLX_BRACKET)} absent: row not printed")
        return None
    B = json.load(open(PLX_BRACKET))
    for tr, dd in B["delta"].items():
        P(f"  [information, never in a word: parallax zero-point bracket on the MOCK shell, {tr} truth; OCR1 p_DR4 = 0.991 p_DR3 - 0.044 mas] "
          + "; ".join(f"parallax {k} mas: delta gamma-hat canonical {v['gamma']['canonical']:+.4f}, alt {v['gamma']['alt']:+.4f}, delta r_b {v['rb']:+.4f}"
                      for k, v in dd.items()))
    an = B.get("analytic", {})
    P("  [information] analytic scale: " + "; ".join(f"parallax {k} mas: d {100 * v['d_scale']:+.2f} %, vtilde (~ d^1.25) {100 * v['vtilde_scale']:+.2f} %, "
                                                  f"y (~ d^-1.5) {100 * v['y_scale']:+.2f} %" for k, v in an.items()))
    return dict(file=rel(PLX_BRACKET), sha256=sha(PLX_BRACKET), delta=B["delta"], analytic=an)


def s8(cx):
    os.makedirs(cx.s8dir, exist_ok=True)
    marker = os.path.join(cx.s8dir, "cs1_score_UNSEALED.json")
    if os.path.exists(marker):                                   # run once; never overwrite a scoring run's outputs
        if not cx.a.second_run_after_crash:
            print(f"S8 REFUSED (exit 4): the scoring run already unsealed ({rel(marker)}: {json.load(open(marker)).get('started_utc')}); "
                  "a second run only after a crash, with --second-run-after-crash. Nothing was touched.", flush=True)
            return 4
        stamp = utc().replace(":", "")
        for f in ("cs1_score.out", "cs1_score_result.json", "s8_summary.json", "s8_driver.out"):
            q = os.path.join(cx.s8dir, f)
            if os.path.exists(q):
                os.replace(q, q + f".before_second_run_{stamp}")
    P = logger(os.path.join(cx.s8dir, "s8_driver.out"))
    t0 = time.time()
    P(f"DR4CS1 post-build S8 (unseal once, inside one cs1_score.py run). {HDR}" + (" [DRY RUN, MOCK DATA]" if cx.dry else ""))
    mfp = cx.out("manifest_S5_S7.json")
    blob, how = committed_manifest(cx)
    if open(mfp, "rb").read() != blob:
        raise SystemExit("S8 refused: the working manifest_S5_S7.json differs from the committed one")
    MF = json.loads(blob)
    pred = os.path.join(ROOT, MF["predictions"])
    if sha(pred) != MF["predictions_sha256"]:
        raise SystemExit(f"S8 refused: predictions sha256 {sha(pred)[:16]} != committed {MF['predictions_sha256'][:16]}")
    for k, v in MF["outputs"].items():
        if sha(os.path.join(ROOT, k)) != v:
            raise SystemExit(f"S8 refused: {k} changed since the commit point")
    P(f"  [commit check] manifest_S5_S7.json as committed ({how}); predictions sha256 {MF['predictions_sha256'][:16]} matches; "
      f"{len(MF['outputs'])} outputs unchanged")
    if MF.get("dry_run_mock") != cx.dry:
        raise SystemExit("S8 refused: the manifest's dry-run flag differs from this run's")
    # the S8 input files, built now from the committed manifest (open / aug hashes must match it) and the sealed files' hashes
    pins, lad = {}, {"K_expected": cx.K, "nproc": cx.a.nproc, "dry_run_mock": cx.dry, "seeds": []}
    recs = {}
    for nm, d in MF["pair_files"].items():
        op, sp = cx.pair(nm)
        ag = cx.aug(nm)
        if not os.path.exists(sp):
            continue
        if sha(op) != d["open_sha256"] or sha(ag) != d["aug_sha256"]:
            raise SystemExit(f"S8 refused: {nm}: open or flagged file differs from the commit point")
        hs = sha(sp)
        rj = os.path.join(cx.records, f"{nm}.json") if "_seed_k" not in nm else os.path.join(cx.records, "seeds", f"{nm}.json")
        if os.path.exists(rj):
            rs = (json.load(open(rj)).get("seal") or {}).get("sealed_sha256")
            if rs and rs != hs:
                raise SystemExit(f"S8 refused: {nm}: sealed file sha256 {hs[:16]} differs from the fetch lane's record {rs[:16]}")
            recs[nm] = bool(rs)
        if not cx.dry and d.get("sealed_sha256") and d["sealed_sha256"] != hs:
            raise SystemExit(f"S8 refused: {nm}: sealed file changed since the commit point")
        pins[rel(sp)] = hs; pins[rel(ag)] = d["aug_sha256"]
    for k, nb, nr in cx.seed_names():
        if rel(cx.pair(nb)[1]) in pins and rel(cx.pair(nr)[1]) in pins:
            lad["seeds"].append(dict(k=k, base_open=rel(cx.aug(nb)), base_sealed=rel(cx.pair(nb)[1]), rung_open=rel(cx.aug(nr)), rung_sealed=rel(cx.pair(nr)[1])))
    if rel(cx.pair(RUNG_NAME)[1]) in pins:
        lad["nss_off"] = dict(open=rel(cx.aug(RUNG_NAME)), sealed=rel(cx.pair(RUNG_NAME)[1]))
    P(f"  [ladder inputs] NSS-off rung k = 0 {'present' if 'nss_off' in lad else 'ABSENT'}; seed builds {len(lad['seeds'])} of {cx.K}"
      + (f" [DRY RUN: K = {cx.K}, registered {K_REG}]" if cx.dry and cx.K != K_REG else "")
      + f"; sealed hashes checked against the fetch lane's records for {sum(recs.values())} of {len(pins) // 2} files")
    gpos = dict(removed_catalog=rel(os.path.join(cx.scr, "aug", "removed_by_cut11_12_aug.csv")), removed_sealed=rel(cx.pair(RUNG_NAME)[1]),
                removed_predictions=rel(cx.out("cs1_predictions_removed.json")), ruwe_col="ruwe_max")
    for k in ("removed_catalog", "removed_predictions"):
        p = os.path.join(ROOT, gpos[k])
        if os.path.exists(p):
            pins[gpos[k]] = sha(p)
    pins[MF["predictions"]] = MF["predictions_sha256"]
    pins[rel(TWINS)] = MF["twins"]["sha256"]
    for k in (rel(cx.out("s8_inputs.json")), rel(cx.out("cs1_field_shell_tables.npz")), rel(cx.out("cs1_h4_shell.json"))):
        pins[k] = MF["outputs"][k]
    files = dict(pins=os.path.join(cx.s8dir, "s8_pins.json"), ladder=os.path.join(cx.s8dir, "s8_ladder.json"), gpos=os.path.join(cx.s8dir, "s8_gpos.json"))
    json.dump(pins, open(files["pins"], "w"), indent=1); json.dump(lad, open(files["ladder"], "w"), indent=1)
    json.dump(gpos, open(files["gpos"], "w"), indent=1)
    res = os.path.join(cx.s8dir, "cs1_score_result.json")
    argv = [sys.executable, "-B", os.path.join(LANE, "cs1_score.py"), "--catalog", rel(cx.aug(CAT_NAME)), "--sealed", rel(cx.pair(CAT_NAME)[1]),
            "--predictions", MF["predictions"], "--ladder-inputs", rel(files["ladder"]), "--twins", rel(TWINS), "--s8-inputs", rel(cx.out("s8_inputs.json")),
            "--pins", rel(files["pins"]), "--state-dir", rel(cx.s8dir), "--out-json", rel(res),
            "--tag", ("DRY RUN ON MOCK DATA " + cx.tag) if cx.dry else "DR4CS1 S8 250-500 pc shell"]
    if all(os.path.exists(os.path.join(ROOT, gpos[k])) for k in ("removed_catalog", "removed_sealed", "removed_predictions")):
        argv += ["--gpos", rel(files["gpos"])]
    else:
        P("  [G-pos] inputs absent (no NSS-off rung): G-pos fails closed in cs1_score.py (every word UNDECIDED (control failed))")
    if cx.a.second_run_after_crash:
        argv.append("--second-run-after-crash")
    tmpd = os.path.join(cx.scr, f"S8_tmp{('_' + cx.tag) if cx.tag else ''}"); os.makedirs(tmpd, exist_ok=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", TMPDIR=tmpd)
    P(f"  [cs1_score.py] one run; stdout -> {rel(os.path.join(cx.s8dir, 'cs1_score.out'))}")
    t1 = time.time()
    with open(os.path.join(cx.s8dir, "cs1_score.out"), "w") as f:
        rc = subprocess.run(argv, cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, env=env).returncode
    wall_score = time.time() - t1
    P(f"  [cs1_score.py] exit {rc} ({wall_score:.0f} s)")
    J = json.load(open(res)) if os.path.exists(res) else {}
    summ = dict(step="S8", dry_run_mock=cx.dry, tag=cx.tag, exit=rc, wall_s=dict(cs1_score=wall_score, total=time.time() - t0),
                ladder_wall_s=(J.get("ladder") or {}).get("wall_s"), stop=J.get("stop"), words={}, G_pos=(J.get("G_pos") or {}).get("pass"),
                unconditioned_information=json.load(open(pred)).get("unconditioned_information"), step_wall_s=MF.get("step_wall_s"),
                manifest_steps={k: v.get("wall_s") for k, v in man_load(cx)["steps"].items()})
    if J.get("words"):
        for f, blk in J["words"].items():
            for sn, w in blk.items():
                summ["words"][f"{f}|{sn}"] = dict(gamma=w["gamma"]["final_word"], rb=w["rb"]["final_word"], gamma_x=w["gamma"]["x"], rb_x=w["rb"]["x"],
                                                   statistics_disagree=w.get("statistics_disagree"), overall=w.get("overall"))
        P("  WORDS (final; footings never pooled; R primary):")
        for k, v in summ["words"].items():
            P(f"    {k:14s} gamma-hat {v['gamma_x']:.4f} -> {v['gamma']}; r_b {v['rb_x']:+.4f} -> {v['rb']}"
              + (f"; overall {v['overall']}" if v.get("overall") else "") + ("; STATISTICS DISAGREE" if v.get("statistics_disagree") else ""))
        b_ = bracket_row(P)
        if b_:
            summ["parallax_zero_point_bracket_information"] = b_
        U = summ["unconditioned_information"] or {}
        if U:
            P("  [information, unconditioned references, never in a word] " + "; ".join(f"{f} gamma_N {U[f]['gamma_N']:.4f}, T'_f {U[f]['T_prime']:.4f}"
                                                                                       for f in ("canonical", "alt")) + f"; rb_N {U['rb_N']:+.4f}")
    json.dump(summ, open(os.path.join(cx.s8dir, "s8_summary.json"), "w"), indent=1, default=float)
    if rc == 0:
        step_record(cx, f"S8{('_' + cx.tag) if cx.tag else ''}", [], [res, os.path.join(cx.s8dir, "cs1_score.out"), os.path.join(cx.s8dir, "s8_summary.json")], t0)
        if not cx.dry:
            P("  next: audit, the scoring script's planted-error twins (cs1_score_twins.py), commit and push (criteria section 8, S8)")
    P(f"S8 {'done' if rc == 0 else 'STOPPED (exit %d)' % rc} ({time.time() - t0:.0f} s)")
    return rc


# ================================================================ main
def status(cx):
    M = man_load(cx)
    for k, v in M["steps"].items():
        print(f"{k:8s} done {v['done_utc']}  wall {v['wall_s']:.0f} s")
    if not M["steps"]:
        print("no step done yet")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=("all", "s5", "s6", "s7", "s8", "status"))
    ap.add_argument("--data-root", default=None, help="the fetch lane's data folder (default real_research/data/widebinaries/dr4cs1_shell)")
    ap.add_argument("--fetch-records", default=None, help="the fetch lane's JSON records (default fetch_build/)")
    ap.add_argument("--work", default=None, help="committed outputs (default post_build/out)")
    ap.add_argument("--scratch", default=None, help="data intermediates, gitignored (default real_research/data/widebinaries/dr4cs1_post)")
    ap.add_argument("--stage-a", default=None); ap.add_argument("--corr", default=None); ap.add_argument("--stage-f", default=None)
    ap.add_argument("--dr3-pm", default=None, help="DR3 proper motions (npz, or a table astropy reads) for Q3; absent -> C2 NOT BUILT")
    ap.add_argument("--vet1-csv", default=None, help="VET1 columns (vet1_columns_dr4.csv layout) for Q4; absent -> C2 NOT BUILT")
    ap.add_argument("--R", type=int, default=64); ap.add_argument("--h4-R", type=int, default=64); ap.add_argument("--nproc", type=int, default=3)
    ap.add_argument("--seed-k", type=int, default=None, help="dry run only: number of seed builds (registered 50)")
    ap.add_argument("--dry-run-mock", action="store_true", help="mock shell: every path under the mock folder; the commit is simulated")
    ap.add_argument("--second-run-after-crash", action="store_true")
    ap.add_argument("--force-incomplete", action="store_true", help="start S5 before the fetch lane's driver reports DONE")
    a = ap.parse_args()
    cx = Ctx(a)
    if a.step == "status":
        return status(cx)
    if a.step in ("s5", "s6", "s7", "s8"):
        return {"s5": s5, "s6": s6, "s7": s7, "s8": s8}[a.step](cx)
    # all: each step in its own process (memory released between steps); stop at the commit point unless dry run
    base = [sys.executable, "-B", os.path.abspath(__file__)] + [x for x in sys.argv[1:] if x != "all"]
    t0 = time.time()
    for st in ("s5", "s6", "s7") + (("s8",) if cx.dry else ()):
        t1 = time.time()
        rc = subprocess.run(base + [st], cwd=ROOT).returncode
        print(f"[all] {st} exit {rc} ({time.time() - t1:.0f} s; total {time.time() - t0:.0f} s)", flush=True)
        if rc != 0:
            return rc
    if not cx.dry:
        print("[all] stopped at the COMMIT POINT: run the printed git command, then the s8 step", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

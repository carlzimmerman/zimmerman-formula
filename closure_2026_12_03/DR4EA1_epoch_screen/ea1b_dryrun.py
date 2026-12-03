"""DR4EA1 phase B dry run: a MOCK phase B data directory for `ea1b_driver.sh --dry-run` (code test; nothing here is a result).

  make        fake DataLink batches: phase A's delivered epoch rows (raw/A1_*, K0_* in the phase A data directory, read only)
              relabelled onto phase B ids (the second ECSV field, source_id), cycling over phase A's stars: the components of
              2,600 R pairs (seeded choice) as queue B1 and the first 3,000 B3 field stars (fetch order) as queue B3, in
              batches of 25 with a manifest like the fetch's; 4 B1 stars are left out of their batch (listed as missing, then
              still missing in one R retry batch) so K2 has something to list. The epoch rows belong to other stars, so K1
              fails by design (EA1_DRY=1 lets S5B go on).
  velocities  MOCK velocities for the 13,111 R pairs: one DR4CS1 conditioned mock sky (cs1_mocks.conditioned_sky, Newton +
              noise + perspective, seed 20261298), written as v_perp_kms so the frozen pipeline's vtilde equals the mock's;
              the sealed shell velocities are never read by the dry run
  controls    a stand-in for phase A's P1-P4 results (all PASS, labelled DRY RUN) when phase A's own file is not committed yet
Writes only under real_research/data/widebinaries/dr4ea1/phaseB_dry/ (gitignored); never touches phase A's or phase B's data.
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import gzip, hashlib, json, os, shutil, subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
WB = REPO / "real_research" / "data" / "widebinaries"
DATA_A = WB / "dr4ea1"
PHB_REAL = DATA_A / "phaseB"
DRY = DATA_A / "phaseB_dry"
N_PAIRS, N_FIELD, BATCH = 2600, 3000, 25
SEED_PICK, SEED_VEL = 20261297, 20261298


def _read_src_stars():
    """phase A's delivered stars as (header lines, column line, {source_id: [rows]}) from raw/A1_* and K0_* (read only)."""
    stars, hdr, head = {}, None, None
    for f in sorted((DATA_A / "raw").glob("*.ecsv.gz")):
        if not (f.name.startswith("A1_") or f.name.startswith("K0_")):
            continue
        with gzip.open(f, "rt", encoding="utf-8", errors="replace") as g:
            lines = g.readlines()
        h = [ln for ln in lines if ln.startswith("#")]
        body = [ln for ln in lines if not ln.startswith("#")]
        if not body:
            continue
        if hdr is None:
            hdr, head = h, body[0]
        si = head.rstrip("\n").split(",").index("source_id")
        assert si == 1
        for r in body[1:]:
            if not r.strip():
                continue
            sid = int(r.split(",", 2)[1])
            stars.setdefault(sid, []).append(r)
    return hdr, head, stars


def make():
    if DRY.exists():                                   # a fresh mock directory; the dry driver's own log and status are kept
        for p in DRY.iterdir():
            if p.name in ("driver.log", "driver_status_dry.txt"):
                continue
            shutil.rmtree(p) if p.is_dir() else p.unlink()
    (DRY / "raw").mkdir(parents=True)
    shutil.copy2(PHB_REAL / "samples_phaseB.npz", DRY / "samples_phaseB.npz")
    B = np.load(DRY / "samples_phaseB.npz")
    hdr, head, src = _read_src_stars()
    keys = sorted(src)
    print(f"[dry make] phase A stars available for relabelling: {len(keys)}")
    rng = np.random.default_rng(SEED_PICK)
    pp = np.sort(rng.permutation(len(B["r_id1"]))[:N_PAIRS])
    b1 = np.sort(np.concatenate([B["r_id1"][pp], B["r_id2"][pp]]))
    b3 = B["field_order"][:N_FIELD]
    leave_out = set(b1[rng.permutation(len(b1))[:4]].tolist())
    recs, j = [], 0
    for qn, ids in (("B1", b1), ("B3", b3)):
        for k in range(0, len(ids), BATCH):
            chunk = [int(x) for x in ids[k:k + BATCH]]
            body = []
            got = []
            for sid in chunk:
                if sid in leave_out:
                    continue
                rows = src[keys[j % len(keys)]]; j += 1
                body += [r.split(",", 2)[0] + "," + str(sid) + "," + r.split(",", 2)[2] for r in rows]
                got.append(sid)
            text = "".join(hdr + [head] + body)
            fn = DRY / "raw" / f"{qn}_{k // BATCH:05d}.ecsv.gz"
            with gzip.open(fn, "wt", encoding="utf-8", compresslevel=1) as g:
                g.write(text)
            miss = sorted(set(chunk) - set(got))
            recs.append({"queue": qn, "batch": k // BATCH, "utc": "DRY", "n_ids": len(chunk),
                         "ids_sha256": hashlib.sha256(np.asarray(chunk, np.int64).tobytes()).hexdigest(), "ids": chunk,
                         "bytes": len(text), "sha256": hashlib.sha256(text.encode()).hexdigest(), "rows": len(body),
                         "n_found": len(got), "missing": miss, "wall_s": 0.0, "file": fn.name, "gz_bytes": fn.stat().st_size,
                         "_session": "DRY"})
    lo = sorted(leave_out)
    text = "".join(hdr + [head])
    fn = DRY / "raw" / "R_00000.ecsv.gz"
    with gzip.open(fn, "wt", encoding="utf-8", compresslevel=1) as g:
        g.write(text)
    recs.append({"queue": "R", "batch": 0, "utc": "DRY", "n_ids": len(lo), "ids": lo, "bytes": len(text), "sha256": "-", "rows": 0,
                 "n_found": 0, "missing": lo, "wall_s": 0.0, "file": fn.name, "gz_bytes": fn.stat().st_size, "_session": "DRY"})
    with open(DRY / "manifest.jsonl", "w") as f:
        for r in recs:
            f.write(json.dumps(r) + "\n")
    (DRY / "FETCH_STATE").write_text("DONE\n")
    n_gz = sum(p.stat().st_size for p in (DRY / "raw").glob("*.gz"))
    print(f"[dry make] {len(recs)} batches; B1 {len(b1)} stars ({N_PAIRS} pairs), B3 {len(b3)} stars; left out {len(lo)}; "
          f"{n_gz / 1e9:.2f} GB gz written under {DRY.relative_to(REPO)}")
    return 0


def velocities():
    sys.path.insert(0, str(REPO / "closure_2026_12_03" / "DR4CS1_shell_250_500pc"))
    import cs1_harness as H
    import cs1_mocks as M
    sys.path.pop(0)
    sys.path.insert(0, str(REPO / "closure_2026_12_03" / "DR4NZ1_noise_inflation"))
    import nz1_run as nz
    sys.path.pop(0)
    sext = WB / "dr4cs1_shell" / "side" / "real_research" / "data" / "widebinaries" / "dr4_extract"
    aug = WB / "dr4cs1_post" / "aug" / "wide_binaries_cs1_shell_aug.csv"
    c = M.read_cols(str(aug), M.NONVEL_COLS)
    star = M.load_star_errors(str(sext / "stage_A.npz"), str(sext / "stage_G_corr_primary.npz"), c["source_id1"], c["source_id2"])
    pool = nz.orbit_pool(nz.NPOOL, np.random.default_rng(M.POOL_SEED))
    n = len(c["sep_kAU"])
    L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
    rng = np.random.default_rng(SEED_VEL)
    oi = nz.draw_orbits(pool, c["sep_kAU"], rng)
    z1, z2, zv = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    srng = np.random.default_rng([SEED_VEL, 77])
    sk, vt, gN, info = M.conditioned_sky(c, star, L1, L2, pool, oi, z1, z2, zv, 1.0, "H0_f1.0", True, srng, (250.0, 500.0))
    Mt = c["M1_msun"] + c["M2_msun"]
    vperp = vt * np.sqrt(H.G * Mt * H.MSUN / (c["sep_kAU"] * H.KAU)) / 1e3
    out = DRY / "mock_velocity.csv"
    with open(out, "w") as f:
        f.write("source_id1,source_id2,v_perp_kms\n")
        for a, b, v in zip(c["source_id1"], c["source_id2"], vperp):
            f.write(f"{int(a)},{int(b)},{float(v)!r}\n")
    print(f"[dry velocities] MOCK H0 velocities for {n} pairs -> {out.relative_to(REPO)} (selection {info})")
    return 0


def controls():
    rel = "closure_2026_12_03/DR4EA1_epoch_screen/s5_controls.json"
    r = subprocess.run(["git", "log", "-1", "--format=%H", "--", rel], cwd=REPO, capture_output=True, text=True)
    out = DRY / "controls_for_dry_run.json"
    if r.stdout.strip() and (REPO / rel).exists():
        shutil.copy2(REPO / rel, out)
        print(f"[dry controls] phase A's committed s5_controls.json copied ({r.stdout.strip()[:10]})")
    else:
        J = {k: {"result": "PASS", "flagged_fraction": None, "n_evaluable": 0} for k in ("P1", "P2", "P3", "P4")}
        J.update(all_P1_P4_pass=True, label="DRY RUN STAND-IN: phase A's S5 has not run; not a control result")
        out.write_text(json.dumps(J, indent=1))
        print("[dry controls] phase A's s5_controls.json is not committed yet: a DRY RUN stand-in (all PASS) is used")
    print(out)
    return 0


if __name__ == "__main__":
    sys.exit({"make": make, "velocities": velocities, "controls": controls}[sys.argv[1]]())

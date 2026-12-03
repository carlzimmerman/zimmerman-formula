#!/usr/bin/env python3
"""DR4CS1 fetch-and-build lane: stage F (El-Badry's R = N_chance / N_candidates) by the DR4SF1 needed-pairs route, with
the three recorded changes of BUILD_PLAN 1.4. A patched copy of closure_2026_12_02/DR4SF1_needed_pairs_route/
sf1_stage_f.py (that file is not edited; diff: sf1s_stage_f.diff).

Changes against sf1_stage_f.py:
  1. the needed set uses frozen_cuts with the shell's one-line distance patch when --shell-edges is given (the same
     patch the build wrapper installs; refuses unless the frozen line is found exactly once);
  2. the candidate density Nc is computed only for the needed rows of each leave-10%-out fold (same folds, same
     training rows, the builder's own kde_density; each query is scored independently, so the needed rows' values
     are unchanged: checked bit for bit by gate E-KDE on the 12-02 data with --full-nc);
  3. the chance density is the sum over the 30 realisations (one training chunk per realisation) of the builder's own
     kde_density(train_chunk, query, len(train_chunk)), divided by 30: the same sum of kernels, equal to the single
     tree only to sklearn's tolerance (rtol 1e-4). Owner decision 2026-12-03 item 2: gate |dR|/R < 1e-3 on all
     13,131 needed pairs of 12-02 and the same R < 0.01 verdict for every one; if it fails, the shell stops at stage F.
Also (exact reformulation, gated bit for bit): Sigma_18 is evaluated once per distinct primary star (sigma18_at is a pure
function of the star's ra, dec) and indexed per chance pair; the features are then the builder's features() unchanged.

Stage E is read either from one npz (keys a<r>, b<r>, th<r>, the builder's file) or from a folder of per-realisation
files written by cs1fb_stage_e.py. Writes a stage-F file with the builder's fields (R is NaN where not computed). No
socket. Prints counts only (no velocity statistic). kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, inspect, json, linecache, os, signal, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder"))
import build_catalog as BC  # noqa: E402
import socket  # noqa: E402


def _blocked(*a, **k):
    raise RuntimeError("network disabled")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = _blocked
SHELL_OLD = '        "d<250": dist < 250,\n'
SHELL_FILE = "<dr4cs1 shell frozen_cuts>"
_G = {}


def install_shell(lo, hi):
    src = inspect.getsource(BC.frozen_cuts)
    if src.count(SHELL_OLD) != 1:
        raise RuntimeError("the frozen distance line is not found exactly once: refusing to patch")
    new = src.replace(SHELL_OLD, f'        "{lo}<=d<{hi}": (dist >= {lo}) & (dist < {hi}),\n')
    linecache.cache[SHELL_FILE] = (len(new), None, new.splitlines(True), SHELL_FILE)
    exec(compile(new, SHELL_FILE, "exec"), BC.__dict__)
    return hashlib.sha256(new.encode()).hexdigest()


def load_E(src, r):
    src = Path(src)
    if src.is_dir():
        z = np.load(src / f"stage_E_r{r:02d}.npz")
        return z["a"], z["b"], z["th"]
    z = np.load(src)
    return z[f"a{r}"], z[f"b{r}"], z[f"th{r}"]


def _sig_block(idx):
    S, m18 = _G["S"], _G["m18"]
    return BC.sigma18_at(S["ra"][idx], S["dec"][idx], m18)


def sigma18_per_star(S, m18, stars, nproc):
    _G.update(S=S, m18=m18)
    blocks = np.array_split(stars, max(1, nproc * 8))
    with BC.CTX.Pool(nproc) as pool:
        out = pool.map(_sig_block, blocks)
    return np.concatenate(out)


def features_fast(S, ea, eb, et, star_sig, pos):
    """the builder's features() with Sigma_18 looked up per primary star (exactly the same function values)."""
    return BC.features(S, ea, eb, et, star_sig[pos[ea]])


_MAIN_PID = os.getpid()


def _term(signum, frame):
    if os.getpid() != _MAIN_PID:          # a pool worker being terminated by its pool: exit quietly
        os._exit(0)
    raise SystemExit("SIGTERM: stopped (resumable from the per-realisation checkpoint)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ext", required=True, help="folder with stage_A.npz, stage_D.npz, sigma18_hpx7.fits")
    ap.add_argument("--stage-e", required=True, help="the builder's stage_E.npz or a folder of per-realisation files")
    ap.add_argument("--out", required=True, help="folder for stage_F.npz and the checkpoints")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--shell-edges", default=None)
    ap.add_argument("--full-nc", action="store_true", help="gate: also compute Nc for every candidate (the builder's way)")
    ap.add_argument("--check-features", action="store_true", help="gate: also compute every realisation's features with the builder's per-pair Sigma_18")
    ap.add_argument("--reference-f", default=None, help="gate: a stage-F file whose R on the needed pairs is the reference")
    ap.add_argument("--gate-json", default=None)
    a_ = ap.parse_args()
    signal.signal(signal.SIGTERM, _term)
    t0 = time.time()
    P = lambda s: print(f"[{time.time() - t0:6.0f} s] {s}", flush=True)
    ext, out = Path(a_.ext), Path(a_.out)
    out.mkdir(parents=True, exist_ok=True)
    BC.NPROC = a_.nproc
    shell_sha = install_shell(*(int(x) for x in a_.shell_edges.split(","))) if a_.shell_edges else None
    S = dict(np.load(ext / "stage_A.npz")); D = dict(np.load(ext / "stage_D.npz"))
    m18 = BC.sigma18_map(ext)
    # the builder's _f, line for line, up to the features
    sep_c = 1000 / S["parallax"][D["a"]] * D["th"]
    sel = sep_c < BC.S_KDE_AU
    a, b, th = D["a"][sel], D["b"][sel], D["th"][sel]
    Xc = BC.features(S, a, b, th, BC.sigma18_at(S["ra"][a], S["dec"][a], m18))
    # departure D2 of DR4SF1 ("wide"): the five manifest-changeable columns at the driver's passing values
    n = len(S["source_id"]); Sn = dict(S)
    Sn.update(ruwe=np.zeros(n), ipd_frac_multi_peak=np.zeros(n), radial_velocity=np.full(n, np.nan),
              radial_velocity_error=np.full(n, np.nan), non_single_star=np.zeros(n, np.int16))
    keep0, flow0, _ = BC.frozen_cuts(Sn, a, b, np.zeros(len(a)), {"third": np.zeros(len(a), bool)})
    need = np.flatnonzero(keep0)
    del Sn
    P(f"candidates with s < {BC.S_KDE_AU:.0f} au: {len(a):,}; needed pairs (wide; R passing, triple flag unset): {len(need):,}")
    P("cut flow with R passing: " + "; ".join(f"{nm} {c:,}" for nm, c in flow0))
    ids = np.unique(np.concatenate([S["source_id"][a[need]], S["source_id"][b[need]]]))
    np.save(out / "sf1_needed_star_ids.npy", ids)
    P(f"needed stars: {len(ids):,} (identifiers written)")
    # change 2: Nc on the needed rows only, the builder's folds
    rng = np.random.default_rng(BC.SEED)
    fold = rng.integers(0, 10, len(Xc))
    needm = np.zeros(len(Xc), bool); needm[need] = True
    ckN = out / "ckpt_Nc_need.npy"
    if ckN.exists():
        Nc_need_full = np.load(ckN)
        P("candidate density on the needed rows: kept from checkpoint")
    else:
        Nc_need_full = np.full(len(Xc), np.nan)
        for f in range(10):
            tr, te = fold != f, (fold == f) & needm
            if te.any():
                Nc_need_full[te] = BC.kde_density(Xc[tr], Xc[te], len(Xc))
        np.save(ckN, Nc_need_full)
        P("candidate density for the needed rows done")
    gate = {}
    if a_.full_nc:
        ckA = out / "ckpt_Nc_full.npy"
        if ckA.exists():
            Nc = np.load(ckA)
        else:
            Nc = np.empty(len(Xc))
            for f in range(10):
                tr, te = fold != f, fold == f
                Nc[te] = BC.kde_density(Xc[tr], Xc[te], len(Xc))
            np.save(ckA, Nc)
        gate["Nc_needed_rows_bit_equal"] = int((Nc[need].view(np.uint64) == Nc_need_full[need].view(np.uint64)).sum())
        gate["Nc_needed_rows_compared"] = int(len(need))
        P(f"gate: Nc on the needed rows bit-equal to the full computation on {gate['Nc_needed_rows_bit_equal']:,} of {len(need):,}")
    # Sigma_18 once per distinct primary star of the chance pairs (exact reformulation)
    ckS = out / "ckpt_sigma18_star.npz"
    if ckS.exists():
        z = np.load(ckS); stars, star_sig = z["stars"], z["sig"]
        P("per-star Sigma_18: kept from checkpoint")
    else:
        prim = [np.unique(load_E(a_.stage_e, r)[0]) for r in range(BC.N_SHIFT)]
        stars = np.unique(np.concatenate(prim)); del prim
        star_sig = sigma18_per_star(S, m18, stars, a_.nproc)
        np.savez(ckS, stars=stars, sig=star_sig)
        P(f"per-star Sigma_18 for {len(stars):,} distinct primaries")
    pos = np.full(len(S["ra"]), -1, np.int64); pos[stars] = np.arange(len(stars))
    # change 3: chance density summed over the 30 realisation chunks
    Q = Xc[need]
    ckF = out / "ckpt_Ns_chunks.npz"
    done = dict(np.load(ckF)) if ckF.exists() else {}
    n_chance, feat_equal = 0, []
    for r in range(BC.N_SHIFT):
        key = f"r{r:02d}"
        ea, eb, et = load_E(a_.stage_e, r)
        n_chance += len(ea)
        if key in done and not a_.check_features:
            continue
        Xs = features_fast(S, ea, eb, et, star_sig, pos)
        if a_.check_features:
            Xref = BC.features(S, ea, eb, et, BC.sigma18_at(S["ra"][ea], S["dec"][ea], m18))
            feat_equal.append(bool(np.array_equal(Xs, Xref, equal_nan=True)))
            del Xref
        if key not in done:
            t1 = time.time()
            done[key] = BC.kde_density(Xs, Q, len(Xs))
            done[f"n_{key}"] = np.array(len(Xs))
            tmp = out / "ckpt_Ns_chunks.tmp.npz"
            np.savez(tmp, **done); os.replace(tmp, ckF)
            P(f"chance density, realisation chunk {r}: {len(Xs):,} rows ({time.time() - t1:.0f} s)")
        del Xs, ea, eb, et
    Ns_need = np.sum([done[f"r{r:02d}"] for r in range(BC.N_SHIFT)], axis=0) / BC.N_SHIFT
    P(f"chance density for the needed pairs done: {n_chance:,} chance pairs in 30 chunks")
    R = np.full(len(a), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        R[need] = Ns_need / Nc_need_full[need]
    rec = dict(lane="DR4CS1 fetch-build (sf1s_stage_f.py)", shell_edges=a_.shell_edges, shell_patched_source_sha256=shell_sha,
               n_candidates=int(len(a)), n_needed=int(len(need)), n_needed_stars=int(len(ids)), n_chance_pairs=int(n_chance),
               n_R_below_0p01_among_needed=int((R[need] < 0.01).sum()), nonfinite_R_among_needed=int((~np.isfinite(R[need])).sum()),
               nproc=a_.nproc, seconds=round(time.time() - t0), cut_flow_R_passing=flow0)
    np.savez(out / "stage_F.npz", a=a, b=b, th=th, R=R, Xc=Xc)
    rec["stage_F_sha256"] = hashlib.sha256((out / "stage_F.npz").read_bytes()).hexdigest()
    if a_.check_features:
        gate["features_fast_bit_equal_realisations"] = int(sum(feat_equal))
    if a_.reference_f:
        L = np.load(a_.reference_f)
        same = bool(np.array_equal(L["a"], a) and np.array_equal(L["b"], b) and np.array_equal(L["th"], th))
        gate.update(reference=str(Path(a_.reference_f).name), reference_sha256=hashlib.sha256(Path(a_.reference_f).read_bytes()).hexdigest(),
                    pairs_equal=same, features_Xc_equal=bool(np.array_equal(L["Xc"], Xc, equal_nan=True)))
        if same:
            rl = L["R"]
            ref_need = np.flatnonzero(np.isfinite(rl))
            gate["needed_set_equal"] = bool(np.array_equal(ref_need, need))
            rel_ = np.abs(R[need] - rl[need]) / np.abs(rl[need])
            gate.update(n_compared=int(len(need)), max_abs_rel_dR=float(np.max(rel_)), n_rel_dR_ge_1e3=int((rel_ >= 1e-3).sum()),
                        n_R_bit_equal=int((R[need].view(np.uint64) == rl[need].view(np.uint64)).sum()),
                        verdict_R_lt_0p01_same=int(((R[need] < 0.01) == (rl[need] < 0.01)).sum()),
                        n_below_0p01_route=int((R[need] < 0.01).sum()), n_below_0p01_reference=int((rl[need] < 0.01).sum()))
            ok = (gate["needed_set_equal"] and gate["features_Xc_equal"] and gate["n_rel_dR_ge_1e3"] == 0
                  and gate["verdict_R_lt_0p01_same"] == len(need)
                  and gate.get("Nc_needed_rows_bit_equal", -1) == gate.get("Nc_needed_rows_compared", -2)
                  and (not a_.check_features or gate["features_fast_bit_equal_realisations"] == BC.N_SHIFT))
        else:
            ok = False
        gate["word"] = "CHUNKED ROUTE WITHIN TOLERANCE" if ok else "CHUNKED ROUTE FAILS THE GATE"
        rec["gate"] = gate
        P("gate: " + json.dumps(gate))
    (out / "sf1s_stage_f.json").write_text(json.dumps(rec, indent=1) + "\n")
    if a_.gate_json:
        Path(a_.gate_json).write_text(json.dumps(rec, indent=1) + "\n")
    P("wrote stage_F.npz; " + json.dumps({k: v for k, v in rec.items() if k.startswith(("n_", "nonfinite"))}))
    return 0 if (not a_.reference_f or rec["gate"]["word"] == "CHUNKED ROUTE WITHIN TOLERANCE") else 2


if __name__ == "__main__":
    sys.exit(main())

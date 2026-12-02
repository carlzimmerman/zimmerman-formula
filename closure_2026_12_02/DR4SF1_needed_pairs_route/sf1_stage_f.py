#!/usr/bin/env python3
"""DR4SF1 step 1: the chance-alignment ratio R (El-Badry eq. 8) for the needed pairs only, by the builder's own calls.

Needed pairs: those that pass every frozen cut other than `R_chance<0.01`, with the triple-search flag unset (the set
the builder itself tests next). Features, folds, estimator settings and the training array are the builder's; only
the list of query rows handed to its chance-density call is shorter. Writes a stage-F file with the builder's fields
into the side folder (R is NaN where it was not computed) and the needed stars' identifiers. Reads the live stage
files and writes nothing beside the side folder. No socket. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, json, time
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "catalog_builder"))
import build_catalog as BC
import socket


class _NoNet(socket.socket):
    def connect(self, *a, **k): raise RuntimeError("network disabled")
    def connect_ex(self, *a, **k): raise RuntimeError("network disabled")


socket.socket = _NoNet
_G = {}


def _feat(r):
    S, E, m18 = _G["S"], _G["E"], _G["m18"]
    ea, eb, et = E[f"a{r}"], E[f"b{r}"], E[f"th{r}"]
    return BC.features(S, ea, eb, et, BC.sigma18_at(S["ra"][ea], S["dec"][ea], m18))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", choices=("dr3", "dr4"), required=True)
    ap.add_argument("--side", required=True, help="side root; the stage-F file goes to <side>/real_research/data/widebinaries/<release>_extract/")
    ap.add_argument("--nproc", type=int, default=4)
    ap.add_argument("--needed", choices=("builder", "wide"), default="wide",
                    help="builder: every frozen cut but R_chance on the stage-A columns as they are (check E1 as first run); wide: departure D2")
    ap.add_argument("--compare-live", action="store_true", help="E1(a): compare with the live stage-F file of this release (DR3)")
    ap.add_argument("--mutate-pair", default=None, help="twin T1: 'id1,id2' of one kept pair whose R is replaced by NaN")
    a_ = ap.parse_args()
    t0 = time.time()
    P = lambda s: print(f"[{time.time() - t0:6.0f} s] {s}", flush=True)
    live = REPO / "real_research" / "data" / "widebinaries" / f"{a_.release}_extract"
    out = Path(a_.side) / "real_research" / "data" / "widebinaries" / f"{a_.release}_extract"
    out.mkdir(parents=True, exist_ok=True)
    assert out.resolve() != live.resolve()
    BC.NPROC = a_.nproc
    S = dict(np.load(live / "stage_A.npz")); D = dict(np.load(live / "stage_D.npz")); E = dict(np.load(live / "stage_E.npz"))
    m18 = BC.sigma18_map(live)
    # the builder's _f, line for line, up to the features
    sep_c = 1000 / S["parallax"][D["a"]] * D["th"]
    sel = sep_c < BC.S_KDE_AU
    a, b, th = D["a"][sel], D["b"][sel], D["th"][sel]
    Xc = BC.features(S, a, b, th, BC.sigma18_at(S["ra"][a], S["dec"][a], m18))
    Sn = S
    if a_.needed == "wide":
        # departure D2: the release chain's driver (dry_run_driver.py) may remap or neutralise five columns before it
        # calls the frozen cuts (its NEUTRAL table; DR4's stage A has no non_single_star at all). The needed set is
        # therefore taken with those five columns at the driver's own passing values: every pair that passes the cuts
        # no manifest can change (latitude, G, distance, parallax S/N and consistency, separation, mass range).
        n = len(S["source_id"]); Sn = dict(S)
        Sn.update(ruwe=np.zeros(n), ipd_frac_multi_peak=np.zeros(n), radial_velocity=np.full(n, np.nan),
                  radial_velocity_error=np.full(n, np.nan), non_single_star=np.zeros(n, np.int16))
    keep0, flow0, _ = BC.frozen_cuts(Sn, a, b, np.zeros(len(a)), {"third": np.zeros(len(a), bool)})
    need = np.flatnonzero(keep0)
    P(f"candidates with s < {BC.S_KDE_AU:.0f} au: {len(a):,}; needed pairs ({a_.needed}; R passing, triple flag unset): {len(need):,}")
    P("cut flow with R passing: " + "; ".join(f"{n} {c:,}" for n, c in flow0))
    ids = np.unique(np.concatenate([S["source_id"][a[need]], S["source_id"][b[need]]]))
    np.save(out / "sf1_needed_star_ids.npy", ids)
    P(f"needed stars: {len(ids):,} (identifiers written)")
    _G.update(S=S, E=E, m18=m18)
    with BC.CTX.Pool(a_.nproc) as pool:
        Xs_list = pool.map(_feat, range(BC.N_SHIFT))
    P(f"features of {BC.N_SHIFT} shifted realisations: {sum(len(x) for x in Xs_list):,} chance pairs")
    # the builder's r_chance, first part: candidate density for every candidate, leave-10%-out
    rng = np.random.default_rng(BC.SEED)
    fold = rng.integers(0, 10, len(Xc))
    Nc = np.empty(len(Xc))
    for f in range(10):
        tr, te = fold != f, fold == f
        Nc[te] = BC.kde_density(Xc[tr], Xc[te], len(Xc))
    P("candidate density for every candidate done")
    # second part: chance density, the builder's own call, on the needed rows only
    Xs = np.vstack(Xs_list)
    n_real = len(Xs_list); del Xs_list
    Ns_need = BC.kde_density(Xs, Xc[need], len(Xs)) / n_real
    P("chance density for the needed pairs done")
    R = np.full(len(a), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        R[need] = Ns_need / Nc[need]
    rec = dict(lane="DR4SF1", release=a_.release, needed=a_.needed, n_candidates=int(len(a)), n_needed=int(len(need)), n_needed_stars=int(len(ids)),
               n_chance_pairs=int(len(Xs)), n_R_below_0p01_among_needed=int((R[need] < 0.01).sum()),
               nonfinite_R_among_needed=int((~np.isfinite(R[need])).sum()), nproc=a_.nproc, seconds=round(time.time() - t0))
    if a_.compare_live:
        Lf = np.load(live / "stage_F.npz")
        same_pairs = bool(np.array_equal(Lf["a"], a) and np.array_equal(Lf["b"], b) and np.array_equal(Lf["th"], th))
        same_X = bool(np.array_equal(Lf["Xc"], Xc, equal_nan=True))
        rl = Lf["R"]
        bit = int((R[need].view(np.uint64) == rl[need].view(np.uint64)).sum()) if same_pairs else -1
        rec.update(E1a_pairs_equal=same_pairs, E1a_features_equal=same_X, E1a_R_bit_equal=bit, E1a_R_compared=int(len(need)),
                   E1a_max_abs_rel_diff=float(np.nanmax(np.abs(R[need] - rl[need]) / np.maximum(np.abs(rl[need]), 1e-300))) if same_pairs else None)
        P(f"E1(a): pairs equal {same_pairs}; features equal {same_X}; R bit-equal on {bit:,} of {len(need):,} needed pairs")
    if a_.mutate_pair:
        i1, i2 = (int(x) for x in a_.mutate_pair.split(","))
        k = np.flatnonzero((S["source_id"][a] == i1) & (S["source_id"][b] == i2))
        assert len(k) == 1, "the twin's pair is not among the candidates"
        R[k[0]] = np.nan
        rec["MUTATED_pair"] = a_.mutate_pair
        P(f"TWIN T1: R of pair {a_.mutate_pair} replaced by NaN")
    np.savez(out / "stage_F.npz", a=a, b=b, th=th, R=R, Xc=Xc)
    rec["stage_F_sha256"] = hashlib.sha256((out / "stage_F.npz").read_bytes()).hexdigest()
    (out / "sf1_stage_f.json").write_text(json.dumps(rec, indent=1) + "\n")
    P("wrote the side stage-F file; " + json.dumps({k: v for k, v in rec.items() if k.startswith(("n_", "E1a", "nonfinite"))}))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""DR4NZ1 K2: rebuild the builder's per-pair sigma(vtilde) exactly as the primary build's stage G called it.

idx2 = the pairs that pass every frozen cut except A_V and the vtilde-error cut, in stage-F order: the cut-13 candidates
(candidates_dr4.csv, the pairs reaching cut 13 = np.flatnonzero(pre)) minus the cones-literal flags; then
build_catalog.vt_error_mc(S, a, b, th, corr) with its default seed, as dry_run_driver.stage_g calls it (seed_offset 0).
Writes nz1_sigma_vt.npz (source_id1, source_id2, sigma_vt, vt0, av_ok, in_catalogue) to the scratch folder and a JSON summary here.
Read-only on every input. POST HOC, information only. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, os, socket
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4NZ1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/nz1")
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep/catalog_builder"))
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep/dr4_ready_1"))
import build_catalog as B  # noqa: E402
import cones_cut13  # noqa: E402


def main():
    S = dict(np.load(os.path.join(EXT, "stage_A.npz")))
    bj = json.load(open(os.path.join(REL, "G8_primary_build.json")))
    F = dict(np.load(os.path.join(ROOT, bj["stage_F_dir"], "stage_F.npz")))
    sid = S["source_id"]
    fa, fb = sid[F["a"]], sid[F["b"]]
    key = {(int(x), int(y)): i for i, (x, y) in enumerate(zip(fa.tolist(), fb.tolist()))}
    cand = [tuple(map(int, (r["source_id1"], r["source_id2"]))) for r in csv.DictReader(open(os.path.join(REL, "candidates_dr4.csv")))]
    ci = np.array(sorted(key[c] for c in cand))
    assert len(ci) == len(cand), "candidate missing from stage F"
    nm = json.load(open(os.path.join(REL, "neighbours_manifest_dr4.json")))[0]
    cones = cones_cut13.ConeTable.from_files([(os.path.join(ROOT, nm["neighbours"]), os.path.join(ROOT, nm["pairs"]))])
    flags, info = cones.flags(S, F["a"][ci], F["b"][ci], mode="literal", missing="error")
    idx2 = ci[~flags]
    a, b, th = F["a"][idx2], F["b"][idx2], F["th"][idx2]
    corr = dict(np.load(os.path.join(EXT, "stage_G_corr_primary.npz")))
    sig = B.vt_error_mc(S, a, b, th, corr)
    # vt0 from the builder's table formulas (frozen_cuts needs non_single_star; recompute its table columns directly)
    from wide_binary_pipeline import mass_of_MG, G as GN, MSUN, AU
    p1, p2 = S["parallax"][a], S["parallax"][b]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    sep_au = 1000 / p1 * th
    Mt = mass_of_MG(S["phot_g_mean_mag"][a] - 5 * np.log10(dist / 10)) + mass_of_MG(S["phot_g_mean_mag"][b] - 5 * np.log10(dist / 10))
    vsky = 4.74047 * np.hypot(S["pmra"][a] - S["pmra"][b], S["pmdec"][a] - S["pmdec"][b]) * dist / 1000
    vt0 = vsky / (np.sqrt(GN * Mt * MSUN / (sep_au * AU)) / 1e3)
    ok_vt = sig <= 0.1 * np.maximum(1.0, vt0 / 2)
    z = np.load(os.path.join(EXT, "AV_sfd98.npz"))
    av_ok = (z["av"][a] < 0.5) & (z["av"][b] < 0.5)
    cat = list(csv.DictReader(open(os.path.join(REL, "wide_binaries_dr4.csv"))))
    cset = {(int(r["source_id1"]), int(r["source_id2"])) for r in cat}
    s1, s2 = sid[a], sid[b]
    incat = np.array([(int(x), int(y)) in cset for x, y in zip(s1.tolist(), s2.tolist())])
    passed = {(int(x), int(y)) for x, y, o in zip(s1.tolist(), s2.tolist(), ok_vt & av_ok) if o}
    res = dict(n_candidates=int(len(ci)), n_flagged=int(flags.sum()), cones_info={k: v for k, v in info.items()},
               n_idx2=int(len(idx2)), n_catalogue=len(cset), n_catalogue_in_idx2=int(incat.sum()),
               k2_i_all_catalogue_pass=bool(ok_vt[incat].all()), n_catalogue_fail=int((~ok_vt[incat]).sum()),
               n_pass_av_and_vt=len(passed), k2_ii_set_equal=bool(passed == cset),
               n_vt_fail_among_av_ok=int((av_ok & ~ok_vt).sum()), flow_expected=dict(after_AV=7891, after_vt=7416))
    res["K2_PASS"] = bool(res["k2_i_all_catalogue_pass"] and res["k2_ii_set_equal"] and res["n_idx2"] == 8750)
    np.savez(os.path.join(SCR, "nz1_sigma_vt.npz"), source_id1=s1, source_id2=s2, sigma_vt=sig, vt0=vt0, av_ok=av_ok, in_catalogue=incat)
    json.dump(res, open(os.path.join(HERE, "nz1_k2.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""The registered catalogue's last cut keeps a pair if the error of its scaled speed is small enough, and that error comes from 212 random trials with one seed.
Here: the same cut with other seeds, and with many trials, each list read by the frozen pipeline's own command line, near sample (under 250 pc).
  python3 -B wcn1_draw.py k0 k1 PROCESSES     seeds k0 to k1-1 (0 = the registered seed) -> _external_data/wcn1/draw_k0.json
  python3 -B wcn1_draw.py 999 0 1            the registered list with Gaia's parallax correction, with the motions subtracted as vectors in space (WBM1, second fault), and with both
From k0 = 0 the lists go through the frozen command line itself (slow). From any other k0 through the same fit in one process (fast; its random step averaged over three seeds).
Information only: the registered value and label stand. kappa = 1/2 FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, json, multiprocessing as mp, os
import numpy as np
import wcn1_cut as Q
for p in ("closure_2026_12_23/WBM2_every_repair_at_once", "closure_2026_12_23/WBJ1_two_samples_ordinary_causes"): sys.path.insert(0, os.path.join(Q.ROOT, p))
import wbm2_data as D
sys.path.insert(0, os.path.join(Q.ROOT, "closure_2026_12_03", "DR4BF1_bright_versus_faint_pairs"))
import bf1_common as C  # noqa: E402
W, B, wbp, H = D.W, D.B, D.wbp, D.H; J = {}


def one(k):
    lim = .1 * np.maximum(1, J["vt"] / 2); sg = B.vt_error_mc(J["S"], J["a"], J["b"], J["th"], J["corr"], n_trials=212, seed=B.SEED + k); return fit(f"s{k}", J["av"] & (sg <= lim))


def fit(tag, m):
    path = os.path.join(Q.BIG, f"draw_{tag}.csv")
    if J["fast"]:
        r = [{f: np.mean([C.gfit(gN, vt, f, np.random.default_rng([5, q]), m)[:2] for q in range(3)], 0).tolist() for f in W.FOOTS} for gN, vt in [(J["gN"], J["vt"])] + J["cor"]]; return (tag, int(m.sum()), *r)   # three random steps, averaged; then the same pairs with Gaia's parallax correction, with the motions subtracted as vectors, and with both
    z = W.cli({c: v[m] for c, v in J["cat"].items()}, path); os.remove(path); return tag, int(m.sum()), {f: [z[f]["g"], z[f]["s"]] for f in W.FOOTS}


def main(k0, k1, procs):
    J["fast"] = k0 > 0; k0 and (C.H.models(), C.H.dp8_model())
    t = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "trials_U.npz")); f = ("parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "ra", "dec", "bp_rp", "radial_velocity", "radial_velocity_error")
    st = D.stars("U", t["i1"], t["i2"], f); n = len(t["i1"]); S = {x: np.r_[st[x + "1"], st[x + "2"]] for x in ("source_id",) + f}; a, b = np.arange(n), n + np.arange(n); z0 = {q: np.zeros(n) for q in "12"}
    c = D.pairs(st, z0, vector=False); M = c["M1_msun"] + c["M2_msun"]; vt = c["v_perp_kms"] * 1e3 / np.sqrt(H.G * M * H.MSUN / (c["sep_kAU"] * H.KAU))
    A = np.load(os.path.join(W.EXT["U"], "stage_A.npz"))["source_id"]; o = np.argsort(A); av = np.load(os.path.join(W.EXT["U"], "AV_sfd98.npz"))["av"][o[np.searchsorted(A[o], S["source_id"])]]
    J.update(gN=H.G * M * H.MSUN / (c["sep_kAU"] * H.KAU) ** 2, S=S, a=a, b=b, th=np.asarray(c["sep_kAU"]) * 1e3 * st["parallax1"] / 1e3, corr=dict(np.load(os.path.join(W.EXT["U"], "stage_G_corr_primary.npz"))), av=(av[a] < .5) & (av[b] < .5), vt=vt, cat={k: c[k] for k in W.COLS})
    if k0:                                                                 # Gaia's own correction for each star that has one on disk, the fitted one for the others (WBM2's rule)
        D.colours("U", st); cU, sU = W.load("U"); bi = {int(x["source_id"]): float(x["tentative_parallax_bias"]) for x in csv.DictReader(open(W.BIAS))}; pr = W.predicted(sU, {q: np.array([bi[i] for i in cU["source_id" + q]]) for q in "12"}, st, False)
        bias = {q: np.array([bi.get(int(i), p) for i, p in zip(st["source_id" + q], pr[q])]) for q in "12"}; J["cor"] = []; J["kept"] = {}
        for tag, b_, v_ in (("parallax", bias, False), ("motions", z0, True), ("both", bias, True)):
            e = D.pairs(st, b_, vector=v_); N = e["M1_msun"] + e["M2_msun"]; J["cor"].append((H.G * N * H.MSUN / (e["sep_kAU"] * H.KAU) ** 2, e["v_perp_kms"] * 1e3 / np.sqrt(H.G * N * H.MSUN / (e["sep_kAU"] * H.KAU)))); J["kept"][tag] = {k: e[k] for k in W.COLS}
        if k0 == 999:                                                     # the registered list itself, each repair, through the frozen command line
            J["fast"] = False; r = []
            for tag in J["kept"]: J["cat"] = J["kept"][tag]; r.append(fit("registered_" + tag, t["reg"]))
            json.dump(r, open(os.path.join(Q.BIG, "draw_registered.json"), "w")); print("\n".join(map(str, r))); return
    with mp.get_context("fork").Pool(procs) as P: r = P.map(one, range(k0, k1), chunksize=1)
    if k0 == 0:
        r.append(fit("many", t["many"])); r.append(fit("registered_list", t["reg"])); z = np.load(os.path.join(Q.ROOT, "_external_data", "wbm_shared", "pairs.npz")); bias = {q: np.zeros(n) for q in "12"}; ids = {int(i): float(x) for q in "12" for i, x in zip(z["U_plain|source_id" + q], z["U_plain|bias" + q])}
        for q in "12": bias[q][t["many"]] = [ids[int(i)] for i in st["source_id" + q][t["many"]]]
        J["cat"] = {k: v for k, v in D.pairs(st, bias, vector=False).items() if k in W.COLS}; r.append(fit("many_gaia_offset", t["many"]))
    json.dump(r, open(os.path.join(Q.BIG, f"draw_{k0}.json"), "w")); print("\n".join(str(x) for x in r[:3] + r[-3:]))


if __name__ == "__main__": main(*map(int, sys.argv[1:4]))

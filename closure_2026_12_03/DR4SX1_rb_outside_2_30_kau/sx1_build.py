#!/usr/bin/env python3
"""DR4SX1 sample U (criteria FROZEN_CRITERIA.md section 1, committed alone first): the frozen builder's stage G on the builder's
own stage F with ONE line of frozen_cuts changed (separation window 0.3-100 kAU), cut 12 and the vtilde-error cut not applied,
cut 13 from the builder's extract fallback (third_star_flags, with the shell rule's neighbour filter).

Distance first: d = (1000/p1 + 1000/p2)/2 for every stage-F candidate, and ONLY candidates with d < 250 pc are passed on
(asserted) before frozen_cuts forms v_perp.  Nothing at d >= 250 pc gets a velocity, proper-motion difference or vtilde here.

K4: the wrapped frozen_cuts with the separation line left at 2-30 kAU and cut 12 patched as DP6's A17 patch does reproduces the
registered G8 cut flow from "d<250" through "NSS screen".  K4b: a replica of the cut masks (for the per-bin cut flow) equals
frozen_cuts' own flow and keep mask exactly.

Writes the catalogue of sample U (with velocities; git-ignored scratch) and sx1_build.json / .out (counts, flows, overlaps).
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import copy, csv, hashlib, inspect, json, os, socket, time
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4SX1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
EXT = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract")
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1")
CAT250 = os.path.join(REL, "wide_binaries_dr4.csv")
OUT_CSV = os.path.join(SCR, "sx1_sample_U.csv")
PREP = os.path.join(ROOT, "prep_2026/gaia_dr4_prep")
for p in (os.path.join(PREP, "catalog_builder"), PREP, os.path.join(PREP, "dr4_ready_1")):
    if p not in sys.path:
        sys.path.insert(0, p)
import build_catalog as B  # noqa: E402  (read-only; frozen)
import wide_binary_pipeline as wbp  # noqa: E402  (read-only)
sys.path.insert(0, os.path.join(ROOT, "dr4_push_2026_11_05/DP6_cut12_wiring"))
import a17_cut12 as A17  # noqa: E402  (read-only: patched_source, _make_nss; install() is never called)
import cut12_nss_union as U12  # noqa: E402  (read-only)
from sklearn.neighbors import BallTree  # noqa: E402

SEP_LINE = '"2<s<30 kAU": (sep_au > 2000) & (sep_au < 30000),'
SEP_NEW = '"0.3<s<100 kAU": (sep_au > 300) & (sep_au < 100000),'
DMAX = 250.0
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 70.0, 100.0]
G8_FLOW = [("d<250", 104007), ("plx S/N>=40 both", 94624), ("plx consistency", 82920), ("2<s<30 kAU", 13141),
           ("RUWE<1.4 both", 9963), ("ipd_frac_multi_peak<=2 both", 9822), ("mass range", 9816), ("RV screen", 9543),
           ("NSS screen", 8951)]
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def wrapped_frozen_cuts(src_fn_source, extra_ns=None, new_sep=SEP_NEW):
    """frozen_cuts from its own source text with the separation line replaced (asserted once), executed in a COPY of the builder's
    namespace (the builder module itself is not changed)."""
    src = src_fn_source
    assert src.count(SEP_LINE) == 1, "the separation line is not found exactly once: refusing to wrap"
    if new_sep is not None:
        src = src.replace(SEP_LINE, new_sep)
    ns = dict(B.__dict__)
    if extra_ns:
        ns.update(extra_ns)
    exec(compile(src, "<DR4SX1 frozen_cuts, separation window changed>", "exec"), ns)
    return ns["frozen_cuts"]


def third_star_flags_shellsafe(S, a, b, plx):
    """the frozen builder's third_star_flags (cut 13 extract fallback), maths copied line for line, plus ONE filter: a neighbour js
    whose mean distance with the primary k is >= 250 pc is dropped before its proper-motion difference is formed (shell rule)."""
    coords = np.vstack([np.radians(S["dec"]), np.radians(S["ra"])]).T
    tree = BallTree(coords, leaf_size=20, metric="haversine")
    flags = np.zeros(len(a), bool)
    n_dropped = 0
    for comp in (a, b):
        th = 30000.0 / (1000 / S["parallax"][a]) * np.pi / 180 / 3600
        inds, dd = tree.query_radius(coords[comp], r=th, return_distance=True)
        for i, (js, d) in enumerate(zip(inds, dd)):
            js = js[(js != a[i]) & (js != b[i])]
            k = a[i]
            near = 0.5 * (1000 / plx[k] + 1000 / plx[js]) < DMAX          # shell rule (the only addition)
            n_dropped += int((~near).sum())
            js = js[near]
            if len(js) == 0:
                continue
            thk = B.ang_sep_arcsec(S["ra"][k], S["dec"][k], S["ra"][js], S["dec"][js])
            dpar = np.abs(S["parallax"][k] - S["parallax"][js]) / np.hypot(S["parallax_error"][k], S["parallax_error"][js])
            dmu, sdmu = B.delta_mu_and_sigma(S["pmra"][k], S["pmdec"][k], S["pmra"][js], S["pmdec"][js],
                                             S["pmra_error"][k], S["pmdec_error"][k],
                                             S["pmra_error"][js], S["pmdec_error"][js])
            with np.errstate(divide="ignore"):
                orb = np.where(thk > 0, 0.44428 * S["parallax"][k] ** 1.5 * thk ** -0.5, 1e9)
            hit = (dpar < 3) & (dmu < orb + 2 * sdmu) & (S["phot_g_mean_mag"][js] < 20)
            flags[i] |= bool(hit.any())
    return flags, n_dropped


def replica_masks(S, a, b, R, third, av_ok, smin_au=300.0, smax_au=100000.0):
    """the frozen cut formulas replicated (for the per-bin cut flow only; checked equal to frozen_cuts' own flow and keep)."""
    p1, p2 = S["parallax"][a], S["parallax"][b]
    d1, d2 = 1000 / p1, 1000 / p2
    dist = 0.5 * (d1 + d2)
    sd = np.hypot(1000 * S["parallax_error"][a] / p1 ** 2, 1000 * S["parallax_error"][b] / p2 ** 2)
    th = B.ang_sep_arcsec(S["ra"][a], S["dec"][a], S["ra"][b], S["dec"][b])
    sep_au = 1000 / p1 * th
    g1, g2 = S["phot_g_mean_mag"][a], S["phot_g_mean_mag"][b]
    MG1, MG2 = g1 - 5 * np.log10(dist / 10), g2 - 5 * np.log10(dist / 10)
    Mt = wbp.mass_of_MG(MG1) + wbp.mass_of_MG(MG2)
    vc = np.sqrt(wbp.G * Mt * wbp.MSUN / (sep_au * wbp.AU)) / 1e3
    rv1, rv2 = S["radial_velocity"][a], S["radial_velocity"][b]
    erv = np.hypot(S["radial_velocity_error"][a], S["radial_velocity_error"][b])
    both = np.isfinite(rv1) & np.isfinite(rv2)
    rv_bad = both & (np.abs(rv1 - rv2) > np.maximum(3 * erv, 3 * vc))
    cut = [("|b|>15", np.abs(S["b"][a]) > 15), ("G<17 both", (g1 < 17) & (g2 < 17)), ("d<250", dist < 250),
           ("plx S/N>=40 both", (p1 / S["parallax_error"][a] >= 40) & (p2 / S["parallax_error"][b] >= 40)),
           ("plx consistency", np.abs(d1 - d2) < np.minimum(4 * sd, 8)), ("sep window", (sep_au > smin_au) & (sep_au < smax_au)),
           ("RUWE<1.4 both", (S["ruwe"][a] < 1.4) & (S["ruwe"][b] < 1.4)),
           ("ipd_frac_multi_peak<=2 both", (S["ipd_frac_multi_peak"][a] <= 2) & (S["ipd_frac_multi_peak"][b] <= 2)),
           ("mass range", (Mt > 0.464) & (Mt < 4.31)), ("RV screen", ~rv_bad),
           ("NSS screen", ~((S["non_single_star"][a] > 0) | (S["non_single_star"][b] > 0))),
           ("triple search", ~third), ("R_chance<0.01", R < 0.01), ("A_V<0.5", av_ok)]
    return cut, sep_au / 1e3, th


def main():
    t0 = time.time()
    os.makedirs(SCR, exist_ok=True)
    lines, res = [], {}
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4SX1 sample U build (POST HOC, information only). " + HDR)
    F = np.load(os.path.join(EXT, "stage_F.npz"))
    a_all, b_all, R_all = F["a"], F["b"], F["R"]
    Az = np.load(os.path.join(EXT, "stage_A.npz"))
    S = {k: Az[k] for k in Az.files}
    # ---------------------------------------------------------------- the distance cut, FIRST
    dist_all = 0.5 * (1000 / S["parallax"][a_all] + 1000 / S["parallax"][b_all])
    near = dist_all < DMAX
    a, b, R = a_all[near], b_all[near], R_all[near]
    del dist_all
    dist = 0.5 * (1000 / S["parallax"][a] + 1000 / S["parallax"][b])
    assert np.all(dist < DMAX), "DISTANCE CUT NOT APPLIED"
    P(f"  stage F candidates {len(a_all):,d}; kept with d < 250 pc (asserted) {len(a):,d}; the rest are never passed on")
    res.update(n_candidates=int(len(a_all)), n_d_lt_250=int(len(a)), stage_F_sha256=sha256(os.path.join(EXT, "stage_F.npz")))
    S["non_single_star"] = np.zeros(len(S["source_id"]), np.int64)          # cut 12 NOT APPLIED in sample U
    av = np.load(os.path.join(EXT, "AV_sfd98.npz"))["av"]
    av_ok = (av[a] < 0.5) & (av[b] < 0.5)
    src = inspect.getsource(B.frozen_cuts)
    res["frozen_cuts_source_sha256"] = hashlib.sha256(src.encode()).hexdigest()
    # ---------------------------------------------------------------- K4: window 2-30, cut 12 as DP6's A17 patch
    man = json.load(open(os.path.join(REL, "manifest_dr4.json")))
    c12 = copy.deepcopy(man["cut12_nss"])
    srcK4 = A17.patched_source(B.frozen_cuts)
    fcK4 = wrapped_frozen_cuts(srcK4, {"_DP6_NSS": A17._make_nss(c12, "A17_primary")}, new_sep=None)
    _, flowK4, _ = fcK4(S, a, b, R, {"third": np.zeros(len(a), bool)})
    got = dict(flowK4)
    k4 = all(got.get(n) == v for n, v in G8_FLOW)
    res["K4"] = dict(flow=flowK4, registered=G8_FLOW, PASS=bool(k4))
    P("  K4 (window 2-30 kAU, cut 12 as A17): " + ", ".join(f"{n} {got.get(n)}" for n, _ in G8_FLOW) + f" -> {'PASS' if k4 else 'FAIL'}")
    if not k4:
        json.dump(res, open(os.path.join(HERE, "sx1_build.json"), "w"), indent=1, default=str)
        open(os.path.join(HERE, "sx1_build.out"), "w").write("\n".join(lines) + "\n")
        raise SystemExit("K4 FAIL: stopping")
    del fcK4
    # ---------------------------------------------------------------- sample U: the builder's stage G order
    fcU = wrapped_frozen_cuts(src)
    extra = {"third": np.zeros(len(a), bool)}
    pre, _, _ = fcU(S, a, b, R, extra)
    idx = np.flatnonzero(pre)
    P(f"  pairs past every cut but the triple search, A_V and vtilde error: {len(idx):,d}")
    flags, ndrop = third_star_flags_shellsafe(S, a[idx], b[idx], S["parallax"])
    extra["third"][idx] = flags
    P(f"  cut 13 (extract fallback): {int(flags.sum())} flagged; neighbours dropped by the shell rule before any dmu: {ndrop}")
    extra["AV_ok"] = av_ok
    keep, flow, table = fcU(S, a, b, R, extra)
    res["flow_total"] = flow
    res["not_applied"] = ["NSS screen (cut 12): non_single_star = 0", "vtilde error (cut 15): correlations absent outside 2-30 kAU",
                          "cut 13 cone form: extract fallback instead"]
    for n, v in flow:
        P(f"    {n:30s} {v:>8,d}")
    # ---------------------------------------------------------------- K4b replica and the per-bin flow
    cuts, sk_all, th_all = replica_masks(S, a, b, R, extra["third"], av_ok)
    m = np.ones(len(a), bool); rep_flow = []
    for n, c in cuts:
        m &= c; rep_flow.append(int(m.sum()))
    k4b = (rep_flow == [v for _, v in flow]) and np.array_equal(m, keep)
    res["K4b"] = dict(replica=rep_flow, PASS=bool(k4b))
    P(f"  K4b replica of the cut masks equals frozen_cuts' flow and keep: {'PASS' if k4b else 'FAIL'}")
    if not k4b:
        raise SystemExit("K4b FAIL: stopping")
    per_bin = []
    P("  per-bin cut flow (pairs in the bin by the builder's s, cumulative):")
    P("    bin kAU       " + " | ".join(n.split()[0][:8] for n, _ in cuts[5:]))
    base = np.ones(len(a), bool)
    for n, c in cuts[:5]:
        base &= c
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        mb = base & (sk_all >= lo) & (sk_all < hi)
        seq = []
        mm = mb.copy()
        for n, c in cuts[5:]:
            mm &= c; seq.append(int(mm.sum()))
        per_bin.append(dict(lo=lo, hi=hi, after_1_5=int(mb.sum()), seq=dict(zip([n for n, _ in cuts[5:]], seq)), sumR=float(R[mm].sum()),
                            n=int(mm.sum())))
        P(f"    {lo:6.2f}-{hi:6.2f}  {int(mb.sum()):6d} -> " + " ".join(f"{x:6d}" for x in seq) + f"   sum R {R[mm].sum():.2f}")
    res["per_bin"] = per_bin
    # ---------------------------------------------------------------- write sample U
    ik = np.flatnonzero(keep)
    aa, bb = a[ik], b[ik]
    sid1, sid2 = S["source_id"][aa], S["source_id"][bb]
    cov = np.isin(sid1, np.load(os.path.join(REL, "G5_superset_ids.npz"))["source_id"]) & \
        np.isin(sid2, np.load(os.path.join(REL, "G5_superset_ids.npz"))["source_id"])
    f12, rep12 = U12.run_a17({"cut12_nss": copy.deepcopy(c12)}, sid1.astype(np.int64), sid2.astype(np.int64))
    nss12 = np.asarray(f12["A17_primary"], bool)
    reg = set()
    for r in csv.DictReader(open(CAT250)):
        reg.add((int(r["source_id1"]), int(r["source_id2"])))
    in_reg = np.array([(int(x), int(y)) in reg for x, y in zip(sid1, sid2)])
    ruwe_max = np.maximum(S["ruwe"][aa], S["ruwe"][bb])
    nrv = np.isfinite(S["radial_velocity"][aa]).astype(int) + np.isfinite(S["radial_velocity"][bb]).astype(int)
    cols = list(table)
    extra_cols = dict(theta_arcsec=th_all[ik], ruwe_max=ruwe_max, n_rv=nrv, in_registered=in_reg.astype(int),
                      g5_covered=cov.astype(int), cut12_flag=nss12.astype(int))
    tmp = OUT_CSV + ".tmp"
    with open(tmp, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols + list(extra_cols))
        for j, i in enumerate(ik):
            w.writerow([table[c][i] for c in cols] + [extra_cols[c][j] for c in extra_cols])
    os.replace(tmp, OUT_CSV)
    dcat = np.array([float(table["d_pc"][i]) for i in ik])
    assert np.all(dcat < DMAX), "a pair at d >= 250 pc reached the catalogue"
    skU = table["sep_kAU"][ik]
    res["sample_U"] = dict(n=int(len(ik)), sha256=sha256(OUT_CSV), path=os.path.relpath(OUT_CSV, ROOT), d_max=float(dcat.max()))
    P(f"  sample U: {len(ik):,d} pairs (d max {dcat.max():.2f} pc, asserted < 250), sha256 {res['sample_U']['sha256'][:16]}")
    # overlaps
    mid = (skU >= 2) & (skU < 30)
    res["overlap_registered"] = dict(U_2_30=int(mid.sum()), U_2_30_in_registered=int((mid & in_reg).sum()), registered=len(reg),
                                     U_outside_in_registered=int((~mid & in_reg).sum()))
    P(f"  U's 2-30 kAU part {mid.sum():,d} pairs, of which {int((mid & in_reg).sum()):,d} are registered pairs (registered {len(reg):,d})")
    covb = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        mb = (skU >= lo) & (skU < hi)
        covb.append(dict(lo=lo, hi=hi, n=int(mb.sum()), g5_covered=int((mb & cov).sum()), cut12_flagged_covered=int((mb & cov & nss12).sum()),
                         theta_ge4=int((mb & (th_all[ik] >= 4)).sum()), cleanest=int((mb & (ruwe_max <= 1.0127)).sum()),
                         top=int((mb & (ruwe_max > 1.0386)).sum()), with_rv_both=int((mb & (nrv == 2)).sum())))
    res["bins_U"] = covb
    P("  sample U per bin: n | G5-covered (cut-12 flagged among them) | theta >= 4 arcsec | RUWE cleanest / top third | both RVs")
    for x in covb:
        P(f"    {x['lo']:6.2f}-{x['hi']:6.2f}: {x['n']:6d} | {x['g5_covered']:6d} ({x['cut12_flagged_covered']:4d}) | {x['theta_ge4']:6d} | "
          f"{x['cleanest']:6d} / {x['top']:6d} | {x['with_rv_both']:6d}")
    # RPC1 overlap (ids and geometry only)
    from astropy.io import fits
    with fits.open(os.path.join(ROOT, "closure_2026_12_02/RPC1_resolved_pair_newtonian_control/data/rpc1_dr4_pairs.fits"), memmap=True) as h:
        d = h[1].data
        r1, r2 = np.asarray(d["source_id"], np.int64), np.asarray(d["source_id_secondary"], np.int64)
        plx, sep, sau = np.asarray(d["parallax"], float), np.asarray(d["separation"], float), np.asarray(d["separation_au"], float)
    geo = (plx > 10) & (plx < 40) & (sep >= 1000) & (sep < 4000)
    pr_all = set(zip(r1.tolist(), r2.tolist())) | set(zip(r2.tolist(), r1.tolist()))
    pr_geo = set(zip(r1[geo].tolist(), r2[geo].tolist())) | set(zip(r2[geo].tolist(), r1[geo].tolist()))
    close = (skU >= 0.3) & (skU < 2.0)
    o_all = sum((int(x), int(y)) in pr_all for x, y in zip(sid1[close], sid2[close]))
    o_geo = sum((int(x), int(y)) in pr_geo for x, y in zip(sid1[close], sid2[close]))
    res["rpc1_overlap"] = dict(U_close=int(close.sum()), in_any_rpc1_row=int(o_all), in_rpc1_rows_theta_1_4_plx_10_40=int(o_geo),
                               note="separation column read as mas (1000-4000 = 1-4 arcsec); RPC1's final 3,327 is a subset of the geometric rows")
    P(f"  RPC1 overlap: of U's {close.sum():,d} close pairs, {o_all} appear among RPC1's 44,460 archive rows, {o_geo} among its rows with "
      f"1-4 arcsec and parallax 10-40 mas (an upper bound on the overlap with its 3,327)")
    res["wall_s"] = time.time() - t0
    P(f"done in {time.time() - t0:.0f} s. " + HDR)
    json.dump(res, open(os.path.join(HERE, "sx1_build.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "sx1_build.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()

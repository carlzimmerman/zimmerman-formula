"""DR4EA1 information row EA1D1: flagged fraction of pair members by distance (INFO_ROW_EA1D1.md, registered alone as
1c4155bd49 on origin before this code and before any pair star's screen outcome existed). Information only; no word.

Modes
  power            before any flag: model skies with the draft's planning detector (section 4 of the registration);
                   writes ea1_d1_power.json / .out beside this file
  run --phase A|B  once per phase, after that phase's flags are committed (phase A after S7's commit, phase B after S5B's):
                   observed fractions (stars.npz, flags.npz; only source ids, d_pc, ok and flag_0.03 are kept) against the
                   frozen section 5.1 population through the phase's measured injection map, (a) cuts at each pair's own
                   distance, (b) cuts as if at 150 pc; writes ea1_d1_phase{A,B}.json / .out beside this file
  test --phase A|B CODE TEST ONLY (scratch output, not data): synthetic flags drawn from (a) or from (b) on the real pair
                   list, the phase B dry-run injection map; checks that each planted shape is read back

The model is ea1_power.py executed unchanged above run_sample, loaded as H4-EA loads it (ea1a_h4ea.load_power_model;
phase B swaps in DR4CS1's R pairs with ea1b_h4ea.shell_population). Population seeds as H4-EA's (11 / 12 + 100 x scale),
so (a) has H4-EA's companions; (b) re-draws the same companions (same seed) with every distance set to 150 pc and keeps only
its cut outcome. kappa = 1/2 FITTED; footings never pooled; the 250 pc sample and the shell are never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, json, os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import ea1a_h4ea as HA      # noqa: E402  (read-only: model loader and injection-map reader)
import ea1b_h4ea as HB      # noqa: E402  (read-only: shell population)
sys.path.pop(0)

FAR = 0.03
D_REF = 150.0
SLICES = {"A": [0, 100, 150, 200, 250], "B": [250, 300, 350, 400, 450, 500]}
SEED_BOOT, SEED_SKY = 20261214, 20261215
N_BOOT, N_SKY = 1000, 1000
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
PH = {"A": dict(data=DATA, cat=REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02" / "wide_binaries_dr4.csv",
                pop_seed=11, label="POST HOC (the 250 pc velocities have been seen)"),
      "B": dict(data=DATA / "phaseB", cat=HB.CAT_R, pop_seed=12,
                label="registered before DR4CS1 unsealed; scored after DR4CS1's aggregate words were printed")}
TOPLINE = ("Information row EA1D1 (registered 1c4155bd49 on origin after the velocity distance trend DR4FA1 / DR4FA2 / DR4TD1 was seen, "
           "before any pair star's screen outcome existed). No word; changes no gate, statistic or word. The screen cannot "
           "separate Newton from a 10 % boost at 3 sigma, and sees only periods below about 200 yr.")
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


# ---------------------------------------------------------------- model
def load_model(phase):
    ns = HA.load_power_model()
    if phase == "B":
        HB.shell_population(ns)
    return ns


def model_stars(ns, phase, scale):
    """members of the model pairs: (a) at the true distance, (b) the same companions with the cuts at 150 pc."""
    cat, R, sim = ns["cat"], ns["R"], ns["simulate_stars"]
    idx = np.repeat(np.arange(len(cat)), R)
    d = np.asarray(cat["d_pc"], float)[idx]; s_au = np.asarray(cat["sep_kAU"], float)[idx] * 1e3
    M1, M2 = np.asarray(cat["M1_msun"], float)[idx], np.asarray(cat["M2_msun"], float)[idx]
    seed = PH[phase]["pop_seed"] + int(scale * 100)
    rng = np.random.default_rng(seed)
    A = sim(M1, d, s_au, rng, scale); B = sim(M2, d, s_au, rng, scale)
    rng = np.random.default_rng(seed)
    dref = np.full_like(d, D_REF)
    A0 = sim(M1, dref, s_au, rng, scale); B0 = sim(M2, dref, s_au, rng, scale)
    for X, Y in ((A, A0), (B, B0)):
        assert np.array_equal(X["has"], Y["has"]) and np.allclose(X["P"][X["has"]], Y["P"][Y["has"]]) \
            and np.allclose(X["m2"][X["has"]], Y["m2"][Y["has"]]), "(b) did not re-draw the same companions"
    reg_a = ~(A["reg_fail"] | B["reg_fail"]); reg_b = ~(A0["reg_fail"] | B0["reg_fail"])
    return dict(d=d, A=A, B=B, reg_a=reg_a, reg_b=reg_b, M1=M1, M2=M2, s_au=s_au, rng_seed=seed)


def p_flag_map(Mp, S, d):
    lum = (S["m2"] >= 0.08).astype(int)
    pdet = np.where(S["has"], Mp(S["m2"], S["P"], lum, S["G"], d), 0.0)
    return 1 - (1 - FAR) * (1 - pdet)


def flags_planning(ns, ms, scale):
    """the draft's planning detector, calibrated on modelled field stars exactly as run_sample does, put on the
    registration's section 2 convention (as the measured map is used): a star with a companion is flagged with
    probability 1 - (1 - FAR)(1 - det), det the planning detector's flag; a star without one with probability FAR.
    (Without this, the planning detector flags single stars below FAR, and the A >= 0 fit separates (a) from (b) by
    level, not by distance shape: seen in a first, uncommitted power run, DEPARTURES D-EA1-L08.)"""
    E, sim = ns["E"], ns["simulate_stars"]
    rng = np.random.default_rng(ms["rng_seed"] + 7)
    F = sim(np.concatenate([ms["M1"], ms["M2"]])[:60000], np.concatenate([ms["d"], ms["d"]])[:60000], np.full(60000, 5e4), rng, scale)
    fmask = ~(F["ruwe_bad"] | F["ipd"])
    det = E.Detector(FAR); det.calibrate({k: F[k][fmask] for k in ("D1", "D2", "D3")})
    out = []
    for S in (ms["A"], ms["B"]):
        f = det.flag(S).astype(float)
        out.append(np.where(S["has"], 1 - (1 - FAR) * (1 - f), FAR))
    return out[0], out[1]


def model_fractions(ms, pa, pb, edges):
    out = {}
    for v, reg in (("a", ms["reg_a"]), ("b", ms["reg_b"])):
        f, n = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = reg & (ms["d"] >= lo) & (ms["d"] < hi)
            f.append(float((pa[m].sum() + pb[m].sum()) / max(2 * m.sum(), 1))); n.append(int(2 * m.sum()))
        out[v] = np.array(f); out["n_" + v] = n
    out["frac_pairs_with_companion_after_cuts"] = {
        v: [float((ms["A"]["has"] | ms["B"]["has"])[reg & (ms["d"] >= lo) & (ms["d"] < hi)].mean())
            if (reg & (ms["d"] >= lo) & (ms["d"] < hi)).any() else float("nan") for lo, hi in zip(edges[:-1], edges[1:])]
        for v, reg in (("a", ms["reg_a"]), ("b", ms["reg_b"]))}
    return out


# ---------------------------------------------------------------- comparison
def fit(y_obs, sig, f_field, f_model):
    x = f_model - FAR; y = y_obs - f_field; w = 1.0 / np.maximum(sig, 1e-6) ** 2
    A = max(0.0, float((w * x * y).sum() / max((w * x * x).sum(), 1e-300)))
    return A, float((w * (y - A * x) ** 2).sum())


def compare(y_obs, sig, f_field, fm):
    Aa, ca = fit(y_obs, sig, f_field, fm["a"]); Ab, cb = fit(y_obs, sig, f_field, fm["b"])
    return dict(A_a=Aa, chi2_a=ca, A_b=Ab, chi2_b=cb, dof=len(y_obs) - 1, dchi2=cb - ca)


def reading(dc):
    if dc >= 9: return "the flagged fraction follows the mechanism's distance shape"
    if dc <= -9: return "it follows the no-mechanism shape"
    return "not separated"


# ---------------------------------------------------------------- observed
def pairs_of(cat_csv):
    with open(cat_csv) as fh:
        r = csv.reader(fh); hdr = next(r)
        i1, i2, idd = hdr.index("source_id1"), hdr.index("source_id2"), hdr.index("d_pc")
        rows = [(int(x[i1]), int(x[i2]), float(x[idd])) for x in r]      # only these three columns are kept
    a = np.array(rows, dtype=object)
    return np.array(a[:, 0], np.int64), np.array(a[:, 1], np.int64), np.array(a[:, 2], float)


def observed(data_dir, cat_csv, edges, stars=None, flags=None):
    T = stars if stars is not None else np.load(data_dir / "stars.npz")
    F = flags if flags is not None else np.load(data_dir / "flags.npz")
    sid = np.asarray(T["source_id"]); assert np.array_equal(sid, np.asarray(F["source_id"]))
    ok = np.asarray(T["ok"], bool); fl = np.asarray(F[f"flag_{FAR}"], bool)
    s1, s2, d = pairs_of(cat_csv)

    def look(x):
        i = np.clip(np.searchsorted(sid, x), 0, len(sid) - 1); have = sid[i] == x
        return have & ok[i], have & ok[i] & fl[i]
    e1, f1 = look(s1); e2, f2 = look(s2)
    E2 = np.stack([e1, e2], 1).astype(float); F2 = np.stack([f1, f2], 1).astype(float)
    sl = np.digitize(d, edges) - 1
    ns_ = len(edges) - 1

    def fr(ix):
        e = np.bincount(sl[ix], weights=E2[ix].sum(1), minlength=ns_ + 1)[:ns_]
        f = np.bincount(sl[ix], weights=F2[ix].sum(1), minlength=ns_ + 1)[:ns_]
        return f / np.maximum(e, 1), e
    inr = (sl >= 0) & (sl < ns_)
    base = np.flatnonzero(inr)
    y, nev = fr(base)
    rng = np.random.default_rng(SEED_BOOT)
    bs = np.array([fr(rng.choice(base, len(base), replace=True))[0] for _ in range(N_BOOT)])
    sig = bs.std(axis=0, ddof=1)
    # field stars in the same slices (distance from the base-extract parallax kept in stars.npz)
    ffrac, fn = [], []
    if "in_field" in T and "cat_parallax" in T:
        infield = np.asarray(T["in_field"], bool) & ok
        dfield = 1000.0 / np.asarray(T["cat_parallax"], float)
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = infield & (dfield >= lo) & (dfield < hi)
            fn.append(int(m.sum())); ffrac.append(float(fl[m].mean()) if m.sum() >= 50 else float("nan"))
    else:
        ffrac, fn = [float("nan")] * ns_, [0] * ns_
    counts = dict(pairs=int(len(s1)), pairs_in_slices=int(inr.sum()), members_evaluable=int(E2[inr].sum()),
                  members_without_rows_or_not_ok=int(2 * inr.sum() - E2[inr].sum()))
    return dict(y=y, sig=sig, n_eval=nev.astype(int).tolist(), field=ffrac, field_n=fn, counts=counts)


# ---------------------------------------------------------------- modes
def do_power():
    res = dict(rule="registration section 4: model skies, binomial draws on the catalogue's member counts per slice, the "
                    "draft's planning detector (the measured injection map does not exist yet); field fraction = FAR",
               seed_sky=SEED_SKY, n_sky=N_SKY, phases={})
    P("DR4EA1 information row EA1D1, POWER (before any flag; planning detector)"); P(TOPLINE)
    for phase in ("A", "B"):
        ns = load_model(phase); edges = SLICES[phase]
        _, _, dcat = pairs_of(PH[phase]["cat"])
        nmem = np.array([2 * int(((dcat >= lo) & (dcat < hi)).sum()) for lo, hi in zip(edges[:-1], edges[1:])])
        res["phases"][phase] = {"members_per_slice": nmem.tolist(), "scales": {}}
        P(f"\n[phase {phase}] slices {edges} pc; catalogue members per slice {nmem.tolist()}")
        for scale in (1.0, 0.5, 1.5):
            ms = model_stars(ns, phase, scale)
            pa, pb = flags_planning(ns, ms, scale)
            fm = model_fractions(ms, pa, pb, edges)
            rng = np.random.default_rng(SEED_SKY + int(scale * 100) + (0 if phase == "A" else 1000))
            share = {}
            for truth in ("a", "b"):
                dcs = []
                for _ in range(N_SKY):
                    y = rng.binomial(nmem, fm[truth]) / np.maximum(nmem, 1)
                    sig = np.sqrt(np.maximum(y * (1 - y), 1.0 / np.maximum(nmem, 1)) / np.maximum(nmem, 1))
                    dcs.append(compare(y, sig, np.full(len(y), FAR), fm)["dchi2"])
                dcs = np.array(dcs)
                share[truth] = float((dcs >= 9).mean() if truth == "a" else (dcs <= -9).mean())
                share["median_dchi2_" + truth] = float(np.median(dcs))
            power_ok = min(share["a"], share["b"]) >= 0.5
            res["phases"][phase]["scales"][str(scale)] = dict(f_a=fm["a"].tolist(), f_b=fm["b"].tolist(),
                companion_after_cuts=fm["frac_pairs_with_companion_after_cuts"], share=share, power=bool(power_ok))
            P(f"  x {scale}: flagged fraction (a) {np.round(fm['a'], 4).tolist()}  (b) {np.round(fm['b'], 4).tolist()}")
            P(f"          pairs with a companion after the cuts (a) {np.round(fm['frac_pairs_with_companion_after_cuts']['a'], 3).tolist()}"
              f"  (b) {np.round(fm['frac_pairs_with_companion_after_cuts']['b'], 3).tolist()}")
            P(f"          (a) skies with Delta chi2 >= 9: {share['a']:.3f} (median {share['median_dchi2_a']:+.1f}); "
              f"(b) skies with Delta chi2 <= -9: {share['b']:.3f} (median {share['median_dchi2_b']:+.1f}) -> "
              f"{'power' if power_ok else 'NO POWER'}")
        res["phases"][phase]["power_x1.0"] = res["phases"][phase]["scales"]["1.0"]["power"]
    (HERE / "ea1_d1_power.json").write_text(json.dumps(res, indent=1, default=float))
    (HERE / "ea1_d1_power.out").write_text("\n".join(OUT) + "\n")
    return 0


def do_run(phase, test=None, outdir=None, mapfile=None):
    edges = SLICES[phase]; cfg = PH[phase]
    Mp = HA.Map(mapfile or (cfg["data"] / "inj_map.npz"))
    ns = load_model(phase)
    pw = json.load(open(HERE / "ea1_d1_power.json"))["phases"][phase]["power_x1.0"]
    res = dict(phase=phase, label=cfg["label"], edges=edges, FAR=FAR, power_from_planning=pw, scales={})
    P(f"DR4EA1 information row EA1D1, phase {phase}: {cfg['label']}"); P(TOPLINE)
    if not pw:
        P("NO POWER (registration section 4: the planning-detector skies did not separate (a) from (b))")
    fms = {}
    for scale in (1.0, 0.5, 1.5):
        ms = model_stars(ns, phase, scale)
        pa = p_flag_map(Mp, ms["A"], ms["d"]); pb = p_flag_map(Mp, ms["B"], ms["d"])
        fms[scale] = (ms, model_fractions(ms, pa, pb, edges), pa, pb)
    stars = flags = None
    if test:
        stars, flags = synth_flags(phase, fms[1.0], test)
    ob = observed(cfg["data"], cfg["cat"], edges, stars, flags)
    ffield = np.where(np.isfinite(ob["field"]), ob["field"], FAR)
    res["observed"] = dict(fraction=ob["y"].tolist(), sigma=ob["sig"].tolist(), members_evaluable=ob["n_eval"],
                           field_fraction=ob["field"], field_n=ob["field_n"], counts=ob["counts"])
    P(f"\nslices {edges} pc; counts {json.dumps(ob['counts'])}")
    P(f"observed flagged fraction {np.round(ob['y'], 4).tolist()} +- {np.round(ob['sig'], 4).tolist()} (members {ob['n_eval']})")
    P(f"field stars, same slices  {np.round(ob['field'], 4).tolist()} (n {ob['field_n']}; FAR used where n < 50)")
    for scale in (1.0, 0.5, 1.5):
        _, fm, _, _ = fms[scale]
        c = compare(ob["y"], ob["sig"], ffield, fm)
        res["scales"][str(scale)] = dict(f_a=fm["a"].tolist(), f_b=fm["b"].tolist(),
                                         companion_after_cuts=fm["frac_pairs_with_companion_after_cuts"], **c, reading=reading(c["dchi2"]))
        P(f"\n[multiplicity x {scale}] expected (a) {np.round(fm['a'], 4).tolist()}  (b) {np.round(fm['b'], 4).tolist()}")
        P(f"  pairs with a companion after the cuts (a) {np.round(fm['frac_pairs_with_companion_after_cuts']['a'], 3).tolist()}"
          f"  (b) {np.round(fm['frac_pairs_with_companion_after_cuts']['b'], 3).tolist()}")
        P(f"  A_a {c['A_a']:.3f} chi2_a {c['chi2_a']:.2f}; A_b {c['A_b']:.3f} chi2_b {c['chi2_b']:.2f}; dof {c['dof']}; "
          f"Delta chi2 {c['dchi2']:+.2f} -> {'NO POWER; ' if not pw else ''}{reading(c['dchi2'])}")
    c1 = res["scales"]["1.0"]
    res["reading_x1.0"] = ("NO POWER; " if not pw else "") + c1["reading"]
    P(f"\nEA1D1 phase {phase} (x 1.0, information only, no word): {res['reading_x1.0']} (Delta chi2 {c1['dchi2']:+.2f})")
    od = Path(outdir) if outdir else HERE
    od.mkdir(parents=True, exist_ok=True)
    (od / f"ea1_d1_phase{phase}.json").write_text(json.dumps(res, indent=1, default=float))
    (od / f"ea1_d1_phase{phase}.out").write_text("\n".join(OUT) + "\n")
    return res


def synth_flags(phase, fm_pack, truth):
    """CODE TEST ONLY: the real pair list with every member delivered and ok, flags drawn from version `truth` of the model's
    expected fraction in the member's slice; field stars at FAR. Not data."""
    ms, fm, _, _ = fm_pack
    s1, s2, d = pairs_of(PH[phase]["cat"])
    edges = SLICES[phase]
    sl = np.clip(np.digitize(d, edges) - 1, 0, len(edges) - 2)
    rng = np.random.default_rng(99)
    p = fm[truth][sl]
    f1, f2 = rng.uniform(0, 1, len(d)) < p, rng.uniform(0, 1, len(d)) < p
    sid = np.concatenate([s1, s2]); fl = np.concatenate([f1, f2])
    o = np.argsort(sid); sid, fl = sid[o], fl[o]
    u = np.unique(sid, return_index=True)[1]; sid, fl = sid[u], fl[u]
    T = {"source_id": sid, "ok": np.ones(len(sid), bool)}
    return T, {"source_id": sid, f"flag_{FAR}": fl}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=("power", "run", "test"))
    ap.add_argument("--phase", choices=("A", "B"))
    ap.add_argument("--truth", choices=("a", "b"), default="a")
    ap.add_argument("--outdir", default="")
    a = ap.parse_args()
    if a.mode == "power":
        return do_power()
    if a.mode == "run":
        for f in ("stars.npz", "flags.npz", "inj_map.npz"):
            assert (PH[a.phase]["data"] / f).exists(), f"missing {f}"
        do_run(a.phase)
        return 0
    assert a.outdir, "test mode writes only to a scratch --outdir"
    P("CODE TEST ONLY (synthetic flags, the phase B dry-run injection map): not data, nothing here is a result")
    r = do_run(a.phase, test=a.truth, outdir=a.outdir, mapfile=DATA / "phaseB_dry" / "inj_map.npz")
    want = "mechanism's" if a.truth == "a" else "no-mechanism"
    print(f"TEST planted ({a.truth}) -> read: {r['reading_x1.0']} | {'OK' if want in r['reading_x1.0'] or 'NO POWER' in r['reading_x1.0'] else 'MISMATCH'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""DR4CS1 harness: the frozen pipeline's gamma-hat fit and DP8's registered r_b, callable on any catalogue (criteria
FROZEN_CRITERIA.md in this folder, sections 1-2).  NEW CODE; every frozen file is imported read-only and hash-checked.

  (a) the frozen pipeline's model medians, built exactly as its main() builds them (seed 20261216, make_population(3,000,000),
      model_medians canonical then alt), cached in scratch with the rng state that main() holds after them; any catalogue's
      gamma-hat is fitted with the pipeline's own bin_medians (boot 200) / fit_gamma / GRID;
  (b) DP8's seven-bin r_b (dp8_sepbins.sepbins_data on dp8.model_population()) and the inverse-variance weighted mean of the seven
      bins (w = 1 / sig_b^2, error 1 / sqrt(sum w)), as DR4NZ1 / DR4BT1 computed it.

K0 (`python3 -B cs1_harness.py --k0`): on the 250 pc catalogue (published velocities; no star with d >= 250 pc is read) the harness
must reproduce the frozen pipeline's printed gamma-hat for both footings to within one grid step (0.0025), sigma_fit to within
10 %, and DP8's seven r_b values to within 0.002.  The primary K0 replays main()'s rng stream through its GATE, spread check,
ecc bracket and the canonical anisotropy split (the calls that consume the rng before each catalogue fit), so the catalogue fit
sees main()'s own bootstrap stream; the fast mode (independent bootstrap seeds) is printed beside it as information.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, contextlib, hashlib, importlib.util, io, json, math, os, socket, time
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4CS1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIPE = os.path.join(ROOT, "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py")
DP8F = os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py")
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02")
CAT250 = os.path.join(REL, "wide_binaries_dr4.csv")
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/cs1")
SHA_PIPE = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
SHA_DP8 = "4a38669c9ac7d3767be681e63e8011a16dbd33b3da2b7726427a0d63bb31fe2a"
HDR = ("kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


for _p, _h in ((PIPE, SHA_PIPE), (DP8F, SHA_DP8)):
    if sha256(_p) != _h:
        raise SystemExit(f"G-hash FAIL (fail closed): {os.path.relpath(_p, ROOT)} sha256 {sha256(_p)} != {_h}")
sys.path.insert(0, os.path.dirname(PIPE))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only)
sys.path.pop(0)
_spec = importlib.util.spec_from_file_location("dp8_ro_cs1", DP8F)
dp8 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(dp8)

G, MSUN, AU, KAU = wbp.G, wbp.MSUN, wbp.AU, wbp.KAU
FOOT = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
T_F = {"canonical": 1.1375, "alt": 1.1575}                 # the 250 pc gamma-hat of each footing (criteria section 0 item 3)
REG_GAMMA = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}   # pipeline_dr4_fitlines.out, 12-02
REG_RB = [0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035]       # sepbins_dr4.out, 12-02
NM_MAIN, SEED_MAIN, NDATA_MAIN = 3_000_000, 20261216, 30000
os.makedirs(SCR, exist_ok=True)


# ---------------------------------------------------------------- (a) the frozen fit
def _models_path():
    return os.path.join(SCR, f"cs1_models_{SHA_PIPE[:12]}.npz")


def build_models(verbose=True):
    """main()'s model medians (same seed, same call sequence up to model_medians, both footings); cached with main()'s rng state."""
    path = _models_path()
    if os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        st = json.loads(str(z["rng_state"]))
        return {f: (z[f + "_med"], z[f + "_sig"]) for f in FOOT}, st
    t0 = time.time()
    rng = np.random.default_rng(SEED_MAIN)
    pop_m = wbp.make_population(NM_MAIN, rng, dr4=True)
    mod_can = wbp.model_medians(pop_m, wbp.A0_CAN, wbp.GRID, rng)
    mod_alt = wbp.model_medians(pop_m, wbp.A0_ALT, wbp.GRID, rng)
    n_sel = len(pop_m["s_obs"]); del pop_m
    st = rng.bit_generator.state
    tmp = path + ".tmp.npz"
    np.savez(tmp, canonical_med=mod_can[0], canonical_sig=mod_can[1], alt_med=mod_alt[0], alt_sig=mod_alt[1],
             rng_state=json.dumps(st), n_master_selected=n_sel)
    os.replace(tmp, path)
    if verbose:
        print(f"[harness] model medians built as main() builds them: master {n_sel:,d} pairs after selection ({time.time() - t0:.0f} s)", flush=True)
    return {"canonical": mod_can, "alt": mod_alt}, st


_MOD = {}


def models():
    if not _MOD:
        m, st = build_models()
        _MOD.update(m); _MOD["_state"] = st
    return {f: _MOD[f] for f in FOOT}


def gamma_fit(gN, vt, foot, rng, mask=None):
    """the pipeline's run_fit maths (bin_medians boot 200 with the given rng, then fit_gamma on GRID); returns g, sigma_fit, kappa, bins."""
    m = np.ones(len(vt), bool) if mask is None else mask
    med, sig, cnt = wbp.bin_medians(np.log10(gN[m] / FOOT[foot]), vt[m], boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med, sig, models()[foot], wbp.GRID)
    return float(g), float(sg), float(kap), int(nb)


# ---------------------------------------------------------------- (b) DP8's r_b
_DP8 = {}


def dp8_model():
    if not _DP8:
        path = os.path.join(SCR, f"cs1_dp8model_{SHA_DP8[:12]}.npz")
        if os.path.exists(path):
            z = np.load(path); _DP8.update(skm=z["skm"], vt1=z["vt1"])
        else:
            _, skm, vt1 = dp8.model_population()
            tmp = path + ".tmp.npz"; np.savez(tmp, skm=skm, vt1=vt1); os.replace(tmp, path)
            _DP8.update(skm=skm, vt1=vt1)
    return _DP8["skm"], _DP8["vt1"]


def wmean(r, s):
    r, s = np.asarray(r, float), np.asarray(s, float)
    ok = np.isfinite(r) & np.isfinite(s) & (s > 0)
    w = 1.0 / s[ok] ** 2
    return float(np.sum(r[ok] * w) / np.sum(w)), float(1.0 / math.sqrt(np.sum(w)))


def rb_stat(sk, vt, mask=None, nmin=0):
    """DP8's registered seven-bin r_b (its own boot 100, seed 5) and the inverse-variance weighted mean of the seven bins.
    nmin > 0 (ladder-rung shifts only, DEPARTURES D-CS1-20): bins with fewer than nmin pairs are left out of the weighted mean."""
    m = np.ones(len(vt), bool) if mask is None else mask
    skm, vt1 = dp8_model()
    with np.errstate(invalid="ignore", divide="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            rows = dp8.sepbins_data(sk[m], vt[m], skm, vt1)
    r = np.array([x["ratio"] for x in rows]); s = np.array([x["sig_med"] for x in rows]); n = np.array([x["n"] for x in rows])
    use = n >= max(nmin, 1)
    wm, we = wmean(np.where(use, r, np.nan), np.where(use, s, np.nan))
    return dict(rb=r.tolist(), sig=s.tolist(), n=n.tolist(), wmean=wm, werr=we)


def read_catalogue(path):
    """sep_kAU (DP8's s) and the pipeline's own ingest_csv (gN, vtilde, extra columns)."""
    gN, vt, extra = wbp.ingest_csv(path)
    s, _ = dp8.read_catalogue(path)
    return s, gN, vt, extra


# ---------------------------------------------------------------- main()'s rng stream up to the catalogue fit
def replay_to_catalogue(state, n_data=NDATA_MAIN):
    """consume main()'s rng exactly as its GATE, spread check and ecc bracket do (stdout discarded); returns the rng main() hands
    to the catalogue fit."""
    rng = np.random.default_rng(); rng.bit_generator.state = state
    mod = models()
    mod_can, mod_alt = mod["canonical"], mod["alt"]
    with contextlib.redirect_stdout(io.StringIO()):
        for ginj in (1.00, wbp.GAMMA_TARGET, wbp.GAMMA_TARGET_ALT, wbp.GAMMA_MOND):
            pop_d = wbp.make_population(int(n_data * 2.7), rng, dr4=True)
            keep = rng.permutation(len(pop_d['s_obs']))[:n_data]
            pop_d = {k: v[keep] for k, v in pop_d.items()}
            vt_d = wbp.vtilde_of(pop_d, ginj, wbp.A0_CAN)
            wbp.run_fit(np.log10(pop_d['g_proj'] / wbp.A0_CAN), vt_d, mod_can, rng, "r")
            wbp.run_fit(np.log10(pop_d['g_proj'] / wbp.A0_ALT), vt_d, mod_alt, rng, "r")
        for _ in range(8):
            pop_d = wbp.make_population(int(n_data * 2.7), rng, dr4=True)
            keep = rng.permutation(len(pop_d['s_obs']))[:n_data]
            pop_d = {k: v[keep] for k, v in pop_d.items()}
            vt_d = wbp.vtilde_of(pop_d, wbp.GAMMA_TARGET, wbp.A0_CAN)
            med_d, sig_d, _ = wbp.bin_medians(np.log10(pop_d['g_proj'] / wbp.A0_CAN), vt_d, boot=200, rng=rng)
            wbp.fit_gamma(med_d, sig_d, mod_can, wbp.GRID)
        pop_f = wbp.make_population(int(n_data * 2.7), rng, dr4=True, ecc='flat')
        keep = rng.permutation(len(pop_f['s_obs']))[:n_data]
        pop_f = {k: v[keep] for k, v in pop_f.items()}
        vt_f = wbp.vtilde_of(pop_f, wbp.GAMMA_TARGET, wbp.A0_CAN)
        wbp.run_fit(np.log10(pop_f['g_proj'] / wbp.A0_CAN), vt_f, mod_can, rng, "r")
    return rng


def fit_catalogue_as_main(path):
    """the catalogue fit with main()'s own rng stream: canonical fit, then (as main() does) the canonical anisotropy split, which
    consumes the rng, then the alt fit.  Returns {foot: (g, sigma_fit, kappa, bins)}."""
    m, st = models(), _MOD["_state"]
    rng = replay_to_catalogue(st)
    s, gN, vt, extra = read_catalogue(path)
    out = {}
    out["canonical"] = gamma_fit(gN, vt, "canonical", rng)
    with contextlib.redirect_stdout(io.StringIO()):
        wbp.anisotropy_split(gN, vt, extra, m["canonical"], rng, wbp.A0_CAN, "r")
    out["alt"] = gamma_fit(gN, vt, "alt", rng)
    return out


def k0(fast_seeds=8):
    t0 = time.time()
    lines = []
    P = lambda s_: (print(s_, flush=True), lines.append(s_))
    P("DR4CS1 harness K0 (equivalence on the 250 pc catalogue; published velocities; no star with d >= 250 pc is read)")
    P(f"  frozen pipeline sha256 {SHA_PIPE[:16]}... ; dp8_sepbins sha256 {SHA_DP8[:16]}... ; catalogue {os.path.relpath(CAT250, ROOT)} "
      f"sha256 {sha256(CAT250)[:16]}")
    models()
    s, gN, vt, extra = read_catalogue(CAT250)
    assert np.max([float(r) for r in np.genfromtxt(CAT250, delimiter=",", names=True)["d_pc"]]) < 250.0
    res = {"replay": {}, "fast": {}, "dp8": {}}
    ex = fit_catalogue_as_main(CAT250)
    ok_g = True
    for f in FOOT:
        g, sg, kap, nb = ex[f]
        rg, rs = REG_GAMMA[f]
        okf = abs(g - rg) <= 0.0025 + 1e-9 and abs(sg / rs - 1) <= 0.10
        ok_g &= okf
        res["replay"][f] = dict(gamma=g, sigma_fit=sg, kappa=kap, bins=nb, registered=[rg, rs], ok=okf)
        P(f"  [replay of main()'s rng] {f:9s} gamma-hat {g:.4f} +- {sg:.4f} (kappa {kap:.4f}, bins {nb}); printed 12-02 {rg:.4f} +- {rs:.4f} -> "
          f"{'PASS' if okf else 'FAIL'}")
    for f in FOOT:
        gs = [gamma_fit(gN, vt, f, np.random.default_rng(900 + k)) for k in range(fast_seeds)]
        g_ = np.array([x[0] for x in gs]); s_ = np.array([x[1] for x in gs])
        within = int(np.sum(np.abs(g_ - REG_GAMMA[f][0]) <= 0.0025 + 1e-9))
        res["fast"][f] = dict(gammas=g_.tolist(), sigmas=s_.tolist(), within_one_step=within)
        P(f"  [fast mode, information] {f:9s} {fast_seeds} bootstrap seeds: gamma-hat {g_.min():.4f}-{g_.max():.4f} (mean {g_.mean():.4f}); "
          f"sigma_fit {s_.min():.4f}-{s_.max():.4f}; within one grid step of the printed value in {within} of {fast_seeds}")
    rb = rb_stat(s, vt)
    d = np.abs(np.array(rb["rb"]) - np.array(REG_RB))
    ok_rb = bool(np.all(d <= 0.002))
    res["dp8"] = dict(rb=rb, max_abs_diff=float(d.max()), ok=ok_rb)
    P("  [DP8] r_b " + " ".join(f"{v:+.4f}" for v in rb["rb"]) + f"; printed 12-02 " + " ".join(f"{v:+.4f}" for v in REG_RB) +
      f"; max |diff| {d.max():.1e} -> {'PASS' if ok_rb else 'FAIL'}")
    P(f"  [DP8] inverse-variance weighted mean of the seven bins {rb['wmean']:+.4f} +- {rb['werr']:.4f} (DR4NZ1: +0.0438 +- 0.0092)")
    ok = bool(ok_g and ok_rb)
    res["K0_PASS"] = ok
    P(f"K0 {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s).  " + HDR)
    json.dump(res, open(os.path.join(HERE, "cs1_harness_k0.json"), "w"), indent=1)
    open(os.path.join(HERE, "cs1_harness_k0.out"), "w").write("\n".join(lines) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--k0", action="store_true")
    a = ap.parse_args()
    if a.k0:
        sys.exit(k0())
    ap.print_help()

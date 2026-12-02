#!/usr/bin/env python3
"""BMS1 Part A propagation (FROZEN_CRITERIA.md A5): mass-scale ratio r(M_G) -> gamma-hat shift, per footing.

  python3 -B bms1_propagate.py --scale SCALE.json --work DIR [--proxy CSV] [--draws 20]

Perturbed catalogues: M_i' = M_i * r(M_G,i), M_G,i = MG_of_mass(M_i), ln r linear between bin centres, constant beyond
the outer evaluable centres. One child process (nice 15; VET1's heavy-job / release-window gate, imported unchanged)
loads the frozen pipeline by path (sha256 checked), runs its main() on the proxy exactly as O9 does, records for each
footing the model and the RNG state handed to run_fit, then refits the baseline and every perturbed catalogue with
the pipeline's own run_fit, same model, RNG restored. K1: baseline refit == main(). K2: sub-grid argmin == fit_gamma's.
"""
import sys
sys.dont_write_bytecode = True
import argparse, copy, csv, hashlib, importlib.util, io, json, os, subprocess, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026" / "gaia_dr4_prep" / "wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
VET1 = REPO / "closure_2026_12_01" / "VET1_dr4_information_vetoes" / "vet1_rows.py"
VET1_SHA = "3bea8581747aadf090c05bd4324dc129994112a8ee50938e33ad181c1ea6fd89"
PROXY = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract" / "wide_binaries_dr3.csv"
PROXY_SHA = "6fff64d964ebaa72773f22a3ca4adf1325fab0d2251771436644e91988225fdd"
SEED = 20261202
FOOT = {"catalog [a0 canonical]": "canonical", "catalog [a0 alt footing]": "alt"}


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(path, want, name):
    if sha(path) != want: raise SystemExit(f"{name} sha256 mismatch")
    sp = importlib.util.spec_from_file_location(name, str(path))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


# ---------------------------------------------------------------- child
def subgrid(mod_tuple, med_d, sig_d, grid):
    """Copy of fit_gamma's chi2 lines; parabola through the minimum and its neighbours."""
    mod_med, mod_sig = mod_tuple
    sig_d = np.sqrt(sig_d ** 2 + mod_sig ** 2)
    ANCHOR = np.array([-1.5, -1.1, -0.8, -0.5, -0.2, 0.1, 0.5, 1.0]) >= 0.5
    ok = np.isfinite(med_d) & np.isfinite(sig_d) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & ANCHOR, ok & ~ANCHOR
    if anc.sum() < 1 or dep.sum() < 2: anc, dep = ok, ok
    da, sa, Ma = med_d[anc], sig_d[anc], mod_med[:, anc]
    dd, sd, Md = med_d[dep], sig_d[dep], mod_med[:, dep]
    k_hat = (Ma * da / sa ** 2).sum(1) / (Ma ** 2 / sa ** 2).sum(1)
    vk = 1.0 / (Ma ** 2 / sa ** 2).sum(1)
    A = (Md ** 2 / sd ** 2).sum(1) + 1.0 / vk
    B = (Md * dd / sd ** 2).sum(1) + k_hat / vk
    chi2 = ((dd ** 2 / sd ** 2).sum() + k_hat ** 2 / vk) - B ** 2 / A
    i0 = int(np.argmin(chi2)); h = grid[1] - grid[0]
    if 0 < i0 < len(grid) - 1:
        cm, c0, cp = chi2[i0 - 1], chi2[i0], chi2[i0 + 1]
        den = cm - 2 * c0 + cp
        x = grid[i0] + (0.5 * h * (cm - cp) / den if den > 0 else 0.0)
    else:
        x = grid[i0]
    return float(grid[i0]), float(x)


def child(proxy, cats, out):
    P = load(PIPE, PIPE_SHA, "wbp_frozen")
    rec, orig = {}, P.run_fit
    def wrap(data_logy, data_vt, m, rng, label, kap_note=""):
        st = copy.deepcopy(rng.bit_generator.state)
        r = orig(data_logy, data_vt, m, rng, label, kap_note)
        if label in FOOT and label not in rec:
            rec[label] = {"mod": m, "state": st, "g": float(r[0]), "sg": float(r[1])}
        return r
    P.run_fit = wrap
    sys.argv = [str(PIPE), "--catalog", str(proxy)]
    try: P.main()
    except SystemExit: pass
    P.run_fit = orig
    a0 = {"canonical": P.A0_CAN, "alt": P.A0_ALT}
    res = {"main": {FOOT[k]: [v["g"], v["sg"]] for k, v in rec.items()}, "fits": {}}
    for name, path in [("baseline", proxy)] + list(cats):
        gN, vt, _ = P.ingest_csv(str(path))
        res["fits"][name] = {}
        for lab, v in rec.items():
            f = FOOT[lab]
            rng = np.random.default_rng(); rng.bit_generator.state = copy.deepcopy(v["state"])
            g, sg, med_d, sig_d, cnt = orig(np.log10(gN / a0[f]), vt, v["mod"], rng, lab + " BMS1 " + name)
            gg, gs = subgrid(v["mod"], med_d, sig_d, P.GRID)
            res["fits"][name][f] = {"g": float(g), "sg": float(sg), "g_grid_copy": gg, "g_sub": gs}
    json.dump(res, open(out, "w"), indent=1)


# ---------------------------------------------------------------- parent
def lnr_fn(scale):
    b = [r for r in scale["bins"] if "mu" in r]
    xc = np.array([0.5 * (r["lo"] + r["hi"]) for r in b]); mu = np.array([r["mu"] for r in b])
    sg = np.array([r["sigma_mu"] for r in b])
    return xc, mu, sg


def perturb(proxy, path, f):
    from importlib import util
    P = load(PIPE, PIPE_SHA, "wbp_frozen_p")
    with open(proxy, newline="") as fh:
        rd = csv.reader(fh); hdr = next(rd); rows = list(rd)
    i1, i2 = hdr.index("M1_msun"), hdr.index("M2_msun")
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(hdr)
    for r in rows:
        r = list(r)
        for i in (i1, i2):
            m = float(r[i]); r[i] = repr(m * float(f(P.MG_of_mass(m))))
        w.writerow(r)
    Path(path).write_text(buf.getvalue())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scale"); ap.add_argument("--work", required=True)
    ap.add_argument("--proxy", default=str(PROXY)); ap.add_argument("--draws", type=int, default=20)
    ap.add_argument("--_child", nargs=3)
    a = ap.parse_args()
    if a._child:
        cats = json.load(open(a._child[1])); child(a._child[0], cats, a._child[2]); return 0
    if Path(a.proxy) == PROXY and sha(PROXY) != PROXY_SHA: raise SystemExit("proxy sha256 mismatch")
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    cats = []
    def add(name, f):
        p = work / f"proxy_{name}.csv"; perturb(a.proxy, p, f); cats.append((name, str(p)))
    for r in (0.90, 0.95, 1.05):
        add(f"flat_{r:.2f}", lambda mg, r=r: r)
    meta = {}
    if a.scale:
        sc = json.load(open(a.scale))["primary_per_component"]
        xc, mu, sg = lnr_fn(sc)
        meta = {"centres": xc.tolist(), "mu": mu.tolist(), "sigma_mu": sg.tolist(), "sample": sc["sample"]}
        if len(xc):
            add("central", lambda mg: np.exp(np.interp(mg, xc, mu)))
            if "lnr_sample" in sc["sample"]:
                rs = np.exp(sc["sample"]["lnr_sample"]); add("flat_sample", lambda mg, rs=rs: rs)
            rng = np.random.default_rng(SEED)
            for k in range(a.draws):
                dmu = mu + sg * rng.standard_normal(len(mu))
                add(f"draw_{k:02d}", lambda mg, dmu=dmu: np.exp(np.interp(mg, xc, dmu)))
    cj = work / "cats.json"; json.dump(cats, open(cj, "w"))
    V = load(VET1, VET1_SHA, "vet1_rows_frozen")
    while True:
        ok, why = V.fit_may_start()
        if ok: break
        print(f"waiting 60 s: {why[:160]}", flush=True); time.sleep(60)
    out = work / "fits.json"
    with open(work / "child.log", "w") as fh:
        r = subprocess.run(["nice", "-n", "15", sys.executable, "-B", __file__, "--work", str(work),
                            "--_child", a.proxy, str(cj), str(out)], stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode or not out.exists(): raise SystemExit(f"child failed {r.returncode}")
    F = json.load(open(out))
    summ = {"proxy": a.proxy, "proxy_sha256": sha(a.proxy), "scale": meta, "main": F["main"], "per_footing": {}}
    allok = True
    for f in ("canonical", "alt"):
        base = F["fits"]["baseline"][f]
        k1 = abs(base["g"] - F["main"][f][0]) < 1e-12 and abs(base["sg"] - F["main"][f][1]) < 1e-12
        k2 = all(abs(v[f]["g"] - v[f]["g_grid_copy"]) < 1e-12 for v in F["fits"].values())
        row = {"K1_baseline_equals_main": k1, "K2_subgrid_argmin_equals_fit_gamma": k2,
               "baseline": base, "shifts": {}}
        for name, v in F["fits"].items():
            if name == "baseline": continue
            row["shifts"][name] = {"d_grid": v[f]["g"] - base["g"], "d_sub": v[f]["g_sub"] - base["g_sub"]}
        dr = [row["shifts"][n]["d_sub"] for n in row["shifts"] if n.startswith("draw_")]
        if dr: row["central_sigma_draws"] = float(np.std(dr, ddof=1)); row["n_draws"] = len(dr)
        row["twin_flat_090_moves_fit"] = abs(row["shifts"]["flat_0.90"]["d_sub"]) > 0
        allok &= k1 and k2 and row["twin_flat_090_moves_fit"]
        summ["per_footing"][f] = row
    summ["checks_pass"] = bool(allok)
    json.dump(summ, open(work / "propagation.json", "w"), indent=1)
    for f, row in summ["per_footing"].items():
        print(f"[{f}] base {row['baseline']['g']:.4f} (sub {row['baseline']['g_sub']:.5f}) +- {row['baseline']['sg']:.4f}; K1 {row['K1_baseline_equals_main']} K2 {row['K2_subgrid_argmin_equals_fit_gamma']}")
        for n, s in row["shifts"].items():
            if not n.startswith("draw_"): print(f"    {n:12s} d_grid {s['d_grid']:+.4f}  d_sub {s['d_sub']:+.5f}")
        if "central_sigma_draws" in row: print(f"    sigma over {row['n_draws']} draws (sub-grid): {row['central_sigma_draws']:.5f}")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())

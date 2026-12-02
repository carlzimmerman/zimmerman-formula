#!/usr/bin/env python3
"""VET1 ADDITION, OUTSIDE FROZEN_CRITERIA.md (written 2026-12-02 on the coordinator's request; post hoc; no verdict weight).

For each veto (V2, V1 under the spec's reading, and their union) the registered catalogue is split into the pairs that
SURVIVE the veto (neither star vetoed; pairs the veto cannot see are kept) and the pairs it REMOVES (either star vetoed).
For each part, beside the full sample:
  - the registered r_b: DP8's ratio per separation bin (dp8_sepbins.sepbins_data, its own bootstrap and seed, model
    population dp8.model_population), and its weighted mean over the seven bins (weights 1/sig^2, as DR4HC1's wmean);
  - the frozen pipeline's gamma-hat +- sigma_fit per footing (wide_binary_pipeline.py run unchanged through its --catalog
    path on the part's CSV, via vet1_rows.run_fit_on: same gate, same child process, sha256 checked).
Survivors of V2 differ from frozen row V2 (which is taken inside the control V2c); survivors of V1 / union equal frozen
rows V1 / V12, and those fits are re-used when a fit JSON of a byte-identical subset exists in --reuse-dir.
No word is attached to any number here. Nothing here enters, gates or replaces a frozen row, the headline or any
registered label. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, glob, importlib.util, json, math, os
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import vet1_rows as vr  # noqa: E402  (socket guard)

REPO = vr.REPO
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
_sp = importlib.util.spec_from_file_location(
    "dp8_ro", str(REPO / "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"))
dp8 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(dp8)


def wmean(a, sig):
    a, w = np.asarray(a, float), 1 / np.asarray(sig, float) ** 2
    ok = np.isfinite(a) & np.isfinite(w)
    if not ok.any(): return float("nan"), float("nan")
    return float(np.sum(a[ok] * w[ok]) / np.sum(w[ok])), float(1 / math.sqrt(np.sum(w[ok])))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--columns", required=True)
    ap.add_argument("--spec", required=True); ap.add_argument("--work-dir", required=True)
    ap.add_argument("--reuse-dir", default=None); ap.add_argument("--json-out")
    ap.add_argument("--no-fits", action="store_true")
    a = ap.parse_args(argv)
    L = []
    def log(s=""): print(s, flush=True); L.append(str(s))
    spec = json.load(open(a.spec))
    header, rows, pairs = vr.read_catalogue(a.catalog); stars = vr.read_stars(a.columns)
    rd = spec["v1"].get("reading"); v1r = spec["v1"]["readings"].get(rd) if rd else None
    e = {}
    s2 = {s: vr.v2_veto(stars.get(s, e), spec) for p in pairs for s in p}
    vetoes = {"V2": np.array([s2[x] or s2[y] for x, y in pairs])}
    if v1r and v1r.get("any_of"):
        s1 = {s: vr.v1_veto(stars.get(s, e), v1r) for p in pairs for s in p}
        vetoes["V1"] = np.array([s1[x] or s1[y] for x, y in pairs])
        vetoes["union"] = vetoes["V1"] | vetoes["V2"]
    log("VET1 ADDITION (outside the frozen criteria; post hoc; no verdict weight; no word attached)")
    log(f"catalogue {Path(a.catalog).name} sha256 {vr.sha(a.catalog)[:16]} pairs {len(pairs)}; columns "
        f"{Path(a.columns).name} sha256 {vr.sha(a.columns)[:16]}; V1 reading {rd}")
    s_d, vt_d = dp8.read_catalogue(a.catalog)
    assert len(s_d) == len(pairs)
    _, skm, vt1 = dp8.model_population()
    reuse = {}
    if a.reuse_dir:
        for f in glob.glob(os.path.join(a.reuse_dir, "*.fit.json")):
            d = json.load(open(f))
            if "subset_sha256" in d: reuse[d["subset_sha256"]] = d
    work = Path(a.work_dir); work.mkdir(parents=True, exist_ok=True)
    eol = vr.line_end(a.catalog)
    parts = {"full": np.ones(len(pairs), bool)}
    for k, v in vetoes.items():
        parts[f"{k}_survivors"] = ~v; parts[f"{k}_removed"] = v
    out = {}
    for name, m in parts.items():
        n = int(m.sum()); r = {"N": n}
        if n == 0:
            r["status"] = "empty"; out[name] = r; log(f"  {name:16s} N = 0"); continue
        rb = dp8.sepbins_data(s_d[m], vt_d[m], skm, vt1)
        r["rb_bins"] = [x["ratio"] for x in rb]; r["rb_sig"] = [x["sig_med"] for x in rb]; r["rb_n"] = [x["n"] for x in rb]
        r["rb_wmean"] = wmean(r["rb_bins"], r["rb_sig"])
        if not a.no_fits:
            sub = work / f"part_{name}.csv"
            vr.write_subset(header, rows, list(m), sub, eol)
            key = vr.sha(sub); r["subset_sha256"] = key
            if key in reuse:
                fit = reuse[key]; r["fit_reused"] = True
            else:
                log(f"  fitting {name} (N = {n}) ...")
                fit = vr.run_fit_on(sub, log)
            for fn, label in vr.FOOTINGS:
                got = (fit.get("fits") or {}).get(label)
                r[fn] = ({"gamma_hat": got[0][0], "sigma_fit": got[0][1], "n_fit": got[0][2]} if got
                         else {"status": "fit failed", "why": fit.get("error")})
        out[name] = r
        g = "; ".join(f"{fn} gamma {r[fn]['gamma_hat']:.4f} +- {r[fn]['sigma_fit']:.4f}" if "gamma_hat" in r.get(fn, {})
                      else f"{fn} {r.get(fn, {}).get('status', 'not fitted')}" for fn, _ in vr.FOOTINGS)
        log(f"  {name:16s} N = {n:5d}; r_b weighted mean {r['rb_wmean'][0]:+.4f} +- {r['rb_wmean'][1]:.4f}; {g}")
        log(f"  {'':16s} r_b per bin " + " ".join(f"{x:+.4f}" for x in r["rb_bins"]) + "  (n " +
            " ".join(str(x) for x in r["rb_n"]) + ")")
    if a.json_out:
        json.dump(dict(note="ADDITION OUTSIDE FROZEN_CRITERIA.md; post hoc; no verdict weight", v1_reading=rd,
                       columns_sha256=vr.sha(a.columns), parts=out), open(a.json_out, "w"), indent=1)
        open(os.path.splitext(a.json_out)[0] + ".out", "w").write("\n".join(L) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

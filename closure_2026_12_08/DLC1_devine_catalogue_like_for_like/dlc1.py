#!/usr/bin/env python3
"""DLC1 (FROZEN_CRITERIA.md, commit e518689725): our frozen wide-binary estimator on Devine's DR4 pair catalogue.

  python3 -I -B dlc1.py --build        write row CSVs + counts + K3 (no fit)
  python3 -I -B dlc1.py --fit [-j 4]   fit every row through VET1's child-fit path (pipeline sha-checked)
  python3 -I -B dlc1.py --words        words, dlc1.json, Lean ints   (DLC1_MUTATE=1 flips one inequality)

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, csv, hashlib, importlib.util, json, os, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
PIPE = REPO / "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
PIPE_SHA = "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9"
VET1 = REPO / "closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py"
OURS = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
ZIP_SHA = "03d751b5f6d058a5ef5ac3ad3c43d5045f929dbadb4e2c2cb8ae05c526d78fc5"
HIS = HERE / "data/unpacked/catalogs/wave7A_dr4_wide_binaries_catalog.csv"
ROWS = HERE / "rows"
REF = {"canonical": 1.1375, "alt": 1.1575}                 # registered DR4 gamma-hat (statistical only)
FOOT = (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]"))
COLS = ["sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc"]
NMIN = 1000
G_SI, MSUN, KAU = 6.674e-11, 1.989e30, 1.495978707e14


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def pipe():
    if sha(PIPE) != PIPE_SHA: raise SystemExit("pipeline sha256 differs from the frozen one")
    sp = importlib.util.spec_from_file_location("wbp_frozen", str(PIPE))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def truthy(x): return str(x).strip().lower() in ("1", "true", "t", "yes")


def vtilde(sep_kAU, vp_kms, mtot):
    return vp_kms * 1e3 / np.sqrt(G_SI * mtot * MSUN / (sep_kAU * KAU))


def build():
    P = pipe()
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    rows = list(csv.DictReader(open(HIS, newline="")))
    f = lambda k: np.array([float(r[k]) for r in rows])
    p1, p2 = f("parallax_1"), f("parallax_2")
    d = 1000.0 / (0.5 * (p1 + p2))
    sep = f("theta_arcsec") * d / 1000.0
    vp = f("v_2d_kms")
    g1, g2 = f("phot_g_1"), f("phot_g_2")
    MG1, MG2 = g1 + 5 * np.log10(p1 / 100.0), g2 + 5 * np.log10(p2 / 100.0)
    m1, m2 = P.mass_of_MG(MG1), P.mass_of_MG(MG2)
    b = SkyCoord(ra=f("ra_1") * u.deg, dec=f("dec_1") * u.deg, frame="icrs").galactic.b.deg
    snr = np.minimum(p1 / f("parallax_error_1"), p2 / f("parallax_error_2"))
    mt = m1 + m2
    cuts = {"2<s<30 kAU": (sep > 2) & (sep < 30), "d<250 pc": d < 250,
            "0.464<Mtot<4.31": (mt > 0.464) & (mt < 4.31), "|b|>15": np.abs(b) > 15,
            "G<17 both": (g1 < 17) & (g2 < 17), "plx S/N>=40 both": snr >= 40}
    dom = np.ones(len(rows), bool); flow = {"file rows": len(rows)}
    for k, c in cuts.items():
        dom &= c; flow[f"after {k}"] = int(dom.sum())
    tiers = {t: np.array([truthy(r[t]) for r in rows]) for t in ("tier0", "tier1", "tier3", "tier4")}
    ids = [tuple(sorted((int(r["source_id_1"]), int(r["source_id_2"])))) for r in rows]
    # ours
    orows = list(csv.DictReader(open(OURS, newline="")))
    oids = [tuple(sorted((int(r["source_id1"]), int(r["source_id2"])))) for r in orows]
    oset = set(oids)
    ROWS.mkdir(exist_ok=True)

    def write_his(name, mask, vscale=1.0):
        p = ROWS / f"{name}.csv"
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n"); w.writerow(COLS)
            for i in np.flatnonzero(mask):
                w.writerow([repr(sep[i]), repr(vp[i] * vscale), repr(m1[i]), repr(m2[i]), repr(d[i])])
        return int(mask.sum())

    def write_ours(name, keep):
        p = ROWS / f"{name}.csv"
        with open(OURS, newline="") as fh:
            rd = csv.reader(fh); hdr = next(rd); body = list(rd)
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n"); w.writerow(hdr)
            for r, k in zip(body, keep):
                if k: w.writerow(r)
        return int(sum(keep))

    D1 = dom & tiers["tier1"]
    d1set = {ids[i] for i in np.flatnonzero(D1)}
    inours = np.array([x in oset for x in ids])
    counts = {}
    counts["D1"] = write_his("D1", D1)
    counts["D0"] = write_his("D0", dom & tiers["tier0"])
    counts["D3"] = write_his("D3", dom & tiers["tier3"])
    counts["D4"] = write_his("D4", dom & tiers["tier4"])
    counts["O"] = write_his("O", D1 & inours)
    counts["H"] = write_his("H", D1 & ~inours)
    counts["K2"] = write_his("K2_D1_v_x1p10", D1, 1.10)
    counts["K1"] = write_ours("K1_ours_all", [True] * len(orows))
    counts["U"] = write_ours("U", [x not in d1set for x in oids])
    ovt = vtilde(np.array([float(r["sep_kAU"]) for r in orows]), np.array([float(r["v_perp_kms"]) for r in orows]),
                 np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in orows]))
    counts["U30"] = write_ours("U30_ours_vt_lt_3", list(ovt < 3.0))     # departure D2 control row
    # K3: mapping check on shared pairs
    hidx = {ids[i]: i for i in range(len(rows))}
    fs, fv, fm = [], [], []
    for r, x in zip(orows, oids):
        i = hidx.get(x)
        if i is None: continue
        fs.append(abs(sep[i] / float(r["sep_kAU"]) - 1)); fv.append(abs(vp[i] / float(r["v_perp_kms"]) - 1))
        fm.append(abs(mt[i] / (float(r["M1_msun"]) + float(r["M2_msun"])) - 1))
    k3 = {"shared_pairs_any_tier": len(fs),
          "median_abs_frac_diff_sep": float(np.median(fs)) if fs else None,
          "median_abs_frac_diff_vperp": float(np.median(fv)) if fv else None,
          "median_abs_frac_diff_mtot": float(np.median(fm)) if fm else None}
    k3["word"] = ("MAPPING WARNING" if fs and max(k3["median_abs_frac_diff_sep"], k3["median_abs_frac_diff_vperp"]) > 0.05
                  else "mapping consistent" if fs else "NO SHARED PAIRS")
    his_mass = f("mass_tot_msun")
    info = {"his_tier_counts_whole_file": {t: int(v.sum()) for t, v in tiers.items()},
            "domain_cut_flow": flow, "row_counts": counts, "K3": k3,
            "mass_check_median_abs_frac_vs_his_mass_tot": float(np.median(np.abs(mt / his_mass - 1))),
            "his_vtilde_max_in_D1": float(f("v_tilde")[D1].max()) if D1.any() else None,
            "our_pairs_with_vtilde_ge_3": int((ovt >= 3.0).sum()), "zip_sha256": ZIP_SHA,
            "his_csv_sha256": sha(HIS), "ours_csv_sha256": sha(OURS)}
    json.dump(info, open(HERE / "dlc1_build.json", "w"), indent=1)
    print(json.dumps(info, indent=1))


def fit_one(name):
    p = ROWS / f"{name}.csv"; out = Path(str(p) + ".fit.json"); log = Path(str(p) + ".pipeline.log")
    n = sum(1 for _ in open(p)) - 1
    if n < NMIN:
        json.dump({"not_evaluable": f"N = {n} < {NMIN}"}, open(out, "w")); return name, "skip"
    with open(log, "w") as fh:
        r = subprocess.run(["nice", "-n", "15", sys.executable, "-B", str(VET1), "--_child-fit", str(p),
                            "--_child-out", str(out)], stdout=fh, stderr=subprocess.STDOUT,
                           env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    return name, r.returncode


def fits(j):
    if sha(PIPE) != PIPE_SHA: raise SystemExit("pipeline sha256 differs")
    names = ["K1_ours_all", "D1", "K2_D1_v_x1p10", "U30_ours_vt_lt_3", "D0", "D3", "D4", "O", "H", "U"]
    with ThreadPoolExecutor(j) as ex:
        for name, rc in ex.map(fit_one, names): print(name, rc, flush=True)


def read_fit(name):
    d = json.load(open(ROWS / f"{name}.csv.fit.json"))
    if "not_evaluable" in d or "error" in d: return d
    return {f: [round(x, 6) for x in d["fits"][lab][0][:3]] for f, lab in FOOT}


def word(g, s, ref, mutate=False):
    sel = abs(g - 1) <= 2 * s and (ref - g) >= 2 * s
    est = abs(g - ref) <= 2 * s and (g - 1) >= (1 if mutate else 2) * s
    if sel and not est: return "HIS SELECTION CARRIES THE DIFFERENCE"
    if est and not sel: return "HIS ESTIMATOR CARRIES THE DIFFERENCE"
    return "CANNOT TELL"


def words():
    mutate = os.environ.get("DLC1_MUTATE") == "1"
    b = json.load(open(HERE / "dlc1_build.json"))
    res = {n: read_fit(n) for n in ["K1_ours_all", "D1", "K2_D1_v_x1p10", "U30_ours_vt_lt_3", "D0", "D3", "D4", "O", "H", "U"]}
    out = {"build": b, "fits": res, "words": {}, "controls": {}, "lean_ints": {}}
    k1 = res["K1_ours_all"]
    out["controls"]["K1"] = {f: ("PASS" if "error" not in k1 and abs(k1[f][0] - REF[f]) < 5e-5 else "FAIL") for f in REF}
    d1 = res["D1"]
    if "not_evaluable" in d1 or "error" in d1:
        out["words"] = {f: "NOT EVALUABLE" for f in REF}
    else:
        for f in REF:
            g, s = d1[f][0], d1[f][1]
            out["words"][f] = word(g, s, REF[f], mutate)
            out["lean_ints"][f] = {"g": round(g * 1e4), "s": round(s * 1e4), "ref": round(REF[f] * 1e4)}
        k2 = res["K2_D1_v_x1p10"]
        out["controls"]["K2"] = {f: ("PASS" if k2[f][0] - d1[f][0] > 2 * d1[f][1] else "FAIL") for f in REF}
    out["controls"]["K3"] = b["K3"]["word"]
    json.dump(out, open(HERE / ("dlc1_MUTATE.json" if mutate else "dlc1.json"), "w"), indent=1)
    print(json.dumps({"words": out["words"], "controls": out["controls"]}, indent=1))
    for n, r in res.items(): print(n, r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true"); ap.add_argument("--fit", action="store_true")
    ap.add_argument("--words", action="store_true"); ap.add_argument("-j", type=int, default=4)
    a = ap.parse_args()
    if a.build: build()
    if a.fit: fits(a.j)
    if a.words: words()

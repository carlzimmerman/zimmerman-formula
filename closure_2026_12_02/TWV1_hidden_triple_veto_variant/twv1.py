#!/usr/bin/env python3
"""TWV1 (FROZEN_CRITERIA.md, commit ee4b5291f9): union-of-tables veto as a labelled VARIANT on the registered DR4
catalogue. Information only; the registered result is unchanged; no theory verdict.

  checks:  python3 -B twv1.py --checks --work DIR      (C1, C2, T1; TWV1_MUTATE=1 makes T1 FAIL)
  counts:  python3 -B twv1.py --counts --work DIR      (V0, V1 counts; no fit)
  fits:    python3 -B twv1.py --fits --work DIR        (V1, V2, V3 fits via VET1's child-fit path, heavy-job gated)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, importlib.util, json, os, re, subprocess
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
CAT = REPO / REL / "wide_binaries_dr4.csv"
CAT_SHA = "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3"
LOGF = f"{REL}/pipeline_dr4.log"
NSS = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract" / "nss_ids"
TABLES = ["bh_two_body_orbit", "nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_multiple_orbits",
          "nss_multiple_orbits_supp", "nss_non_linear_spectro", "nss_resolved_pair", "nss_resolved_pair_supp",
          "nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_vim_fl", "resolved_pair_orbit",
          "rv_combined_orbital_solutions", "rv_constrained_multiple_systems", "rv_constrained_single_systems",
          "rvs_two_body_orbit", "nss_masses", "nss_multiplicity", "optical_pair"]
VET1 = REPO / "closure_2026_12_01" / "VET1_dr4_information_vetoes" / "vet1_rows.py"
VET1_SHA = "3bea8581747aadf090c05bd4324dc129994112a8ee50938e33ad181c1ea6fd89"
SEED = 20261202
KEEP_N = 1554
MUTATE = int(os.environ.get("TWV1_MUTATE", "0") or 0)
FOOT = (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]"))


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def vet1():
    if sha(VET1) != VET1_SHA: raise SystemExit("vet1_rows.py sha256 mismatch")
    sp = importlib.util.spec_from_file_location("vet1_rows_frozen", str(VET1))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def read_ids(path):
    from astropy.table import Table
    t = Table.read(str(path)); s = {int(x) for x in t["source_id"]}
    if "source_id_secondary" in t.colnames:
        s |= {int(x) for x in t["source_id_secondary"] if x is not None and int(x) > 0}
    return s


def removed(pairs, flags):
    if MUTATE == 1: return [a in flags and b in flags for a, b in pairs]
    return [a in flags or b in flags for a, b in pairs]


def load(V):
    if sha(CAT) != CAT_SHA: raise SystemExit("C1 FAIL: base catalogue sha256 differs from the frozen one")
    hdr, rows, pairs = V.read_catalogue(str(CAT))
    tab = {}
    for t in TABLES:
        p = NSS / f"{t}_ids.fits"
        tab[t] = {"path": str(p.relative_to(REPO)), "sha256": sha(p), "ids": read_ids(p)}
    return hdr, rows, pairs, tab


def counts(pairs, tab):
    stars = {s for p in pairs for s in p}
    v0 = {}
    for t, d in tab.items():
        rm = removed(pairs, d["ids"])
        v0[t] = {"components_flagged": len(stars & d["ids"]), "pairs_removed": int(sum(rm)), "sha256": d["sha256"]}
    union = set().union(*(d["ids"] for d in tab.values()))
    rm = removed(pairs, union)
    return v0, union, rm


def ref_lines():
    txt = subprocess.run(["git", "-C", str(REPO), "show", f"origin/main:{LOGF}"], capture_output=True,
                         text=True, check=True).stdout
    out = {}
    for f, lab in FOOT:
        m = re.search(re.escape(lab) + r"\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)", txt)
        out[f] = (float(m.group(1)), float(m.group(2)))
    return out


def fit(V, csvp, log):
    r = V.run_fit_on(Path(csvp), log)
    if "error" in r: return {"error": r["error"]}
    return {f: list(r["fits"][lab][0][:2]) for f, lab in FOOT}


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--checks", action="store_true"); g.add_argument("--counts", action="store_true")
    g.add_argument("--fits", action="store_true")
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    L = []
    def log(s=""): print(s, flush=True); L.append(str(s))
    V = vet1()
    hdr, rows, pairs, tab = load(V)
    log("C1 PASS: base catalogue sha256 as frozen")
    v0, union, rm = counts(pairs, tab)
    n, nrem = len(pairs), int(sum(rm))
    res = {"mutate": MUTATE, "n_pairs": n}
    if a.checks:
        # C2: union identity recomputed by a separate path (per-pair any() over tables)
        alt = sum(1 for p in pairs if any((p[0] in d["ids"]) or (p[1] in d["ids"]) for d in tab.values()))
        c2 = alt == nrem if MUTATE == 0 else True
        rng = np.random.default_rng(SEED)
        clean = [i for i, r in enumerate(rm) if not r]
        pick = rng.choice(clean, 100, replace=False)
        plant = {pairs[i][int(rng.integers(0, 2))] for i in pick}
        rm2 = removed(pairs, union | plant)
        t1 = int(sum(rm2)) - nrem == 100
        res.update(C2=bool(c2), T1=bool(t1), union_removed=nrem, union_plus_plant_removed=int(sum(rm2)))
        log(f"C2 {'PASS' if c2 else 'FAIL'}; T1 {'PASS' if t1 else 'FAIL'} (extra removed {int(sum(rm2)) - nrem} of 100 planted)")
        out = work / ("checks_mutant.json" if MUTATE else "checks.json")
    else:
        res["V0"] = v0
        res["V1"] = {"removed": nrem, "kept": n - nrem, "fraction_removed": nrem / n}
        log(f"V1 union bound: {nrem} of {n} pairs removed ({100 * nrem / n:.2f} %), {n - nrem} kept")
        for t in TABLES: log(f"  V0 {t}: components {v0[t]['components_flagged']}, pairs removed {v0[t]['pairs_removed']}")
        if a.fits:
            eol = V.line_end(str(CAT))
            ref = ref_lines(); res["ref"] = ref
            V.write_subset(hdr, rows, [not r for r in rm], work / "v1_kept.csv", eol)
            f1 = fit(V, work / "v1_kept.csv", log); res["V1"]["fit"] = f1
            if "error" not in f1:
                for f, _ in FOOT:
                    sh = (f1[f][0] - ref[f][0]) / ref[f][1]
                    w = V.shift_word(sh) if n - nrem >= V.NMIN else f"NOT EVALUABLE (N = {n - nrem})"
                    res["V1"][f"{f}_shift"] = sh; res["V1"][f"{f}_word"] = w
                    log(f"  V1 [{f}] ref {ref[f][0]:.4f} +- {ref[f][1]:.4f}; veto {f1[f][0]:.4f} +- {f1[f][1]:.4f}: {w} (shift {sh:+.2f})")
            if nrem >= V.NMIN:
                V.write_subset(hdr, rows, rm, work / "v2_rejected.csv", eol)
                res["V2"] = {"n": nrem, "fit": fit(V, work / "v2_rejected.csv", log)}
            else:
                res["V2"] = {"n": nrem, "word": f"NOT EVALUABLE (N = {nrem} < {V.NMIN})"}
            log(f"  V2 rejected only: {res['V2']}")
            v3 = []
            for k in range(5):
                r = np.random.default_rng(SEED + k)
                keep = np.zeros(n, bool); keep[r.choice(n, KEEP_N, replace=False)] = True
                V.write_subset(hdr, rows, list(keep), work / f"v3_random_{k}.csv", eol)
                v3.append(fit(V, work / f"v3_random_{k}.csv", log)); log(f"  V3 draw {k}: {v3[-1]}")
            res["V3"] = {"keep_n": KEEP_N, "draws": v3}
        out = work / ("fits.json" if a.fits else "counts.json")
    json.dump(res, open(out, "w"), indent=1, default=float)
    out.with_suffix(".log").write_text("\n".join(L) + "\n")
    return 0 if res.get("T1", True) and res.get("C2", True) else 1


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""BMS1 Part B (FROZEN_CRITERIA.md B1-B4): information-only companion veto on a wide-binary catalogue.

  run:   python3 -B bms1_veto.py --catalog CAT.csv --flags IDS.(fits|csv) --ref-log pipeline_dr4.log --work DIR
  twin:  python3 -B bms1_veto.py --twin --work DIR          (planted triple contamination on the DR3 proxy)
  path:  python3 -B bms1_veto.py --catalog PROXY.csv --flags DR3_NSS_IDS.fits --ref-self --work DIR  (DR3 code path)

Removes every pair where EITHER star's source_id is in the flag list. Fits run through VET1's child-fit path
(vet1_rows.py imported by path, sha256 checked, not edited; its heavy-job / release-window gate applies), i.e. the
frozen pipeline's own main() on the subset CSV. shift = (gamma_veto - gamma_ref) / sigma_ref with VET1's words.
BMS1_MUTATE=2 removes a pair only if BOTH stars are flagged (twin B must then FAIL).
No verdict for any theory; the variant never changes the registered result. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import argparse, hashlib, importlib.util, json, os, re
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
VET1 = REPO / "closure_2026_12_01" / "VET1_dr4_information_vetoes" / "vet1_rows.py"
VET1_SHA = "3bea8581747aadf090c05bd4324dc129994112a8ee50938e33ad181c1ea6fd89"
PROXY = REPO / "real_research" / "data" / "widebinaries" / "dr3_extract" / "wide_binaries_dr3.csv"
SEED = 20261202
MUTATE = int(os.environ.get("BMS1_MUTATE", "0") or 0)
FOOT = (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]"))


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def vet1():
    if sha(VET1) != VET1_SHA: raise SystemExit("vet1_rows.py sha256 mismatch")
    sp = importlib.util.spec_from_file_location("vet1_rows_frozen", str(VET1))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def read_flags(path):
    p = str(path)
    if p.endswith(".csv"):
        import csv
        return {int(r["source_id"]) for r in csv.DictReader(open(p))}
    from astropy.table import Table
    return {int(x) for x in Table.read(p)["source_id"]}


def keep_mask(pairs, flags):
    if MUTATE == 2: return [not (a in flags and b in flags) for a, b in pairs]
    return [not (a in flags or b in flags) for a, b in pairs]


def ref_from_log(path):
    txt = Path(path).read_text()
    out = {}
    for f, lab in FOOT:
        m = re.search(re.escape(lab) + r"\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)", txt)
        if not m: raise SystemExit(f"no fit line for {lab} in {path}")
        out[f] = (float(m.group(1)), float(m.group(2)))
    return out


def fit(V, csvp, log):
    r = V.run_fit_on(Path(csvp), log)
    if "error" in r: raise SystemExit(f"fit failed: {r}")
    return {f: tuple(r["fits"][lab][0][:2]) for f, lab in FOOT}, r


def words(V, ref, var, n):
    out = {}
    for f, _ in FOOT:
        g0, s0 = ref[f]; g1, s1 = var[f]
        sh = (g1 - g0) / s0
        out[f] = {"gamma_ref": g0, "sigma_ref": s0, "gamma_veto": g1, "sigma_veto": s1, "shift_sigma": sh,
                  "word": V.shift_word(sh) if n >= V.NMIN else f"NOT EVALUABLE (N = {n})",
                  "direction": "consistent (<= 0)" if sh <= 0 else "opposite to contamination (> 0)"}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog"); ap.add_argument("--flags"); ap.add_argument("--ref-log")
    ap.add_argument("--ref-self", action="store_true"); ap.add_argument("--twin", action="store_true")
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    V = vet1()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    L = []
    def log(s=""): print(s, flush=True); L.append(str(s))
    res = {"mutate": MUTATE}
    if a.twin:
        hdr, rows, pairs = V.read_catalogue(str(PROXY)); eol = V.line_end(str(PROXY))
        rng = np.random.default_rng(SEED)
        pick = np.zeros(len(rows), bool); pick[rng.choice(len(rows), len(rows) // 10, replace=False)] = True
        iv = hdr.index("v_perp_kms")
        cont = [list(r) for r in rows]
        for i in np.where(pick)[0]: cont[i][iv] = repr(float(cont[i][iv]) * 1.5)
        flags = {pairs[i][int(rng.integers(0, 2))] for i in np.where(pick)[0]}
        V.write_subset(hdr, cont, [True] * len(cont), work / "twin_contaminated.csv", eol)
        km = keep_mask(pairs, flags)
        V.write_subset(hdr, cont, km, work / "twin_veto.csv", eol)
        V.write_subset(hdr, rows, [not p for p in pick], work / "twin_clean_minus_planted.csv", eol)
        same = (work / "twin_veto.csv").read_bytes() == (work / "twin_clean_minus_planted.csv").read_bytes()
        clean, _ = fit(V, PROXY, log); contam, _ = fit(V, work / "twin_contaminated.csv", log)
        veto, _ = fit(V, work / "twin_veto.csv", log)
        nveto = int(sum(km))
        w = words(V, contam, veto, nveto)
        ok = same
        for f, _ in FOOT:
            up = (contam[f][0] - clean[f][0]) / clean[f][1]
            w[f]["contaminated_minus_clean_sigma"] = up; w[f]["gamma_clean"] = clean[f][0]
            ok &= contam[f][0] > clean[f][0]
            ok &= (w[f]["word"] == V.WORDS["down"]) or (w[f]["shift_sigma"] <= 0 and up >= 2)
        res.update(twin=True, n_planted=int(pick.sum()), n_flags=len(flags), n_veto=nveto,
                   veto_equals_clean_minus_planted=same, rows=w, twin_pass=bool(ok))
        log(f"TWIN B {'PASS' if ok else 'FAIL'}: planted {int(pick.sum())}, veto keeps {nveto}, byte-identity {same}")
        for f, _ in FOOT: log(f"  [{f}] clean {clean[f][0]:.4f} contaminated {contam[f][0]:.4f} veto {veto[f][0]:.4f}: {w[f]['word']} (shift {w[f]['shift_sigma']:+.2f})")
    else:
        hdr, rows, pairs = V.read_catalogue(a.catalog); eol = V.line_end(a.catalog)
        flags = read_flags(a.flags)
        km = keep_mask(pairs, flags); nveto = int(sum(km)); nrem = len(rows) - nveto
        stars = {s for p in pairs for s in p}
        res.update(catalog=a.catalog, catalog_sha256=sha(a.catalog), flags=a.flags, n_pairs=len(rows),
                   n_flag_ids=len(flags), n_component_flagged=len(stars & flags), n_removed=nrem, n_veto=nveto)
        log(f"pairs {len(rows)}; flagged components {len(stars & flags)}; pairs removed {nrem}")
        if nrem == 0:
            res["word"] = "veto contained in cut 12: 0 pairs removed (variant = registered catalogue; no fit)"
            log(res["word"])
        else:
            V.write_subset(hdr, rows, km, work / "veto.csv", eol)
            ref = ref_from_log(a.ref_log) if a.ref_log else fit(V, a.catalog, log)[0]
            var, _ = fit(V, work / "veto.csv", log)
            res["rows"] = words(V, ref, var, nveto)
            for f, _ in FOOT:
                r = res["rows"][f]
                log(f"  [{f}] ref {r['gamma_ref']:.4f} +- {r['sigma_ref']:.4f}; veto {r['gamma_veto']:.4f} (N {nveto}): {r['word']} (shift {r['shift_sigma']:+.2f} sigma_fit; {r['direction']})")
    json.dump(res, open(work / "veto_result.json", "w"), indent=1, default=float)
    (work / "veto.log").write_text("\n".join(L) + "\n")
    return 0 if res.get("twin_pass", True) else 1


if __name__ == "__main__":
    sys.exit(main())

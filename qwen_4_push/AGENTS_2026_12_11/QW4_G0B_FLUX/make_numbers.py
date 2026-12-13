#!/usr/bin/env python3
"""QW4_G0B_FLUX / make_numbers.py

Merges the lane's check records into QW4_G0B_FLUX_results.json, computes the
summary numbers quoted in REPORT.md, hashes the committed artifacts, and prints
the frozen verdict rule's outcome. Run after g0bf_identity.py and g0bf_cosmo.py
(and after g0bf_verify.py and REPORT.md exist, for the hash list).

    python3 make_numbers.py -> QW4_G0B_FLUX_results.json (final), make_numbers.out

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, json, hashlib, glob

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


main = json.load(open(os.path.join(HERE, "QW4_G0B_FLUX_results.json")))
ident = json.load(open(os.path.join(HERE, "g0bf_identity.json")))
ver = json.load(open(os.path.join(HERE, "g0bf_verify.json")))
RES["lane"] = "QW4_G0B_FLUX"
# accept both the raw g0bf_cosmo output and this script's own merged output (idempotent rerun)
C = main.get("checks", main) if "z0_cells" in main.get("checks", {}) else main
RES["checks"] = {k: v for k, v in C.items() if k.startswith("K") or k in
                 ("verdict_inputs", "z0_cells", "K5_bench", "K7_rows", "K8_rows", "K9_rows", "K11_rows")}
RES["identity"] = ident
RES["verify"] = ver

# summary numbers for the report
summary = {}
for ft in ("canonical", "alt"):
    cells = C["z0_cells"][ft]
    rows = []
    for c in cells:
        d3 = c["D3"]; com = c["C_over_Mb"]
        req_strict = 1.0
        req_once = 1.0 - 5.41 / com
        rows.append(dict(logMb=c["logMb"], D3=d3, C_over_Mb=com, required_once=req_once,
                         shortfall_strict=1.0 / d3, shortfall_once=req_once / d3))
    rows.sort(key=lambda r: r["D3"])
    summary[ft] = dict(cells=rows, best=max(rows, key=lambda r: r["D3"]), worst=min(rows, key=lambda r: r["D3"]),
                       bench=C["K5_bench"][ft])
    b = C["K5_bench"][ft]
    b_req = 1.0 - 5.41 / b["C_over_Mb"]
    summary[ft]["bench_required_once"] = b_req
    summary[ft]["bench_shortfall_strict"] = 1.0 / b["D3"]
    summary[ft]["bench_shortfall_once"] = b_req / b["D3"]
RES["summary"] = summary

k4 = C["K4_runs"]
k5 = C["K5 target reached (D3 >= 1, benchmark logM 10.75 z 0.3)"]["pass"]
k6 = C["K6 charitable sensitivity (D3 >= 1 - X/(C_law/M_b))"]["pass"]
k7 = C["K7 donor debit"]["pass"]
k8 = C["K8 energy balance"]["pass"]
k9 = C["K9 share-fit independence"]["pass"]
k10 = C["K10 MUTATE M1 record arm (slipped sign caught on all six)"]["pass"]
k11 = C["K11 phantom twins caught"]["pass"]
k12 = C["K12 C0 reader control vs R6CONV z=0"]["pass"]
k4ok = C["K4 record identity at moving R_3 (corrected sign, all six S-cos runs)"]["pass"]
if k4ok and not k5 and k7 and k8 and k9 and k10 and k11 and k12:  # K6 is a sensitivity, not the frozen target
    verdict = "NO-GO RETAINED (numbers)"
    step = "the integrated flux at moving R_3 (transport magnitude): the corrected identity holds; the delivered fraction D_3 does not reach C_law(R_3)"
elif k4ok and k5:
    verdict = "TRANSPORT ESTABLISHED (numbers)"
    step = ""
elif not k4ok:
    verdict = "OPEN (identity not verified at record resolution)"
    step = "K4 moving-boundary identity on the recorded cosmological integration"
else:
    verdict = "OPEN (ledger not closed)"
    step = "K7/K8 donor or energy ledger"
RES["verdict"] = {"word": verdict, "failed_step": step,
                  "per_footing": {ft: dict(bench_D3=summary[ft]["bench"]["D3"],
                                           bench_required_once=summary[ft]["bench_required_once"],
                                           best_D3=summary[ft]["best"]["D3"],
                                           best_shortfall_once=summary[ft]["best"]["shortfall_once"],
                                           best_shortfall_strict=summary[ft]["best"]["shortfall_strict"])
                                  for ft in ("canonical", "alt")}}

files = []
for pat in ("FROZEN_CRITERIA.md", "g0bf_identity.py", "g0bf_cosmo.py", "g0bf_verify.py", "make_numbers.py",
            "g0bf_identity.out", "g0bf_cosmo.out", "g0bf_verify.out",
            "g0bf_identity_MUTATE.out", "g0bf_cosmo_MUTATE.out", "g0bf_verify_MUTATE.out",
            "REPORT.md", "DEPARTURES.md", "SOURCES.md"):
    p = os.path.join(HERE, pat)
    if os.path.exists(p):
        files.append((pat, sha(p), os.path.getsize(p)))
RES["artifacts"] = files
json.dump(RES, open(os.path.join(HERE, "QW4_G0B_FLUX_results.json"), "w"), indent=1)

for ft in ("canonical", "alt"):
    s = summary[ft]
    P(f"{ft}: benchmark D3 = {s['bench']['D3']:.5f}, required_once = {s['bench_required_once']:.5f}, "
      f"shortfall strict = {s['bench_shortfall_strict']:.3f}x, once = {s['bench_shortfall_once']:.3f}x; "
      f"best logM {s['best']['logMb']} D3 = {s['best']['D3']:.5f} (strict {s['best']['shortfall_strict']:.3f}x, "
      f"once {s['best']['shortfall_once']:.3f}x); worst logM {s['worst']['logMb']} D3 = {s['worst']['D3']:.5f} "
      f"(strict {s['worst']['shortfall_strict']:.3f}x, once {s['worst']['shortfall_once']:.3f}x)")
P(f"VERDICT: {verdict}" + (f"; failed step: {step}" if step else ""))
P("qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "make_numbers.out"), "w").write("\n".join(OUT) + "\n")

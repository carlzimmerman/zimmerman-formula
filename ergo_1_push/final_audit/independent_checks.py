#!/usr/bin/env python3
"""Independent adversarial checks for ERGO1 wave 1 (final gate).

Separate SPARC parser, separate chi-square, separate arithmetic. Reads the lane
results only where the audit is explicitly re-checking a reported number.
Writes only ergo_1_push/final_audit/independent_checks.json.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
H = HERE.parent
REPO = H.parent
SPARC = REPO / "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc"
KPC = 3.0856775814913673e19
G = 6.67430e-11
MSUN = 1.98847e30
D0 = 0.0741
A0 = {"canonical": 9.3603e-11, "alternative": 1.1312e-10}

out = {}


def man_load_rotmod(p):
    rows = []
    for line in p.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        t = line.split()
        if len(t) < 6:
            continue
        try:
            v = [float(x) for x in t[:6]]
        except ValueError:
            continue
        rows.append(v)
    return rows


def collect():
    meta = {}
    for line in (SPARC / "SPARC_Lelli2016c.mrt").read_text(errors="replace").splitlines():
        t = line.split()
        if len(t) < 19:
            continue
        if t[17] not in ("1", "2", "3"):
            continue
        try:
            meta[t[0]] = (float(t[5]), int(t[17]))
        except ValueError:
            continue
    sel = []
    for name in sorted(meta):
        inc, q = meta[name]
        f = SPARC / "rotmod" / f"{name}_rotmod.dat"
        if q != 1 or inc < 30.0 or not f.exists():
            continue
        rows = [r for r in man_load_rotmod(f)
                if all(math.isfinite(x) for x in r) and r[0] > 0 and r[2] > 0]
        if len(rows) < 5:
            continue
        sel.append((name, np.array(rows)))
    return meta, sel


def chi2_for(sel, a0, kernel, ud, ub):
    tot = 0.0
    for name, d in sel:
        r, vobs, errv, vg, vd, vb = d.T
        v2 = vg * np.abs(vg) + ud * vd * np.abs(vd) + ub * vb * np.abs(vb)
        v2 = np.maximum(v2, 0.0)
        gN = v2 * 1e6 / (r * KPC)
        if kernel == "formB":
            g = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * a0 * gN))
        else:
            g = np.sqrt(gN * (a0 + gN))
        vpred = np.sqrt(r * KPC * g) / 1000.0
        tot += float(np.sum((vobs - vpred) ** 2 / (errv * errv + 4.0)))
    return tot


meta, sel = collect()
n_gal = len(sel)
n_rows = sum(len(d) for _, d in sel)
out["sample"] = {"n_meta": len(meta), "n_galaxies": n_gal, "n_rows": n_rows,
                 "expected": [93, 2062], "pass": (n_gal, n_rows) == (93, 2062)}

lane = json.loads((H / "empirical_btfr/results.json").read_text())
emp = {"primary": {}, "recompute": {}, "refit": {}}
for foot in ("canonical", "alternative"):
    a0 = lane["footings"][foot]["a0"]
    assert abs(a0 - A0[foot]) < 1e-20
    for kern in ("formB", "a0line"):
        rp = lane["footings"][foot]["primary"][kern]
        x = (rp["upsilon_d"], rp["upsilon_b"])
        c = chi2_for(sel, a0, kern, *x)
        emp["recompute"][f"{foot}:{kern}"] = {
            "reported": rp["chi2"], "recomputed": c, "abs_diff": abs(c - rp["chi2"]),
            "pass_1e-6": abs(c - rp["chi2"]) < 1e-6,
        }
        # local polish from the reported point (independent optimizer)
        f = lambda z: chi2_for(sel, a0, kern, z[0], z[1])
        r = minimize(f, x, method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-8, "maxiter": 2000})
        emp["refit"][f"{foot}:{kern}"] = {
            "nm_chi2": float(r.fun), "improvement": rp["chi2"] - float(r.fun),
            "nm_x": [float(r.x[0]), float(r.x[1])],
            "pass_stationary": rp["chi2"] - float(r.fun) < 1e-6,
        }
    dc = (emp["recompute"][f"{foot}:a0line"]["recomputed"]
          - emp["recompute"][f"{foot}:formB"]["recomputed"])
    emp["primary"][foot] = {"delta_recomputed": dc,
                            "delta_reported": lane["footings"][foot]["primary"]["delta"]}
out["btfr"] = emp

# edge arithmetic
radii = {}
for mkey, mb in (("1e10", 1e10 * MSUN), ("1e11", 1e11 * MSUN)):
    radii[mkey] = {}
    for foot, a0 in A0.items():
        radii[mkey][foot] = math.sqrt(G * mb / a0 * (1 - D0) / D0 ** 2) / KPC
ratio = (1 - D0) / D0
out["edge"] = {
    "shell_ratio": ratio,
    "shell_ratio_expected": 12.49527665317139,
    "shell_ratio_pass": abs(ratio - 12.49527665317139) < 1e-12,
    "radii_kpc": radii,
    "radii_expected": {"1e10": {"canonical": 50.1107, "alternative": 45.5833},
                       "1e11": {"canonical": 158.4641, "alternative": 144.1471}},
    "radii_pass": None,
}
_exp = out["edge"]["radii_expected"]
out["edge"]["radii_pass"] = all(
    abs(radii[m][f] - _exp[m][f]) < 5e-4 for m in radii for f in radii[m])
# thin-shell integral, numeric
Mshell, a = 12.5, 50.0
th = np.linspace(0, np.pi / 2, 2000001)
sig = lambda R: Mshell / (2 * math.pi * a * math.sqrt(a * a - R * R))
integrand = np.sin(th)  # 2 pi R Sigma dR = M sin(theta) dtheta
trap = getattr(np, "trapezoid", None) or np.trapz
out["thin_shell"] = {
    "integral_over_M": float(trap(integrand, th)),
    "profile_at_0.5a": sig(0.5 * a),
    "expected_profile": Mshell / (2 * math.pi * a * math.sqrt(a * a - 0.25 * a * a)),
    "pass": abs(float(trap(integrand, th)) - 1.0) < 1e-6,
}

# lean counts and hashes
lb = json.loads((H / "run/lean_build.json").read_text())
summ = json.loads((H / "run/summary.json").read_text())
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
lean_files = {"main": "GravityFirstPrinciples.lean", "mutate": "GravityMUTATE.lean",
              "ceiling_general": "CeilingGeneral.lean", "shell_lensing": "ShellLensing.lean",
              "ceiling_general_mutate": "CeilingGeneralMUTATE.lean",
              "shell_lensing_mutate": "ShellLensingMUTATE.lean"}
hashes = {}
for k, fn in lean_files.items():
    hashes[k] = sha(H / "lean" / fn)
out["lean"] = {
    "hashes": hashes,
    "hash_match_main": hashes["main"] == lb["main"]["source_sha256"],
    "hash_match_mutate": hashes["mutate"] == lb["mutate"]["source_sha256"],
    "hash_match_ext": (hashes["ceiling_general"] == lb["extensions"]["ceiling_general"]["source_sha256"]
                       and hashes["shell_lensing"] == lb["extensions"]["shell_lensing"]["source_sha256"]),
    "total_captured": lb["total_captured_theorems"],
    "main_captured": lb["main"]["captured_theorems"],
    "ext_captured": {k: v["captured_theorems"] for k, v in lb["extensions"].items()},
    "total_pass": lb["total_captured_theorems"] == 47 and lb["main"]["captured_theorems"] == 39,
    "mutants": lb["mutate"]["mutant_count"],
    "mutant_errors": lb["mutate"]["error_lines"],
    "mutants_all_error": not lb["mutate"]["mutants_without_errors"],
    "summary_tmpdir": summ["lean"]["temporary_build_dir"],
    "build_py_uses_scratch": "cache\" / \"scratch\"" in (H / "lean/build.py").read_text(),
    "summary_tmpdir_is_scratch": "scratch" in summ["lean"]["temporary_build_dir"],
}

# mutated verification
mv = json.loads((H / "run/mutate_verification.json").read_text())
out["mutate_verification"] = {"passed": mv["passed"], "total": mv["total"],
                              "failed_ids": [c["id"] for c in mv["checks"] if not c["pass"]]}

# premise audit re-derivation
graph = json.loads((H / "premises.json").read_text())
nodes = graph["nodes"]
indeg = {n["id"]: len(n["depends_on"]) for n in nodes}
ch = {n["id"]: [] for n in nodes}
for n in nodes:
    for d in n["depends_on"]:
        ch[d].append(n["id"])
q = sorted([k for k, v in indeg.items() if v == 0]); order = []
while q:
    cur = q.pop(0); order.append(cur)
    for c in ch[cur]:
        indeg[c] -= 1
        if indeg[c] == 0:
            q.append(c)
    q.sort()
out["premise"] = {"nodes": len(nodes), "acyclic_order_len": len(order),
                  "acyclic": len(order) == len(nodes),
                  "derived": sum(n["type"] == "derived" for n in nodes),
                  "nonvacuity": sum(n["type"] == "nonvacuity" for n in nodes)}

# stale-artifact evidence
import os
def mt(p):
    return os.stat(p).st_mtime
out["freshness"] = {
    "summary_mtime": mt(H / "run/summary.json"),
    "build_py_mtime": mt(H / "lean/build.py"),
    "premises_mtime": mt(H / "premises.json"),
    "premise_audit_mtime": mt(H / "run/premise_audit.json"),
    "build_py_newer_than_summary": mt(H / "lean/build.py") > mt(H / "run/summary.json"),
    "premises_newer_than_audit": mt(H / "premises.json") > mt(H / "run/premise_audit.json"),
    "btfr_runtime_recorded": lane.get("runtime_seconds"),
    "btfr_runtime_in_RESULT_md": 421.0,
    "empirical_summary_mtime": mt(H / "run/empirical_summary.json"),
}

# run_empirical hard-codes edge arithmetic verdict
out["summary_hardcodes"] = {
    "run_empirical_edge_arithmetic_literal": "arithmetic_verdict\": \"PASS\"" in
        (H / "run_empirical.py").read_text(),
    "run_all_result_literal": "\"result\": \"PASS\"" in (H / "run_all.py").read_text(),
}

(HERE / "independent_checks.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))

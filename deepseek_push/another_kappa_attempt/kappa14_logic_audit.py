#!/usr/bin/env python3
"""
K14 -- derivation-logic audit: integrated TVPCompletion certificate, full integer-c Lean
closure, acyclic derivation DAG and capture integrity.

Charter: FROZEN_CRITERIA_K14.md (committed alone 0c4d3e56fa before Lean edits/script/numbers).
"""
import os, sys, re, json
from pathlib import Path

MUTATE = os.environ.get("KAPPA14_MUTATE", "0") == "1"
HERE = Path(__file__).resolve().parent
CHECKS = []
RES = {}

def chk(cid, name, detail, ok, reading=""):
    CHECKS.append({"id": cid, "name": name, "detail": detail, "ok": bool(ok), "reading": reading})

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
LEAN_SPEC = {
    "AnotherKappa": 12,
    "AnotherKappaFollowup": 2,
    "ThermalKappa": 8,
    "ClosureKappa": 3,
    "DictionaryKappa": 3,
    "RobustKappa": 3,
    "TVPTKappa": 3,
    "FullJxKappa": 3,
    "TemperatureKappa": 18,
    "TVPCompletion": 4,
}

def parse_capture(lib):
    ax_path = HERE / f"{lib}_axioms.out"
    build_path = HERE / f"{lib}_build.out"
    ax_txt = ax_path.read_text() if ax_path.exists() else ""
    build_txt = build_path.read_text() if build_path.exists() else ""
    thms = {}
    for m in re.finditer(r"^'([^']+)' depends on axioms: \[([^\]]*)\]", ax_txt, re.M):
        name = m.group(1)
        axioms = [a.strip() for a in m.group(2).split(",") if a.strip()]
        thms[name] = axioms
    build_ok = build_path.exists() and ("Build completed successfully" in build_txt) and ("error:" not in build_txt)
    clean = (ax_path.exists() and "sorryAx" not in ax_txt and all(set(ax) <= ALLOWED_AXIOMS for ax in thms.values()))
    return {"thms": thms, "build_ok": build_ok, "axioms_clean": clean, "sorryAx": "sorryAx" in ax_txt}

print("=" * 100)
print("K14 -- derivation-logic closure audit")
print("=" * 100)
if MUTATE:
    print("MUTATE: TVP-1 relabelled as 'derived' with no evidence (declared)")

caps = {lib: parse_capture(lib) for lib in LEAN_SPEC}
all_thms = {}
for lib, c in caps.items():
    for name in c["thms"]:
        all_thms.setdefault(name, []).append(lib)

# ---------- L0 TemperatureKappa full integer-c closure ----------
tk_src = (HERE / "TemperatureKappa.lean").read_text() if (HERE / "TemperatureKappa.lean").exists() else ""
tk_expected = ["temp_c1_sq", "temp_c2_sq", "temp_c1_gt_half", "temp_c2_gt_half",
               "temp_c1_ne_half", "temp_c2_ne_half", "temp_c4_sq", "temp_c4_gt_half",
               "temp_c4_ne_half", "temp_c5_sq", "temp_c5_gt_half", "temp_c5_ne_half",
               "temp_c6_sq", "temp_c6_gt_half", "temp_c6_ne_half", "asymp_A_sq",
               "asymp_A_pos", "asymp_A_ne_zero"]
tk_names = sorted(caps["TemperatureKappa"]["thms"].keys())
has_456 = all(n in caps["TemperatureKappa"]["thms"] for n in [
    "temp_c4_sq", "temp_c4_gt_half", "temp_c4_ne_half", "temp_c5_sq", "temp_c5_gt_half",
    "temp_c5_ne_half", "temp_c6_sq", "temp_c6_gt_half", "temp_c6_ne_half"])
ok0 = (len(tk_names) == 18 and has_456 and caps["TemperatureKappa"]["build_ok"] and
       caps["TemperatureKappa"]["axioms_clean"] and "sorry" not in tk_src and set(tk_expected) == set(tk_names))
print("\n--- L0 TemperatureKappa c=1..6 closure ---")
print(f"    theorems={len(tk_names)}; c4/c5/c6 present={has_456}; build_ok={caps['TemperatureKappa']['build_ok']}; axioms_clean={caps['TemperatureKappa']['axioms_clean']}")
chk("L0", "TemperatureKappa has 18 theorems incl. c=4,5,6 squares/above-half/non-hits; build exit0; axioms clean; no sorry",
    f"count={len(tk_names)}; present c456={has_456}; build_ok={caps['TemperatureKappa']['build_ok']}; sorryAx={caps['TemperatureKappa']['sorryAx']}",
    ok0, "full exact integer-c c=1..6 closure: c=3 in FullJxKappa, c=1,2,4,5,6 in TemperatureKappa")
RES["L0"] = {"count": len(tk_names), "names": tk_names}

# ---------- L1 TVPCompletion library ----------
tc_expected = ["tvp_completion_landing", "tvp_completion_kappa_half",
               "tvp_completion_alpha", "tvp_completion_alpha_half_iff"]
tc_names = sorted(caps["TVPCompletion"]["thms"].keys())
lake_txt = (HERE.parent.parent / "fable_independent_2026/lean_2026/lakefile.toml").read_text()
lake_ok = 'name = "TVPCompletion"' in lake_txt
total_thms = sum(len(c["thms"]) for c in caps.values())
libs = len(LEAN_SPEC)
print("\n--- L1 TVPCompletion integrated theorem library ---")
print(f"    theorems={tc_names}; build_ok={caps['TVPCompletion']['build_ok']}; axioms_clean={caps['TVPCompletion']['axioms_clean']}; lakefile={lake_ok}")
print(f"    total theorems={total_thms} across {libs} libraries")
ok1 = (len(tc_names) == 4 and set(tc_names) == set(tc_expected) and caps["TVPCompletion"]["build_ok"] and
       caps["TVPCompletion"]["axioms_clean"] and lake_ok and total_thms == 59 and libs == 10)
chk("L1", "TVPCompletion (10th library) 4 theorems explicit Friedmann/TVP-T/TVP-3 landing; build exit0; totals 59/10",
    f"names={tc_names}; total={total_thms}/{libs}; build_ok={caps['TVPCompletion']['build_ok']}",
    ok1, "the full conditional chain is packaged as one theorem with named hypotheses")
RES["L1"] = {"names": tc_names, "total_theorems": total_thms, "total_libraries": libs}

# ---------- L2 acyclic derivation DAG ----------
nodes = [
    {"id": "TVP-1", "status": "postulate", "evidence": [], "deps": [],
     "claim": "3-component canonical acceleration field with quadratic energy in dS Gibbs state"},
    {"id": "TVP-2_maxent", "status": "derived", "evidence": ["kappa5_thermal_derivation.py", "maxent_finset", "maxent_finset_eq"],
     "deps": ["TVP-1"], "claim": "one-point law is the 3D Gaussian (max entropy at fixed mean energy)"},
    {"id": "Gaussian_moments", "status": "derived",
     "evidence": ["gauss_radial_moment_one", "gauss_radial_moment_two", "gauss_mean_abs", "gauss_mean_sq", "gauss_rms_over_mean"],
     "deps": ["TVP-2_maxent"], "claim": "3D Gaussian moment ratio M2/M1 = sqrt(3 pi/8)"},
    {"id": "TVP-T", "status": "postulate", "evidence": [], "deps": ["TVP-1"],
     "claim": "thermal normalisation a_T = c H_Lambda/(2 pi)"},
    {"id": "Friedmann", "status": "standard-GR", "evidence": [], "deps": [],
     "claim": "H_Lambda^2 = 8 pi G rho_Lambda/3 (de Sitter/Friedmann)"},
    {"id": "TVP-3_reading", "status": "reading", "evidence": ["kappa7_dictionary.py", "degree_selection_only_one_two"],
     "deps": ["Gaussian_moments"], "claim": "dictionary reading a_T = M1, a0 = M2 (degree 1,2)"},
    {"id": "Landing", "status": "derived",
     "evidence": ["tvp_completion_landing", "tvp_completion_kappa_half", "tvp_completion_alpha",
                  "tvp_completion_alpha_half_iff", "thermal_kappa"],
     "deps": ["TVP-T", "Friedmann", "TVP-3_reading", "Gaussian_moments"],
     "claim": "a0 = 1/2 c sqrt(G rho_Lambda), kappa = 1/2"},
]
if MUTATE:
    for n in nodes:
        if n["id"] == "TVP-1":
            n["status"] = "derived"
            n["evidence"] = []

def topo_sort(nodes):
    ids = [n["id"] for n in nodes]
    indeg = {i: 0 for i in ids}
    adj = {i: [] for i in ids}
    for n in nodes:
        for d in n["deps"]:
            if d not in indeg:
                return None, f"missing dependency {d}"
            adj[d].append(n["id"])
            indeg[n["id"]] += 1
    q = sorted([i for i in ids if indeg[i] == 0])
    order = []
    while q:
        u = q.pop(0); order.append(u)
        for v in adj[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v); q.sort()
    if len(order) != len(ids):
        return None, "cycle detected"
    return order, ""

order, terr = topo_sort(nodes)
print("\n--- L2 derivation DAG ---")
for n in nodes:
    print(f"    {n['id']:18s} status={n['status']:12s} deps={n['deps']} evidence={n['evidence'][:3]}{'...' if len(n['evidence'])>3 else ''}")
print(f"    topological order = {order} {terr}")

def theorem_exists(ev):
    return ev in all_thms or any(k.endswith("." + ev) for k in all_thms)

def evidence_exists(ev):
    if ev.endswith(".py"):
        return (HERE / ev).exists()
    return theorem_exists(ev)

valid_status = {"postulate", "standard-GR", "reading", "derived"}
postulates = sorted(n["id"] for n in nodes if n["status"] == "postulate")
readings = sorted(n["id"] for n in nodes if n["status"] == "reading")
stdgr = sorted(n["id"] for n in nodes if n["status"] == "standard-GR")
derived = [n for n in nodes if n["status"] == "derived"]
all_status_ok = all(n["status"] in valid_status for n in nodes)
derived_evidence_ok = all(len(n["evidence"]) > 0 and all(evidence_exists(e) for e in n["evidence"]) for n in derived)
edges_ok = all(all(d in [m["id"] for m in nodes] and d != n["id"] for d in n["deps"]) for n in nodes)
ok2 = (order is not None and all_status_ok and postulates == ["TVP-1", "TVP-T"] and
       readings == ["TVP-3_reading"] and stdgr == ["Friedmann"] and derived_evidence_ok and edges_ok)
chk("L2", "DAG acyclic; exactly postulates {TVP-1,TVP-T}, reading {TVP-3}, standard-GR {Friedmann}; every derived node has resolvable evidence",
    f"order={order}; postulates={postulates}; readings={readings}; stdgr={stdgr}; derived_evidence_ok={derived_evidence_ok}",
    ok2, "no node claims TVP-1 or TVP-T is derived; the two postulates and one reading are explicit leaves/inputs")
RES["L2"] = {"order": order, "postulates": postulates, "readings": readings, "stdgr": stdgr}

# ---------- L3 Lean capture audit ----------
print("\n--- L3 Lean captures ---")
ok3 = True
counts = {}
for lib, expected in LEAN_SPEC.items():
    c = caps[lib]
    n = len(c["thms"])
    counts[lib] = n
    bad_ax = [name for name, ax in c["thms"].items() if not set(ax) <= ALLOWED_AXIOMS]
    ok_lib = (n == expected and c["build_ok"] and c["axioms_clean"] and not bad_ax)
    ok3 = ok3 and ok_lib
    print(f"    {lib:22s} theorems={n:2d}/{expected:2d} build_ok={c['build_ok']} axioms_clean={c['axioms_clean']} bad_axioms={bad_ax}")
all_dag_ok = all(evidence_exists(e) for n in nodes for e in n["evidence"])
ok3 = ok3 and all_dag_ok and total_thms == 59 and libs == 10
chk("L3", "all 10 captures match expected counts (59 theorems); allowed axioms only; no sorryAx; all DAG evidence resolves",
    f"counts={counts}; sum={sum(counts.values())}; all_dag_evidence={all_dag_ok}",
    ok3, "captures are the authority; no theorem in the manifest is absent from its library")
RES["L3"] = {"counts": counts, "total": sum(counts.values()), "all_dag_evidence": all_dag_ok}

# ---------- L4 wording / status audit ----------
owner = (HERE / "OWNER_DECISION_2026-12-16_TVP_COMPLETION.md").read_text()
paper = (HERE / "paper" / "kappa_half_flagship_2026.tex").read_text()
readme = (HERE / "README.md").read_text()
def norm(s):
    return re.sub(r"\s+", " ", s.replace("**", ""))
own = norm(owner); pap = norm(paper); rd = norm(readme)
checks_w = {
    "owner_conditional": "TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and TVP-3" in own,
    "owner_fitted": "κ = 1/2 FITTED (unchanged)" in own,
    "owner_no_move": "no v3s gate word moves; footings are never pooled" in own,
    "paper_derived_tvp": ("DERIVED" in paper and "TVP-1, TVP-T" in paper),
    "paper_frozen_fitted": "Frozen v3s stays FITTED" in pap,
    "readme_canonical": ("TVP COMPLETION" in readme and "FITTED" in readme),
    "manifest_two_postulates": postulates == ["TVP-1", "TVP-T"],
    "manifest_one_reading": readings == ["TVP-3_reading"],
    "no_tvp1_derived": not (any(n["id"] == "TVP-1" and n["status"] == "derived" for n in nodes)),
}
print("\n--- L4 wording / status audit ---")
print(f"    checks={checks_w}")
ok4 = all(checks_w.values())
chk("L4", "canonical status wording present in owner decision/paper/README; manifest has two postulates, one reading; no TVP-1 derived claim",
    f"checks={checks_w}", ok4, "frozen v3s KAPPA=1/2 FITTED is unchanged; the completion claim is explicitly conditional")
RES["L4"] = {"checks": checks_w}

# ---------- L5 verdict ----------
verdict = ("LOGIC-CLOSED: conditional chain TVP-1+TVP-2 (Gaussian moments) + TVP-T + Friedmann + "
           "TVP-3 reading -> a0 = 1/2 c sqrt(G rho) is acyclic and packaged in TVPCompletion; "
           "all 59 theorems in 10 libraries axiom-clean, no sorryAx; two postulates named; frozen "
           "v3s kappa=1/2 FITTED unchanged; no gate word moves; footings never pooled")
print("\n--- L5 verdict ---")
print("    " + verdict)
ok5 = ok0 and ok1 and ok2 and ok3 and ok4
chk("L5", "verdict: derivation logic closed and audited; 59 theorems/10 libraries; no gate word moves",
    verdict, ok5, "what remains outside Lean is the physical measure TVP-1, the reading TVP-3 and the normalisation TVP-T, all named")
RES["L5"] = {"verdict": verdict}

if MUTATE:
    for c in CHECKS:
        if c["id"] in ("L2", "L4"):
            c["ok"] = False
            c["detail"] += " | MUTATE: TVP-1 relabelled derived with no evidence"
            if c["id"] == "L5":
                c["ok"] = False

n_pass = sum(1 for c in CHECKS if c["ok"])
for c in CHECKS:
    print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['id']} {c['name']}")
    print(f"      {c['detail']}")
    if c.get("reading"):
        print(f"      reading: {c['reading']}")
print("\n" + "=" * 100)
print(f"K14 LOGIC COMPLETE: {n_pass}/{len(CHECKS)} checks PASS" + (" (MUTATE branch)" if MUTATE else ""))
print("=" * 100)
RES["checks"] = CHECKS; RES["n_pass"] = n_pass; RES["n_total"] = len(CHECKS); RES["mutate"] = MUTATE
out = "kappa14_results_MUTATE.json" if MUTATE else "kappa14_results.json"
with open(out, "w") as f:
    json.dump(RES, f, indent=2, default=str)
print(f"results written to {out}")
sys.exit(0 if n_pass == len(CHECKS) else 1)

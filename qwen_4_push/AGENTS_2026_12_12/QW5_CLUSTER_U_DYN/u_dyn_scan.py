#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN scan reproduction (FROZEN_CRITERIA.md K2 and K2b; committed alone as bd27f3caa5).
Executes FXG13 A5's own machinery READ-ONLY (fxg13a5.py, truncated before its mode dispatch) and:
  K2  - recomputes A5's frozen 144-run verdict from A5's stored run parts (2 footings x (5 KiDS + 7 X-COP)
        x mu in {3, 1, 0.3}/Mpc x phi in {1, 0.5}), independently of A5's WORDS code path;
  K2b - reruns the median KiDS cluster at mu = 3/Mpc, phi = 1, both footings, through A5's own run5 and
        compares to the stored run;
and computes the attainability measure alpha(R) = lift(R) / (target(R) - record(R)) at R = 1.42 and 3.0 Mpc
for every stored KiDS run (the frozen measure of FROZEN_CRITERIA section 2).
Writes u_dyn_scan.json / u_dyn_scan.out in this folder only.  No other lane's file is written.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, os, resource, sys, time
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A5 = os.path.join(REPO, "closure_2026_12_10", "FXG13_g13a_fix", "A5")
T0 = time.time(); LOG = []
RES = dict(lane="QW5_CLUSTER_U_DYN", criteria="bd27f3caa5", checks={}, words={}, alpha={}, notes=[])
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, "u_dyn_scan.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, "u_dyn_scan.out"), "w").write("\n".join(LOG) + "\n")
P("QW5_CLUSTER_U_DYN scan reproduction: FXG13 A5's stored 144-run family, read-only.  Adopts nothing; changes no gate word.")

A5P = os.path.join(A5, "fxg13a5.py")
TXT = open(A5P).read()
CUT = TXT.index("MUS = (3.0, 1.0, 0.3)")
NS = {"__file__": A5P, "__name__": "fxg13_a5_lib"}
exec(compile(TXT[:CUT], A5P, "exec"), NS)
FEET = tuple(NS["FEET"]); run5 = NS["run5"]; rec_of = NS["rec_of"]; chain_profiles = NS["chain_profiles"]
import hashlib
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
P(f"A5 machinery sha256 {sha(A5P)[:16]} (read-only; its parts/ read, its files never written).")

# ------------------------------------------------------------------ K2: the 144-run verdict recomputed from the stored parts
parts = os.path.join(A5, "parts")
runs = {}
for ft in FEET:
    for phi in (1.0, 0.5):
        f = os.path.join(parts, f"run_{ft}_{phi:g}.json")
        j = json.load(open(f)); runs.update(j["runs"])
VALID = json.load(open(os.path.join(parts, "valid.json")))
CTRL = json.load(open(os.path.join(parts, "ctrl.json")))
A5J = json.load(open(os.path.join(A5, "fxg13a5.json")))
MUS = (3.0, 1.0, 0.3); PHIS = (1.0, 0.5)
P(f"stored runs loaded: {len(runs)} (must be 144 = 2 x (5+7) x 3 x 2)")
RES["checks"]["K2_n_runs_144"] = dict(pass_=len(runs) == 144, n=len(runs))

vok = bool(VALID["V1"]["ok"] and VALID["V2"]["ok"])
words = {}
for ft in FEET:
    allvalid = vok; reach = []; best = None; cells = {}
    for mu in MUS:
        for phi in PHIS:
            ks = [runs[f"{ft}|kids{j}|mu{mu:g}|phi{phi:g}"] for j in range(5)]
            allvalid &= all(k["ok"] for k in ks + [runs[f"{ft}|xcop{j}|mu{mu:g}|phi{phi:g}"] for j in range(7)])
            nreach = sum(k["reach"] for k in ks)
            cells[f"mu{mu:g}|phi{phi:g}"] = dict(valid=all(k["ok"] for k in ks), reach_sum=int(nreach),
                                                 lift_median=[float(np.median([k["lift"][i] for k in ks])) for i in (0, 1)])
            if vok and all(k["ok"] for k in ks) and nreach >= 3: reach.append((mu, phi))
            ml = [float(np.median([k["lift"][i] for k in ks])) for i in (0, 1)]
            if best is None or ml[0] > best[2][0]: best = (mu, phi, ml)
    need = [float(np.median([runs[f"{ft}|kids{j}|mu3|phi1"]["need"][i] for j in range(5)])) for i in (0, 1)]
    w = "TRANSIENT REACHES U-SHAPE" if reach else ("FALLS SHORT" if allvalid else "NOT DECIDED")
    words[ft] = dict(word=w, reach=reach, best_mu=best[0], best_phi=best[1], best_lift_median=best[2], need_median=need,
                      short_by=[need[i] - best[2][i] for i in (0, 1)], all_valid=allvalid, cells=cells,
                      spans_Gyr_max=max(v["span_Gyr"] for k, v in runs.items() if k.startswith(ft + "|")))
    P(f"WORD [{ft}] {w}: best (mu {best[0]:g}, phi {best[1]:g}) median lift {best[2][0]:+.6f} / {best[2][1]:+.6f} vs needed "
      f"{need[0]:+.4f} / {need[1]:+.4f}; short by {need[0]-best[2][0]:.4f} / {need[1]-best[2][1]:.4f}; reach cells {reach}; longest span {words[ft]['spans_Gyr_max']:.2f} Gyr")
RES["words"] = words
# compare with A5's committed words
cmp = {}
for ft in FEET:
    w5 = A5J["words"][ft]
    cmp[ft] = dict(a5_word=w5["word"], recomputed=words[ft]["word"], same_word=(w5["word"] == words[ft]["word"]),
                   a5_best=[w5["best_lift_median"][i] for i in (0, 1)], d_lift=[abs(w5["best_lift_median"][i] - words[ft]["best_lift_median"][i]) for i in (0, 1)],
                   a5_short=[w5["short_by"][i] for i in (0, 1)], d_short=[abs(w5["short_by"][i] - words[ft]["short_by"][i]) for i in (0, 1)],
                   a5_reach=w5["reach"], same_reach=(w5["reach"] == words[ft]["reach"]))
    RES["checks"][f"K2_word|{ft}"] = dict(pass_=cmp[ft]["same_word"] and cmp[ft]["same_reach"] and max(cmp[ft]["d_lift"]) <= 1e-9 and max(cmp[ft]["d_short"]) <= 1e-9, **cmp[ft])
    P(f"  K2 compare [{ft}]: word A5 '{cmp[ft]['a5_word']}' vs recomputed '{cmp[ft]['recomputed']}'; lift A5 {cmp[ft]['a5_best']} vs {words[ft]['best_lift_median']}")
# the frozen K2 numbers
RES["checks"]["K2_best_lift_canonical"] = dict(pass_=abs(words["canonical"]["best_lift_median"][0] - 0.096) <= 1e-3 and abs(words["canonical"]["best_lift_median"][1] + 0.065) <= 1e-3, **dict(zip(("l1", "l2"), words["canonical"]["best_lift_median"])))
RES["checks"]["K2_best_lift_alt"] = dict(pass_=abs(words["alt"]["best_lift_median"][0] - 0.090) <= 1e-3 and abs(words["alt"]["best_lift_median"][1] + 0.068) <= 1e-3, **dict(zip(("l1", "l2"), words["alt"]["best_lift_median"])))
reach0 = all(words[ft]["cells"][c]["reach_sum"] == 0 for ft in FEET for c in words[ft]["cells"])
RES["checks"]["K2_zero_reach_every_cell"] = dict(pass_=reach0, detail={ft: {c: words[ft]["cells"][c]["reach_sum"] for c in words[ft]["cells"]} for ft in FEET})
RES["checks"]["K2_validation"] = dict(pass_=vok, V1=VALID["V1"]["ok"], V2=VALID["V2"]["ok"], L1_V1=VALID["V1"]["L1"], L1_V2=VALID["V2"]["L1"])

# ------------------------------------------------------------------ K2b: independent rerun of the median KiDS cluster at mu = 3, phi = 1
P("\nK2b: independent rerun (median KiDS, mu = 3/Mpc, phi = 1), through A5's run5.")
rec_of2 = rec_of
PRK = {}
t = time.time()
PR, k0 = chain_profiles()
P(f"  chain profiles built in {time.time() - t:.0f} s; K0 chain base {k0}")
RES["checks"]["K0_chain_base"] = dict(pass_=abs(k0["canonical"] - 0.0129) <= 1e-4 and abs(k0["alt"] - 0.0129) <= 1e-4, **k0)
rerun = {}
for ft in FEET:
    p = PR[ft]["kids"][2]; t = time.time()
    o = run5(p, 3.0, 1.0); rr = rec_of2(o, p)
    st = runs[f"{ft}|kids2|mu3|phi1"]
    d = dict(ok=rr["ok"], frac=rr["frac"], lift=rr["lift"], span_Gyr=rr["span_Gyr"], charge_err=rr["charge_err"],
             stored_frac=st["frac"], stored_lift=st["lift"], stored_ok=st["ok"],
             d_frac=[abs(rr["frac"][i] - st["frac"][i]) for i in (0, 1)], d_lift=[abs(rr["lift"][i] - st["lift"][i]) for i in (0, 1)],
             wall_s=time.time() - t, T=p["T"], Rec=p["Rec"])
    rerun[ft] = d
    P(f"  [{ft}] rerun: frac {rr['frac']} lift {rr['lift']} ok {rr['ok']} ({d['wall_s']:.0f} s); stored {st['frac']} {st['lift']}; "
      f"d_frac {d['d_frac'][0]:.2e}/{d['d_frac'][1]:.2e}")
    RES["checks"][f"K2b_rerun|{ft}"] = dict(pass_=rr["ok"] and st["ok"] and max(d["d_frac"]) <= 1e-6, **d)
RES["rerun"] = rerun

# ------------------------------------------------------------------ the attainability measure alpha(R) for every stored KiDS run
AL = {}
for ft in FEET:
    v = []
    for mu in MUS:
        for phi in PHIS:
            for j in range(5):
                k = runs[f"{ft}|kids{j}|mu{mu:g}|phi{phi:g}"]
                tgt = k.get("T", [1.0, 1.0]); rec = k["Rec"]
                a1 = k["lift"][0] / (tgt[0] - rec[0]) if abs(tgt[0] - rec[0]) > 1e-9 else float("nan")
                a3 = k["lift"][1] / (tgt[1] - rec[1]) if abs(tgt[1] - rec[1]) > 1e-9 else float("nan")
                v.append(dict(key=f"{ft}|kids{j}|mu{mu:g}|phi{phi:g}", a142=a1, a300=a3, lift=list(k["lift"]), Rec=list(rec), T=list(tgt)))
    a1 = [x["a142"] for x in v]; a3 = [x["a300"] for x in v]
    both = [min(x["a142"], x["a300"]) for x in v]
    AL[ft] = dict(n=len(v), a142_median=float(np.median(a1)), a142_max=float(np.max(a1)), a300_median=float(np.median(a3)), a300_max=float(np.max(a3)),
                  both_max=float(np.max(both)), best=dict(max(v, key=lambda x: x["a142"])),
                  record_C142_median=float(np.median([x["Rec"][0] for x in v])), record_C300_median=float(np.median([x["Rec"][1] for x in v])),
                  by_cluster={f"kids{j}": dict(Rec=v[j]["Rec"], T=v[j]["T"]) for j in range(5)})
    P(f"ALPHA [{ft}] over the 30 KiDS runs: alpha(1.42) median {AL[ft]['a142_median']:+.3f} max {AL[ft]['a142_max']:+.3f}; "
      f"alpha(3.0) median {AL[ft]['a300_median']:+.3f} max {AL[ft]['a300_max']:+.3f}; max min(alpha) {AL[ft]['both_max']:+.3f}; record C(<1.42) median {AL[ft]['record_C142_median']:.3f}")
RES["alpha"] = AL
RES["checks"]["K2_alpha_two_sided"] = dict(pass_=AL["canonical"]["both_max"] < 1.0 or AL["alt"]["both_max"] < 1.0, canonical=AL["canonical"]["both_max"], alt=AL["alt"]["both_max"],
                                           note="max over the 30 KiDS runs of min(alpha(1.42), alpha(3.0)); a single alpha needs both = 1")
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"\nchecks: {len(RES['checks']) - nf} pass, {nf} fail.")
save()
P(f"done [{time.time() - T0:.0f} s]; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e9:.2f} GB.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()

"""RAD1 report tables (no new physics): reads rad1_window.json (as frozen), rad1_window_A3.json (POST HOC A3/A4),
rad1_static.json, and prints per-cell escape-allowed margins under the graded, strict and lenient readings, the words
of each reading, and the cluster ratios. Lenient reading (FROZEN_CRITERIA section 4, reported): the cosmic line also
at delta <= 0.249, i.e. beta_cos x sqrt(0.249/1e-3) = 15.78.
Usage: python3 -I -B rad1_report.py OUT.json > rad1_report.out
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = sys.argv[1]; LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
W = json.load(open(os.path.join(HERE, "rad1_window.json"))); A = json.load(open(os.path.join(HERE, "rad1_window_A3.json")))
ST = {(c["footing"], c["logMb"], c["k"]): c for c in json.load(open(os.path.join(HERE, "rad1_static.json")))["cells"]}
G = np.array(W["grid_kms"]); LEN = math.sqrt(0.249 / 1e-3); res = {}

def lenient_rows(o, st):
    out = []
    for x in o["rows"]:
        cpd = x["c_kms"] / st["v_f_kms"]; bcos = st["beta_cos_c"] * st["cd"] / cpd
        b = min(st["beta_loc"], bcos, st["beta_H"]); bl = min(st["beta_loc"], LEN * bcos, st["beta_H"])
        broll = 1e-3 / (7.84e-3 * x["c_kms"] / 299792.458)          # C7: psi = DEX1's rolling DE (1 + w = 6.3e-5), STP1's roll over 10 Gyr
        out.append(dict(c_kms=x["c_kms"], m=x["margin"], ml=x["margin"] * (bl / b)**2, mr=x["margin"] * min(1.0, (broll / b)**2), esc=x["escape"], res=x["resolved"]))
    return out
def words(cells, key):
    cp = np.array([[r[key] >= 1 and r["esc"] and r["res"] for r in c] for c in cells])
    if cp.all(axis=0).any():
        i = np.where(cp.all(axis=0))[0]; return f"WINDOW OPENS [{G[i[0]]:.1f}, {G[i[-1]]:.1f}] km/s"
    if cp.any(): return "PARTIAL"
    return "NO WINDOW"
P("== coupling (i), POST HOC A3/A4 graded-equivalent arm f_osc0 = 1e-4 (clip-free) and cap readings ==")
for f0, cap in ((1e-4, 0.999999), (1e-3, 0.999999), (0.1, 0.99), (0.1, 0.85), (0.3, 0.99), (0.3, 0.85), (0.3, 0.999999)):
    for fo in ("canonical", "alt"):
        cs = [o for o in A["rows"] if o["footing"] == fo and o["f_osc0"] == f0 and abs(o["cap"] - cap) < 1e-12]
        cells = [lenient_rows(o, ST[(o["footing"], o["logMb"], o["k"])]) for o in cs]
        bests = [max([r["m"] for r in c if r["esc"] and r["res"]] or [0]) for c in cells]
        bestl = [max([r["ml"] for r in c if r["esc"] and r["res"]] or [0]) for c in cells]
        wg = words(cells, "m"); wl = words(cells, "ml")
        bestr = [max([r["mr"] for r in c if r["esc"] and r["res"]] or [0]) for c in cells]
        res[f"i_f{f0:g}_cap{cap:g}_{fo}"] = dict(word_graded=wg, word_lenient=wl, best_allowed=bests, best_allowed_lenient=bestl, best_allowed_C7_roll=bestr,
                                                 MT1=[o["MT1_margin_at_c"] for o in cs], eta_peak_kms=[o["eta_peak_c_kms"] for o in cs],
                                                 eta_M4_over_M1=[o["eta_M4_over_M1"] for o in cs], dyn_factor=[o["dyn_factor"] for o in cs])
        P(f"(i) f_osc0 {f0:g} cap {cap:g} [{fo}]: graded {wg} (best escape-allowed margins {', '.join(f'{b:.1e}' for b in bests)}); "
          f"lenient {wl} ({', '.join(f'{b:.1e}' for b in bestl)}); C7 rolling-DE {max(bestr):.1e}; MT1 at c max {max(o['MT1_margin_at_c'] for o in cs):.1e}; "
          f"eta(M=4)/eta(M=1) {min(o['eta_M4_over_M1'] for o in cs):.2f}-{max(o['eta_M4_over_M1'] for o in cs):.2f}; mean-source factor {min(o['dyn_factor'] for o in cs):.2e}-{max(o['dyn_factor'] for o in cs):.2f}")
P("== S-FL sources (as frozen; graded (ii) = BASE p3) ==")
for o in W["fluid"]:
    st = ST[(o["footing"], o["logMb"], 2)]
    for src, so in o["sources"].items():
        best = 0.0; bestl = 0.0; bc = None
        for wn, w in so["windows"].items():
            for x in w["rows"]:
                if not (x["escape"] and x["resolved"]): continue
                cpd = x["c_kms"] / st["v_f_kms"]
                bcos = so["beta_cos_c"] * st["cd"] / cpd; b = min(so["beta_loc"], bcos); bl = min(so["beta_loc"], LEN * bcos)
                if x["margin"] > best: best = x["margin"]; bc = x["c_kms"]
                bestl = max(bestl, x["margin"] * (bl / b)**2)
        res[f"fl_{o['arm']}_{o['footing']}_{o['logMb']}_{src}"] = dict(best_allowed=best, best_c_kms=bc, best_allowed_lenient=bestl, R_hot_kpc=o["R_hot_kpc"],
                                                                     eta_M4_over_M1=so.get("eta_M4_over_M1"))
        P(f"S-FL {o['arm']} [{o['footing']}] {o['logMb']} {src}: best escape-allowed margin {best:.1e} at {bc} km/s; lenient {bestl:.1e}; R_hot {o['R_hot_kpc']:.0f} kpc; eta(M=4)/eta(M=1) {so.get('eta_M4_over_M1', float('nan')):.2f}")
P("== extra POST HOC reading (AMENDMENTS A5, not graded): a 10 Gyr line, escape within 10 Gyr; (i) A3 arms ==")
for f0, cap in ((1e-4, 0.999999), (0.1, 0.99), (0.3, 0.99)):
    for fo in ("canonical", "alt"):
        cs = [o for o in A["rows"] if o["footing"] == fo and o["f_osc0"] == f0 and abs(o["cap"] - cap) < 1e-12]
        need = []; needl = []
        for o in cs:
            st = ST[(o["footing"], o["logMb"], o["k"])]; rows = lenient_rows(o, st)
            ok = [r for r in o["rows"] if st["x_k"] * st["t_unit_Gyr"] / (r["c_kms"] / st["v_f_kms"]) <= 10.0 and r["resolved"]]
            okl = [lr for lr, r in zip(rows, o["rows"]) if st["x_k"] * st["t_unit_Gyr"] / (r["c_kms"] / st["v_f_kms"]) <= 10.0 and r["resolved"]]
            need.append(max(r["margin"] for r in ok) / 0.2); needl.append(max(r["ml"] for r in okl) / 0.2)
        res[f"extra10_i_f{f0:g}_cap{cap:g}_{fo}"] = dict(best_over_line=need, best_over_line_lenient=needl)
        P(f"(i) f_osc0 {f0:g} cap {cap:g} [{fo}]: best (2 Gyr / t_cool) / 0.2 where waves leave R_k in 10 Gyr: {', '.join(f'{x:.2e}' for x in need)} (lenient {', '.join(f'{x:.2e}' for x in needl)}); 1 = the 10 Gyr line met")
res["log"] = LOG
json.dump(res, open(OUT, "w"), indent=1)
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

#!/usr/bin/env python3
"""MWK1: every Gaia DR4 Milky Way row of form B scored with one kernel, through each source lane's own code (read-only).

  nice -n 15 python3 -B mwk1_score.py KERNEL        KERNEL in mono | simple | nu10  ->  mwk1_rows_KERNEL.json / .out

Criteria FROZEN_CRITERIA.md (8156301d95). POST HOC information; the sealed file and every published label are unchanged.
Modules imported read-only (spec_from_file_location; no bytecode written):
  LFL1  closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py (imports MWB1's mwb1_score.py)
  KDR4  closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py   (its module name nu_mono rebound to the kernel)
  KZD1  closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_run.py  (its module global PRED rebound to the rebuilt table)
  DR4MJ1 closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.py      (its module globals S, H rebound; d["KP"] replaced)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, io, json, glob, math, contextlib, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import mwk1_core as C

ROOT = C.ROOT
KERNEL = sys.argv[1]
assert KERNEL in C.KERNELS
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()):
        spec.loader.exec_module(m)
    return m


for v in ("LFL1_MUTATE", "MWB1_MUTATE", "KAP1_MUTATE", "DR4MJ1_CURVE", "DR4MJ1_NOPIN"):
    os.environ.pop(v, None)
L1 = load("lfl1_score", "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")
MW = L1.MW
KD = load("kdr4_scan", "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py")
KR = load("kzd1_run", "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_run.py")
DM = load("dr4mj1", "closure_2026_12_03/DR4MJ1_milky_way_joint_odds/dr4mj1.py")

DR4 = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")
MWD = os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run")
KZD = os.path.join(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")

sealed, kzp = C.tables(KERNEL)
S = MW.Sealed(sealed)
H = L1.Halo(S)


# ---------------------------------------------------------------- LFL1 + MWB1 on one file
def lfl_mwb(A):
    r = L1.score(S, H, A)
    lfl = {}
    for foot in C.FOOTS:
        d = r[foot]["detail"]
        lfl[foot] = dict(labels=r[foot]["labels"], chi2_F=d["chi2_F"], s_F=d["s_F"], chi2_L=d["chi2_L"], chi2_L_best=d["chi2_L_best"],
                         delta=d["delta"], p_F=d["p_F"], p_L=d["p_L"],
                         scalars={q: dict(value=v["value"], sigma=v["sigma"], F_band=list(v["F_band"]), d_F=v["d_F"], d_L=v["d_L"], label=v["label"])
                                  for q, v in d["scalars"].items()})
    m = MW.score_analysis(S, A)
    mwb = {foot: dict(labels=m[foot]["labels"],
                      P2_vector={k: v for k, v in m[foot]["detail"]["curve"]["P2_vector"].items()} if "curve" in m[foot]["detail"] else None)
           for foot in C.FOOTS}
    return lfl, mwb


def g12(lfl, mwb):
    out = {}
    for foot in C.FOOTS:
        excl = [q for q, l in mwb[foot]["labels"].items() if "EXCLUDED" in l and "BOTH" not in l]
        rival = lfl[foot]["labels"]["vector"] == "PREDICTED HALO PREFERRED"
        out[foot] = dict(word="PASSES" if not excl and not rival else "FAILS", mwb1_excluded=excl, lfl1_prefers_rival=rival)
    return out


OUT = dict(kernel=KERNEL)
A = json.load(open(DR4))
P(f"MWK1 rows with kernel {KERNEL}. POST HOC information; kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")

# R-LFL1, R-MWB1, R-G12
lfl, mwb = lfl_mwb(A)
OUT["LFL1"], OUT["MWB1"], OUT["G12"] = lfl, mwb, g12(lfl, mwb)
for foot in C.FOOTS:
    x = lfl[foot]
    P(f"[{foot}] LFL1: chi2 F {x['chi2_F']:.4f} (s {x['s_F']:.4f}), halo best {x['chi2_L_best']:.4f}, Delta {x['delta']:+.4f} -> {x['labels']}")
    for q, v in x["scalars"].items():
        P(f"[{foot}]   {q}: {v['value']:.1f} +- {v['sigma']:.1f}; form B {v['F_band'][0]:.2f}..{v['F_band'][1]:.2f} d_F {v['d_F']:.3f} d_L {v['d_L']:.3f} -> {v['label']}")
    P(f"[{foot}] MWB1: {mwb[foot]['labels']}")
    P(f"[{foot}] G12 (ARA3 rule): {OUT['G12'][foot]}")

# R-KDR4
KD.nu_mono = C.KERNELS[KERNEL]
R, V, st, _ = KD.load_meas(DR4)
kd = KD.scan_curve(R, V, st)
OUT["KDR4"] = kd
for foot in C.FOOTS:
    r = kd[foot]; s1 = r["variants"]["s1"]
    P(f"[{foot}] KDR4: envelope68 {r['envelope68']}; B1_s1 best {s1['kappa_best']:.4f} (a0 {(9.36e-11 if foot == 'canonical' else 1.13e-10) * s1['kappa_best'] / 0.5:.4e} m/s^2) 68% {s1['ci68']}; "
      f"1/2 inside {r['half_inside']}; 0.551 inside {r['record_0551_inside']}")
KD.nu_mono = C.NU_MONO

# R-KZD1 (primary scoring; covariance = DR4MJ1's from the stored file; robustness runs not repeated)
KR.PRED = kzp
K = json.load(open(KZD))
keys = K["keys"]
q = {"grid": np.array([np.nan if v is None else v for v in K["Kz_grid"]], float)}
sig = {}
for k in keys:
    if k in K["scalars"]:
        q[k], sig[k] = float(K["scalars"][k][0]), float(K["scalars"][k][1])
    else:
        q[k], sig[k] = float("nan"), float("nan")
idx = [i for i in range(36) if KR.GRID[i] in KR.VALID_CELLS and K["Kz_grid"][i] is not None]
st_k = np.array([K["Kz_grid_stat"][i] for i in idx])
cov_grid = np.diag(st_k ** 2) + sum(np.outer(x, x) for x in [np.array(v, float)[idx] for v in K["systematics"].values()])
kz = KR.score(q, cov_grid, idx, sig)
with contextlib.redirect_stdout(io.StringIO()):
    hl = KR.headline_block(q, sig, {})
OUT["KZD1"] = dict(primary=kz, headline=hl, n_cells=len(idx))
for foot in C.FOOTS:
    v = kz[foot]["vector"]
    P(f"[{foot}] KZD1 vector ({v['N']} cells): chi2 RMv {v['chi2']['RMv']:.3f} RMphi {v['chi2']['RMphi']:.3f} PD {v['chi2']['PD']:.3f}; LCDM "
      + " / ".join(f"{c:.3f}" for c in v["chi2_LCDM"]) + f"; kill {v['formB_kill']}; lfl bracket {v['lfl_bracket']} (Delta {v['lfl_bracket_delta']:+.3f}, F {v['lfl_bracket_F']}); "
      f"RM-v alone {v['lfl_RMv']} (Delta {v['lfl_RMv_delta']:+.3f})")
    for qn, s in kz[foot]["scalars"].items():
        P(f"[{foot}]   {qn}: d RMv {s['d']['RMv']:.3f} RMphi {s['d']['RMphi']:.3f} PD {s['d']['PD']:.3f} LCDM {s['d_LCDM']:.3f}; kill {s['formB_kill']}; bracket {s['lfl_bracket']}; RM-v {s['lfl_RMv']}")
    for which in ("H", "H2"):
        h = hl.get(f"{which}|{foot}")
        if h:
            P(f"[{foot}]   headline {which} {h['value']:.4f}: RMv band {h['bands']['RMv'][0]:.4f}-{h['bands']['RMv'][1]:.4f}; d RMv {h['d']['RMv']:.3f} "
              f"RMphi {h['d']['RMphi']:.3f} PD {h['d']['PD']:.3f} LCDM {h['d']['LCDM']:.3f} -> {h['label']} (disc vs round {h['disc_vs_round']})")
P("KZD1 bracket at R0 (K_z(R0,1.1), Sigma11_true, H), census s:")
for foot in C.FOOTS:
    for kind in C.KINDS:
        vals = [kzp["predictions"][foot][kind][v] for v in C.CENSUS]
        k11 = [x["Kz11_R0"] for x in vals]; s11 = [x["Sigma11_true"] for x in vals]; hh = [x["Kz20_R0"] / x["Kz11_R0"] for x in vals]
        P(f"  [{foot}] {kind:<5} Kz11 {min(k11):.2f}-{max(k11):.2f}; Sigma11_true {min(s11):.2f}-{max(s11):.2f}; H {min(hh):.4f}-{max(hh):.4f}")

# R-MJ3, R-MJ4
DM.S = S; DM.H = H
d = DM.load_data(); d["KP"] = kzp
DM.D_O, DM.D_Q = d["sO"], d["sQ"]
mj = {}
for foot in C.FOOTS:
    m = DM.models(d, foot)
    o, ch = DM.score_all(m, d["V"], d["K"], d["O"], d["Q"], d["st"], d["nf"])
    pp = {p: DM.per_probe(ch, p, DM.IR_Q if p == "Q" else DM.IR_C) for p in ("C", "K", "O", "Q")}
    mj[foot] = dict(joint=o, per_probe=pp)
    for j in ("J3", "J4"):
        P(f"[{foot}] DR4MJ1 {j}: Delta " + " / ".join(f"{x:+.4f}" for x in o[j]["delta"]) + f" -> {o[j]['word']}; raw lnBF {o[j]['lnBF']:+.4f}")
    P(f"[{foot}]   per probe Delta: " + ", ".join(f"{p} {v['delta']:+.4f}" for p, v in pp.items()))
OUT["DR4MJ1"] = mj

# R-MWD1
prim = os.path.join(MWD, "mwd1_dr4_mwb1.json")
lp, mp = lfl_mwb(json.load(open(prim)))
frag = {}
for fp in sorted(glob.glob(os.path.join(MWD, "fragile", "*.json"))):
    lf, mf = lfl_mwb(json.load(open(fp)))
    frag[os.path.basename(fp)] = dict(words={f: lf[f]["labels"]["vector"] for f in C.FOOTS}, delta={f: lf[f]["delta"] for f in C.FOOTS},
                                      mwb1={f: mf[f]["labels"] for f in C.FOOTS})
lr, _ = lfl_mwb(json.load(open(os.path.join(MWD, "mwd1_dr4_mwb1_random_only.json"))))
mw = {}
for foot in C.FOOTS:
    w = lp[foot]["labels"]["vector"]
    changed = [k for k, v in frag.items() if v["words"][foot] != w]
    final = f"NO VERDICT (DISTANCE SCALE); as computed: {w}" + (" FRAGILE (changed by " + ", ".join(changed) + ")" if changed else " (not FRAGILE)")
    mw[foot] = dict(final=final, as_computed=w, fragile=changed, delta=lp[foot]["delta"], chi2_F=lp[foot]["chi2_F"], s_F=lp[foot]["s_F"],
                    chi2_L_best=lp[foot]["chi2_L_best"], scalars=lp[foot]["labels"], mwb1=mp[foot]["labels"], random_only=lr[foot]["labels"]["vector"])
    P(f"[{foot}] MWD1: {final}; Delta {lp[foot]['delta']:+.4f} (chi2 F {lp[foot]['chi2_F']:.4f}, s {lp[foot]['s_F']:.4f}; halo {lp[foot]['chi2_L_best']:.4f}); "
      f"random-only {lr[foot]['labels']['vector']}; MWB1 {sorted(set(mp[foot]['labels'].values()))}")
    P(f"[{foot}]   bracket Deltas: " + ", ".join(f"{k.replace('mwd1_dr4_mwb1_', '').replace('.json', '')} {v['delta'][foot]:+.2f}" for k, v in frag.items()))
OUT["MWD1"] = dict(words=mw, fragile=frag, gates_carried="G1' FAIL (kernel-free, carried); G2' PASS (carried, not re-run)")

json.dump(OUT, open(os.path.join(HERE, f"mwk1_rows_{KERNEL}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"mwk1_rows_{KERNEL}.out"), "w").write("\n".join(LOG) + "\n")
P("done")

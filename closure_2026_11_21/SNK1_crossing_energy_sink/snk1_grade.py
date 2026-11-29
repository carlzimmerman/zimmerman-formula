#!/usr/bin/env python3
"""SNK1 grader (FROZEN_CRITERIA.md sections 3-6): D_k / f_k / D(R_k/2) per run at its own mass (CLA4's analyse, copied in
snk1_common.py); gains against same-seed controls; the gain's resolution factor rho from E3; D_ext,sink / D_ext2,sink from
DRQ1's spec; the 10.45 check; the energy bill (K-HEALTH from the event log, xi band, K-DESI) and the lead's comparisons;
words per eps and footing; known answers KA0, KA-E, KA-D; MUTATE MU-S / MU-B / MU-R (applicable) and MU-D (reported).
  nice -n 19 python3 -B snk1_grade.py -> snk1_grade.out / .json
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math
import numpy as np
from snk1_common import *
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
SHA = open(os.path.join(HERE, "FROZEN_SHA256.txt")).read().split()[0]
P(f"SNK1 grader; criteria sha256 {SHA}")
RES = dict(lane="SNK1", criteria_sha256=SHA, note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
DRQ = json.load(open(os.path.join(HERE, "..", "DRQ1_dwarf_requirement", "drq1_spec.json")))["deficit"]
LO, HI = 0.794, 1.26
EMID = json.load(open(os.path.join(HERE, "snk1_emid.json")))["eps_mid"] if os.path.exists(os.path.join(HERE, "snk1_emid.json")) else None
EPSS = [0.25, 0.5] + ([EMID] if EMID is not None and EMID not in (0.25, 0.5) else [])
SEEDS = {9.4: (0, 8, 19), 9.0: (1, 3, 6), 10.45: (0,)}
c_SI = 2.99792458e8; rho_DE = 5.842623654147841e-27; MSUN = 1.98847e30

# ---------------- load / analyse
AN = {}
def get(key, f):
    if key in AN: return AN[key]
    r = loadf(f)
    AN[key] = None if r is None else {"meta": r[0], **{z: analyse(r, z) for z in ZS}}
    return AN[key]
def sinkrun(T, s, cid, e, k=2): return get(("S", T, s, cid, e, k), path(T, s, cid, e, k))
def ctrl(T, s, cid): return get(("C", T, s, cid), control_path(T, s, cid))

# ---------------- KA-D
kad = (round(DRQ["canonical|z0.0|k2|9.0"]["D"]["ext"], 3), round(DRQ["canonical|z0.0|k2|9.0"]["D"]["ext2"], 3), round(DRQ["canonical|z0.0|k2|10.45"]["D"]["ext"], 3))
KAD = kad == (0.55, 0.509, 1.163); P(f"KA-D DRQ1 values {kad} -> {'PASS' if KAD else 'FAIL'}")

# ---------------- KA0
KA0 = False; k0 = sinkrun(9.4, 0, "R2", 0.0); c0 = ctrl(9.4, 0, "R2")
if k0 and c0:
    dl = [abs(math.log10(k0[z]["cells"][(ft, k)]["D"] / c0[z]["cells"][(ft, k)]["D"])) for z in ZS for ft in FOOTS for k in KS]
    df = [abs(k0[z]["cells"][(ft, k)]["f"] - c0[z]["cells"][(ft, k)]["f"]) for z in ZS for ft in FOOTS for k in KS]
    rk = loadf(path(9.4, 0, "R2", 0.0)); rc = loadf(control_path(9.4, 0, "R2"))
    same = float(np.mean(rk[1]["z0.0"]["nperi"] == rc[1]["z0.0"]["nperi"])); bit = bool(np.array_equal(rk[1]["z0.0"]["x"], rc[1]["z0.0"]["x"]))
    KA0 = max(dl) <= 0.005 and max(df) <= 0.005 and same >= 0.999
    P(f"KA0 eps = 0 vs CLA4 R2 s0: max |dlog D| {max(dl):.2e} dex, max |df| {max(df):.2e}, n_peri identical {100 * same:.3f} %, positions bitwise identical {bit} -> {'PASS' if KA0 else 'FAIL'}")
    RES["KA0"] = dict(max_dlogD=max(dl), max_df=max(df), nperi_same=same, bitwise=bit, ok=KA0)
else: P("KA0 NOT AVAILABLE -> FAIL")

# ---------------- KA-E over every sink run
KAE = True; RES["KA_E"] = {}
for f in sorted(os.listdir(RUNS)):
    if "_sk" not in f or not f.endswith(".npz") or "ckpt" in f: continue
    r = loadf(os.path.join(RUNS, f)); meta, sn = r; kk = meta["sink_k"]
    ok1 = meta["bk_maxerr"] <= 1e-3
    tot = float(sn["z0.0"]["dEp"].astype(float).sum()); Es = sn["z0.0"]["Esink"]
    ok2 = (abs(tot - Es) <= 1e-3 * abs(Es)) if Es != 0 else abs(tot) == 0
    ok3 = all(np.array_equal(sn[z]["sunk"], sn[z]["nperi"] >= kk) for z in ("z0.3", "z0.0"))
    RES["KA_E"][f] = dict(maxerr=meta["bk_maxerr"], sum_dEp=tot, Esink=Es, nsink=meta["nsink"], sunk_matches=ok3, ok=bool(ok1 and ok2 and ok3))
    KAE = KAE and ok1 and ok2 and ok3
    P(f"KA-E {f}: event check max err {meta['bk_maxerr']:.1e}, sum dEp / Esink {tot / Es if Es else float('nan'):.6f}, sunk == (n_peri >= {kk}) {ok3}, events {meta['nsink']} -> {'PASS' if ok1 and ok2 and ok3 else 'FAIL'}")
P(f"KA-E all sink runs -> {'PASS' if KAE else 'FAIL'}")
KA_OK = KAD and KA0 and KAE

# ---------------- per-run tables and gains
def gains(T, e, cid="R2", k=2):
    out = {}
    for s in SEEDS[T]:
        a = sinkrun(T, s, cid, e, k); b = ctrl(T, s, cid)
        if a and b: out[s] = (a, b)
    return out
def gmean(v): return float(10 ** np.mean(np.log10(v)))
P("\nper-run D at own mass (R2; z 0 | z 0.3): canonical D_2 / D_3, f_2 / f_3, D(R_2/2); alt D_2 / D_3; Esink [M_b v_f^2 can / alt]")
TAB = {}; GAIN = {}
for T in (9.4, 9.0, 10.45):
    for e in EPSS + [-0.25, ("k1", 0.5)]:
        ee, kk = (e[1], 1) if isinstance(e, tuple) else (e, 2)
        G_ = gains(T, ee, k=kk)
        if not G_: continue
        lab = f"{ee:g}" + ("@k1" if kk == 1 else "")
        for s, (a, b) in G_.items():
            for z in ZS:
                for nm, A in (("sink " + lab, a), ("control", b)):
                    c2, c3 = A[z]["cells"][("canonical", 2)], A[z]["cells"][("canonical", 3)]; a2, a3 = A[z]["cells"][("alt", 2)], A[z]["cells"][("alt", 3)]
                    if nm == "control" and (T, s, z) in TAB: continue
                    if nm == "control": TAB[(T, s, z)] = 1
                    P(f"  T {T} s{s:<2} z {z} {nm:<14}: logMb {A[z]['lMb']:.3f} | can D {c2['D']:.3f} / {c3['D']:.3f} f {c2['f']:.3f} / {c3['f']:.3f} D(R2/2) {c2['Dhalf']:.3f} "
                      f"| alt D {a2['D']:.3f} / {a3['D']:.3f} | E {A[z]['E_canonical']:.2f} / {A[z]['E_alt']:.2f}")
        for ft in FOOTS:
            for z in ZS:
                for k in KS:
                    g = [a[z]["cells"][(ft, k)]["D"] / b[z]["cells"][(ft, k)]["D"] for s, (a, b) in G_.items()]
                    GAIN[(T, lab, ft, z, k)] = dict(G=gmean(g), per_seed=g, sd_dex=float(np.std(np.log10(g), ddof=1)) if len(g) > 1 else float("nan"),
                                                    Dsink=gmean([a[z]["cells"][(ft, k)]["D"] for a, b in G_.values()]), Dctrl=gmean([b[z]["cells"][(ft, k)]["D"] for a, b in G_.values()]),
                                                    Dhalf_sink=gmean([a[z]["cells"][(ft, k)]["Dhalf"] for a, b in G_.values()]), Dhalf_ctrl=gmean([b[z]["cells"][(ft, k)]["Dhalf"] for a, b in G_.values()]),
                                                    f_sink=float(np.mean([a[z]["cells"][(ft, k)]["f"] for a, b in G_.values()])),
                                                    E=float(np.median([a[z][f"E_{ft}"] for a, b in G_.values()])), E_all=[a[z][f"E_{ft}"] for a, b in G_.values()], seeds=list(G_))
P("\ngains G = D(sink) / D(control), geometric mean over seeds (seed sd in dex); raw geometric-mean D sink / control; D(R_k/2) sink / control; E median [M_b v_f^2]:")
for key in sorted(GAIN, key=lambda t: (t[0], str(t[1]), t[2], t[3], t[4])):
    v = GAIN[key]
    P(f"  T {key[0]} eps {key[1]} [{key[2]}] z {key[3]} k {key[4]}: G {v['G']:.3f} (sd {v['sd_dex']:.3f} dex, seeds {v['seeds']}; per seed " + ", ".join(f"{x:.3f}" for x in v["per_seed"]) +
      f") | D {v['Dsink']:.3f} vs {v['Dctrl']:.3f} | D(R_k/2) {v['Dhalf_sink']:.3f} vs {v['Dhalf_ctrl']:.3f} | f_k {v['f_sink']:.3f} | E {v['E']:.2f}")
RES["gains"] = {"|".join(map(str, k)): v for k, v in GAIN.items()}
# AMENDMENTS.md A1(c): an eps is graded only if complete at all three masses
EPS_ALL = list(EPSS)
EPSS = [e for e in EPS_ALL if all((T, f"{e:g}", "canonical", 0.0, 2) in GAIN and len(GAIN[(T, f"{e:g}", "canonical", 0.0, 2)]["seeds"]) == len(SEEDS[T]) for T in (9.4, 9.0, 10.45))]
P(f"eps graded (complete, A1(c)): {EPSS}; reported only: {[e for e in EPS_ALL if e not in EPSS]}")

# ---------------- resolution factor rho
RHO_M = {}
for e in EPSS:
    a = sinkrun(9.4, 0, "E3", e); b = ctrl(9.4, 0, "E3"); a2 = sinkrun(9.4, 0, "R2", e); b2 = ctrl(9.4, 0, "R2")
    if a and b and a2 and b2:
        for ft in FOOTS:
            for z in ZS:
                for k in KS:
                    gE = a[z]["cells"][(ft, k)]["D"] / b[z]["cells"][(ft, k)]["D"]; gR = a2[z]["cells"][(ft, k)]["D"] / b2[z]["cells"][(ft, k)]["D"]
                    RHO_M[(e, ft, z, k)] = math.log10(gE / gR)
                    P(f"rho measured eps {e:g} [{ft}] z {z} k {k}: G(E3 s0) {gE:.3f}, G(R2 s0) {gR:.3f} -> log10 rho {math.log10(gE / gR):+.4f} "
                      f"(control E3 / R2 {b[z]['cells'][(ft, k)]['D'] / b2[z]['cells'][(ft, k)]['D']:.3f}, sink E3 / R2 {a[z]['cells'][(ft, k)]['D'] / a2[z]['cells'][(ft, k)]['D']:.3f})")
EMEAS = sorted({k[0] for k in RHO_M})
def lrho(e, ft, z, k):
    if not EMEAS: return float("nan"), "none"
    if e in EMEAS: return RHO_M[(e, ft, z, k)], "measured"
    xs = [0.0] + EMEAS; ys = [0.0] + [RHO_M[(x, ft, z, k)] for x in EMEAS]
    if e <= xs[-1]: return float(np.interp(e, xs, ys)), "interpolated"
    return ys[-1] + (ys[-1] - ys[-2]) / (xs[-1] - xs[-2]) * (e - xs[-1]), "extrapolated"

# ---------------- energy bill
def health(T, e, k=2):
    rows = []
    for s in SEEDS[T]:
        f = path(T, s, "R2", e, k)
        if not os.path.exists(f): continue
        r = loadf(f); el = r[0]["elog"]; A = sinkrun(T, s, "R2", e, k)
        if el.size == 0: continue
        t = el[:, 0]; cum = np.cumsum(el[:, 2]); win = 0.0
        for i in range(len(t)):
            j = np.searchsorted(t, t[i] + 100.0, side="right") - 1; e0 = cum[i - 1] if i > 0 else 0.0; win = max(win, cum[j] - e0)
        Edot = win * MSUN * (KPC / MYR) ** 2 / (100 * MYR)          # W
        for ft in FOOTS:
            for kk in KS:
                Rk = A[0.0]["cells"][(ft, kk)]["Rk"] * KPC; F = Edot / (4 * math.pi * Rk ** 2); w = 100 * F / (rho_DE * c_SI ** 3)
                Ez = A[0.0][f"E_{ft}"]
                rows.append(dict(T=T, seed=s, ft=ft, k=kk, one_plus_w_min=w, E=Ez, B_health=Ez * 1e-3 / w if w > 0 else float("inf"), Edot_W=Edot))
    return rows
def bill(e):
    rows = [r for T in (9.4, 9.0, 10.45) for r in health(T, e)]
    res = {}
    for ft in FOOTS:
        rr = [r for r in rows if r["ft"] == ft]
        if not rr: res[ft] = dict(ok=None); continue
        wmax = max(r["one_plus_w_min"] for r in rr); Emax = max(r["E"] for r in rr); Bmin = min(r["B_health"] for r in rr)
        Om = Emax * (300e3 / c_SI) ** 2 * 0.006; xi = Om / 0.26 / math.log(1091)
        okH = wmax <= 1e-3; okX = abs(xi) <= 0.0011; okD = Om <= 3.15e-4
        res[ft] = dict(one_plus_w_min_max=wmax, E_max=Emax, B_health_min=Bmin, Omega=Om, xi_eq=xi, K_HEALTH=okH, xi_band=okX, K_DESI=okD, ok=bool(okH and okX and okD))
    return res
BILL = {}
for e in EPSS:
    BILL[e] = bill(e)
    for ft in FOOTS:
        b = BILL[e][ft]
        if b.get("ok") is None: continue
        P(f"bill eps {e:g} [{ft}]: max 1 + w_min at R_k {b['one_plus_w_min_max']:.2e} (<= 1e-3: {b['K_HEALTH']}; payable bound B_health >= {b['B_health_min']:.1f} M_b v_f^2), "
          f"max E {b['E_max']:.2f} M_b v_f^2 -> Omega {b['Omega']:.2e} (K-DESI {b['K_DESI']}), xi_eq {b['xi_eq']:.2e} (band {b['xi_band']}) -> {'PAYABLE' if b['ok'] else 'TOO LARGE'}")
RES["bill"] = {str(e): v for e, v in BILL.items()}

# ---------------- words
WSW = {"canonical": (3.30, 9.63), "alt": (3.68, 10.22)}
def dwarf_vals(ft, Gfun, rhofun):
    vals = {}
    for T in (9.0, 9.4):
        for z in ZS:
            for k in KS:
                d = DRQ[f"{ft}|z{z}|k{k}|{T}"]["D"]; g = Gfun(T, z, k); lr = rhofun(z, k)
                vals[(T, z, k)] = dict(ext=d["ext"] * g * 10 ** lr, ext2=d["ext2"] * g * 10 ** (2 * lr), G=g, lrho=lr, drq_ext=d["ext"], drq_ext2=d["ext2"])
    return vals
def word_for(ft, e, mut=None):
    if not EMEAS: return "NOT RESOLVED", {}
    lr = {(z, k): lrho(e, ft, z, k) for z in ZS for k in KS}
    if mut == "MU-R": lr = {q: (0.0, "MU-R") for q in lr}
    if any(abs(v[0]) > 0.10 for v in lr.values()): return "NOT RESOLVED", dict(lrho={str(q): v for q, v in lr.items()})
    def Gf(T, z, k):
        key = (T, f"{e:g}", ft, z, k); return GAIN[key]["G"] if key in GAIN else float("nan")
    dv = dwarf_vals(ft, Gf, lambda z, k: lr[(z, k)][0])
    if any(not np.isfinite(v["ext"]) for v in dv.values()): return "NOT RESOLVED (GAIN MISSING)", dict(dwarfs=dv)
    det = dict(dwarfs={"|".join(map(str, q)): v for q, v in dv.items()}, lrho={f"z{q[0]}|k{q[1]}": v for q, v in lr.items()})
    gi = {}
    for z in ZS:
        for k in KS:
            key = (10.45, f"{e:g}", ft, z, k); g = GAIN[key]["G"] if key in GAIN else float("nan"); d = DRQ[f"{ft}|z{z}|k{k}|10.45"]["D"]
            gi[f"z{z}|k{k}"] = dict(G=g, D=d["ext"] * g, B_ext=d["B_ext"] * g)
    det["giants"] = gi
    q = []
    if any(v["ext2"] < LO for v in dv.values()): q.append("(NOT ROBUST AT D_ext2)")
    if any(v["ext"] > HI for v in dv.values()): q.append("(dwarfs above 1.26)")
    det["qual"] = q
    if any(v["ext"] < LO for v in dv.values()): return "SINK SHORT", det
    if any(not np.isfinite(gi[f"z0.0|k{k}"]["D"]) for k in KS): return "NOT RESOLVED (10.45 MISSING)", det
    if any(gi[f"z0.0|k{k}"]["D"] > HI for k in KS): return "SINK DELIVERS BUT OVERSUPPLIES GIANTS", det
    if not BILL[e][ft].get("ok"): return "SINK DELIVERS BUT BILL TOO LARGE", det
    return "SINK DELIVERS DWARFS", det
RES["per_eps"] = {}; LANE = {}
for ft in FOOTS:
    ws = {}
    for e in EPSS:
        w, det = word_for(ft, e); ws[e] = w; RES["per_eps"][f"{ft}|{e:g}"] = dict(word=w, **det)
        P(f"\n[{ft}] eps {e:g}: {w} {' '.join(det.get('qual', []))}")
        for q, v in det.get("dwarfs", {}).items():
            P(f"   dwarf {q}: DRQ1 D_ext {v['drq_ext']:.3f} x G {v['G']:.3f} x rho {10 ** v['lrho']:.3f} -> D_ext,sink {v['ext']:.3f} (D_ext2,sink {v['ext2']:.3f}) {'OK' if v['ext'] >= LO else 'SHORT'}")
        for q, v in det.get("giants", {}).items():
            P(f"   10.45 {q}: G {v['G']:.3f} -> D {v['D']:.3f} (bracket B {v['B_ext']:.3f}) {'> 1.26' if v['D'] > HI else '<= 1.26'}")
        for T in (9.4, 9.0, 10.45):
            key = (T, f"{e:g}", ft, 0.0, 2)
            if key in GAIN:
                E = GAIN[key]["E"]; lo, hi = WSW[ft]
                P(f"   energy removed by z 0 at {T}: median {E:.2f} M_b v_f^2 (seeds " + ", ".join(f"{x:.2f}" for x in GAIN[key]["E_all"]) +
                  f"); W_sw {lo}-{hi}: {'INSIDE' if lo <= E <= hi else ('BELOW' if E < lo else 'ABOVE')}; S3 sink R 0.25-0.87: {E / 0.87:.1f}-{E / 0.25:.1f} x; DRQ1 sizing 2.7-5.9: {E / 5.9:.2f}-{E / 2.7:.2f} x")
    order = ["SINK DELIVERS DWARFS", "SINK DELIVERS BUT OVERSUPPLIES GIANTS", "SINK DELIVERS BUT BILL TOO LARGE"]
    lw = None
    for o in order:
        hit = [e for e in EPSS if ws[e] == o]
        if hit: lw = f"{o} (eps {', '.join(f'{x:g}' for x in hit)})"; break
    if lw is None: lw = "SINK SHORT" if all(ws[e] == "SINK SHORT" for e in EPSS) else "NOT RESOLVED"
    LANE[ft] = lw
RES["words_before_checks"] = dict(LANE)

# ---------------- MUTATE
RES["mutate"] = {}
for ft in FOOTS:
    lw = LANE[ft]; mu = {}
    # MU-D (reported) and MU-S dwarf decisions from single-seed twin gains
    for nm, lab in (("MU-S", "-0.25"), ("MU-D", "0.5@k1")):
        if all((T, lab, ft, z, k) in GAIN for T in (9.0, 9.4) for z in ZS for k in KS):
            dv = dwarf_vals(ft, lambda T, z, k: GAIN[(T, lab, ft, z, k)]["G"], lambda z, k: 0.0)
            dec = "SINK SHORT" if any(v["ext"] < LO for v in dv.values()) else "DWARFS DELIVERED"
            mu[nm] = dict(decision=dec, min_ext=min(v["ext"] for v in dv.values()), G={"|".join(map(str, q)): v["G"] for q, v in dv.items()})
            P(f"[MUTATE] [{ft}] {nm} ({lab}): dwarf decision {dec}; min D_ext {mu[nm]['min_ext']:.3f}; gains " + ", ".join(f"{q[0]} z{q[1]} k{q[2]} {v['G']:.3f}" for q, v in dv.items()))
    if lw.startswith("SINK DELIVERS"):
        appl = "MU-S"; bites = mu.get("MU-S", {}).get("decision") == "SINK SHORT"
    elif lw == "SINK SHORT":
        appl = "MU-B"; best = None
        for e in EPSS:
            det = RES["per_eps"][f"{ft}|{e:g}"]; dw = det.get("dwarfs", {})
            if dw:
                mn = min(v["ext"] for v in dw.values())
                if best is None or mn > best[1]: best = (e, mn, dw)
        dec = "DWARFS DELIVERED" if best and all(v["ext"] / 0.6 >= LO for v in best[2].values()) else "SINK SHORT"
        mu["MU-B"] = dict(eps=best[0] if best else None, min_ext_over_0p6=best[1] / 0.6 if best else None, decision=dec); bites = dec == "DWARFS DELIVERED"
        P(f"[MUTATE] [{ft}] MU-B (demand x 0.6) at eps {best[0] if best else None}: min D_ext / 0.6 = {best[1] / 0.6 if best else float('nan'):.3f} -> {dec}")
    else:
        appl = "MU-R"; ws2 = [word_for(ft, e, "MU-R")[0] for e in EPSS]; mu["MU-R"] = ws2; bites = any(w != "NOT RESOLVED" for w in ws2)
        P(f"[MUTATE] [{ft}] MU-R (rho = 1): {ws2}")
    mu.update(applicable=appl, bites=bool(bites)); RES["mutate"][ft] = mu
    P(f"[MUTATE] [{ft}] applicable {appl} -> {'BITES' if bites else 'DOES NOT BITE'}")
    if not (KA_OK and bites): LANE[ft] = "NO VERDICT"
RES["known_answers"] = dict(KA_D=KAD, KA0=KA0, KA_E=KAE); RES["lane_word"] = LANE; RES["eps_graded"] = EPSS; RES["eps_rho_measured"] = EMEAS
P(f"\nLANE WORDS: {LANE} (before checks {RES['words_before_checks']}; known answers {RES['known_answers']}; eps graded {EPSS}, rho measured at {EMEAS})")
P("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
json.dump(RES, open(os.path.join(HERE, "snk1_grade.json"), "w"), indent=1, default=lambda o: float(o) if np.isscalar(o) else str(o))
open(os.path.join(HERE, "snk1_grade.out"), "w").write("\n".join(OUT) + "\n")

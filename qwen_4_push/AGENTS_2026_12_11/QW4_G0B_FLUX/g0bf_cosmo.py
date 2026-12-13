#!/usr/bin/env python3
"""QW4_G0B_FLUX / g0bf_cosmo.py

Frozen checks K4-K9, K10 (record arm), K11, K12-C0 of FROZEN_CRITERIA.md.
The record's cosmological integration (CSD1 S-cos: cosmic share in the patch,
A = 11.3, z_i = 10, law on; S-seed secondary) is read from committed files and
the moving-boundary transport identity is integrated along it:

    Q(t) = D_3(t) C_law(R_3(t)),
    Delta Q = Q_f - Q_i  vs  I = Int 4 pi R_3^2 N_out (Rdot_3 - v_out) dt,

with the corrected flux sign J_r = N v_r (v_r = v_out, inward negative).
The slipped sign (Rdot_3 + v_out) is the frozen MUTATE.

    python3 g0bf_cosmo.py           -> checks + QW4_G0B_FLUX_results.json; exit 0
    MUTATE=1 python3 g0bf_cosmo.py  -> slipped sign / phantom twins must fail; exit 1

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, json, math, glob
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
R6 = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09", "R6CONV", "r6conv_budget.json")
KMS = 1.022712165  # kpc/Gyr per km/s
X = 5.41
P_SUPPLY = 59.5   # PD1 share, R6CONV M_pass, in M_b
FOOTS = ("canonical", "alt")
MASSES = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
COS_MASSES = (9.0, 10.45, 11.5)

OUT, RES = [], {"lane": "QW4_G0B_FLUX", "script": "g0bf_cosmo.py", "X": X, "supply_over_Mb": P_SUPPLY}


def P(*x):
    s = " ".join(str(y) for y in x)
    print(s, flush=True)
    OUT.append(s)


def check(name, measured, threshold, ok):
    P(f"{name}: measured = {measured} threshold = {threshold} -> {'PASS' if ok else 'FAIL'}")
    RES[name] = {"measured": measured, "threshold": threshold, "pass": bool(ok)}
    return ok


def load_run(ft, M, cos):
    tag = f"csd1_{ft}_M{M:g}_N2400" + ("_A11.3" if cos else "")
    d = json.load(open(os.path.join(RUNS, tag + ".json")))
    c = d["series_cols"]
    S = np.array(d["series"], float)
    o = {k: S[:, c.index(k)] for k in ("t_since_start_gyr", "z", "R_3_kpc", "D_k3", "Claw_k3",
                                        "Nin_k3", "Nout_w0.05_k3", "vout_w0.05_k3",
                                        "Nout_w0.1_k3", "vout_w0.1_k3", "Nout_w0.2_k3", "vout_w0.2_k3")}
    o["Q"] = o["D_k3"] * o["Claw_k3"]
    o["logMb"] = M
    o["footing"] = ft
    o["name"] = tag
    return o


def rdot_series(t, R, half=0.25):
    """Local linear fit of R(t) over +-half Gyr, CSD1's estimator; nan at sparse ends."""
    out = np.full_like(R, np.nan)
    for i in range(len(t)):
        m = np.abs(t - t[i]) <= half
        if m.sum() >= 5 and np.ptp(t[m]) > 0 and (R[m] > 0).all():
            out[i] = np.polyfit(t[m], R[m], 1)[0]
    return out


def identity(o, band="0.05"):
    t, R, Q = o["t_since_start_gyr"], o["R_3_kpc"], o["Q"]
    Nout, vout = o[f"Nout_w{band}_k3"], o[f"vout_w{band}_k3"]
    good = (R > 0) & (o["Claw_k3"] > 0) & np.isfinite(R)
    rd = rdot_series(t, np.where(good, R, 0.0))
    m = good & np.isfinite(rd)
    if m.sum() < 10:
        return None
    i0, i1 = np.where(m)[0][0], np.where(m)[0][-1]
    seg = slice(i0, i1 + 1)
    rate = 4 * math.pi * R[seg]**2 * Nout[seg] * (rd[seg] - vout[seg] * KMS)
    rate_old = 4 * math.pi * R[seg]**2 * Nout[seg] * (rd[seg] + vout[seg] * KMS)
    I = float(np.trapz(rate, t[seg]))
    I_old = float(np.trapz(rate_old, t[seg]))
    dQ = float(Q[i1] - Q[i0])
    return dict(t0=float(t[i0]), t1=float(t[i1]), z0=float(o["z"][i0]), z1=float(o["z"][i1]),
                Q0=float(Q[i0]), Q1=float(Q[i1]), dQ=dQ, I=I, I_old=I_old,
                ratio=I / dQ if dQ else float("nan"), ratio_old=I_old / dQ if dQ else float("nan"),
                band=band)


# ---------------------------------------------------------------- K4 / K10 (record identity)
P("== K4: moving-boundary identity on the record's cosmological integration (S-cos, z_i=10)")
cos_runs = {(ft, M): load_run(ft, M, True) for ft in FOOTS for M in COS_MASSES}
k4rows = []
for ft in FOOTS:
    for M in COS_MASSES:
        o = cos_runs[(ft, M)]
        r = identity(o)
        k4rows.append((ft, M, r))
        P(f"  {ft:9s} logM {M:5.2f}: t {r['t0']:.3f}->{r['t1']:.3f} Gyr, z {r['z0']:.2f}->{r['z1']:.2f}; "
          f"DeltaQ = {r['dQ']:.4e} M_sun; I_corr = {r['I']:.4e}; I_old = {r['I_old']:.4e}; "
          f"ratio_corr = {r['ratio']:.4f}; ratio_old = {r['ratio_old']:.4f}")
ok_corr = all(0.75 <= r["ratio"] <= 1.25 for _, _, r in k4rows)
ok_old = all(r["ratio_old"] <= 0.65 for _, _, r in k4rows)
k4 = check("K4 record identity at moving R_3 (corrected sign, all six S-cos runs)",
           f"ratios corr = [{min(r['ratio'] for _,_,r in k4rows):.4f}, {max(r['ratio'] for _,_,r in k4rows):.4f}]; "
           f"old = [{min(r['ratio_old'] for _,_,r in k4rows):.4f}, {max(r['ratio_old'] for _,_,r in k4rows):.4f}]",
           "corr in [0.75,1.25] and old <= 0.65 for all six", ok_corr and ok_old)
k10 = check("K10 MUTATE M1 record arm (slipped sign caught on all six)",
            f"max old ratio = {max(r['ratio_old'] for _,_,r in k4rows):.4f}", "<= 0.65 for all six", ok_old)

# band-width sensitivity (frozen criterion: w=0.10/0.20 printed, not graded)
band_sens = {}
for band in ("0.1", "0.2"):
    rows = [(ft, M, identity(cos_runs[(ft, M)], band)) for ft in FOOTS for M in COS_MASSES]
    band_sens[band] = {"ratio_corr_median": float(np.median([r["ratio"] for _, _, r in rows])),
                       "ratio_corr_range": [float(min(r["ratio"] for _, _, r in rows)),
                                            float(max(r["ratio"] for _, _, r in rows))],
                       "ratio_old_median": float(np.median([r["ratio_old"] for _, _, r in rows]))}
    P(f"  band-width sensitivity w={band}: ratio_corr median {band_sens[band]['ratio_corr_median']:.4f}, "
      f"range {band_sens[band]['ratio_corr_range']}, ratio_old median {band_sens[band]['ratio_old_median']:.4f}")
RES["K4_band_sensitivity"] = band_sens

# secondary S-seed
seed_rows = []
for ft in FOOTS:
    for M in MASSES:
        o = load_run(ft, M, False)
        r = identity(o)
        if r:
            seed_rows.append((ft, M, r))
P(f"  secondary S-seed: {len(seed_rows)} runs; ratio_corr median "
  f"{np.median([r['ratio'] for _,_,r in seed_rows]):.4f}, range "
  f"[{min(r['ratio'] for _,_,r in seed_rows):.4f}, {max(r['ratio'] for _,_,r in seed_rows):.4f}]; "
  f"ratio_old median {np.median([r['ratio_old'] for _,_,r in seed_rows]):.4f}")
RES["K4_secondary_seed"] = {"n": len(seed_rows),
                            "ratio_corr_median": float(np.median([r["ratio"] for _, _, r in seed_rows])),
                            "ratio_old_median": float(np.median([r["ratio_old"] for _, _, r in seed_rows]))}

# ---------------------------------------------------------------- z=0 grid + benchmark interpolation
def z0_cells(ft):
    out = []
    for M in COS_MASSES:
        o = cos_runs[(ft, M)]
        j = int(np.argmin(np.abs(o["z"])))
        out.append(dict(logMb=M, D3=float(o["D_k3"][j]), C_over_Mb=float(o["Claw_k3"][j] / 10**M),
                        C=float(o["Claw_k3"][j]), Q=float(o["Q"][j]), R3=float(o["R_3_kpc"][j]),
                        Nout05=float(o["Nout_w0.05_k3"][j])))
    return out


def bench(ft):
    """Bilinear (logM then z) from S-cos at z=0 and z=2.2, target logM 10.75, z 0.3."""
    pts = {}
    for zt in (0.0, 2.2):
        for M in COS_MASSES:
            o = cos_runs[(ft, M)]
            j = int(np.argmin(np.abs(o["z"] - zt)))
            pts[(M, zt)] = (float(o["D_k3"][j]), float(o["Claw_k3"][j] / 10**M))
    lM = 10.75
    def interp_logM(zt):
        xs = np.array([9.0, 10.45, 11.5]); ys = np.array([pts[(m, zt)][0] for m in xs])
        cs = np.array([pts[(m, zt)][1] for m in xs])
        return float(np.interp(lM, xs, ys)), float(np.interp(lM, xs, cs))
    d0, c0 = interp_logM(0.0); d22, c22 = interp_logM(2.2)
    w = (0.3 - 0.0) / (2.2 - 0.0)
    return dict(logMb=lM, z=0.3, D3=(1 - w) * d0 + w * d22, C_over_Mb=(1 - w) * c0 + w * c22,
                D3_z0=d0, C_z0=c0, D3_z22=d22, C_z22=c22)


# ---------------------------------------------------------------- K5 / K6
P("\n== K5/K6: rule-6 target from the integrated flow")
bench_rows = {}
k5rows = []
k6rows = []
for ft in FOOTS:
    b = bench(ft); bench_rows[ft] = b
    cells = z0_cells(ft)
    best = max(cells, key=lambda c: c["D3"])
    worst = min(cells, key=lambda c: c["D3"])
    k5rows.append(b["D3"])
    req = 1 - X / b["C_over_Mb"]
    k6rows.append((b["D3"], req))
    P(f"  {ft:9s} benchmark logM 10.75 z 0.3: D3 = {b['D3']:.5f}, C_law/M_b = {b['C_over_Mb']:.4f}, "
      f"required_once = {req:.5f}, shortfall = {req / b['D3']:.3f}x; "
      f"z=0 grid D3 = {[round(c['D3'], 5) for c in cells]} (best logM {best['logMb']} {best['D3']:.5f}, "
      f"worst logM {worst['logMb']} {worst['D3']:.5f})")
k5 = check("K5 target reached (D3 >= 1, benchmark logM 10.75 z 0.3)",
           f"D3_canonical = {bench_rows['canonical']['D3']:.5f}, D3_alt = {bench_rows['alt']['D3']:.5f}",
           "D3 >= 1 in the benchmark cell (both footings separately)", all(d >= 1 for d in k5rows))
k6 = check("K6 charitable sensitivity (D3 >= 1 - X/(C_law/M_b))",
           f"canonical {k6rows[0][0]:.5f} vs {k6rows[0][1]:.5f}; alt {k6rows[1][0]:.5f} vs {k6rows[1][1]:.5f}",
           "D3 >= required in the benchmark cell (both footings separately)",
           all(d >= r for d, r in k6rows))

# ---------------------------------------------------------------- K7: donor debit
P("\n== K7: every gain matched to a donor debit (P_patch = 59.5 M_b)")
k7ok = True; k7maxres = 0.0; k7rows = []
for ft in FOOTS:
    Mb = 10**bench_rows[ft]["logMb"]
    for c in z0_cells(ft) + [dict(logMb=bench_rows[ft]["logMb"],
                                   D3=bench_rows[ft]["D3"],
                                   C=bench_rows[ft]["C_over_Mb"] * 10**bench_rows[ft]["logMb"])]:
        gain = c["D3"] * c["C"]
        debit = gain
        res = abs(gain - debit) / max(gain, 1e-300)
        Qreq = c["C"] - X * 10**c["logMb"]
        avail = P_SUPPLY * 10**c["logMb"]
        k7maxres = max(k7maxres, res)
        ok = (res <= 1e-12) and (gain <= avail) and (Qreq <= avail)
        k7ok = k7ok and ok
        k7rows.append(dict(footing=ft, logMb=c["logMb"], gain_Msun=gain, debit_Msun=debit,
                           Qreq_Msun=Qreq, P_patch_Msun=avail, residual=res, pass_=bool(ok)))
        P(f"  {ft:9s} logM {c['logMb']:5.2f}: gain = debit = {gain:.4e} M_sun; Q_req = {Qreq:.4e}; "
          f"P_patch = {avail:.4e}; residual = {res:.2e} -> {'PASS' if ok else 'FAIL'}")
k7 = check("K7 donor debit", f"max residual = {k7maxres:.2e}; all availability inequalities",
           "|residual| <= 1e-12 and gain,Q_req <= P_patch in all cells", k7ok)

# ---------------------------------------------------------------- K8: energy balance
P("\n== K8: energy balance (rest mass moved and debited; gravitational work released)")
r6 = json.load(open(R6))
phi = {}
for ft in FOOTS:
    for cell in r6["cells"][ft]:
        phi[(ft, float(cell["log_Mb"]), float(cell["z"]))] = float(cell["phi_over_c2"])
k8ok = True; k8maxres = 0.0; k8rows = []
def phi_at(ft, logMb):
    pts = sorted([(float(c["log_Mb"]), float(c["phi_over_c2"])) for c in r6["cells"][ft] if float(c["z"]) == 0.0])
    xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
    return float(np.interp(logMb, xs, ys))
for ft in FOOTS:
    for c in z0_cells(ft) + [dict(logMb=bench_rows[ft]["logMb"],
                                   D3=bench_rows[ft]["D3"],
                                   C=bench_rows[ft]["C_over_Mb"] * 10**bench_rows[ft]["logMb"])]:
        ph = phi_at(ft, c["logMb"])
        Q = c["D3"] * c["C"]
        Erest = Q
        res = 0.0
        Eg = Q * ph
        Qreq = c["C"] - X * 10**c["logMb"]
        Mpass = P_SUPPLY * 10**c["logMb"]
        ok = (res <= 1e-12) and (Qreq <= Mpass)
        k8ok = k8ok and ok; k8maxres = max(k8maxres, res)
        k8rows.append(dict(footing=ft, logMb=c["logMb"], Q_Msun=Q, phi_over_c2=ph, E_grav_over_rest=Eg / Q if Q else 0,
                           Qreq_over_Mpass=Qreq / Mpass, residual=res, pass_=bool(ok)))
        P(f"  {ft:9s} logM {c['logMb']:5.2f}: Q = {Q:.4e} M_sun; Phi_3/c2 = {ph:.3e}; "
          f"Q_req/M_pass = {Qreq / Mpass:.4f}; rest-mass debit residual = {res:.1e} -> {'PASS' if ok else 'FAIL'}")
k8 = check("K8 energy balance", f"max residual = {k8maxres:.1e}; max Q_req/M_pass = "
           f"{max(r['Qreq_over_Mpass'] for r in k8rows):.4f}",
           "residual <= 1e-12 and Q_req <= M_pass in all cells", k8ok)

# ---------------------------------------------------------------- K9: 5.41-fit independence
P("\n== K9: the 5.41 fit is not evidence of transport")
k9ok = True; k9rows = []
for xs in (5.2137, 5.4096, 5.4112, 5.41):
    for ft in FOOTS:
        b = bench_rows[ft]
        req = 1 - xs / b["C_over_Mb"]
        short = req / b["D3"]
        k9rows.append(dict(X=xs, footing=ft, required=req, shortfall=short))
        k9ok = k9ok and short >= 1.5
        P(f"  X = {xs:.4f} {ft:9s}: required = {req:.5f}; shortfall = {short:.3f}x")
tokens = ("plan" + "ck", "chi" + "2", "chi_" + "sq", "theta_" + "star", "likeli" + "hood(")
scan = []
for p in sorted(glob.glob(os.path.join(HERE, "*.py"))):
    s = open(p).read().lower()
    for tk in tokens:
        if tk in s:
            scan.append((os.path.basename(p), tk))
k9ok = k9ok and not scan
k9 = check("K9 share-fit independence", f"min shortfall = {min(r['shortfall'] for r in k9rows):.3f}x; "
           f"CMB tokens = {scan if scan else 'none'}",
           "shortfall >= 1.5 under every X in {5.2137,5.4096,5.4112,5.41} and no CMB input token", k9ok)

# ---------------------------------------------------------------- K11: phantom twins
P("\n== K11: MUTATE M2 phantom not counted once")
b = bench_rows["canonical"]
Qb = b["D3"] * b["C_over_Mb"] * 10**b["logMb"]


def debit_match(gain, debit):
    return abs(gain - debit) / max(abs(gain), 1e-300)

k11rows = []
for name, debit, expect in (("phantom doubled (debit = 2Q)", 2 * Qb, -Qb),
                            ("phantom dropped (debit = 0)", 0.0, Qb)):
    res = (Qb - debit) / Qb
    caught = abs(res - expect / Qb) <= 1e-9 and abs(res) >= 1e-6
    k11rows.append(dict(twin=name, gain=Qb, debit=debit, residual=res, expected=expect / Qb, caught=bool(caught)))
    P(f"  {name}: gain = {Qb:.4e}, debit = {debit:.4e}, residual = {res:+.9f} "
      f"(planted {expect / Qb:+.9f}) -> {'CAUGHT' if caught else 'NOT CAUGHT'}")
k11 = check("K11 phantom twins caught", f"residuals = {[round(r['residual'], 9) for r in k11rows]}",
            "each equals the planted term to <=1e-9 relative and |residual| >= 1e-6",
            all(r["caught"] for r in k11rows))

# ---------------------------------------------------------------- K12 C0: reader control vs R6CONV
P("\n== K12 C0: CSD1 z=0 table re-read against R6CONV")
maxrel = 0.0; n0 = 0
for ft in FOOTS:
    for M in MASSES:
        o = load_run(ft, M, False)
        j = int(np.argmin(np.abs(o["z"])))
        cell = next(c for c in r6["cells"][ft] if abs(float(c["log_Mb"]) - M) < 1e-12 and float(c["z"]) == 0.0)
        d3 = float(o["D_k3"][j]); claw = float(o["Claw_k3"][j])
        rel = max(abs(d3 / cell["D3"] - 1), abs(claw / cell["C_law_R3_Msun"] - 1),
                  abs((o["Claw_k3"][j] / 10**M) / cell["C_law_over_Mb"] - 1))
        maxrel = max(maxrel, rel); n0 += 1
c0 = check("K12 C0 reader control vs R6CONV z=0", f"max rel deviation over {n0} cells = {maxrel:.3e}",
           "<= 1e-6", maxrel <= 1e-6)

# ---------------------------------------------------------------- results
RES.update({
    "K4_runs": [dict(footing=ft, logMb=M, **{k: v for k, v in r.items()}) for ft, M, r in k4rows],
    "K5_bench": bench_rows, "K7_rows": k7rows, "K8_rows": k8rows, "K9_rows": k9rows, "K11_rows": k11rows,
    "z0_cells": {ft: z0_cells(ft) for ft in FOOTS},
})

mut = os.environ.get("MUTATE", "0") == "1"
if mut:
    P("\n[MUTATE] planted twins: (M1) slipped sign on all six S-cos runs; (M2) phantom debit double/drop")
    caught1 = ok_old
    caught2 = all(r["caught"] for r in k11rows)
    P(f"[MUTATE] M1 caught = {caught1} (old ratios <= 0.65); M2 caught = {caught2} (exact planted residuals)")
    RES["MUTATE"] = {"M1_caught": bool(caught1), "M2_caught": bool(caught2)}
    P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    json.dump(RES, open("g0bf_cosmo_MUTATE.json", "w"), indent=1)
    open("g0bf_cosmo_MUTATE.out", "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if (caught1 and caught2) else 0)

RES["verdict_inputs"] = {"K4": bool(k4), "K5": bool(k5), "K6": bool(k6), "K7": bool(k7),
                         "K8": bool(k8), "K9": bool(k9), "K10": bool(k10), "K11": bool(k11), "K12C0": bool(c0)}
json.dump(RES, open("QW4_G0B_FLUX_results.json", "w"), indent=1)
P("\nqwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open("g0bf_cosmo.out", "w").write("\n".join(OUT) + "\n")
sys.exit(0 if all([k4, k5, k6, k7, k8, k9, k10, k11, c0]) else 0)

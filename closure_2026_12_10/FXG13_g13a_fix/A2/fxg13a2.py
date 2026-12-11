#!/usr/bin/env python3
"""FXG13 A2 (A2/FROZEN_CRITERIA.md, committed alone first): Model U on clusters.  Cold = M_b,t Mph(min(r, r_ta) / r_M),
Mph(x) = sqrt(1/4 + x^2) - 1/2, r_M = sqrt(G M_b,t / a0), flat beyond r_ta; graded on ZN4's own chain (OTA1's driver,
all 15 keys, f* 0.034 / 0.0615 x h 0.672 / 0.686, both footings) and X-COP from the same run; the link lift vs charge
factor (L = 1 + f_c (kappa - 1)); the counted-once harness (mc_g13a.dsig_M, as FXG11 A2) beside; one curve plot.
  nice -n 15 python3 -I -B fxg13a2.py            -> fxg13a2.json / .out / fxg13a2_curve.png
  nice -n 15 python3 -I -B fxg13a2.py MUTATE     -> x_ta halved in U (M1), fxg13a2_MUTATE.*
Information only: adopts nothing, changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled."""
import hashlib, importlib.util, json, math, os, sys, time, resource
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"; TAG = "_MUTATE" if MUT else ""
T0 = time.time(); LOG = []
RES = dict(lane="FXG13 A2", mutate_run=MUT, checks={}, fxg11_fn={}, chain={}, clusters={}, link={}, counted_once={}, curve={}, words={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def jd(o):
    if hasattr(o, "tolist"): return o.tolist()
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    return str(o)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, f"fxg13a2{TAG}.json"), "w"), indent=1, default=jd)
    open(os.path.join(HERE, f"fxg13a2{TAG}.out"), "w").write("\n".join(LOG) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(pass_=bool(ok), **kw); P(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {json.dumps(kw, default=jd)}")
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
FEET = ("canonical", "alt"); HOF = {"canonical": "h0672", "alt": "h0686"}
P("FXG13 A2: Model U on clusters (ZN4's chain, 15 keys, X-COP) and the G11a-G13a link.  Adopts nothing; changes no gate word.")

# ---------------------------------------------------------------- FXG11's Model U functions, read-only (not refit)
UP = os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix", "fxg11_u.py")
spec = importlib.util.spec_from_file_location("fxg11_u", UP); U = importlib.util.module_from_spec(spec); spec.loader.exec_module(U)
P(f"  fxg11_u.py sha256 {sha(UP)[:16]} (imported read-only)")
LGB = [10.223, 10.731, 10.963, 11.161]; Q = [2.01, 0.801, 0.74, 0.676]       # FXG11 A1 bins and demand (canonical)
REF11 = {"canonical": [2.3194, 1.8765, 1.7372, 1.6083], "alt": [2.5502, 2.0633, 1.9103, 1.7685]}
for f in FEET:
    v = [U.u_share_node(10 ** lg, f)[0] for lg in LGB]
    RES["fxg11_fn"][f] = dict(lgMb=LGB, u_share_node=v, ref=REF11[f], u_share_scaled=[float(U.u_share_scaled(10 ** lg, f)) for lg in LGB])
    chk(f"K0_fxg11_fn|{f}", max(abs(a - b) for a, b in zip(v, REF11[f])) <= 1e-3, mine=[round(x, 4) for x in v], ref=REF11[f])

# ---------------------------------------------------------------- ZN4's own chain through OTA1's driver
OTP = os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")
OT = open(OTP).read(); OT = OT[:OT.rindex('if __name__ == "__main__":')]
ONS = {"__file__": OTP, "__name__": "ota1_lib"}; exec(compile(OT, OTP, "exec"), ONS)
P(f"  OTA1 driver sha256 {sha(OTP)[:16]} (its job() and cache are not used)")
U_CODE = r'''
OTA_STAT = []; OTA_CUR = {"i": -1, "hk": ""}
_U_ORIG = zn1_fn
_A0U = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
def _mph(x):
    x = np.asarray(x, float); return np.sqrt(0.25 + x * x) - 0.5
def zn1_fn(foot, tag, pp, z):
    f = _U_ORIG(foot, tag, pp, z)
    if ZN1_MODE != "fs" or U_CFG["mode"] == "off": return f
    xc = "R500" not in pp; rta = float(pp["rta"]); Mbt = float(np.asarray(pp["Mb"], float)[-1])
    MT = float(np.asarray(f(np.array([rta])), float)[0]); rM = math.sqrt(GE * Mbt / _A0U[foot]); xta = rta / rM
    md = U_CFG["mode"]
    if md == "scale":
        k_ = U_CFG["k"]; g = lambda r: k_ * np.asarray(f(r), float)
    elif md == "ident":
        g = lambda r: np.asarray(f(np.minimum(np.asarray(r, float), rta)), float)
    else:
        rcap = rta * U_CFG.get("xta_mult", 1.0)
        g = lambda r: Mbt * _mph(np.minimum(np.asarray(r, float), rcap) / rM)
    OTA_STAT.append(dict(i=(-1 if xc else OTA_CUR["i"]), hk=("xcop" if xc else OTA_CUR["hk"]), foot=foot, xcop=xc, z=float(z),
                         Mbt_msun=Mbt / 1.98847e30, rta_mpc=rta / MPCE, rM_mpc=rM / MPCE, xta=xta, chain_share=MT / Mbt,
                         lam_U=float(Mbt * _mph(xta)) / MT, fxg11_fn=float(_mph(xta)) / 5.41,
                         k1=float(np.asarray(g(np.array([rta])), float)[0] / (Mbt * float(_mph(xta))) - 1) if md == "U" and U_CFG.get("xta_mult", 1.0) == 1.0 else 0.0))
    return g
'''
def xfile(cfg):
    code = f"U_CFG = {cfg!r}\n" + U_CODE
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(code) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += "sub('pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]', 'OTA_CUR[\"i\"] = int(i); OTA_CUR[\"hk\"] = hk; pp = prep(int(i), foot, hk); Mtot = (pp[\"Mfair\"]')\n"
    return ONS["G5"] + x
def chain(name, fs, cfg):
    t = time.time(); R = ONS["run"](fs, "fs", xfile(cfg), ONS["SH"])
    O = dict(cfg=cfg, fs=fs, cells={ft: ONS["cellsf"](R, ft) for ft in FEET},
             xcop={ft: {k: R["footings"][ft][k] for k in ("mean", "rms")} for ft in FEET}, stat=R.get("ota1", []))
    P(f"  [{name} f* {fs}] done in {time.time() - t:.0f} s")
    for ft in FEET:
        c = O["cells"][ft]; bad = sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2})
        P(f"    {ft}: " + " | ".join(f"{h} M3 {c[h]['G-OUT-M3']['Z']:+.3f} Mall {c[h]['G-OUT-Mall']['Z']:+.3f} IN-Mall {c[h]['G-IN-Mall']['Z']:+.2f} MID-T3 {c[h]['G-MID-T3']['Z']:+.2f}" for h in c)
          + f" | {15 - len(bad)} of 15, over 2: {bad} | X-COP mean {O['xcop'][ft]['mean']:+.4f} rms {O['xcop'][ft]['rms']:.4f}")
    RES["chain"][f"{name}|{fs}"] = {k: v for k, v in O.items() if k != "stat"}
    return O
C_OFF = dict(mode="off"); C_U = dict(mode="U", xta_mult=(0.5 if MUT else 1.0))
JOBS = ([("BASE", "0.034", C_OFF), ("U", "0.034", C_U)] if MUT else
        [("BASE", "0.034", C_OFF), ("BASE", "0.0615", C_OFF), ("U", "0.034", C_U), ("U", "0.0615", C_U), ("IDENT", "0.034", dict(mode="ident")),
         ("B", "0.034", dict(mode="scale", k=1e-6)), ("S2", "0.034", dict(mode="scale", k=2.0))])
P("\n===== ZN4's own chain (OTA1's driver, wrapper modes off / U / ident / scale)")
OUT = {}
for name, fs, cfg in JOBS:
    OUT[f"{name}|{fs}"] = O = chain(name, fs, cfg)
    if name == "BASE" and fs == "0.034":
        for h, ref in (("h0672", 4.408134), ("h0686", 4.073681)):
            chk(f"K0_chain_base|canonical|{h}", abs(O["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - ref) <= 1e-6, Z=O["cells"]["canonical"][h]["G-OUT-M3"]["Z"], ref=ref)
        for ft in FEET:
            chk(f"K0_chain_xcop|{ft}", abs(O["xcop"][ft]["mean"] - 0.0129) <= 1e-4 and abs(O["xcop"][ft]["rms"] - 0.0750) <= 1e-4, **O["xcop"][ft])
    if name == "IDENT":
        d = max(abs(O["cells"][ft][h][k]["Z"] - OUT["BASE|0.034"]["cells"][ft][h][k]["Z"]) for ft in FEET for h in O["cells"][ft] for k in O["cells"][ft][h])
        chk("K1_ident_reproduces_base", d <= 1e-9, max_abs_dZ=d)
    if name == "U":
        st = [s for s in O["stat"]]; k1 = max(abs(s["k1"]) for s in st) if st else float("nan")
        if not MUT: chk(f"K1_CU_at_rta|{fs}", k1 <= 1e-9, max_rel=k1)
        for grp, sel in (("KiDS", lambda s: not s["xcop"]), ("X-COP", lambda s: s["xcop"])):
            for ft in FEET:
                v = [s for s in st if sel(s) and s["foot"] == ft]
                if not v: continue
                arr = lambda k: np.array([s[k] for s in v], float)
                RES["clusters"][f"{grp}|{ft}|{fs}"] = dict(n=len(v), **{f"{k}_median": float(np.median(arr(k))) for k in ("lam_U", "fxg11_fn", "chain_share", "xta", "rta_mpc", "Mbt_msun")},
                                                           lam_U_16_84=np.quantile(arr("lam_U"), [0.16, 0.84]).tolist(), lam_U_min_max=[float(arr("lam_U").min()), float(arr("lam_U").max())],
                                                           lgMbt_min_max=[float(np.log10(arr("Mbt_msun")).min()), float(np.log10(arr("Mbt_msun")).max())],
                                                           u_share_scaled_median=float(np.median(U.u_share_scaled(arr("Mbt_msun"), ft))))
                c = RES["clusters"][f"{grp}|{ft}|{fs}"]
                P(f"    {grp} [{ft}] n {len(v)}: lambda_U = C_U(r_ta)/Mc_rec(r_ta) median {c['lam_U_median']:.3f} (16-84 {c['lam_U_16_84'][0]:.3f}-{c['lam_U_16_84'][1]:.3f}); "
                  f"FXG11 fn Mph(x_ta)/5.41 median {c['fxg11_fn_median']:.3f}; chain share Mc(r_ta)/M_b,t {c['chain_share_median']:.3f}; x_ta {c['xta_median']:.2f}; "
                  f"r_ta {c['rta_mpc_median']:.2f} Mpc; log M_b,t {c['lgMbt_min_max'][0]:.2f}-{c['lgMbt_min_max'][1]:.2f}; u_share_scaled (cross-check) {c['u_share_scaled_median']:.3f}")
        if not MUT and fs == "0.034":
            RES["cluster_rows"] = [dict(foot=s["foot"], xcop=s["xcop"], lgMbt=math.log10(s["Mbt_msun"]), lam_U=s["lam_U"], fxg11_fn=s["fxg11_fn"]) for s in st]
    save()

# ---------------------------------------------------------------- the link: L = 1 + f_c (kappa - 1), lambda_req
P("\n===== the link: outer-band lift against charge factor (G-OUT-M3)")
CO_LREQ = {"0.034": {"h0672": 1.171, "h0686": 1.144}, "0.0615": {"h0672": 1.1415, "h0686": 1.1144}}
for ft in FEET:
    for fs in ("0.034", "0.0615"):
        if f"U|{fs}" not in OUT: continue
        for h in ("h0672", "h0686"):
            b = OUT[f"BASE|{fs}"]["cells"][ft][h]["G-OUT-M3"]; u = OUT[f"U|{fs}"]["cells"][ft][h]["G-OUT-M3"]
            L_U = u["pred"] / b["pred"]; L_req = (b["meas"] - 2 * b["s"]) / b["pred"]; L_req_hi = (b["meas"] + 2 * b["s"]) / b["pred"]
            row = dict(L_U=L_U, L_req_ZN4=L_req, L_hi_ZN4=L_req_hi, L_req_counted_once=CO_LREQ[fs][h], Z_base=b["Z"], Z_U=u["Z"])
            if fs == "0.034" and "B|0.034" in OUT:
                L_B = OUT["B|0.034"]["cells"][ft][h]["G-OUT-M3"]["pred"] / b["pred"]; L_2 = OUT["S2|0.034"]["cells"][ft][h]["G-OUT-M3"]["pred"] / b["pred"]
                fc = 1.0 - L_B; kap = 1.0 + (L_U - 1.0) / fc
                row.update(f_c=fc, linearity_S2=L_2 - 1.0 - fc, kappa_U=kap, lambda_req_ZN4=1.0 + (L_req - 1.0) / fc,
                           lambda_hi_ZN4=1.0 + (L_req_hi - 1.0) / fc, lambda_req_counted_once=1.0 + (CO_LREQ[fs][h] - 1.0) / fc)
            RES["link"][f"{ft}|{fs}|{h}"] = row
            P(f"  [{ft} f* {fs} {h}] L_U {L_U:.4f} vs L_req {L_req:.4f} (ZN4; window to {L_req_hi:.4f}) / {CO_LREQ[fs][h]:.4f} (counted once); Z {b['Z']:+.3f} -> {u['Z']:+.3f}"
              + (f"; f_c {row['f_c']:.4f} (S2 linearity {row['linearity_S2']:+.1e}); kappa_U {row['kappa_U']:.3f}; lambda_req {row['lambda_req_ZN4']:.3f} (ZN4) "
                 f"/ {row['lambda_req_counted_once']:.3f} (counted once), window top {row['lambda_hi_ZN4']:.3f}" if "f_c" in row else ""))
if not MUT:
    lin = max(abs(r["linearity_S2"]) for r in RES["link"].values() if "linearity_S2" in r)
    chk("K1_band_linear_in_cold", lin <= 1e-3, max_abs=lin)
save()

# ---------------------------------------------------------------- beside: the counted-once harness (mc_g13a.dsig_M), FXG11 A2's lines
if not MUT:
    P("\n===== beside: counted-once harness (mc_g13a.dsig_M, the lines FXG11 A2 uses), f* 0.034 direct")
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "JLS1_joint_lensing_phi_plus_psi"))
    import jls1_core as JC
    m13, info13 = JC.load_g13()
    ZJ = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "ZN4_cluster_resolution", "zn4_results.json")))["runs"]
    HKF = {"h0672": "canonical", "h0686": "alt"}
    for hk in m13.HK:
        f = HKF[hk]; Gg = m13.GLOB[hk]; Wm, Pz, S1 = Gg["Wm"], Gg["Pz"], Gg["S1"]; Ud = np.empty((len(m13.IDS), 8)); rat = []
        for a, i in enumerate(m13.IDS):
            rw = info13[hk][a]; MB3 = Gg["MB3"][a]; Mbt = rw["Mb"]
            rM = math.sqrt(m13.G * Mbt * m13.MSUN / m13.A0[f]) / m13.MPC; xta = rw["rta"] / rM
            Mnew = MB3 + Mbt * m13.MSUN * U.mph(np.minimum(m13.RG / rM, xta)); Mold = (1.0 + JC.CHG) * MB3
            z_, o_ = float(m13.zc[i]), float(m13.off[i])
            Ud[a] = m13.dsig_M(Mnew, o_, z_, hk) - m13.dsig_M(Mold, o_, z_, hk)
            rat.append(float(U.u_cold_over_record_from_rta(Mbt, rw["rta"], f)))
        rel = {}
        for band, jj in (("outer", [6, 7]), ("mid", [3, 4, 5])):
            den = (Wm[:, jj] * Pz[:, jj]).sum(); rel[band] = float((Wm[:, jj] * Ud[:, jj]).sum() / den) / float((Wm[:, jj] * S1[:, jj]).sum() / den)
        cc = ZJ["f* 0.034, gas +0.005"]["cells"][hk]
        zo = (cc["G-OUT-M3"]["meas"] - cc["G-OUT-M3"]["pred"] * (1 + rel["outer"])) / cc["G-OUT-M3"]["s"]
        zm = (cc["G-MID-T3"]["meas"] - cc["G-MID-T3"]["pred"] * (1 + rel["mid"])) / cc["G-MID-T3"]["s"]
        RES["counted_once"][f] = dict(hk=hk, rel=rel, Z_out=zo, Z_mid=zm, Z_out_record=cc["G-OUT-M3"]["Z"], Z_mid_record=cc["G-MID-T3"]["Z"],
                                      fxg11_fn_median=float(np.median(rat)), fxg11_fn_min_max=[min(rat), max(rat)], n=len(rat))
        P(f"  [{f} {hk}] outer lift {100 * rel['outer']:+.1f} %, mid {100 * rel['mid']:+.1f} %; Z_out {cc['G-OUT-M3']['Z']:+.2f} -> {zo:+.2f}, Z_mid {cc['G-MID-T3']['Z']:+.2f} -> {zm:+.2f}; "
          f"Mph(x_ta)/5.41 median {np.median(rat):.3f} (min {min(rat):.3f}, max {max(rat):.3f}) over {len(rat)} clusters")
    save()

# ---------------------------------------------------------------- the one curve
if not MUT:
    P("\n===== the curve: charge factor (U's charge at r_ta over the record's) against log M_b")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    lg = np.linspace(9.6, 13.0, 69)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for k, ft in enumerate(FEET):
        A = ax[k]; nodev = np.array([U.u_share_node(10 ** x, ft)[0] for x in lg]); scal = np.array([float(U.u_share_scaled(10 ** x, ft)) for x in lg])
        RES["curve"][ft] = dict(lgMb=lg.tolist(), u_share_node=nodev.tolist(), u_share_scaled=scal.tolist())
        A.plot(lg, nodev, "-", color="#2a6f97", lw=2, label="groups/galaxies: Mph(x_ta)/X (RGK1 node)")
        A.plot(lg, scal, ":", color="#2a6f97", lw=1, label="x_ta ~ M_b^(-1/6) from bin 1 (cross-check)")
        cr = [r for r in RES["cluster_rows"] if r["foot"] == ft and not r["xcop"]]; xr = [r for r in RES["cluster_rows"] if r["foot"] == ft and r["xcop"]]
        A.scatter([r["lgMbt"] for r in cr], [r["lam_U"] for r in cr], s=6, color="#c44536", alpha=0.35, label="KiDS clusters: C_U(r_ta)/M_c,rec(r_ta) (ZN4 chain)")
        A.scatter([r["lgMbt"] for r in xr], [r["lam_U"] for r in xr], s=30, marker="D", color="#772e25", label="X-COP")
        if ft == "canonical":
            A.scatter(LGB, [1 + q for q in Q], s=60, marker="s", facecolor="none", edgecolor="k", lw=1.5, label="G11a demand 1 + q (FXG11 A1)")
        lk = RES["link"].get(f"{ft}|0.034|{HOF[ft]}", {}); mlg = float(np.median([r["lgMbt"] for r in cr]))
        if "lambda_req_ZN4" in lk:
            A.errorbar([mlg], [lk["lambda_req_ZN4"]], yerr=[[0], [lk["lambda_hi_ZN4"] - lk["lambda_req_ZN4"]]], fmt="^", ms=10, color="#e09f3e", capsize=4, label="G13a demand lambda_req (ZN4; bar to |Z|<=2 top)")
            A.scatter([mlg], [lk["lambda_req_counted_once"]], s=70, marker="v", color="#e09f3e", label="G13a demand (counted once)")
        A.axhline(1.0, color="0.4", lw=1, ls="--")
        A.text(9.65, 1.04, "A_charge class (compensated: charge factor = 1); G13a A<=0.5236, G11a A>=2", fontsize=7, color="0.3")
        A.set_title(f"{ft} footing"); A.set_xlabel("log10 M_b [Msun]"); A.grid(alpha=0.3)
        if k == 0: A.set_ylabel("charge factor: U's charge at r_ta / record's")
        A.legend(fontsize=6.5, loc="upper right")
    fig.suptitle("FXG13 A2: one quantity, Mph(x_ta) over the record's charge, from G11a's groups to G13a's clusters", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fxg13a2_curve.png"), dpi=130); plt.close(fig)
    P("  fxg13a2_curve.png written")

# ---------------------------------------------------------------- words
P("\n===== words")
for ft in FEET:
    hk = HOF[ft]; W = {}
    for fs in ("0.034", "0.0615"):
        if f"U|{fs}" not in OUT: continue
        c = OUT[f"U|{fs}"]["cells"][ft]; z = [c[h]["G-OUT-M3"]["Z"] for h in c]
        W[fs] = dict(Z=z, passes=all(abs(x) <= 2 for x in z), keys_over_2=sorted({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2}),
                     n_pass=15 - len({k for h in c for k, v in c[h].items() if abs(v["Z"]) > 2}))
    passes = any(w["passes"] for w in W.values()); zall = [x for w in W.values() for x in w["Z"]]
    word = "PASSES (SUPPLIES)" if passes else ("FAILS: OVERSHOOT" if max(zall) < -2 else ("FAILS: FALLS SHORT" if min(zall) > 2 else "FAILS: MIXED"))
    x = OUT["U|0.034"]["xcop"][ft]; xok = abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
    RES["words"][ft] = dict(G13a=word, by_fs=W, xcop=x, xcop_pass=xok)
    P(f"  [{ft}] G13a under U: {word}; " + "; ".join(f"f* {fs}: Z(M3) {', '.join(f'{v:+.2f}' for v in w['Z'])}, {w['n_pass']} of 15 keys" for fs, w in W.items())
      + f"; X-COP {'PASSES' if xok else 'FAILS'} (mean {x['mean']:+.4f}, rms {x['rms']:.4f})")
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"\nchecks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time() - T0:.0f} s], peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB.")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
save()

#!/usr/bin/env python3
"""DR4NF1 data side (FROZEN_CRITERIA.md sections 2, 4-9): fits on the real shell and 250 pc catalogue, mock references from
nf1_mocks.py part files, words, twins.  POST HOC, information only; changes no registered word.
  python3 -I -B nf1_data.py <scratch_dir>          (needs <scratch>/parts_shell, parts_250; runs the second-path CLI once)
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, glob, json, math, re, subprocess
import numpy as np
import nf1_common as C

H, wbp, FOOTS = C.H, C.wbp, C.FOOTS
HERE = C.HERE
SCR = sys.argv[1]
L = []


def P(s=""):
    print(s, flush=True); L.append(s)


def fit(gN, vt, f, m):
    return C.gfit(gN, vt, f, np.random.default_rng(20261203), m)


# ------------------------------------------------------------------ data
def load_data(sample):
    c, star, ext = C.load(sample)
    if sample == "shell":
        vm = {(r["source_id1"], r["source_id2"]): float(r["v_perp_kms"]) for r in csv.DictReader(open(C.SHELL_VEL))}
        rows = list(csv.DictReader(open(C.SHELL_AUG)))
        assert len(vm) == len(rows)
        v = np.array([vm[(r["source_id1"], r["source_id2"])] for r in rows])
    else:
        v = np.array([float(r["v_perp_kms"]) for r in csv.DictReader(open(H.CAT250))])
    return c, star, ext, v


def obs(c, v, scale=None, mscale=None):
    s = c["sep_kAU"].copy(); vv = v.copy(); M1 = c["M1_msun"].copy(); M2 = c["M2_msun"].copy()
    if scale is not None:
        s = s * scale; vv = vv * scale
        dm = 5 * np.log10(scale)
        M1 = wbp.mass_of_MG(wbp.MG_of_mass(M1) - dm); M2 = wbp.mass_of_MG(wbp.MG_of_mass(M2) - dm)
    Mt = (M1 + M2) * H.MSUN; sm = s * H.KAU
    return s, H.G * Mt / sm ** 2, vv * 1e3 / np.sqrt(H.G * Mt / sm)


# ------------------------------------------------------------------ mocks
def load_parts(sample):
    fs = sorted(glob.glob(os.path.join(SCR, f"parts_{sample}", "k*.json")))
    return [json.load(open(f)) for f in fs]


def marr(parts, hyp, sn, f, what="g"):
    if what == "g":
        return np.array([p[hyp][sn]["g"][f][0] for p in parts]), np.array([p[hyp][sn]["g"][f][1] for p in parts])
    return np.array([p[hyp][sn]["rb"] for p in parts])


def ms(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.mean(x)), float(np.std(x, ddof=1))


def slope_fit(x, y, s):
    w = 1 / np.asarray(s) ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    b = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - A @ b) ** 2)); dof = len(x) - 2
    e = math.sqrt(cov[1, 1]); es = e * max(1.0, math.sqrt(chi2 / dof)) if dof > 0 else e
    return float(b[1]), e, es, chi2, dof


def tword(z):
    return "TREND WITH DISTANCE PRESENT" if abs(z) >= 3 else ("NO TREND" if abs(z) < 2 else "UNDECIDED")


# ------------------------------------------------------------------ second path (frozen CLI)
FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)")
CLI_COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")


def second_path(c, v, M):
    out_json = os.path.join(SCR, "cli_halves.json")
    if os.path.exists(out_json):
        return json.load(open(out_json))
    procs = {}
    for h in ("near", "far"):
        p = os.path.join(SCR, f"half_{h}.csv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(CLI_COLS)
            for i in np.flatnonzero(M[h]):
                w.writerow([repr(float(v[i])) if k == "v_perp_kms" else (int(c[k][i]) if k.startswith("source") else repr(float(c[k][i]))) for k in CLI_COLS])
        lp = os.path.join(SCR, f"cli_{h}.log")
        procs[h] = (subprocess.Popen([sys.executable, "-I", "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", p], cwd=C.ROOT,
                                     stdout=open(lp, "w"), stderr=subprocess.STDOUT, env=dict(os.environ, OMP_NUM_THREADS="1")), lp)
    res = {}
    for h, (pr, lp) in procs.items():
        pr.wait()
        r = {}
        for line in open(lp):
            m = FIT_RE.match(line)
            if m:
                f = "canonical" if m.group(1) == "canonical" else "alt"
                r.setdefault(f, [float(m.group(2)), float(m.group(3))])
        res[h] = r
    json.dump(res, open(out_json, "w"))
    return res


def main():
    R = {}
    dat = {s: load_data(s) for s in ("shell", "250")}
    parts = {s: load_parts(s) for s in ("shell", "250", "shell_extra")}
    P("DR4NF1 near/far split of the DR4CS1 shell (POST HOC, information only; changes no registered word). " + H.HDR)
    P(f"mock realisations: shell {len(parts['shell'])}, 250 pc {len(parts['250'])} (conditioned skies, own seeds)")
    c, star, ext, v = dat["shell"]
    M = C.masks("shell", c, star)
    s_, gN, vt = obs(c, v)
    # ---- identity + second path
    reg = {"near": {"canonical": 1.1525, "alt": 1.1475}, "far": {"canonical": 0.9750, "alt": 1.0025}}
    G = {h: {f: fit(gN, vt, f, M[h]) for f in FOOTS} for h in ("near", "far", "R")}
    ident = all(abs(G[h][f][0] - reg[h][f]) < 1e-4 for h in reg for f in FOOTS)
    P(f"\n[identity] halves reproduce DR4CS1's printed values: {'PASS' if ident else 'FAIL'} " +
      "; ".join(f"{h} {f} {G[h][f][0]:.4f}" for h in reg for f in FOOTS))
    cli = second_path(c, v, M)
    sp_ok = True
    for h in ("near", "far"):
        for f in FOOTS:
            x = cli.get(h, {}).get(f)
            ok = x is not None and abs(x[0] - G[h][f][0]) <= 0.5 * G[h][f][1]
            sp_ok &= ok
            P(f"[second path] frozen CLI {h} {f}: {x[0]:.4f} +- {x[1]:.4f} vs fast {G[h][f][0]:.4f} -> {'agree' if ok else 'DISAGREE'}" if x else f"[second path] {h} {f}: no CLI fit line")
    R["identity"] = ident; R["second_path"] = dict(cli=cli, agree=sp_ok)

    # ---- mock aggregates
    def ref(sample, sn, f, hyp="H0"):
        g, sg = marr(parts[sample], hyp, sn, f)
        return ms(g)

    # ---- item 1: recovery per half
    P("\n[1] recovery per half (conditioned mocks, R = 64): H0 mean (SD) | planted T: mean (SD), bias vs T_f, z vs H0 | P(T reads <= data)")
    W1 = {}
    R["recovery"] = {}
    for f in FOOTS:
        for h in ("near", "far", "R"):
            n0, s0 = ref("shell", h, f); gt, _ = marr(parts["shell"], f"T_{f}", h, f)
            t, st = ms(gt); z = (t - n0) / s0
            pr = float(np.mean(gt <= G[h][f][0]))
            ph = float(np.mean(marr(parts["shell"], "H0", h, f)[0] >= G[h][f][0]))
            R["recovery"][f"{h}_{f}"] = dict(H0=n0, H0_sd=s0, T=t, T_sd=st, bias=t - H.T_F[f], z=z, p_T_le_data=pr, p_H0_ge_data=ph, data=G[h][f])
            P(f"  {f:9s} {h:4s} H0 {n0:.4f} ({s0:.4f}) | T {t:.4f} ({st:.4f}) bias {t - H.T_F[f]:+.4f} z {z:+.2f} | P(T <= {G[h][f][0]:.4f}) {pr:.3f}; P(H0 >= data) {ph:.3f}")
        W1[f] = R["recovery"][f"far_{f}"]["z"] < 2

    # ---- item 2: slices
    P("\n[2] distance slices: gamma-hat +- sigma_fit | ref gamma_N (SD) | delta +- sigma_i | gamma - T'")
    R["slices"] = {}
    W2 = {}
    sl_def = [("250", a, b) for a, b in C.SLICES["250"]] + [("shell", a, b) for a, b in C.SLICES["shell"]]
    for f in FOOTS:
        xs, ys, ss = [], [], []
        for sample, a, b in sl_def:
            cc, st_, ex_, vv = dat[sample]
            Ms = C.masks(sample, cc, st_) if sample == "250" else M
            _, gNs, vts = obs(cc, vv)
            sn = f"sl_{a:.0f}_{b:.0f}"
            g = fit(gNs, vts, f, Ms[sn])
            n0, s0 = ref(sample, sn, f); t, _ = ref(sample, sn, f, f"T_{f}")
            si = max(g[1], s0); dmed = float(np.median(cc["d_pc"][Ms[sn]]))
            xs.append(dmed / 100); ys.append(g[0] - n0); ss.append(si)
            R["slices"][f"{sn}_{f}"] = dict(n=int(Ms[sn].sum()), d_med=dmed, gamma=g, ref=n0, ref_sd=s0, delta=g[0] - n0, sigma=si, minus_T=g[0] - t)
            P(f"  {f:9s} {a:3.0f}-{b:3.0f} pc N {int(Ms[sn].sum()):5d} d_med {dmed:5.1f}: {g[0]:.4f} +- {g[1]:.4f} | {n0:.4f} ({s0:.4f}) | "
              f"{g[0] - n0:+.4f} +- {si:.4f} | {g[0] - t:+.4f}")
        sl, e, es, chi2, dof = slope_fit(np.array(xs), np.array(ys), np.array(ss))
        z = sl / es
        W2[f] = tword(z)
        R["slopes"] = R.get("slopes", {}); R["slopes"][f] = dict(slope_per_100pc=sl, err=e, err_scaled=es, chi2=chi2, dof=dof, z=z, word=W2[f])
        P(f"  {f}: slope {sl:+.4f} +- {es:.4f} per 100 pc (unscaled {e:.4f}; chi2 {chi2:.2f} / {dof}); z {z:+.2f} -> {W2[f]}")
        # shell-only slope (information)
        k = [i for i, (sp, _, _) in enumerate(sl_def) if sp == "shell"]
        s2 = slope_fit(np.array(xs)[k], np.array(ys)[k], np.array(ss)[k])
        R["slopes"][f]["shell_only"] = dict(slope=s2[0], err_scaled=s2[2], z=s2[0] / s2[2])
        P(f"  {f}: shell-only slope (information) {s2[0]:+.4f} +- {s2[2]:.4f}, z {s2[0] / s2[2]:+.2f}")

    # ---- twins on mocks: slope per realisation
    P("\n[twins] slope per realisation (same sigma_i rule; references = H0 means)")
    R["twins"] = {}
    for f in FOOTS:
        for hyp in (f"T_{f}", f"TR_{f}"):
            K = min(len(parts["shell"]), len(parts["250"]))
            zs, sls = [], []
            for k in range(K):
                xs, ys, ss = [], [], []
                for sample, a, b in sl_def:
                    sn = f"sl_{a:.0f}_{b:.0f}"
                    g, sg = parts[sample][k][hyp][sn]["g"][f]
                    n0, s0 = ref(sample, sn, f)
                    xs.append(R["slices"][f"{sn}_{f}"]["d_med"] / 100); ys.append(g - n0); ss.append(max(sg, s0))
                sl, e, es, _, _ = slope_fit(np.array(xs), np.array(ys), np.array(ss))
                zs.append(sl / es); sls.append(sl)
            zs = np.array(zs); mz = float(np.mean(zs)); f3 = float(np.mean(np.abs(zs) >= 3))
            ok = (abs(mz) < 1 and f3 <= 0.10) if hyp.startswith("T_") else (mz <= -3 and np.mean(sls) < 0)
            R["twins"][hyp] = dict(mean_z=mz, frac_abs_z_ge3=f3, mean_slope=float(np.mean(sls)), sd_slope=float(np.std(sls, ddof=1)), pass_=bool(ok))
            P(f"  {hyp:13s} mean z {mz:+.2f}, |z|>=3 in {f3:.2f}, mean slope {np.mean(sls):+.4f} (SD {np.std(sls, ddof=1):.4f}) -> {'PASS' if ok else 'FAIL'}"
              + (f" (planted gamma_inf slope {-(H.T_F[f] - 1) / 2.5:+.4f} per 100 pc)" if hyp.startswith("TR") else ""))
    # mutated slice (real data)
    vm = v.copy(); mm = M["sl_375_440"]; vm[mm] *= 1.10
    _, gNm, vtm = obs(c, vm)
    for f in FOOTS:
        before = {sn: fit(gN, vt, f, M[sn])[0] for sn in M if sn.startswith("sl_")}
        after = {sn: fit(gNm, vtm, f, M[sn])[0] for sn in M if sn.startswith("sl_")}
        rise = (after["sl_375_440"] - before["sl_375_440"]) / R["slices"][f"sl_375_440_{f}"]["sigma"]
        others = all(after[s] == before[s] for s in before if s != "sl_375_440")
        R["twins"][f"mutated_slice_{f}"] = dict(rise_sigma=rise, others_unchanged=others, pass_=bool(rise >= 3 and others))
        P(f"  mutated slice 375-440 x1.10 [{f}]: rise {rise:+.2f} sigma, other slices unchanged {others} -> {'PASS' if rise >= 3 and others else 'FAIL'}"
          " (a uniform velocity scale is absorbed by the fitted normalisation kappa; DEPARTURES D-NF1-01)")
    # D-NF1-01: shape mutation, v_perp x gamma_of_y(g_proj / a0_can, 1.30, y_extN(a0_can)) in [375, 440) only
    vs = v.copy(); vs[mm] *= wbp.gamma_of_y(gN[mm] / wbp.A0_CAN, 1.30, wbp.y_extN(wbp.A0_CAN))
    _, gNs2, vts2 = obs(c, vs)
    for f in FOOTS:
        before = {sn: fit(gN, vt, f, M[sn])[0] for sn in M if sn.startswith("sl_")}
        after = {sn: fit(gNs2, vts2, f, M[sn])[0] for sn in M if sn.startswith("sl_")}
        rise = (after["sl_375_440"] - before["sl_375_440"]) / R["slices"][f"sl_375_440_{f}"]["sigma"]
        others = all(after[s] == before[s] for s in before if s != "sl_375_440")
        R["twins"][f"mutated_slice_shape_{f}"] = dict(rise_sigma=rise, others_unchanged=others, pass_=bool(rise >= 3 and others))
        P(f"  mutated slice 375-440 shape boost 1.30 [{f}] (D-NF1-01): rise {rise:+.2f} sigma ({before['sl_375_440']:.4f} -> {after['sl_375_440']:.4f}), "
          f"other slices unchanged {others} -> {'PASS' if rise >= 3 and others else 'FAIL'}")

    # ---- item 3: comparison table
    P("\n[3] near vs far (median [16 %, 84 %]; fractions)")
    sv = C.sig_v(c, star); vc = C.v_c(c)
    ex = C.star_extra(ext, c)
    p1, p2, e1, e2 = star["parallax1"], star["parallax2"], star["parallax_error1"], star["parallax_error2"]
    with np.errstate(invalid="ignore", divide="ignore"):
        sdd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
        pcons = np.abs(1000 / p1 - 1000 / p2) / np.minimum(4 * sdd, 8)
    thr = 0.1 * np.maximum(1.0, vt / 2)
    Mt = c["M1_msun"] + c["M2_msun"]
    qty = {"observed v/sigma_v": v / sv, "expected S/N q = v_c/sigma_v": vc / sv, "sigma_v (km/s)": sv, "sigma_vt": sv / vc,
           "parallax_error mean (mas)": (e1 + e2) / 2, "pm error rms (mas/yr)": np.sqrt((star["pmra_error1"] ** 2 + star["pmra_error2"] ** 2 + star["pmdec_error1"] ** 2 + star["pmdec_error2"] ** 2) / 4),
           "G star 1": star["phot_g_mean_mag1"], "G star 2": star["phot_g_mean_mag2"], "RUWE max": c["ruwe_max"],
           "theta (arcsec)": 1000 * c["sep_kAU"] / c["d_pc"], "log10 R_chance": np.log10(np.maximum(c["R_chance"], 1e-30)), "M_tot (Msun)": Mt,
           "s (kAU)": c["sep_kAU"], "vtilde": vt}
    frac = {"RV for >= 1 star": np.isfinite(ex["radial_velocity1"]) | np.isfinite(ex["radial_velocity2"]),
            "RV for both": np.isfinite(ex["radial_velocity1"]) & np.isfinite(ex["radial_velocity2"]),
            "edge: fainter plx S/N in [40, 50)": np.minimum(p1 / e1, p2 / e2) < 50,
            "edge: s in 2-2.5 or 25-30 kAU": (c["sep_kAU"] < 2.5) | (c["sep_kAU"] >= 25),
            "edge: M_tot within 10 % of a limit": (Mt < 0.464 * 1.1) | (Mt > 4.31 / 1.1),
            "edge: parallax-consistency ratio > 0.75": pcons > 0.75,
            "edge: sigma_vt / thr in (0.6, 1]": ((sv / vc) / thr > 0.6) & ((sv / vc) / thr <= 1.0),
            "in_C1": c["in_C1"] > 0.5}
    R["comparison"] = {}
    for k, x in qty.items():
        a = [np.nanpercentile(x[M[h]], [50, 16, 84]) for h in ("near", "far")]
        R["comparison"][k] = dict(near=a[0].tolist(), far=a[1].tolist())
        P(f"  {k:32s} near {a[0][0]:9.4g} [{a[0][1]:.4g}, {a[0][2]:.4g}]   far {a[1][0]:9.4g} [{a[1][1]:.4g}, {a[1][2]:.4g}]")
    for k, x in frac.items():
        a = [float(np.mean(x[M[h]])) for h in ("near", "far")]
        R["comparison"][k] = dict(near=a[0], far=a[1])
        P(f"  {k:40s} near {a[0]:.3f}   far {a[1]:.3f}")

    # ---- matching and degrading
    P("\n[3b] matching / degrading (referenced to each subset's own conditioned H0 mean): G0 = (near - ref) - (far - ref)")
    add = C.degrade_plan(c, star, M["near"], M["far"])
    R["gap"] = {}
    W3 = {}
    pS = parts["shell"]
    for f in FOOTS:
        rn, _ = ref("shell", "near", f); rf, _ = ref("shell", "far", f)
        dn, df = G["near"][f][0] - rn, G["far"][f][0] - rf
        G0 = dn - df
        hn = marr(pS, "H0", "near", f)[0]; hf = marr(pS, "H0", "far", f)[0]
        sdG0 = float(np.std((hn - rn) - (hf - rf), ddof=1))
        P(f"  {f}: near {G['near'][f][0]:.4f} - ref {rn:.4f} = {dn:+.4f}; far {G['far'][f][0]:.4f} - ref {rf:.4f} = {df:+.4f}; G0 {G0:+.4f} (H0 SD of G0 {sdG0:.4f}, {G0 / sdG0:.2f} sigma)")
        rec = {}
        for nm in ("q", "theta", "Gfaint", "Mtot"):
            sn = "farM_" + nm
            smp = "shell_extra" if nm == "Mtot" else "shell"         # D-NF1-02: Mtot matching added after freezing, own mock run
            g = fit(gN, vt, f, M[sn]); r0, _ = ref(smp, sn, f)
            hm = marr(parts[smp], "H0", sn, f)[0]
            if nm == "Mtot":
                hf_e = marr(parts[smp], "H0", "far", f)[0]
                sdm = float(np.std((hm - r0) - (hf_e - ms(hf_e)[0]), ddof=1))
                clo = (g[0] - r0) - df
                rec[sn] = dict(n=int(M[sn].sum()), gamma=g, ref=r0, closure=clo, sigma_move=sdm, frac_of_gap=clo / G0, departure="D-NF1-02")
                P(f"    far matched in Mtot   N {int(M[sn].sum()):5d}: {g[0]:.4f} +- {g[1]:.4f} ref {r0:.4f} -> delta {g[0] - r0:+.4f}; closure {clo:+.4f} "
                  f"({clo / G0:+.2f} of G0; {clo / sdm:+.2f} sigma_move {sdm:.4f}) [D-NF1-02, not in a word]")
                continue
            sdm = float(np.std((hm - r0) - (hf - rf), ddof=1))
            clo = (g[0] - r0) - df
            rec[sn] = dict(n=int(M[sn].sum()), gamma=g, ref=r0, closure=clo, sigma_move=sdm, frac_of_gap=clo / G0)
            P(f"    far matched in {nm:6s} N {int(M[sn].sum()):5d}: {g[0]:.4f} +- {g[1]:.4f} ref {r0:.4f} -> delta {g[0] - r0:+.4f}; closure {clo:+.4f} "
              f"({clo / G0:+.2f} of G0; {clo / sdm:+.2f} sigma_move {sdm:.4f})")
        gd = []
        for j in range(16):
            vt2 = C.degrade(vt, add, M["near"], np.random.default_rng(20261204600 + j))
            gd.append(fit(gN, vt2, f, M["near"]))
        gd = np.array(gd); g_deg = float(np.mean(gd[:, 0]))
        r0, _ = ref("shell", "near_deg", f)
        hd = marr(pS, "H0", "near_deg", f)[0]
        sdm = float(np.std((hn - rn) - (hd - r0), ddof=1))
        clo = dn - (g_deg - r0)
        rec["near_degraded"] = dict(gamma=g_deg, sigma_fit=float(np.mean(gd[:, 1])), draw_sd=float(np.std(gd[:, 0], ddof=1)), ref=r0, closure=clo, sigma_move=sdm, frac_of_gap=clo / G0)
        P(f"    near degraded to far errors: {g_deg:.4f} (sigma_fit {np.mean(gd[:, 1]):.4f}, draw SD {np.std(gd[:, 0], ddof=1):.4f}) ref {r0:.4f} -> delta {g_deg - r0:+.4f}; "
          f"closure {clo:+.4f} ({clo / G0:+.2f} of G0; {clo / sdm:+.2f} sigma_move {sdm:.4f})")
        W3[f] = any(x["closure"] >= G0 / 2 and x["closure"] >= 2 * x["sigma_move"] for k_, x in rec.items() if k_ != "farM_Mtot")
        R["gap"][f] = dict(G0=G0, G0_sd=sdG0, recipes=rec, follows_quality=W3[f])

    # ---- item 4: parallax zero point
    P("\n[4] parallax zero point +-0.044 mas (data only, no re-cut; references unchanged)")
    R["plx"] = {}
    for dp in (+0.044, -0.044):
        sc = (1000 / c["d_pc"]) / (1000 / c["d_pc"] + dp)
        _, gNp, vtp = obs(c, v, scale=sc)
        for h in ("near", "far", "R"):
            for f in FOOTS:
                g = fit(gNp, vtp, f, M[h])
                R["plx"][f"{dp:+.3f}_{h}_{f}"] = dict(gamma=g, delta=g[0] - G[h][f][0])
        P(f"  {dp:+.3f} mas: " + "; ".join(f"{h} {f[:3]} {R['plx'][f'{dp:+.3f}_{h}_{f}']['delta']:+.4f}" for h in ("near", "far", "R") for f in FOOTS))

    # ---- item 5: r_b and C1 per half
    P("\n[5] r_b and C1 per half (information): data | H0 ref (SD) | T ref")
    R["rb_C1"] = {}
    for sn in ("near", "far", "C1_near", "C1_far"):
        rb = H.rb_stat(s_, vt, M[sn])
        r0 = ms(marr(pS, "H0", sn, None, "rb")); rt = ms(marr(pS, "T_canonical", sn, None, "rb"))
        row = dict(n=int(M[sn].sum()), rb=[rb["wmean"], rb["werr"]], rb_N=r0, rb_T=rt[0])
        line = f"  {sn:8s} N {int(M[sn].sum()):5d} r_b {rb['wmean']:+.4f} +- {rb['werr']:.4f} | {r0[0]:+.4f} ({r0[1]:.4f}) | {rt[0]:+.4f}"
        if sn.startswith("C1"):
            for f in FOOTS:
                g = fit(gN, vt, f, M[sn]); n0 = ref("shell", sn, f); t = ref("shell", sn, f, f"T_{f}")[0]
                row[f] = dict(gamma=g, ref=n0, T=t)
                line += f"; gamma {f[:3]} {g[0]:.4f} +- {g[1]:.4f} (N-ref {n0[0]:.4f} SD {n0[1]:.4f}, T' {t:.4f})"
        R["rb_C1"][sn] = row
        P(line)

    # ---- words
    P("\nWORDS (POST HOC, information only; DR4CS1 stays UNDECIDED, the 250 pc labels stay UNDECIDED)")
    R["words"] = {}
    for f in FOOTS:
        w = []
        if W1[f]:
            w.append("FAR HALF CANNOT RECOVER A BOOST")
        if W3[f]:
            w.append("FAR-HALF DROP FOLLOWS MEASUREMENT QUALITY")
        if not w:
            w.append("NEAR-FAR GAP NOT EXPLAINED")
        w.append(W2[f])
        R["words"][f] = w
        P(f"  {f}: " + "; ".join(w))
    json.dump(R, open(os.path.join(HERE, "nf1_result.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "nf1_data.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()

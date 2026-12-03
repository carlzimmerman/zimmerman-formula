#!/usr/bin/env python3
"""DR4UG1 data side (FROZEN_CRITERIA.md sections 1-7): fits on the real union, per-subset conditioned references from
ug1_mocks.py part files, split families, the four combinations, words, leave-one-out, power, twins, second path.
POST HOC, information only; changes no registered word; the combined number is never a registered result.
  python3 -I -B ug1_data.py <scratch_dir>        (needs <scratch>/parts; runs the frozen CLI on copies in <scratch>/cli)
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, glob, json, math, re, subprocess
import numpy as np
from scipy import stats
import ug1_common as C

H, wbp, FOOTS = C.H, C.wbp, C.FOOTS
SCR = sys.argv[1]
L = []
REG = {"250": {"canonical": 1.1375, "alt": 1.1575}, "shell": {"canonical": 1.0525, "alt": 1.0450}}
REG_ERR = {"250": {"canonical": 0.0629, "alt": 0.0572}, "shell": {"canonical": 0.0365, "alt": 0.0405}}
SHELL_REF = {"canonical": 0.9793, "alt": 0.9788}
CEIL = {"canonical": 0.0725, "alt": 0.0900}
BAND = {"canonical": (0.1614, 0.1814), "alt": (0.1917, 0.2267)}


def P(s=""):
    print(s, flush=True); L.append(s)


def fit(gN, vt, f, m):
    return C.gfit(gN, vt, f, np.random.default_rng(20261203), m)


# ------------------------------------------------------------------ statistics
def family_stats(d, s):
    d, s = np.asarray(d, float), np.asarray(s, float)
    w = 1 / s ** 2; mu = float(np.sum(w * d) / np.sum(w))
    chi2 = float(np.sum(w * (d - mu) ** 2)); dof = len(d) - 1
    S1, S2 = np.sum(w), np.sum(w ** 2)
    tau2 = max(0.0, (chi2 - dof) / (S1 - S2 / S1))
    return dict(mu=mu, mu_err=float(1 / math.sqrt(S1)), chi2=chi2, dof=dof, p=float(stats.chi2.sf(chi2, dof)), tau2=float(tau2),
                tau=math.sqrt(tau2), birge=math.sqrt(chi2 / dof))


def re_mean(d, s, tau2):
    d, s = np.asarray(d, float), np.asarray(s, float)
    w = 1 / (s ** 2 + tau2); mu = float(np.sum(w * d) / np.sum(w)); err = float(1 / math.sqrt(np.sum(w)))
    q = float(np.sum(w * (d - mu) ** 2) / (len(d) - 1)); hk = float(math.sqrt(q / np.sum(w)))
    return mu, err, hk


def iv(ds, ss):
    w = 1 / np.asarray(ss, float) ** 2
    return float(np.sum(w * np.asarray(ds)) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def word(dh, sh, d250):
    if dh / sh >= 3:
        return "ABOVE NEWTON"
    if abs(dh) / sh < 2 and (d250 - dh) / sh >= 2:
        return "CONSISTENT WITH NEWTON"
    return "UNDECIDED"


# ------------------------------------------------------------------ second path (frozen CLI on copies)
FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)")
CLI_COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")


def second_path(ucat, M, names):
    d = os.path.join(SCR, "cli"); os.makedirs(d, exist_ok=True)
    out_json = os.path.join(d, "cli_fits.json")
    res = json.load(open(out_json)) if os.path.exists(out_json) else {}
    todo = [n for n in names if n not in res]
    for i in range(0, len(todo), 3):
        procs = {}
        for n in todo[i:i + 3]:
            p = os.path.join(d, f"{n}.csv")
            with open(p, "w", newline="") as fh:
                w = csv.writer(fh); w.writerow(CLI_COLS)
                for j in np.flatnonzero(M[n]):
                    w.writerow([int(ucat[k][j]) if k.startswith("source") else repr(float(ucat[k][j])) for k in CLI_COLS])
            lp = os.path.join(d, f"{n}.log")
            procs[n] = (subprocess.Popen([sys.executable, "-I", "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", p],
                                         cwd=C.ROOT, stdout=open(lp, "w"), stderr=subprocess.STDOUT,
                                         env=dict(os.environ, OMP_NUM_THREADS="1")), lp)
        for n, (pr, lp) in procs.items():
            pr.wait()
            r = {}
            for line in open(lp):
                m = FIT_RE.match(line)
                if m:
                    r.setdefault("canonical" if m.group(1) == "canonical" else "alt", [float(m.group(2)), float(m.group(3))])
            res[n] = r
            json.dump(res, open(out_json, "w"))
    return res


def main():
    R = {}
    cs, stars, vs = {}, {}, {}
    for s in C.SAMPLES:
        cs[s], stars[s] = C.load(s); vs[s] = C.load_vel(s, cs[s])
    u = C.union_cols(cs, stars)
    M, fam, reg = C.masks(u)
    v = np.concatenate([vs[s] for s in C.SAMPLES])
    Mt = (u["M1_msun"] + u["M2_msun"]) * H.MSUN; sm = u["sep_kAU"] * H.KAU
    gN = H.G * Mt / sm ** 2; vt = v * 1e3 / np.sqrt(H.G * Mt / sm)
    parts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(SCR, "parts", "k*.json")))]
    NR = len(parts)
    P("DR4UG1 combined gamma from all Gaia DR4 pairs, empirical error (POST HOC, information only; changes no registered word; "
      "the combined number is never a registered result). " + H.HDR)
    P(f"union {len(v):,d} pairs (250 pc {int(u['in250'].sum()):,d}, shell {int((~u['in250']).sum()):,d}); conditioned mock unions R = {NR}")

    # ---- data fits
    G = {sn: {f: fit(gN, vt, f, m) for f in FOOTS} for sn, m in M.items()}
    ident = {f: (abs(G["S250"][f][0] - REG["250"][f]) < 1e-4, abs(G["Sshell"][f][0] - REG["shell"][f]) < 1e-4) for f in FOOTS}
    P("\n[identity] harness on the full samples vs registered gamma-hat: " + "; ".join(
        f"{f}: 250 pc {G['S250'][f][0]:.4f} ({'PASS' if ident[f][0] else 'FAIL'}), shell {G['Sshell'][f][0]:.4f} ({'PASS' if ident[f][1] else 'FAIL'})"
        for f in FOOTS))
    R["identity"] = {f: list(map(bool, ident[f])) for f in FOOTS}

    def mk(hyp, sn, f):
        a = np.array([p[hyp][sn][f] for p in parts], float)
        return a[:, 0], a[:, 1]

    ref, sd = {}, {}
    for sn in M:
        for f in FOOTS:
            g, _ = mk("H0", sn, f); g = g[np.isfinite(g)]
            ref[(sn, f)] = float(np.mean(g)); sd[(sn, f)] = float(np.std(g, ddof=1))

    def delta(sn, f, g=None):
        g = G[sn][f] if g is None else g
        return g[0] - ref[(sn, f)], max(g[1], sd[(sn, f)])

    # ---- section 2: families
    P("\n[2] split families: Delta_i = gamma-hat - own conditioned Newton reference, sigma_i = max(sigma_fit, SD)")
    R["subsets"] = {}
    for sn in M:
        R["subsets"][sn] = {f: dict(n=int(M[sn].sum()), gamma=G[sn][f][0], sigma_fit=G[sn][f][1], ref=ref[(sn, f)], sd=sd[(sn, f)],
                                    delta=delta(sn, f)[0], sigma=delta(sn, f)[1]) for f in FOOTS}
    FS = {}
    for F, names in fam.items():
        P(f"\n  family {F}: " + "  ".join(f"{n}({int(M[n].sum())})" for n in names))
        for f in FOOTS:
            P(f"    {f:9s} " + "  ".join(f"{delta(n, f)[0]:+.3f}+-{delta(n, f)[1]:.3f}" for n in names))
    tau_emp = {}
    P("\n  family | footing | mu_w +- err | chi2 / dof | p (analytic) | p (mock null) | DL tau | Birge | word")
    for f in FOOTS:
        for F, names in fam.items():
            st = family_stats(*zip(*[delta(n, f) for n in names]))
            null = []
            for p in parts:
                dd = [p["H0"][n][f][0] - ref[(n, f)] for n in names]; ss = [max(p["H0"][n][f][1], sd[(n, f)]) for n in names]
                if np.all(np.isfinite(dd)):
                    null.append(family_stats(dd, ss)["chi2"])
            st["p_mock"] = float(np.mean(np.array(null) >= st["chi2"])); st["null_chi2_mean"] = float(np.mean(null))
            st["word"] = "SCATTER EXCEEDS ERRORS" if (st["p"] < 0.05 and st["p_mock"] < 0.05) else "SCATTER WITHIN ERRORS"
            FS[(F, f)] = st
            P(f"  {F} | {f} | {st['mu']:+.4f} +- {st['mu_err']:.4f} | {st['chi2']:.1f} / {st['dof']} | {st['p']:.4f} | {st['p_mock']:.3f} "
              f"(null mean {st['null_chi2_mean']:.1f}) | {st['tau']:.4f} | {st['birge']:.2f} | **{st['word']}**")
        tau_emp[f] = max(FS[(F, f)]["tau"] for F in fam)
        P(f"  tau_emp [{f}] = {tau_emp[f]:.4f} (largest family tau)")
    R["families"] = {f"{F}_{f}": FS[(F, f)] for (F, f) in FS}; R["tau_emp"] = tau_emp

    # ---- section 3: combinations
    P("\n[3] combinations (Delta = gamma-hat minus Newton reference; footings never pooled)")
    R["comb"] = {}
    HEAD = {}
    for f in FOOTS:
        d250 = REG["250"][f] - ref[("S250", f)]; dsh = REG["shell"][f] - SHELL_REF[f]
        c1 = iv([d250, dsh], [REG_ERR["250"][f], REG_ERR["shell"][f]])
        c2 = iv([d250, dsh], [math.hypot(REG_ERR["250"][f], tau_emp[f]), math.hypot(REG_ERR["shell"][f], tau_emp[f])])
        c3 = delta("U", f)
        sdl = [delta(n, f) for n in fam["S"]]
        dS, sS = zip(*sdl)
        c4, e4, hk4 = re_mean(dS, sS, tau_emp[f] ** 2)
        c4dl, e4dl, hk4dl = re_mean(dS, sS, FS[("S", f)]["tau2"])
        HEAD[f] = (c4, e4)
        R["comb"][f] = dict(d250=d250, dshell=dsh, i=c1, ii=c2, iii=list(c3), iv=[c4, e4], iv_HK=hk4, iv_DL=[c4dl, e4dl], iv_DL_HK=hk4dl)
        P(f"  {f}: Delta_250 = {d250:+.4f} (ref {ref[('S250', f)]:.4f}), Delta_shell = {dsh:+.4f}")
        P(f"    (i)   two registered samples      {c1[0]:+.4f} +- {c1[1]:.4f}")
        P(f"    (ii)  + tau_emp^2 each             {c2[0]:+.4f} +- {c2[1]:.4f}")
        P(f"    (iii) one fit on the union         {c3[0]:+.4f} +- {c3[1]:.4f}  (gamma-hat {G['U'][f][0]:.4f}, ref {ref[('U', f)]:.4f})")
        P(f"    (iv)  HEADLINE RE over 8 regions   {c4:+.4f} +- {e4:.4f}  (HK error {hk4:.4f})")
        P(f"    (iv-DL) sky family's own tau       {c4dl:+.4f} +- {e4dl:.4f}  (HK error {hk4dl:.4f})")

    # ---- section 4: distances and words
    P("\n[4] headline distances (sigma = headline error) and words")
    R["head"] = {}
    for f in FOOTS:
        dh, sh = HEAD[f]
        d250 = R["comb"][f]["d250"]
        Tp = float(np.nanmean(mk(f"T_{f}", "U", f)[0])) - ref[("U", f)]
        TP6p = float(np.nanmean(mk(f"TP6_{f}", "U", f)[0])) - ref[("U", f)]
        lo, hi = BAND[f]; db = 0.0 if lo <= dh <= hi else (lo - dh if dh < lo else dh - hi)
        w = word(dh, sh, d250)
        R["head"][f] = dict(delta=dh, sigma=sh, gamma_eq=1 + dh, z_newton=dh / sh, z_ceiling=(dh - CEIL[f]) / sh,
                            z_ceiling_recovered=(dh - TP6p) / sh, z_250=(dh - d250) / sh, z_250size_recovered=(dh - Tp) / sh,
                            z_band=-db / sh if dh < lo else db / sh, T_recovered=Tp, TP6_recovered=TP6p, word=w)
        h = R["head"][f]
        P(f"  {f}: Delta = {dh:+.4f} +- {sh:.4f} (gamma-equivalent {1 + dh:.4f}) -> **{w}**")
        P(f"    from Newton {h['z_newton']:+.2f} sigma; from slight-boost ceiling ({CEIL[f]:.4f}) {h['z_ceiling']:+.2f} "
          f"(recovered-scale {TP6p:.4f}: {h['z_ceiling_recovered']:+.2f}); from registered 250 pc ({d250:.4f}) {h['z_250']:+.2f} "
          f"(250 pc-size recovered {Tp:.4f}: {h['z_250size_recovered']:+.2f}); from bare-law band {lo:.4f}-{hi:.4f} {h['z_band']:+.2f}")

    # ---- section 5: leave-one-out
    P("\n[5] leave-one-out")
    R["loo"] = {}
    for f in FOOTS:
        dS, sS = zip(*[delta(n, f) for n in fam["S"]])
        rows = []
        for j in range(8):
            keep = [i for i in range(8) if i != j]
            mu, e, _ = re_mean([dS[i] for i in keep], [sS[i] for i in keep], tau_emp[f] ** 2)
            rows.append((f"S_{j}", mu, e))
        rows2 = [(n, *delta("Uminus_" + n, f)) for n in fam["D"]]
        R["loo"][f] = dict(regions=rows, slices_iii=rows2)
        dh, sh = HEAD[f]
        P(f"  {f}: headline without region j: " + "  ".join(f"{n}:{mu:+.3f}" for n, mu, e in rows) +
          f"  range {min(r[1] for r in rows):+.3f} to {max(r[1] for r in rows):+.3f}; any move > sigma/2 ({sh / 2:.3f}): "
          + (", ".join(n for n, mu, e in rows if abs(mu - dh) > sh / 2) or "none"))
        d3 = delta("U", f)[0]
        P(f"  {f}: (iii) without slice: " + "  ".join(f"{n[2:]}:{mu:+.3f}" for n, mu, e in rows2) +
          f"  range {min(r[1] for r in rows2):+.3f} to {max(r[1] for r in rows2):+.3f} (full {d3:+.3f}); moves > sigma_iii/2: "
          + (", ".join(n for n, mu, e in rows2 if abs(mu - d3) > delta('U', f)[1] / 2) or "none"))

    # ---- section 6: power
    P("\n[6] power (sigma^2 = s1^2 / N + tau_emp^2 / K; target sigma = ceiling / 3)")
    R["power"] = {}
    for f in FOOTS:
        n_i = np.array([M[n].sum() for n in fam["S"]]); s_i = np.array([delta(n, f)[1] for n in fam["S"]])
        s1 = float(np.median(s_i * np.sqrt(n_i)))
        tgt = CEIL[f] / 3
        rowp = {"s1": s1, "target": tgt}
        for K in (8, 32, 128):
            den = tgt ** 2 - tau_emp[f] ** 2 / K
            rowp[f"N_K{K}"] = float(s1 ** 2 / den) if den > 0 else None
        sU = delta("U", f)[1] * math.sqrt(len(v)); rowp["N_stat_only"] = float((sU / tgt) ** 2); rowp["sU"] = sU
        rowp["K_min"] = float(tau_emp[f] ** 2 / tgt ** 2)
        R["power"][f] = rowp
        nk = {K: ("none suffices" if rowp[f"N_K{K}"] is None else "{:,.0f}".format(rowp[f"N_K{K}"])) for K in (8, 32, 128)}
        P(f"  {f}: s1 = {s1:.2f} (per-region sigma x sqrt N), target {tgt:.4f}; N needed at K = 8: {nk[8]}; K = 32: {nk[32]}; "
          f"K = 128: {nk[128]}; minimum K for any N {rowp['K_min']:.1f}; "
          f"statistics-only scaling of (iii): N = {rowp['N_stat_only']:,.0f}")

    # ---- section 7: twins
    P(f"\n[7] twins on the mock unions (R = {NR}; tau_emp as on the data)")
    R["twins"] = {}

    def sky_rows(p, hyp, f):
        return [p[hyp][n][f][0] - ref[(n, f)] for n in fam["S"]], [max(p[hyp][n][f][1], sd[(n, f)]) for n in fam["S"]]

    nullS = {f: np.array([family_stats(*sky_rows(p, "H0", f))["chi2"] for p in parts]) for f in FOOTS}

    def exceeds(dd, ss, f):
        st = family_stats(dd, ss)
        return st["p"] < 0.05 and np.mean(nullS[f] >= st["chi2"]) < 0.05

    for f in FOOTS:
        hyp = f"T_{f}"
        ex = [exceeds(*sky_rows(p, hyp, f), f) for p in parts]
        d4 = [re_mean(*sky_rows(p, hyp, f), tau_emp[f] ** 2)[0] for p in parts]
        d3 = [p[hyp]["U"][f][0] - ref[("U", f)] for p in parts]
        t1 = dict(frac_exceeds=float(np.mean(ex)), mean_iv=float(np.mean(d4)), mean_iii=float(np.mean(d3)))
        t1["pass"] = bool(t1["frac_exceeds"] <= 0.10 and abs(t1["mean_iv"] - t1["mean_iii"]) <= 0.02)
        r4 = [re_mean(*sky_rows(p, "H0", f), tau_emp[f] ** 2)[:2] for p in parts]
        z = np.array([a / b for a, b in r4])
        t2 = dict(frac_within2=float(np.mean(np.abs(z) < 2)), frac_above3=float(np.mean(z >= 3)), mean_z=float(np.mean(z)))
        r4dl = []
        for p in parts:
            dd, ss = sky_rows(p, "H0", f); a, b, _ = re_mean(dd, ss, family_stats(dd, ss)["tau2"]); r4dl.append(a / b)
        t2["frac_within2_skyDL"] = float(np.mean(np.abs(r4dl) < 2))
        t2["pass"] = bool(t2["frac_within2"] >= 0.90 and t2["frac_above3"] <= 0.02)
        ex3 = [exceeds(*sky_rows(p, f"SKY_{f}", f), f) for p in parts]
        t3 = dict(frac_exceeds=float(np.mean(ex3))); t3["pass"] = bool(t3["frac_exceeds"] >= 0.80)
        hits, zs = [], []
        for p in parts:
            dd, ss = sky_rows(p, f"MUT_{f}", f)
            res = []
            for j in range(8):
                o = [i for i in range(8) if i != j]
                mo, eo = iv([dd[i] for i in o], [ss[i] for i in o])
                res.append((dd[j] - mo) / math.hypot(ss[j], eo))
            zs.append(res[0]); hits.append(res[0] >= 3 and int(np.argmax(res)) == 0)
        t4 = dict(frac_caught=float(np.mean(hits)), mean_z0=float(np.mean(zs))); t4["pass"] = bool(t4["frac_caught"] >= 0.80)
        R["twins"][f] = dict(T1=t1, T2=t2, T3=t3, T4=t4)
        P(f"  {f}: T1 uniform boost: sky family EXCEEDS in {t1['frac_exceeds']:.3f}; mean (iv) {t1['mean_iv']:+.4f} vs (iii) "
          f"{t1['mean_iii']:+.4f} -> {'PASS' if t1['pass'] else 'FAIL'}")
        P(f"  {f}: T2 Newton sky: |z| < 2 in {t2['frac_within2']:.3f}, >= 3 in {t2['frac_above3']:.3f} (mean z {t2['mean_z']:+.2f}; "
          f"with the sky family's own DL tau |z| < 2 in {t2['frac_within2_skyDL']:.3f}) -> {'PASS' if t2['pass'] else 'FAIL'}")
        P(f"  {f}: T3 sky-dependent systematic (1.25 in regions 0-3): EXCEEDS in {t3['frac_exceeds']:.3f} -> {'PASS' if t3['pass'] else 'FAIL'}")
        P(f"  {f}: T4 mutated region 0 (1.40): caught in {t4['frac_caught']:.3f} (mean z0 {t4['mean_z0']:+.2f}) -> {'PASS' if t4['pass'] else 'FAIL'}")

    # ---- second path
    P("\n[second path] frozen pipeline CLI (--catalog) on copies of each sky region and of the union")
    ucat = {k: u[k] for k in ("sep_kAU", "d_pc", "l_gal", "b_gal", "M1_msun", "M2_msun")}
    ucat["v_perp_kms"] = v
    for k in ("pa_deg", "source_id1", "source_id2", "R_chance"):
        ucat[k] = np.concatenate([cs[s][k] for s in C.SAMPLES])
    cli = second_path(ucat, M, fam["S"] + ["U"])
    R["second_path"] = {"cli": cli}
    for f in FOOTS:
        ok = all(f in cli.get(n, {}) for n in fam["S"])
        if not ok:
            P(f"  {f}: CLI fit lines missing -> NOT EVALUABLE"); continue
        dd = [cli[n][f][0] - ref[(n, f)] for n in fam["S"]]
        ss = [max(cli[n][f][1], sd[(n, f)]) for n in fam["S"]]
        mu, e, _ = re_mean(dd, ss, tau_emp[f] ** 2)
        agree = abs(mu - HEAD[f][0]) <= HEAD[f][1] / 2
        R["second_path"][f] = dict(headline=mu, err=e, agree=bool(agree))
        u3 = cli.get("U", {}).get(f)
        P(f"  {f}: CLI headline {mu:+.4f} +- {e:.4f} vs fast {HEAD[f][0]:+.4f} -> {'PASS' if agree else 'FAIL'}; per region CLI vs fast: "
          + "  ".join(f"{cli[n][f][0]:.4f}/{G[n][f][0]:.4f}" for n in fam["S"])
          + (f"; union CLI {u3[0]:.4f} +- {u3[1]:.4f} vs fast {G['U'][f][0]:.4f}" if u3 else ""))
    json.dump(R, open(os.path.join(C.HERE, "ug1_result.json"), "w"), indent=1, default=float)
    P("\nDone. " + H.HDR)


if __name__ == "__main__":
    main()

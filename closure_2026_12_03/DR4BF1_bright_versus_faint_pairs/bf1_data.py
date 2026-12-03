#!/usr/bin/env python3
"""DR4BF1 data side (FROZEN_CRITERIA.md sections 2-6): per-group gamma-hat against each group's own conditioned Newton
reference, r_b excess and its rise, bright-third headline and words, slopes against apparent and absolute magnitude,
twins, CLI second path. POST HOC, information only; changes no registered word.
  python3 -I -B bf1_data.py <scratch_dir>       (needs <scratch>/parts; CLI copies go to <scratch>/cli)
kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, glob, json, math, re, subprocess
import numpy as np
import bf1_common as C

H, U, FOOTS = C.H, C.U, C.FOOTS
SCR = sys.argv[1]
L = []
CEIL = {"canonical": 0.0725, "alt": 0.0900}
REG250 = {"canonical": 0.1375, "alt": 0.1575}
BAND = {"canonical": (0.1614, 0.1814), "alt": (0.1917, 0.2267)}
RB_EDGES = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 15), (15, 20), (20, 30)]
LX = np.log10([math.sqrt(a * b) for a, b in RB_EDGES])


def P(s=""):
    print(s, flush=True); L.append(s)


def iv(ds, ss):
    w = 1 / np.asarray(ss, float) ** 2
    return float(np.sum(w * np.asarray(ds)) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def wls(x, y, s):
    x, y, s = map(lambda a: np.asarray(a, float), (x, y, s))
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    x, y, w = x[ok], y[ok], 1 / s[ok] ** 2
    A = np.vstack([np.ones_like(x), x]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None])); b = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - A @ b) ** 2))
    return float(b[1]), float(math.sqrt(cov[1, 1])), chi2, int(ok.sum() - 2), float(b[0])


def head_word(d, s, f):
    if d / s >= 3:
        return "BRIGHT PAIRS ABOVE NEWTON"
    if abs(d) / s < 2 and (REG250[f] - d) / s >= 2:
        return "BRIGHT PAIRS AT NEWTON"
    return "UNDECIDED"


def slope_word(b, e, what):
    z = abs(b) / e
    return f"EXCESS TRACKS {what}" if z >= 3 else ("NO TREND" if z < 2 else "UNDECIDED")


def dists(d, s, f):
    lo, hi = BAND[f]
    db = 0.0 if lo <= d <= hi else (d - lo if d < lo else d - hi)
    return dict(z_newton=d / s, z_ceiling=(d - CEIL[f]) / s, z_250=(d - REG250[f]) / s, z_band=db / s)


FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)")
CLI_COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")


def second_path(jobs):
    d = os.path.join(SCR, "cli"); os.makedirs(d, exist_ok=True)
    out_json = os.path.join(d, "cli_fits.json")
    res = json.load(open(out_json)) if os.path.exists(out_json) else {}
    todo = [j for j in jobs if j[0] not in res]
    for i in range(0, len(todo), 3):
        procs = {}
        for name, c, v, m in todo[i:i + 3]:
            p = os.path.join(d, f"{name}.csv")
            with open(p, "w", newline="") as fh:
                w = csv.writer(fh); w.writerow(CLI_COLS)
                for j in np.flatnonzero(m):
                    w.writerow([int(c[k][j]) if k.startswith("source") else repr(float(v[j] if k == "v_perp_kms" else c[k][j]))
                                for k in CLI_COLS])
            lp = os.path.join(d, f"{name}.log")
            procs[name] = (subprocess.Popen([sys.executable, "-I", "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", p],
                                            cwd=C.ROOT, stdout=open(lp, "w"), stderr=subprocess.STDOUT,
                                            env=dict(os.environ, OMP_NUM_THREADS="1")), lp)
        for name, (pr, lp) in procs.items():
            pr.wait()
            r = {}
            for line in open(lp):
                mm = FIT_RE.match(line)
                if mm:
                    r.setdefault("canonical" if mm.group(1) == "canonical" else "alt", [float(mm.group(2)), float(mm.group(3))])
            res[name] = r
            json.dump(res, open(out_json, "w"))
    return res


def main():
    R = {}
    parts = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(SCR, "parts", "k*.json")))]
    NR = len(parts)
    P("DR4BF1 bright versus faint Gaia DR4 wide-binary pairs (POST HOC, information only; changes no registered word). " + H.HDR)
    P(f"conditioned Newton mocks and twins per sample: R = {NR}")
    D, cat = {}, {}
    for s in C.SAMPLES:
        c, star = C.load(s); v = U.load_vel(s, c)
        M, edges, gf, mg = C.groups(star, c)
        Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN; sm = c["sep_kAU"] * H.KAU
        gN = H.G * Mt / sm ** 2; vt = v * 1e3 / np.sqrt(H.G * Mt / sm)
        cat[s] = (c, v, M)
        D[s] = dict(M=M, edges=edges, gf=gf, mg=mg, gN=gN, vt=vt, sk=c["sep_kAU"])
        P(f"\n[1] {s}: {len(v):,d} pairs; apparent Gfaint tercile edges {edges['A'][0]:.3f}, {edges['A'][1]:.3f}; "
          f"absolute MGfaint edges {edges['M'][0]:.3f}, {edges['M'][1]:.3f}")
    R["edges"] = {s: D[s]["edges"] for s in C.SAMPLES}

    # ---- [2] per-group gamma and r_b
    G, ref, sd = {}, {}, {}
    for s in C.SAMPLES:
        for sn, m in D[s]["M"].items():
            for f in FOOTS:
                G[(s, sn, f)] = C.gfit(D[s]["gN"], D[s]["vt"], f, np.random.default_rng(20261203), m)
                g = np.array([p[s]["H0"][sn][f][0] for p in parts], float); g = g[np.isfinite(g)]
                ref[(s, sn, f)] = float(np.mean(g)); sd[(s, sn, f)] = float(np.std(g, ddof=1))

    def delta(s, sn, f):
        return G[(s, sn, f)][0] - ref[(s, sn, f)], max(G[(s, sn, f)][1], sd[(s, sn, f)])

    P("\n[2] per group: n | median Gfaint | median MGfaint | per footing gamma-hat, Newton ref (SD), Delta +- sigma | "
      "r_b excess (weighted, 2-30 kAU) | rise d(excess)/dlog10 s")
    R["groups"] = {}
    for s in C.SAMPLES:
        for sn, m in D[s]["M"].items():
            row = dict(n=int(m.sum()), med_G=float(np.median(D[s]["gf"][m])), med_MG=float(np.median(D[s]["mg"][m])))
            for f in FOOTS:
                dd, ss = delta(s, sn, f)
                row[f] = dict(gamma=G[(s, sn, f)][0], sigma_fit=G[(s, sn, f)][1], ref=ref[(s, sn, f)], sd=sd[(s, sn, f)], delta=dd, sigma=ss)
            rb = H.rb_stat(D[s]["sk"], D[s]["vt"], m)
            mk = np.array([p[s]["H0"]["_rb"][sn] for p in parts], float)
            ex = np.array(rb["rb"]) - np.nanmean(mk, axis=0); es = np.array(rb["sig"])
            wm, we = H.wmean(ex, es)
            b, be, _, _, _ = wls(LX, ex, es)
            row["rb"] = dict(data=rb["rb"], sig=rb["sig"], n=rb["n"], newton=np.nanmean(mk, axis=0).tolist(), excess=ex.tolist(),
                             wexcess=wm, wexcess_err=we, rise=b, rise_err=be)
            R["groups"][f"{s}:{sn}"] = row
            P(f"  {s:5s} {sn:4s} n {row['n']:5d} | G {row['med_G']:.2f} | MG {row['med_MG']:.2f} | " + " | ".join(
                f"{f[:3]} {row[f]['gamma']:.4f} ref {row[f]['ref']:.4f} ({row[f]['sd']:.4f}) D {row[f]['delta']:+.3f}+-{row[f]['sigma']:.3f}"
                for f in FOOTS) + f" | r_b ex {wm:+.4f}+-{we:.4f} | rise {b:+.3f}+-{be:.3f}")
            P(f"        r_b excess per bin " + " ".join(f"{x:+.3f}" for x in ex))

    # ---- [3] headline
    P("\n[3] bright-third headline (A_0): Delta, sigma distances (targets as target minus 1) and words")
    R["head"] = {}
    for f in FOOTS:
        h = {}
        for s in C.SAMPLES:
            dd, ss = delta(s, "A_0", f); h[s] = dict(delta=dd, sigma=ss, **dists(dd, ss, f), word=head_word(dd, ss, f))
        dc, sc = iv([h[s]["delta"] for s in C.SAMPLES], [h[s]["sigma"] for s in C.SAMPLES])
        h["comb"] = dict(delta=dc, sigma=sc, **dists(dc, sc, f), word=head_word(dc, sc, f))
        # faint-third contrast
        for s in C.SAMPLES:
            a0, s0 = delta(s, "A_0", f); a2, s2 = delta(s, "A_2", f)
            h[s]["faint_minus_bright"] = [a2 - a0, math.hypot(s0, s2)]
        R["head"][f] = h
        for k in ("250", "shell", "comb"):
            x = h[k]
            P(f"  {f:9s} {k:5s}: Delta {x['delta']:+.4f} +- {x['sigma']:.4f} (gamma-equivalent {1 + x['delta']:.4f}); from Newton "
              f"{x['z_newton']:+.2f}; from ceiling {x['z_ceiling']:+.2f}; from registered 250 pc {x['z_250']:+.2f}; from bare-law band "
              f"{x['z_band']:+.2f} -> **{x['word']}**")
        for s in C.SAMPLES:
            fb = h[s]["faint_minus_bright"]
            P(f"  {f:9s} {s:5s}: A_2 - A_0 = {fb[0]:+.4f} +- {fb[1]:.4f} ({fb[0] / fb[1]:+.2f} sigma)")

    # ---- [4] trend
    P("\n[4] trend: weighted line through the six groups of each family (x = group median magnitude)")
    R["trend"] = {}
    for f in FOOTS:
        t = {}
        for F, key, what in (("A", "med_G", "BRIGHTNESS"), ("M", "med_MG", "ABSOLUTE MAGNITUDE")):
            names = [(s, f"{F}_{j}") for s in C.SAMPLES for j in range(3)]
            x = [R["groups"][f"{s}:{n}"][key] for s, n in names]
            y = [R["groups"][f"{s}:{n}"][f]["delta"] for s, n in names]; e = [R["groups"][f"{s}:{n}"][f]["sigma"] for s, n in names]
            b, be, chi2, dof, a = wls(x, y, e)
            # per sample slopes (information)
            per = {s: wls(x[i * 3:i * 3 + 3], y[i * 3:i * 3 + 3], e[i * 3:i * 3 + 3])[:2] for i, s in enumerate(C.SAMPLES)}
            t[F] = dict(slope=b, err=be, z=b / be, chi2=chi2, dof=dof, word=slope_word(b, be, what), per_sample=per)
            P(f"  {f:9s} {F}: slope {b:+.4f} +- {be:.4f} per mag ({b / be:+.2f} sigma), line chi2 {chi2:.2f} / {dof} -> **{t[F]['word']}**; "
              "per sample " + ", ".join(f"{s} {per[s][0]:+.4f}+-{per[s][1]:.4f}" for s in C.SAMPLES))
        dchi = t["M"]["chi2"] - t["A"]["chi2"]
        t["carrier"] = "APPARENT MAGNITUDE (measurement quality)" if dchi >= 4 else ("ABSOLUTE MAGNITUDE (stellar mass)" if dchi <= -4 else "CANNOT TELL")
        t["dchi2_M_minus_A"] = dchi
        R["trend"][f] = t
        P(f"  {f:9s} carrier: chi2(M) - chi2(A) = {dchi:+.2f} -> **{t['carrier']}**")
    P("  r_b weighted excess by group (2-30 kAU, information): " + "; ".join(
        f"{k} {v['rb']['wexcess']:+.3f}+-{v['rb']['wexcess_err']:.3f}" for k, v in R["groups"].items() if k.split(":")[1] != "full"))

    # ---- [5] twins
    P(f"\n[5] twins (R = {NR})")
    R["twins"] = {}
    xA = {s: [R["groups"][f"{s}:A_{j}"]["med_G"] for j in range(3)] for s in C.SAMPLES}
    for f in FOOTS:
        def dlt(p, s, hyp, sn):
            return p[s][hyp][sn][f][0] - ref[(s, sn, f)], max(p[s][hyp][sn][f][1], sd[(s, sn, f)])

        def slopeA(p, hyp):
            x, y, e = [], [], []
            for s in C.SAMPLES:
                for j in range(3):
                    d_, s_ = dlt(p, s, hyp, f"A_{j}"); x.append(xA[s][j]); y.append(d_); e.append(s_)
            b, be, *_ = wls(x, y, e); return b / be
        z1 = np.array([slopeA(p, f"T_{f}") for p in parts])
        mean_d = {s: [float(np.nanmean([dlt(p, s, f"T_{f}", f"A_{j}")[0] for p in parts])) for j in range(3)] for s in C.SAMPLES}
        spread = max(max(v) - min(v) for v in mean_d.values())
        t1 = dict(frac_flat=float(np.mean(np.abs(z1) < 2)), mean_deltas=mean_d, spread=spread)
        t1["pass"] = bool(t1["frac_flat"] >= 0.85 and spread <= 0.03)
        z2 = np.array([slopeA(p, f"FNT_{f}") for p in parts])
        t2 = dict(frac_rec=float(np.mean(z2 >= 3)), mean_z=float(np.mean(z2))); t2["pass"] = bool(t2["frac_rec"] >= 0.80)
        hits, zs = [], []
        for p in parts:
            for s in C.SAMPLES:
                a0 = dlt(p, s, f"MUT_{f}", "A_0"); mo, eo = iv(*zip(dlt(p, s, f"MUT_{f}", "A_1"), dlt(p, s, f"MUT_{f}", "A_2")))
                z = (a0[0] - mo) / math.hypot(a0[1], eo); zs.append(z); hits.append(z >= 3)
        t3 = dict(frac_caught=float(np.mean(hits)), mean_z=float(np.mean(zs))); t3["pass"] = bool(t3["frac_caught"] >= 0.80)
        zn = []
        for p in parts:
            dd = [dlt(p, s, "H0", "A_0") for s in C.SAMPLES]; mu, e = iv(*zip(*dd)); zn.append(mu / e)
        zn = np.array(zn)
        t0 = dict(frac_within2=float(np.mean(np.abs(zn) < 2)), mean_z=float(np.mean(zn))); t0["pass"] = bool(t0["frac_within2"] >= 0.90)
        R["twins"][f] = dict(TW1=t1, TW2=t2, TW3=t3, NULL=t0)
        P(f"  {f}: TW1 uniform boost: |slope z| < 2 in {t1['frac_flat']:.3f}; mean A-group Deltas " +
          "; ".join(f"{s} " + " ".join(f"{x:+.3f}" for x in mean_d[s]) for s in C.SAMPLES) + f" (spread {spread:.3f}) -> {'PASS' if t1['pass'] else 'FAIL'}")
        P(f"  {f}: TW2 faint-only 1.25: slope z >= 3 in {t2['frac_rec']:.3f} (mean z {t2['mean_z']:+.2f}) -> {'PASS' if t2['pass'] else 'FAIL'}")
        P(f"  {f}: TW3 mutated A_0 (1.40): caught in {t3['frac_caught']:.3f} (mean z {t3['mean_z']:+.2f}) -> {'PASS' if t3['pass'] else 'FAIL'}")
        P(f"  {f}: Newton null headline: |z| < 2 in {t0['frac_within2']:.3f} (mean z {t0['mean_z']:+.2f}) -> {'PASS' if t0['pass'] else 'FAIL'}")

    # ---- [6] second path
    P("\n[6] second path: frozen pipeline CLI (--catalog) on copies of A_0 and A_2 of each sample")
    jobs = [(f"{s}_{sn}", cat[s][0], cat[s][1], cat[s][2][sn]) for s in C.SAMPLES for sn in ("A_0", "A_2")]
    cli = second_path(jobs)
    R["second_path"] = {"cli": cli}
    for f in FOOTS:
        for s in C.SAMPLES:
            for sn in ("A_0", "A_2"):
                r = cli.get(f"{s}_{sn}", {}).get(f)
                if not r:
                    P(f"  {f} {s} {sn}: CLI fit line missing -> NOT EVALUABLE"); continue
                dd, ss = delta(s, sn, f); dc = r[0] - ref[(s, sn, f)]
                ok = abs(dc - dd) <= ss / 2
                R["second_path"][f"{f}:{s}:{sn}"] = dict(cli_gamma=r[0], cli_err=r[1], cli_delta=dc, fast_delta=dd, agree=bool(ok))
                P(f"  {f:9s} {s:5s} {sn}: CLI {r[0]:.4f} +- {r[1]:.4f} -> Delta {dc:+.4f} vs fast {dd:+.4f} -> "
                  + ("PASS" if ok else "FAIL") + ("" if sn == "A_0" else " (contrast, information)"))
    json.dump(R, open(os.path.join(C.HERE, "bf1_result.json"), "w"), indent=1, default=float)
    P("\nDone. " + H.HDR)


if __name__ == "__main__":
    main()

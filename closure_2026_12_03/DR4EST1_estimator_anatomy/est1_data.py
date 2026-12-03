#!/usr/bin/env python3
"""DR4EST1 data side, stage A (FROZEN_CRITERIA.md sections 2-3): E-free and E-k fits, the profile in the fit's normalisation,
k_common, K1, raw r_b, and the data's leave-one-group-out / up-weight / 1 % velocity-scale fits; writes CSV copies of each
sample for the CLI second path into the scratch dir. POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B est1_data.py <scratch_dir>
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, json
import numpy as np
import est1_common as E

H, wbp = E.H, E.wbp
SCR = sys.argv[1]
L = []


def P(s=""):
    print(s, flush=True); L.append(s)


def rng():
    return np.random.default_rng(E.DATA_SEED)


def main():
    os.makedirs(SCR, exist_ok=True)
    R = {"samples": {}}
    P("DR4EST1 stage A: data fits (POST HOC, information only; changes no registered word). " + E.HDR)
    D = {}
    for s in E.SAMPLES:
        c, star, v = E.load(s)
        M, fam, edges = E.groups(c, star)
        gN, vt = E.gN_vt(c, v)
        D[s] = dict(c=c, v=v, M=M, fam=fam, gN=gN, vt=vt, sk=c["sep_kAU"])
        P(f"\n[1] {s}: {len(v):,d} pairs; M_tot tercile edges {edges['M'][0]:.3f}, {edges['M'][1]:.3f} Msun; Gfaint edges "
          f"{edges['B'][0]:.3f}, {edges['B'][1]:.3f}")
        P("    group sizes: " + ", ".join(f"{g} {int(M[g].sum())}" for F in ("S", "Ycanonical", "Yalt", "M", "B") for g in fam[F]))
        R["samples"][s] = dict(n=len(v), edges=edges, sizes={g: int(m.sum()) for g, m in M.items()})

    # ---- [2] E-free, surface, profile, K1
    P("\n[2] E-free (frozen fit) and the chi2 surface in (gamma, k); profile gamma-hat(k)")
    SURF, FIT = {}, {}
    for s in E.SAMPLES:
        for f in E.FOOTS:
            r = E.fit_all(D[s]["gN"], D[s]["vt"], f, rng(), want_med=True, want_ref=True)
            S2 = E.surface(r["med"], r["sig"], H.models()[f])
            SURF[(s, f)] = S2; FIT[(s, f)] = r
            ig, ik = np.unravel_index(np.argmin(S2), S2.shape)
            g2, k2 = float(wbp.GRID[ig]), float(E.KGRID[ik])
            k1 = abs(g2 - r["g"]) <= 0.0025 + 1e-9
            prof_g = wbp.GRID[np.argmin(S2, axis=0)]; prof_c = S2.min(axis=0)
            win = prof_c - prof_c.min() <= 4.0
            slope = float(np.polyfit(E.KGRID[win], prof_g[win], 1)[0]) if win.sum() >= 3 else float("nan")
            inside = S2 - S2.min() <= 1.0
            gi, ki = np.nonzero(inside)
            gg, kk = wbp.GRID[gi], E.KGRID[ki]
            corr = float(np.corrcoef(gg, kk)[0, 1]) if len(gg) > 2 else float("nan")
            R["samples"][s][f] = dict(g=r["g"], s=r["s"], kap=r["kap"], refined=r["ref"], surf_min=[g2, k2], K1=bool(k1),
                                      slope_dg_dk=slope, corr=corr, k_range_dchi1=[float(kk.min()), float(kk.max())],
                                      g_range_dchi1=[float(gg.min()), float(gg.max())],
                                      profile={f"{k:.4f}": float(g) for k, g in zip(E.KGRID, prof_g)},
                                      profile_chi2={f"{k:.4f}": float(x - prof_c.min()) for k, x in zip(E.KGRID, prof_c)},
                                      med=r["med"].tolist(), sig=r["sig"].tolist())
            P(f"  {s:5s} {f:9s}: E-free gamma-hat {r['g']:.4f} +- {r['s']:.4f}, the fit's normalisation {r['kap']:.4f}, refined "
              f"{r['ref']:.4f}; 2-D minimum gamma {g2:.4f} at k {k2:.4f} -> K1 {'PASS' if k1 else 'FAIL'}; valley slope d gamma/d k "
              f"{slope:+.3f}; corr(gamma, k) {corr:+.3f}; Delta chi2 <= 1: k {kk.min():.4f}-{kk.max():.4f}, gamma {gg.min():.4f}-{gg.max():.4f}")
            sel = [0.95, 1.0, 1.025, 1.05, 1.075, 1.10]
            P("        profile gamma-hat(k): " + "  ".join(f"k {k:.3f}: {wbp.GRID[np.argmin(S2[:, np.argmin(np.abs(E.KGRID - k))])]:.4f}"
                                                         for k in sel))
            P("        bin medians " + " ".join(f"{x:.3f}" for x in r["med"]) + " | model at gamma-hat x k: " +
              " ".join(f"{x:.3f}" for x in H.models()[f][0][int(np.argmin(np.abs(wbp.GRID - r['g'])))] * r["kap"]))

    # ---- [3] k_common and the fixed-k refits
    P("\n[3] the fit's normalisation fixed: k = 1 and k_common (joint minimum of chi2_250 + chi2_shell, separate gammas)")
    R["k_common"] = {}
    for f in E.FOOTS:
        tot = SURF[("250", f)].min(axis=0) + SURF[("shell", f)].min(axis=0)
        kc = float(E.KGRID[int(np.argmin(tot))])
        R["k_common"][f] = kc
        for s in E.SAMPLES:
            r = FIT[(s, f)]
            g1 = E.fit_fixed_k(r["med"], r["sig"], H.models()[f], 1.0)
            gc = E.fit_fixed_k(r["med"], r["sig"], H.models()[f], kc)
            R["samples"][s][f]["gk"] = {"1": g1, "kc": gc}
            P(f"  {f:9s} k_common {kc:.4f}; {s:5s}: E-free {r['g']:.4f} | k = 1: {g1[0]:.4f} +- {g1[1]:.4f} | k = {kc:.4f}: "
              f"{gc[0]:.4f} +- {gc[1]:.4f}")

    # ---- [3b] information: the all-bins chi2 of the criteria as first written (D-EST1-01), K2, bootstrap-seed spread
    P("\n[3b] information: E-k with the all-bins chi2 (criteria as first written; K1 failed for it, D-EST1-01)")
    for f in E.FOOTS:
        for s in E.SAMPLES:
            r = FIT[(s, f)]
            S2 = E.surface_allbins(r["med"], r["sig"], H.models()[f])
            out = {}
            for nm, k in (("1", 1.0), ("kc", R["k_common"][f])):
                c2 = S2[:, int(np.argmin(np.abs(E.KGRID - k)))]
                out[nm] = float(wbp.GRID[int(np.argmin(c2))])
            R["samples"][s][f]["gk_allbins"] = out
            P(f"  {f:9s} {s:5s}: all-bins k = 1: {out['1']:.4f}; k = {R['k_common'][f]:.4f}: {out['kc']:.4f}")
    BF = json.load(open(os.path.join(E.ROOT, "closure_2026_12_03/DR4BF1_bright_versus_faint_pairs/bf1_result.json")))
    P("  K2 (E-free against DR4BF1's full-sample fits, one grid step) and the bootstrap-seed spread (8 seeds, information):")
    for s in E.SAMPLES:
        for f in E.FOOTS:
            bf = BF["groups"][f"{s}:full"][f]["gamma"]
            ok = abs(R["samples"][s][f]["g"] - bf) <= 0.0025 + 1e-9
            gs = [E.fit_all(D[s]["gN"], D[s]["vt"], f, np.random.default_rng(E.DATA_SEED + 1 + j))["g"] for j in range(8)]
            R["samples"][s][f]["K2"] = dict(bf1=bf, ok=bool(ok), seed_spread=gs)
            P(f"    {s:5s} {f:9s}: this lane {R['samples'][s][f]['g']:.4f}, DR4BF1 {bf:.4f} -> K2 {'PASS' if ok else 'FAIL'}; other seeds "
              f"{min(gs):.4f}-{max(gs):.4f} (mean {np.mean(gs):.4f})")

    # ---- [4] raw r_b
    P("\n[4] raw r_b per DP8 bin (2-3 ... 20-30 kAU)")
    for s in E.SAMPLES:
        rb, sg, nn = E.rb_bins(D[s]["sk"], D[s]["vt"])
        R["samples"][s]["rb"] = dict(rb=rb.tolist(), sig=sg.tolist(), n=nn.tolist())
        P(f"  {s:5s}: " + " ".join(f"{x:+.4f}" for x in rb) + " | n " + " ".join(str(x) for x in nn))

    # ---- [5] data influence operations
    P("\n[5] data: leave-one-group-out, up-weight, 1 % velocity scale per group (raw values; references come from the mocks)")
    for s in E.SAMPLES:
        d = D[s]; M, fam = d["M"], d["fam"]
        base = {f: E.fit_all(d["gN"], d["vt"], f, rng(), want_ref=True) for f in E.FOOTS}
        rb0 = E.rb_bins(d["sk"], d["vt"])
        G = {}
        for F in ("S", "Ycanonical", "Yalt", "M", "B"):
            foots = ["canonical"] if F == "Ycanonical" else (["alt"] if F == "Yalt" else list(E.FOOTS))
            for g in fam[F]:
                m = M[g]
                row = {}
                for op in ("loo", "up", "s1"):
                    if op == "loo":
                        a = (d["sk"][~m], d["vt"][~m], d["gN"][~m])
                    elif op == "up":
                        a = (np.r_[d["sk"], d["sk"][m]], np.r_[d["vt"], d["vt"][m]], np.r_[d["gN"], d["gN"][m]])
                    else:
                        a = (d["sk"], np.where(m, d["vt"] * 1.01, d["vt"]), d["gN"])
                    rr = {"g": {}, "ref": {}}
                    for f in foots:
                        x = E.fit_all(a[2], a[1], f, rng(), want_ref=True)
                        rr["g"][f] = x["g"]; rr["ref"][f] = x["ref"]
                    if F != "Yalt":
                        rb, sg, nn = E.rb_bins(a[0], a[1])
                        rr["rb"] = rb.tolist(); rr["sig"] = sg.tolist()
                    row[op] = rr
                G[g] = row
                P(f"  {s:5s} {g:9s} n {int(m.sum()):5d}: " + " ".join(
                    f"{f[:3]} LOO {row['loo']['g'][f]:.4f} UP {row['up']['g'][f]:.4f} 1% d(refined) {row['s1']['ref'][f] - base[f]['ref']:+.4f}"
                    for f in foots))
        R["samples"][s]["groups"] = G
        R["samples"][s]["base_refined"] = {f: base[f]["ref"] for f in E.FOOTS}
        R["samples"][s]["rb0"] = dict(rb=rb0[0].tolist(), sig=rb0[1].tolist())

    # ---- [6] CSV copies for the CLI second path (scratch only)
    cols = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg")
    for s in E.SAMPLES:
        p = os.path.join(SCR, f"cli_{s}.csv")
        with open(p, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(cols)
            c, v = D[s]["c"], D[s]["v"]
            for j in range(len(v)):
                w.writerow([repr(float(v[j] if k == "v_perp_kms" else c[k][j])) for k in cols])
    P("\n[6] CSV copies for the CLI written to session scratch (not in git).")
    json.dump(R, open(os.path.join(E.HERE, "est1_data_A.json"), "w"), indent=1, default=float)
    open(os.path.join(E.HERE, "est1_data_A.out"), "w").write("\n".join(L) + "\n")
    P("Done. " + E.HDR)


if __name__ == "__main__":
    main()

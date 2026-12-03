#!/usr/bin/env python3
"""DR4SC1 data side (FROZEN_CRITERIA.md sections 1, 2, 4, 6): the four estimators on the real union's U, D and G subsets,
identity checks K0, composition cells and weights, and the frozen pipeline's command line on copies of two subsets (second path).
POST HOC, information only; changes no registered word.
  caffeinate -i nice -n 17 python3 -I -B sc1_data.py <scratch_dir> [--cli]
Writes sc1_data_fits.json and sc1_data.out in this folder (scratch paths never written into them).
kappa = 1/2 FITTED (the fit's normalisation is a different quantity); footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import csv, json, re, subprocess
import numpy as np
import sc1_common as C

H, U, wbp = C.H, C.U, C.wbp
L = []
FIT_RE = re.compile(r"^\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)")
CLI_COLS = ("sep_kAU", "v_perp_kms", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "pa_deg", "source_id1", "source_id2", "R_chance")
CLI_SUBSETS = ("D_125_190", "G_1")


def P(s=""):
    print(s, flush=True); L.append(s)


def main():
    scr = sys.argv[1]; do_cli = "--cli" in sys.argv
    out_json = os.path.join(C.HERE, "sc1_data_fits.json")
    cs, stars, u, M0, fam = C.load_all()
    n = len(u["d_pc"])
    M = C.mask_list(M0, fam, n)
    names = [k for k in M if k == "U" or k[0] in "DG"]
    vs = {s: U.load_vel(s, cs[s]) for s in C.SAMPLES}
    v = np.concatenate([vs[s] for s in C.SAMPLES])
    Mt = (u["M1_msun"] + u["M2_msun"]) * H.MSUN; sm = u["sep_kAU"] * H.KAU
    gN = H.G * Mt / sm ** 2; vt = v * 1e3 / np.sqrt(H.G * Mt / sm)
    cell, edges, x = C.cells(u, cs, stars)
    P("DR4SC1 data side (POST HOC, information only; changes no registered word). " + C.HDR)
    P(f"union {n:,d} pairs; cells = union terciles of Mtot {edges['Mtot']}, sep_kAU {edges['sep']}, vSNR {edges['vsnr']}")
    R = {"edges": edges, "subsets": {}, "K0": {}}
    W = {}
    P("\n[weights] subset | N | effective N after re-weighting | union fraction in cells empty in the subset | max weight")
    for sn in names:
        if sn == "U":
            continue
        w, lost = C.weights(cell, M[sn]); W[sn] = w
        ww = w[M[sn]]
        neff = float(ww.sum() ** 2 / (ww ** 2).sum())
        R["subsets"].setdefault(sn, {})["weights"] = dict(n=int(M[sn].sum()), neff=neff, lost=lost, wmax=float(ww.max()))
        P(f"  {sn:10s} {int(M[sn].sum()):5d}  {neff:8.0f}  {lost:.3f}  {ww.max():.2f}")
    P("\n[composition] subset means: Mtot, sep_kAU, vSNR (median)")
    for sn in names:
        m = M[sn]
        P(f"  {sn:10s} Mtot {np.mean(x['Mtot'][m]):.3f}  sep {np.mean(x['sep'][m]):.2f}  vSNR median {np.median(x['vsnr'][m]):.2f}")

    # ---- fits: fresh default_rng(20261203) per subset, footing and estimator family (as DR4UG1's data fits)
    fits = {}
    for f in C.FOOTS:
        uf = C.fit_set(gN, vt, f, M["U"], C.DATA_SEED, want=("F",))
        k0 = uf["F"][2]
        fits.setdefault("U", {})[f] = uf
        for sn in names:
            if sn == "U":
                continue
            fits.setdefault(sn, {})[f] = C.fit_set(gN, vt, f, M[sn], C.DATA_SEED, k0=k0, w=W[sn])
    R["fits"] = fits

    # ---- K0 identities
    ug = json.load(open(os.path.join(C.ROOT, "closure_2026_12_03/DR4UG1_combined_gamma_empirical_error/ug1_result.json")))["subsets"]
    ok_a = all(abs(fits[sn][f]["F"][0] - ug[sn][f]["gamma"]) < 1e-9 and abs(fits[sn][f]["F"][1] - ug[sn][f]["sigma_fit"]) < 1e-9
               for sn in names for f in C.FOOTS)
    ok_b = True
    for f in C.FOOTS:
        g, s, k, nb = H.gamma_fit(gN, vt, f, np.random.default_rng(C.DATA_SEED), M["U"])
        ok_b &= (g == fits["U"][f]["F"][0] and s == fits["U"][f]["F"][1] and k == fits["U"][f]["F"][2])
    ok_c = True
    for f in C.FOOTS:
        r1 = C.fit_set(gN, vt, f, M["U"], C.DATA_SEED, k0=1.0, w=np.ones(n))
        ok_c &= (r1["W"][0] == r1["F"][0] and r1["W"][1] == r1["F"][1])
        logy = np.log10(gN / H.FOOT[f])
        a = C.bin_medians_w(logy, vt, None, 200, np.random.default_rng(5))
        b = C.bin_medians_w(logy, vt, np.ones(n), 200, np.random.default_rng(5))
        ok_c &= bool(np.allclose(a[0], b[0], rtol=0, atol=1e-12, equal_nan=True) and np.allclose(a[1], b[1], rtol=0, atol=1e-12, equal_nan=True))
    R["K0"] = dict(F_equals_DR4UG1=bool(ok_a), copy_equals_frozen_fit=bool(ok_b), unit_weights_equal_frozen=bool(ok_c))
    P(f"\n[K0] frozen data fits equal DR4UG1's per-subset gamma-hat and sigma_fit: {'PASS' if ok_a else 'FAIL'}; this lane's fit_gamma copy "
      f"equals DR4CS1's harness on U: {'PASS' if ok_b else 'FAIL'}; unit weights reproduce the frozen medians and fit: {'PASS' if ok_c else 'FAIL'}")

    P("\n[fits] subset | footing | F gamma +- sigma_fit (normalisation, fallback) | K (normalisation fixed) | W (re-weighted) | KW")
    for sn in names:
        for f in C.FOOTS:
            r = fits[sn][f]
            s = f"  {sn:10s} {f:9s} F {r['F'][0]:.4f} +- {r['F'][1]:.4f} (k_fit {r['F'][2]:.4f}, fb {r['F'][3]})"
            if "K" in r:
                s += f" | K {r['K'][0]:.4f} +- {r['K'][1]:.4f} | W {r['W'][0]:.4f} +- {r['W'][1]:.4f} (k_fit {r['W'][2]:.4f}) | KW {r['KW'][0]:.4f} +- {r['KW'][1]:.4f}"
            P(s)

    # ---- second path: the frozen CLI on copies (after the mocks have finished: max 3 worker processes)
    if do_cli:
        d = os.path.join(scr, "cli"); os.makedirs(d, exist_ok=True)
        ucat = {k: u[k] for k in ("sep_kAU", "d_pc", "l_gal", "b_gal", "M1_msun", "M2_msun")}
        ucat["v_perp_kms"] = v
        for k in ("pa_deg", "source_id1", "source_id2", "R_chance"):
            ucat[k] = np.concatenate([cs[s][k] for s in C.SAMPLES])
        cli = {}
        procs = {}
        for sn in CLI_SUBSETS:
            p = os.path.join(d, f"{sn}.csv")
            with open(p, "w", newline="") as fh:
                wr = csv.writer(fh); wr.writerow(CLI_COLS)
                for j in np.flatnonzero(M[sn]):
                    wr.writerow([int(ucat[k][j]) if k.startswith("source") else repr(float(ucat[k][j])) for k in CLI_COLS])
            lp = os.path.join(d, f"{sn}.log")
            procs[sn] = (subprocess.Popen([sys.executable, "-I", "-B", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py", "--catalog", p],
                                          cwd=C.ROOT, stdout=open(lp, "w"), stderr=subprocess.STDOUT,
                                          env=dict(os.environ, OMP_NUM_THREADS="1")), lp)
        for sn, (pr, lp) in procs.items():
            pr.wait()
            r = {}
            for line in open(lp):
                m = FIT_RE.match(line)
                if m:
                    r.setdefault("canonical" if m.group(1) == "canonical" else "alt", [float(m.group(2)), float(m.group(3))])
            cli[sn] = r
        sp = {}
        P("\n[second path] frozen pipeline CLI (--catalog) on copies of two data subsets")
        allok = True
        for sn in CLI_SUBSETS:
            for f in C.FOOTS:
                if f not in cli[sn]:
                    P(f"  {sn} {f}: CLI fit line missing -> FAIL"); allok = False; continue
                g, s = cli[sn][f]; gf, sf = fits[sn][f]["F"][:2]
                ok = abs(g - gf) <= sf / 2
                allok &= ok
                sp[f"{sn}_{f}"] = dict(cli=[g, s], fast=[gf, sf], ok=bool(ok))
                P(f"  {sn:10s} {f:9s} CLI {g:.4f} +- {s:.4f} vs fast {gf:.4f} +- {sf:.4f}; |diff| {abs(g - gf):.4f} <= sigma_fit/2 {sf / 2:.4f} -> {'PASS' if ok else 'FAIL'}")
        sp["PASS"] = bool(allok)
        R["second_path"] = sp
        P(f"  second path {'PASS' if allok else 'FAIL'}")
    elif os.path.exists(out_json):
        old = json.load(open(out_json))
        if "second_path" in old:
            R["second_path"] = old["second_path"]
    json.dump(R, open(out_json, "w"), indent=1, default=float)
    tag = "sc1_data_cli.out" if do_cli else "sc1_data.out"
    open(os.path.join(C.HERE, tag), "w").write("\n".join(L) + "\n")
    P("Done. " + C.HDR)


if __name__ == "__main__":
    main()

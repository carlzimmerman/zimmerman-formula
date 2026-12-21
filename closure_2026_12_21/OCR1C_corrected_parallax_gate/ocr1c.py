#!/usr/bin/env python3
"""OCR1C: OCR1's Cepheid distance gate and disc curve with Gaia's DR4 parallax correction (FROZEN_CRITERIA.md, 83ce5ecb25).

  python3 -B ocr1c.py gate  CEP.csv BIAS.csv            KA, D1c, fixed selection, brackets, mutations M1-M3
  python3 -B ocr1c.py curve CEP.csv BIAS.csv frozen|clean5|clean3|clean8|nofar
  nofar (post hoc, no parallax used): drop only stars beyond 100 kpc before the [Fe/H]-gradient step (Andromeda, Triangulum)
ocr1.py is imported unedited. Ids are joined as strings. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import csv, importlib.util, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OC = os.path.join(ROOT, "closure_2026_12_02", "OCR1_outer_curve_cepheids_rrlyrae")
sp = importlib.util.spec_from_file_location("ocr1", os.path.join(OC, "ocr1.py")); O = importlib.util.module_from_spec(sp); sp.loader.exec_module(O)
CEP_SHA = "07dccf8bbb169a73d2588ce012c8be2d769369c0352857af888d23567d50f88a"


def load(cep, bias):
    assert O.sha(cep) == CEP_SHA, "REFUSED: not OCR1's DR4 Cepheid file"
    O.say(f"  input {os.path.basename(cep)} sha256 {O.sha(cep)[:16]}...; {os.path.basename(bias)} sha256 {O.sha(bias)}")
    C = O.read_csv(cep); ids = [r["source_id"] for r in csv.DictReader(open(cep))]
    Z = {r["source_id"]: (float(r["tentative_parallax_bias"]) if r["tentative_parallax_bias"] else np.nan) for r in csv.DictReader(open(bias))}
    z = np.array([Z.get(i, np.nan) for i in ids])
    O.say(f"  ids matched as strings: {sum(i in Z for i in ids)} of {len(ids)}; finite bias {int(np.isfinite(z).sum())}; median Z {np.nanmedian(z) * 1e3:+.2f} microarcsec "
          f"(16/84 % {np.nanpercentile(z, 16) * 1e3:+.2f} / {np.nanpercentile(z, 84) * 1e3:+.2f})")
    return C, z


def gate_arrays(C, feh="gradient", zp=0.0):
    """the stars OCR1's cep_sample hands to gate_D1: same cuts, plus their row numbers."""
    sel = (C["type"] == "DCEP") & np.isin(C["mode"], ["FUNDAMENTAL", "FIRST_OVERTONE"]) & np.isfinite(C["g"]) & np.isfinite(C["bp"]) & np.isfinite(C["rp"])
    sel &= np.where(C["mode"] == "FIRST_OVERTONE", np.isfinite(C["p1o"]), np.isfinite(C["pf"])); i = np.where(sel)[0]
    D = {k: v[i] for k, v in C.items()}; d, PF = O.cep_distance(D, feh, zp)
    ok = (PF >= 1) & (PF <= 60)
    if feh == "gaia":
        ok &= np.isfinite(D["feh_gaia_err"]) & (D["feh_gaia_err"] < 0.3)
    return i[ok], d[ok]


def gate(C, z, name, feh="gradient", zp=0.0, dscale=1.0):
    i, d = gate_arrays(C, feh, zp)
    return O.gate_D1(C["parallax"][i] - z[i], C["parallax_error"][i], C["ruwe"][i], d * dscale, name)


def run_gate(cep, bias):
    C, z = load(cep, bias); zero = np.zeros(len(z)); R = {}
    O.say("\n[KA] Z = 0 (OCR1 as frozen; must give 0.7845 over 991)"); R["KA"] = gate(C, zero, "Cepheids RAW")
    i, d = gate_arrays(C); g = (C["parallax"][i] / C["parallax_error"][i] > 10) & (C["ruwe"][i] < 1.4) & np.isfinite(d)
    fr = float(np.isfinite(z[i][g]).mean()); O.say(f"  gate stars with a finite bias: {fr:.4f} (needs >= 0.95)"); R["finite"] = fr
    O.say("\n[D1c] corrected parallax"); R["D1c"] = gate(C, z, "Cepheids L26-corrected")
    h = g & np.isfinite(z[i]); q = (C["parallax"][i] - z[i])[h] * d[h]; m = float(np.median(q))
    rng = np.random.default_rng(61205); bs = np.std([np.median(rng.choice(q, len(q))) for _ in range(1000)])
    R["fixed"] = m; O.say(f"  same stars as the raw gate selects: N {int(h.sum())}, median {m:.4f} +- {bs:.4f} (bootstrap) -> {'PASS' if 0.93 <= m <= 1.07 else 'FAIL'}")
    lo, hi = np.percentile(q, [16, 84]); O.say(f"  spread of parallax x d on those stars: 16/84 % {lo:.3f} / {hi:.3f}; below 0.5: {(q < 0.5).mean():.3f}; above 1.5: {(q > 1.5).mean():.3f}")
    O.say("\n[brackets]")
    for nm, kw in (("no metallicity term", dict(feh="zero")), ("Gaia metallicity", dict(feh="gaia")), ("zero point +0.05 mag", dict(zp=0.05)), ("zero point -0.05 mag", dict(zp=-0.05))):
        R[nm] = gate(C, z, nm, **kw)
    O.say("\n[mutations]")
    R["M1"] = gate(C, -z, "M1 wrong sign"); R["M2"] = gate(C, z, "M2 distances x 1.15", dscale=1.15)
    zp = z.copy(); f = np.where(np.isfinite(z))[0]; zp[f] = z[np.random.default_rng(61204).permutation(f)]; R["M3"] = gate(C, zp, "M3 permuted correction (limit, not a bite)")
    frag = any(R[k][0] != R["D1c"][0] for k in ("no metallicity term", "Gaia metallicity", "zero point +0.05 mag", "zero point -0.05 mag")) or ((0.93 <= m <= 1.07) != (R["D1c"][0] == "PASS"))
    word = "NOT EVALUABLE" if fr < 0.95 else f"OCR1C-GATE-{R['D1c'][0]}" + (" (FRAGILE)" if frag else "")
    O.say(f"\n  M1 {'BITES' if R['M1'][0] == 'FAIL' else 'DOES NOT BITE'}; M2 {'BITES' if R['M2'][0] == 'FAIL' else 'DOES NOT BITE'}")
    O.say(f"  as frozen on 2026-12-02: NO VERDICT (DISTANCE SCALE), unchanged. WORD: {word}"); R["word"] = word
    out(R, "ocr1c_gate")


def run_curve(cep, bias, mode):
    C, z = load(cep, bias)
    if mode == "nofar":
        i, d = gate_arrays(C); j, d0 = gate_arrays(C, "zero"); assert (i == j).all(); far = d0 > 100
        O.say(f"  NOFAR: {int(far.sum())} stars beyond 100 kpc without the metallicity term removed; the gradient term had put {int((far & (d < 30)).sum())} of them inside 30 kpc")
        keep = np.ones(len(z), bool); keep[i[far]] = False; C = {k: v[keep] for k, v in C.items()}
    elif mode != "frozen":
        t = float(mode[5:]); i, d = gate_arrays(C); w = C["parallax"][i] - z[i]
        pull = np.abs(w - 1 / d) / np.sqrt(C["parallax_error"][i] ** 2 + (0.06 / d) ** 2); bad = ~(pull <= t)
        O.say(f"  CLEAN cut at {t:g} sigma: drops {int(bad.sum())} of {len(i)} period-selected Cepheids (non-finite {int((~np.isfinite(pull)).sum())}); "
              f"of them the corrected parallax is smaller than 1/d for {int((w[bad] < 1 / d[bad]).sum())} (photometric distance too small)")
        keep = np.ones(len(z), bool); keep[i[bad]] = False; C = {k: v[keep] for k, v in C.items()}
    pos, obs, _, N, Nrv = O.cep_sample(C, quiet=True); O.say(f"  sample {N} Cepheids ({Nrv} with average_rv)")
    rows = O.disc_curve(pos, obs)
    for x in rows:
        O.say(f"    R {x['lo']:>5}-{x['hi']:<5} median {x['R']:6.2f}  N {x['N']:4d} (rv {x['nrv']:3d}, clipped {x['clipped']})  V {x['V']:7.2f} +- {x['sig']:5.2f}  s {x['s']:5.1f}  vR {x['vR']:+6.1f}  vz {x['vz']:+6.1f}")
    R = {"mode": mode, "rows": rows, "N": N}
    if mode == "frozen":
        old = json.load(open(os.path.join(OC, "ocr1_dr4_prexm_results.json")))["dc_rows"]
        dv = max(abs(a["V"] - b["V"]) for a, b in zip(rows, old)); same = len(rows) == len(old) and dv < 1e-6
        O.say(f"  KA: reproduces the 2026-12-02 rows: {same} (max |dV| {dv:.1e} km/s, {len(rows)} bins)"); R["KA"] = same
    good = O.dc_ok(rows); O.say(f"  bins at the dispersion bound, left out: {len(rows) - len(good)}")
    A = O.mfile(f"OCR1C {mode} (DR4)", "DR4", [x["R"] for x in good], [x["V"] for x in good], [x["sig"] for x in good], 0.03)
    json.dump(A, open(os.path.join(HERE, f"ocr1c_{mode}_file.json"), "w"), indent=1)
    SC = O.load_scorers(); L = O.labels(SC, A); O.show_labels(mode, A, L, SC)
    R["labels"] = {f: {s: L[f][s] for s in ("MWB1", "LFL1")} for f in L}
    d = L["canonical"]["MWB1_detail"]["curve"]; e = L["alt"]["MWB1_detail"]["curve"]; R["slopes"] = {k: d[k] for k in d if k.startswith("P2_slope")}
    for f, x in (("canonical", d), ("alt", e)):
        v = x["P2_vector"]; O.say(f"    [{f}] vector: N {v['N']}, chi2 form B {v['chi2_RMv']:.1f} (s {v['s_RMv']:.3f}), fitted NFW {v['chi2_NFW']:.1f}")
    Rm, Vm, Em = [8.0, 10.5, 13.0, 16.0, 19.0], [230.9, 223.0, 231.0, 223.5, 216.5], [1.1, 1.25, 1.2, 1.45, 2.95]
    O.say("  against Monari Table 2 (external priors, linear in R; mostly the same stars, so a method check):")
    for x in good:
        if 8 <= x["R"] <= 19:
            m, s = float(np.interp(x["R"], Rm, Vm)), float(np.interp(x["R"], Rm, Em)); O.say(f"    R {x['R']:5.2f}: OCR1C {x['V']:6.1f} +- {x['sig']:4.1f}; Monari {m:6.1f} +- {s:3.1f}; difference {x['V'] - m:+5.1f}")
    out(R, f"ocr1c_{mode}")


def out(R, name):
    json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(O.LOG) + "\n")


if __name__ == "__main__":
    O.say("OCR1C. Information; fills no registered row. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
    run_gate(*sys.argv[2:4]) if sys.argv[1] == "gate" else run_curve(*sys.argv[2:5])

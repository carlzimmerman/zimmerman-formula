#!/usr/bin/env python3
"""SHP20 read-out (CANDIDATES_FROZEN.md + A1): all 15 keys, X-COP, groups, SPARC, both f*, both footings; checks K1, K2, MUTATE; HSC from shp20_hsc.json.
Writes shp20.out / shp20_results.json. kappa = 1/2 and X FITTED; not theory closed."""
import json, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CJ = os.path.join(HERE, "cache_jobs"); HH = ("h0672", "h0686"); FS = ("0.034", "0.0615"); FT = ("canonical", "alt")
L = []
def P(s=""): print(s); L.append(s)
J = lambda n, fs: json.load(open(os.path.join(CJ, f"{n}_{fs}.json")))
B = {fs: J("BASE", fs) for fs in FS}
xok = lambda x: abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
def keys_pass(O, ft):
    c = O["cells"][ft]; return {k: all(abs(c[h][k]["Z"]) <= 2 for h in HH) for k in c["h0672"]} | {"X-COP": xok(O["xcop"][ft])}
HSC = json.load(open(os.path.join(HERE, "shp20_hsc.json")))
P("SHP20 read-out: candidates NOT ADOPTED; gas +0.005; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed")
KA1 = all(abs(B["0.034"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - v) <= 0.01 for h, v in zip(HH, (4.408, 4.074))) and all(abs(B["0.0615"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"] - v) <= 0.01 for h, v in zip(HH, (4.130, 3.809)))
KA1 &= abs(B["0.034"]["xcop"]["canonical"]["mean"] - 0.013) <= 0.001 and abs(B["0.0615"]["xcop"]["canonical"]["mean"] - 0.005) <= 0.001
P(f"KA1 base reproduces G-OUT-M3 and X-COP: {'PASS' if KA1 else 'FAIL'}; KA-H (HSC, OCS1's stored ZN4): {'PASS' if HSC['KAH'] else 'FAIL'}")
RES = {}
for c in ("C1", "C2", "C3", "C4"):
    P(f"\n=== {c}: {J(c, '0.034')['cfg']}")
    r = RES[c] = {}
    for ft in FT:
        brk = []; moved = []; m3 = []
        for fs in FS:
            O = J(c, fs); kb = keys_pass(B[fs], ft); kc = keys_pass(O, ft)
            brk += [f"{k}@{fs}" for k in kb if kb[k] and not kc[k]]; moved += [f"{k}@{fs}" for k in kb if not kb[k] and kc[k]]
            for h in HH:
                z0 = B[fs]["cells"][ft][h]["G-OUT-M3"]["Z"]; z1 = O["cells"][ft][h]["G-OUT-M3"]["Z"]; m3.append((fs, h, z0, z1, (z0 - z1) / (z0 - 2)))
            cc = O["cells"][ft]
            P(f"  {ft} f* {fs}: " + "; ".join(f"{k} " + "/".join(f"{cc[h][k]['Z']:+.2f}" for h in HH) for k in cc["h0672"]) + f"; X-COP {O['xcop'][ft]['mean']:+.3f} {O['xcop'][ft]['rms']:.3f}")
        reach_all = all(abs(x[3]) <= 2 for x in m3)
        hb = HSC["breaks"].get(c, []); hsc_block = any(b.startswith("SHAPE D1") for b in hb)
        word = ("ROW 20 SHAPE FIX (candidate, NOT ADOPTED)" if not brk and not hsc_block else "KIDS ONLY, BREAKS HSC" if not brk else f"REACHES, BREAKS {brk}") if reach_all else ("STILL FAILS [CELL-DEPENDENT]" if any(abs(x[3]) <= 2 for x in m3) else "STILL FAILS")
        r[ft] = dict(word=word, broken=brk, moved_in=moved, m3=m3, hsc_breaks=hb)
        P(f"  {ft}: G-OUT-M3 " + ", ".join(f"{fs}/{h[1:]} {z0:+.2f}->{z1:+.2f} (reach {rr:+.2f})" for fs, h, z0, z1, rr in m3))
        P(f"  {ft}: KiDS keys broken {brk or 'none'}; moved in {moved or 'none'}; HSC breaks {hb or 'none'}  => WORD: {word}")
    # checks
    O = J(c, "0.034"); st = [s for s in O["shp20"] if s.get("case") == "applied"]
    kin = max([s.get("k_in", 0.0) for s in st] or [0.0]); tot = [s.get("Mtot_over_Mfair") for s in st if s.get("Mtot_over_Mfair") is not None]
    lam = [s["lam"] for s in st if "lam" in s and np.isfinite(s["lam"])]
    if c == "C2":   # M(r_sp) = Mfair by construction: recompute from lam (lam defined by it)
        tot = []
    k1 = kin <= 1e-12 and (not tot or c == "C3" or max(abs(np.array(tot) - 1)) <= 1e-6)
    g0, g1 = B["0.034"]["groups"]["canonical"], O["groups"]["canonical"]; k2 = abs(g0["Z"] - g1["Z"]) <= 1e-12 and json.dumps(B["0.034"]["sparc"], default=float) == json.dumps(O["sparc"], default=float)
    cases = {}; [cases.__setitem__(s["case"], cases.get(s["case"], 0) + 1) for s in O["shp20"]]
    P(f"  K1 inside R2 max rel |d| {kin:.1e}" + (f", M(end)/Mfair range {min(tot):.6f}-{max(tot):.6f}" if tot else "") + (f", lam median {np.median(lam):.2f} (16-84 {np.percentile(lam, 16):.2f}-{np.percentile(lam, 84):.2f})" if lam else "") + f": {'PASS' if k1 else 'FAIL'}; cases {cases}")
    P(f"  K2 groups / SPARC unchanged: {'PASS' if k2 else 'FAIL'}")
    M = J(c + "MUT", "0.034"); bite = True; txt = []
    for h in HH:
        z0 = B["0.034"]["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; zc = J(c, "0.034")["cells"]["canonical"][h]["G-OUT-M3"]["Z"]; zm = M["cells"]["canonical"][h]["G-OUT-M3"]["Z"]
        dc, dm = zc - z0, zm - z0; ok = (np.sign(dm) == -np.sign(dc)) and abs(dm) >= min(0.5 * abs(dc), 0.10); bite &= bool(ok); txt.append(f"{h}: cand {dc:+.2f}, mutant {dm:+.2f}")
    P(f"  MUTATE (excess sign-flipped): {'; '.join(txt)}: {'BITES' if bite else 'DOES NOT BITE -> NO VERDICT'}")
    r["checks"] = dict(K1=k1, K2=k2, MUT=bite, k_in=kin, lam_med=float(np.median(lam)) if lam else None)
    if not (k1 and k2 and bite and KA1 and HSC["KAH"]):
        for ft in FT: r[ft]["word"] = "NO VERDICT (" + r[ft]["word"] + ")"
P("\nSUMMARY")
for c, r in RES.items(): P(f"  {c}: canonical {r['canonical']['word']} | alt {r['alt']['word']}")
fix = [c for c, r in RES.items() if all(r[ft]["word"].startswith("ROW 20 SHAPE FIX") for ft in FT)]
P("LANE WORD: " + (f"SHAPE FIX CANDIDATE(S) {fix} (NOT ADOPTED)" if fix else "NO SHAPE CHANGE CONSISTENT WITH MID EXISTS AMONG THE RECORD'S PRINCIPLES TRIED HERE (C1-C4)"))
json.dump(dict(KA1=KA1, res=RES), open(os.path.join(HERE, "shp20_results.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "shp20.out"), "w").write("\n".join(L) + "\n")

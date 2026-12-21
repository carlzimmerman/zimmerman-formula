#!/usr/bin/env python3
"""CEH1: why the DR4 Cepheids run high beyond 12 kpc (FROZEN_CRITERIA.md, 7be067316e).
  python3 -B ceh1.py CEP.csv BIAS.csv GIANTS.npz        (CEH1_MUTATE=1, 2, 3 or KA3: separate outputs)
ocr1.py, ocr1c.py and mwd1_run.py are imported unedited. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing.
"""
import importlib.util, json, math, os, sys, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); MUT = os.environ.get("CEH1_MUTATE", "")
def imp(n, p):
    s = importlib.util.spec_from_file_location(n, os.path.join(ROOT, p)); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
X = imp("ocr1c", "closure_2026_12_21/OCR1C_corrected_parallax_gate/ocr1c.py"); O = X.O; M = imp("mwd1_run", "closure_2026_12_03/MWD1_milky_way_decision_design/run/mwd1_run.py")
MW = imp("mwb1_score", "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"); S = MW.Sealed(MW.load_sealed())
LOG, OUT, BAD = [], {}, []
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
NB = 200; rng = np.random.default_rng(61210); t0 = time.time()
say("CEH1. Information; adopts nothing. kappa = 1/2, 5.41, L* FITTED; footings never pooled." + (f"  MUTATE={MUT}" if MUT else ""))
C, z = X.load(*sys.argv[1:3])

# ---------------------------------------------------------------- Cepheid table (OCR1's cuts), distances scaled by k = 1/b
def cep_table(k=1.0, zp=0.0, clean=True, far=True):
    i, d = X.gate_arrays(C, zp=zp); _, d0 = X.gate_arrays(C, "zero", zp); w = C["parallax"][i] - z[i]; near = (d0 < 100) | (not far)      # far=True drops stars beyond 100 kpc (AMENDMENT A1)
    if clean: near &= np.abs(w - 1 / d) / np.sqrt(C["parallax_error"][i] ** 2 + (0.06 / d) ** 2) <= 5
    i, d, w = i[near], d[near] * k, w[near]; D = {q: v[i] for q, v in C.items()}; n, ea, no = O.basis(D["ra"], D["dec"]); pos = O.P0 + d[:, None] * n; R = np.hypot(pos[:, 0], pos[:, 1])
    kp = (D["ruwe"] < 1.4) & np.isfinite(D["pmra"] + D["pmdec"] + D["pmra_error"] + D["pmdec_error"]) & (d < 30) & ~O.masked(D["ra"], D["dec"], O.MASKS_CEP) & (abs(pos[:, 2]) < 3) & (R >= 4) & (R < 35)
    kp &= d * np.cos(np.radians(D["l"])) * np.cos(np.radians(D["b"])) < O.R0; q = np.where(kp)[0]
    rv = np.where(np.isfinite(D["avg_rv"][q]) & (D["avg_rv_err"][q] < 5), D["avg_rv"][q], np.nan); pma, pmd = D["pmra"][q].copy(), D["pmdec"][q].copy()
    if MUT == "1":                       # +10 km/s along rotation, in every observable
        ph, _ = O.phihat(pos[q]); e = 10 * ph; pma += np.sum(e * ea[q], 1) / (O.K474 * d[q]); pmd += np.sum(e * no[q], 1) / (O.K474 * d[q]); rv = rv + np.sum(e * n[q], 1)
    obs = O.disc_obs(n[q], ea[q], no[q], d[q], pma, pmd, D["pmra_error"][q], D["pmdec_error"][q], np.nan_to_num(D["pmra_pmdec_corr"][q]), rv, D["avg_rv_err"][q])
    P0 = np.where(np.isfinite(D["pf"][q]), D["pf"][q], D["p1o"][q] / 0.7)
    return dict(pos=pos[q], obs=obs, R=R[q], d=d[q], w=w[q], ew=D["parallax_error"][q], l=D["l"][q], P=P0, rv=np.isfinite(rv), phi=np.degrees(np.arctan2(pos[q][:, 1], -pos[q][:, 0])))
def fitbin(T, idx, clip=True):
    ph, rh = O.phihat(T["pos"]); f = O.disc_bin_fit(T["obs"], ph, rh, idx)
    if clip:
        cut = f["chi"] > O.chi2dist.isf(6.334e-5, f["dof"])
        if cut.any(): idx = f["ids"][~cut]; f = O.disc_bin_fit(T["obs"], ph, rh, idx)
    f["idx"] = f["ids"]; return f
EDG = [(8, 9), (9, 10), (10, 11), (11, 12), (12, 13), (13, 14), (14, 15), (15, 16.5), (16.5, 18)]; OUTB = EDG[4:]; INB = EDG[:3]
def curve(T, sel=None, nb=0, edges=EDG):
    rows = []; sel = np.ones(len(T["R"]), bool) if sel is None else sel
    for a, b in edges:
        ix = np.where((T["R"] >= a) & (T["R"] < b) & sel)[0]
        if len(ix) < 8: rows.append(None); continue
        f = fitbin(T, ix); e = np.nan
        if nb: e = float(np.std([fitbin(T, rng.choice(f["idx"], len(f["idx"])), False)["V"] for _ in range(nb)]))
        rows.append(dict(R=float(np.median(T["R"][f["idx"]])), N=len(f["idx"]), V=float(f["V"]), e=e, s=float(f["s"]), vR=float(f["vR"]), vz=float(f["vz"])))
    return rows
FB = {f: S.curve_at_s("RMv", f) for f in MW.FOOTS}
def fb(f, R, k=2): return float(np.interp(R, S.Rc, FB[f][k]))
def excess(rows, f="canonical"): return float(np.mean([r["V"] - fb(f, r["R"]) for r in rows if r]))

T = cep_table(); base = curve(T, nb=100); ob = base[4:]; E = excess(ob); Ealt = excess(ob, "alt")
old = json.load(open(os.path.join(ROOT, "closure_2026_12_21/OCR1C_corrected_parallax_gate/ocr1c_clean5.json")))["rows"]
if not MUT:
    dv = max(abs(a["V"] - [x["V"] for x in old if x["lo"] == e[0]][0]) for a, e in zip(curve(cep_table(far=False)), EDG)); check(f"KA2 the CLEAN rows of OCR1C reproduced (max {dv:.1e} km/s)", dv < 1e-6)
say("\n== the excess =="); [say(f"  R {r['R']:5.2f} N {r['N']:3d}: V {r['V']:6.1f} +- {r['e']:.1f} (vR {r['vR']:+5.1f}, vz {r['vz']:+4.1f}, s {r['s']:4.1f}); form B s = 1 canonical {fb('canonical', r['R']):.1f}, alt {fb('alt', r['R']):.1f}") for r in base]
say(f"  E (12-18 kpc, s = 1): canonical {E:+.1f} km/s, alt {Ealt:+.1f}; inside 8-11 kpc: canonical {excess(base[:3]):+.1f}, alt {excess(base[:3], 'alt'):+.1f}"); OUT.update(E=E, Ealt=Ealt, base=base)

# ---------------------------------------------------------------- T1
say("\n== T1 are the Cepheid distances wrong out there? ==")
def slope(T, m):
    x, y, s2 = 1 / T["d"][m], T["w"][m], T["ew"][m] ** 2 + 0.012 ** 2; k = np.ones(len(x), bool)
    for _ in range(5): b = np.sum(x[k] * y[k] / s2[k]) / np.sum(x[k] ** 2 / s2[k]); k = np.abs(y - b * x) < 5 * np.sqrt(s2 + (0.06 * x) ** 2)
    return b, 1 / math.sqrt(np.sum(x[k] ** 2 / s2[k])), 0.010 * np.sum(x[k] / s2[k]) / np.sum(x[k] ** 2 / s2[k]), int(k.sum())
Tn = cep_table(1.15 if MUT == "2" else 1.0, clean=False); b_out = None
for a, b in EDG + [(12, 18)]:
    m = (Tn["R"] >= a) & (Tn["R"] < b); q = slope(Tn, m); say(f"  R {a:>4}-{b:<4}: N {q[3]:4d}, b = {q[0]:.3f} +- {q[1]:.3f} (stat) +- {q[2]:.3f} (0.010 mas zero point); median d {np.median(Tn['d'][m]):.1f} kpc"); b_out = q
OUT["b_out"] = b_out; bo = b_out[0]; T1 = {}
if MUT != "2":
    for nm, kw in (("d / b", dict(k=1 / bo)), ("b + zero point", dict(k=1 / (bo + b_out[2]))), ("b - zero point", dict(k=1 / (bo - b_out[2]))), ("+0.05 mag", dict(zp=0.05)), ("-0.05 mag", dict(zp=-0.05))):
        r = curve(cep_table(**kw)); T1[nm] = excess(r[4:]); say(f"  {nm:<15} E becomes {T1[nm]:+.1f} (removes {100 * (1 - T1[nm] / E):.0f} %); bins " + " ".join(f"{x['V']:.0f}" for x in r[4:]))
    OUT["T1"] = T1

# ---------------------------------------------------------------- giants
if MUT != "2":
    Z = np.load(sys.argv[3]); G = {k: Z[k] for k in Z.files}; ref = json.load(open(os.path.join(ROOT, "closure_2026_12_03/MWD1_milky_way_decision_design/run/curve.json")))
    if not MUT:
        p = M.run_pipeline(G, M.CFG, boot=False); n = min(len(p["V"]), len(ref["V"])); dv = float(np.nanmax(np.abs(np.array(p["V"][:n]) - np.array(ref["V"][:n], float)))); say(f"\n  giants in MWD1's frame: {p['n']} disc stars, {len(p['V'])} bins, max |dV| {dv:.4f} km/s"); check("KA1 MWD1's curve reproduced to 0.01 km/s", dv < 0.01 and len(p["V"]) == len(ref["V"]))
    CF = dict(M.CFG, r0=O.R0, zsun=O.ZSUN / 1e3, vsun=tuple(float(v) for v in O.VSUN), wedge=60.0)
    def giants(dfac=1.0):
        cf = dict(CF, dfac=dfac); fr = M.frame(cf["r0"], cf["zsun"], cf["vsun"]); plx, ep = G["plx"] / dfac, G["eplx"] / dfac
        R, phi, zz, vR, vp, vz = M.to_cyl(G["ra"], G["dec"], plx, G["pmra"], G["pmdec"], G["rv"], fr); m, _ = M.cut_masks(G, R, phi, zz, vz, cf); m &= (R < 19) & (R > 7)
        se = {k: G[k][m] for k in ("ra", "dec", "pmra", "pmdec", "epmra", "epmdec", "rho", "rv", "erv")}; se["plx"], se["eplx"] = plx[m], ep[m]
        K = M.mc_cov(se, fr, np.random.default_rng(61211), 50); az = np.degrees(np.angle(np.exp(1j * (phi - math.pi))))[m]
        return dict(R=R[m], az=az, z=zz[m], vR=vR[m], vp=vp[m], vz=vz[m], K=K, l=G["l"][m])
    h = M.run_pipeline(G, dict(CF, wedge=30.0), boot=False)["h"]
    g = giants(); sgn = 1.0
    cl = np.abs(np.median(g["az"][(g["l"] < 180)])) ; sgn = np.sign(np.median(g["az"][g["l"] < 180])) * np.sign(np.median(T["phi"][T["l"] < 180])); say(f"  giants in OCR1's frame: {len(g['R'])} stars, h = {h:.1f} kpc; azimuth sign relative to the Cepheids {sgn:+.0f}")
    def mom(g, ix): return dict(R=g["R"][ix].mean(), vp2=np.mean(g["vp"][ix] ** 2 - g["K"]["Cpp"][ix]), vR2=np.mean(g["vR"][ix] ** 2 - g["K"]["CRR"][ix]), vz2=np.mean(g["vz"][ix] ** 2 - g["K"]["Czz"][ix]))
    def gvc(q, hnu=3.0): return math.sqrt(max(q["vp2"] - q["vR2"] * (1 - q["R"] / hnu - q["R"] / h) - (q["vR2"] - q["vz2"]), 0))
    def cvc(f, R, hnu=3.0): return math.sqrt(f["V"] ** 2 + f["s"] ** 2 * (R / hnu + R / h))
    say("\n== T2 Cepheids and giants in the same patches ==")
    GT = {1.0: g, 0.94: giants(0.94)}
    def cells(g, T, lo=8, hi=18):
        c = {}
        for r in range(lo, hi):
            for a in range(-60, 60, 10):
                i = np.where((T["R"] >= r) & (T["R"] < r + 1) & (T["phi"] >= a) & (T["phi"] < a + 10))[0]; ga = sgn * g["az"]; j = np.where((g["R"] >= r) & (g["R"] < r + 1) & (ga >= a) & (ga < a + 10))[0]
                if len(i) >= 5 and len(j) >= 100: c[(r, a)] = (i, j)
        return c
    TT = T
    if MUT == "KA3":                     # Cepheids replaced by giants of the same cells, given rotation and a drift like theirs: gap must vanish
        cc = cells(g, T); GG = {}
        for key, (i, j) in cc.items(): GG[key] = rng.choice(j, 40 * len(i))
    def gap(g, T, hnu=3.0, boot=False, zone=(12, 18), detail=False):
        num = den = 0.0; det = []; vr = np.zeros(4)
        for key, (i, j) in cells(g, T).items():
            if not zone[0] <= key[0] < zone[1]: continue
            if boot: i, j = rng.choice(i, len(i)), rng.choice(j, len(j))
            q = mom(g, j); vg = gvc(q, hnu)
            if MUT == "KA3": k = GG[key] if not boot else rng.choice(GG[key], len(GG[key])); qq = mom(g, k); vc, f = gvc(qq, hnu), dict(vR=g["vR"][k].mean(), vz=g["vz"][k].mean())
            else: f = fitbin(T, i, not boot); vc = cvc(f, float(np.mean(T["R"][i])), hnu)
            n = len(i); num += n * (vc - vg); den += n; vr += n * np.array([f["vR"], g["vR"][j].mean(), f["vz"], g["vz"][j].mean()]); det.append((key, n, len(j), vc, vg, f["vR"], g["vR"][j].mean()))
        return (num / den, vr / den, det) if detail else num / den
    Gp, vr, det = gap(g, T, detail=True); bs = [gap(g, T, boot=True) for _ in range(NB)]; st = float(np.std(bs)); hn = [gap(g, T, 2.0), gap(g, T, 4.0)]; gd = gap(GT[0.94], T); sy = math.hypot(0.5 * abs(hn[0] - hn[1]), 0.5 * abs(gd - Gp)); sg = math.hypot(st, sy)
    say(f"  OUT: {len(det)} cells, {sum(x[1] for x in det)} Cepheids, {sum(x[2] for x in det)} giants. G = {Gp:+.1f} +- {st:.1f} (stat) +- {sy:.1f} (syst) km/s = {abs(Gp) / sg:.1f} sigma; h_nu 2 / 4 kpc {hn[0]:+.1f} / {hn[1]:+.1f}; giant distances x 0.94 {gd:+.1f}")
    say(f"  share of E: {100 * Gp / E:.0f} % canonical"); Gi, _, di = gap(g, T, detail=True, zone=(8, 11)); si = float(np.std([gap(g, T, boot=True, zone=(8, 11)) for _ in range(60)])); say(f"  IN (8-11 kpc): G = {Gi:+.1f} +- {si:.1f} (stat), {len(di)} cells")
    byR = {}
    for r in range(8, 18):
        w = [(x[1], x[3], x[4], x[5], x[6]) for x in det + di + gap(g, T, detail=True, zone=(11, 12))[2] if x[0][0] == r]
        if w: w = np.array(w); a = np.average(w[:, 1:], axis=0, weights=w[:, 0]); byR[r] = a.tolist(); say(f"    R {r}-{r + 1}: Cepheids {a[0]:.1f}, giants {a[1]:.1f}, gap {a[0] - a[1]:+.1f}; radial speed {a[2]:+.1f} / {a[3]:+.1f}; form B s = 1 {fb('canonical', r + .5):.1f} / {fb('alt', r + .5):.1f}")
    OUT.update(G=Gp, G_stat=st, G_syst=sy, G_in=Gi, G_in_stat=si, byR=byR, hnu=hn, g094=gd)
    say("\n== T4 streaming in the same OUT patches =="); say(f"  mean radial speed: Cepheids {vr[0]:+.1f}, giants {vr[1]:+.1f}; vertical: {vr[2]:+.1f}, {vr[3]:+.1f} km/s"); OUT["stream"] = vr.tolist()

    say("\n== T3 direction ==")
    lon = T["l"].copy()
    if MUT == "3": lon = rng.permutation(lon)
    A, B = curve(T, lon < 180, 100), curve(T, lon >= 180, 100); prs = [(a, b) for a, b in zip(A[4:], B[4:]) if a and b]
    w = np.array([1 / (a["e"] ** 2 + b["e"] ** 2) for a, b in prs]); dd = np.array([a["V"] - b["V"] for a, b in prs]); D3, e3 = float(np.sum(w * dd) / w.sum()), float(1 / math.sqrt(w.sum())); wd = np.array([a["N"] + b["N"] for a, b in prs]); 
    say("  Cepheids l < 180: " + " ".join(f"{a['R']:.1f}:{a['V']:.0f}({a['N']})" if a else "-" for a in A)); say("  Cepheids l > 180: " + " ".join(f"{a['R']:.1f}:{a['V']:.0f}({a['N']})" if a else "-" for a in B))
    say(f"  OUT difference (below - above): {D3:+.1f} +- {e3:.1f} km/s; excess over form B canonical: {excess(A[4:]):+.1f} (l < 180), {excess(B[4:]):+.1f} (l > 180)"); OUT.update(D3=D3, e3=e3)
    for nm, m in (("l < 180", g["l"] < 180), ("l > 180", g["l"] >= 180)):
        say(f"  giants {nm} (within 30 deg): " + " ".join(f"{a}:{gvc(mom(g, np.where(m & (g['R'] >= a) & (g['R'] < b) & (abs(g['az']) < 30))[0])):.0f}" for a, b in EDG))

    if not MUT:
        say("\n== T5 age and method (information) =="); med = np.median(T["P"][(T["R"] > 12) & (T["R"] < 18)])
        for nm, m in ((f"period > {med:.1f} d (younger)", T["P"] > med), (f"period < {med:.1f} d (older)", T["P"] <= med), ("with a radial velocity", T["rv"]), ("without", ~T["rv"])):
            r = curve(T, m); say(f"  {nm:<28} E {excess(r[4:]):+.1f}; " + " ".join(f"{a['V']:.0f}({a['N']})" if a else "-" for a in r[4:]))
        say("\n== T6 form B against each tracer, 12-18 kpc ==")
        gb = []
        for a, b in OUTB: j = np.where((g["R"] >= a) & (g["R"] < b) & (abs(g["az"]) < 30))[0]; gb.append((mom(g, j)["R"], gvc(mom(g, j)), gvc(mom(g, j), 2.0), gvc(mom(g, j), 4.0)))
        g9 = GT[0.94]; gb9 = [gvc(mom(g9, np.where((g9["R"] >= a) & (g9["R"] < b) & (abs(g9["az"]) < 30))[0])) for a, b in OUTB]; say("  giants' curve at 12-18 kpc: " + " ".join(f"{x[0]:.1f}:{x[1]:.1f}" for x in gb))
        cv = [cvc(r, r["R"]) for r in ob]
        for f in ("canonical", "alt"):
            up = lambda R: fb(f, R, 4); ec = np.mean([v - up(r["R"]) for v, r in zip(cv, ob)]); eg = np.mean([x[1] - up(x[0]) for x in gb]); egs = 0.5 * abs(np.mean([x[2] - x[3] for x in gb])); egd = 0.5 * abs(np.mean([y - x[1] for x, y in zip(gb, gb9)])); sc = 0.5 * abs(T1["b + zero point"] - T1["b - zero point"])
            e1c, e1g = np.mean([v - fb(f, r["R"]) for v, r in zip(cv, ob)]), np.mean([x[1] - fb(f, x[0]) for x in gb]); k = np.mean([math.log(FB[f][4][i] / FB[f][0][i]) / math.log(1.1049723756906078 / 0.8950276243093923) for i in range(len(S.Rc)) if 12 <= S.Rc[i] <= 18]); mc, mg = (100 * (math.exp(math.log(1 + e / 210) / k) - 1) for e in (e1c, e1g))
            say(f"  [{f}] over s = 1: Cepheids {e1c:+.1f}, giants {e1g:+.1f}; over the top of the s band (+10.5 % baryons): Cepheids {ec:+.1f} +- {sc:.1f} (zero point), giants {eg:+.1f} +- {math.hypot(egs, egd):.1f} (drift, distance); baryons needed at all radii: {mc:+.0f} % for Cepheids, {mg:+.0f} % for giants"); OUT["T6_" + f] = dict(ceph=ec, ceph_sys=sc, giants=eg, giants_sys=math.hypot(egs, egd), mass=(mc, mg))
tag = "ceh1" + (f"_MUTATE_{MUT}" if MUT else ""); say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s")
json.dump(OUT, open(os.path.join(HERE, tag + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, tag + ".out"), "w").write("\n".join(s for s in LOG if not s.startswith("\nchecks") or 1) + "\n"); sys.exit(1 if BAD else 0)

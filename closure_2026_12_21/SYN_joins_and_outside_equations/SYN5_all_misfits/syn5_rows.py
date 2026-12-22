#!/usr/bin/env python3
"""SYN5 rows (CANDIDATES.md, 5ea559d71a). python3 -B syn5_rows.py -> syn5_rows.json / .out. Reads other lanes' files only.
Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import os, sys, json, math, csv, io, contextlib, importlib.util
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R = lambda *p: os.path.join(REPO, *p)
sys.path.insert(0, R("hunt_2026"))
with contextlib.redirect_stdout(io.StringIO()):
    import hunt_lib as H, u10_ledger as U
G, MS, KPC = 6.6743e-11, 1.98892e30, 3.0856776e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FT = ("canonical", "alt")
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.asarray(y, float)); nue = lambda y: 1 / -np.expm1(-np.sqrt(y))
OUT = []; CHK = {}
def P(s): print(s, flush=True); OUT.append(str(s))
def ok(n, c, m): CHK[n] = bool(c); P(f"[{'PASS' if c else 'FAIL'}] {n}: {m}")
def pick(o, i): return o[i] if isinstance(o, (tuple, list)) else o
ROW = {f: [] for f in FT}
def add(f, id, cls, D, s, r, Me, fh, tot, z, st, src, q=0.0, qc=None):
    """r kpc, Me enclosed baryons Msun, tot = M_tot/M_enc, st = star share of the baryons, q = 1 early type"""
    gN = G * Me * MS / (r * KPC) ** 2
    ROW[f].append(dict(id=id, cls=cls, D=float(D), s=float(s), r=float(r), M=float(Me), Mt=float(Me * tot), gN=float(gN), f=fh, z=z, st=st, q=q, src=src))
ok("K2", abs(nu(.5) - 2) < 1e-12 and abs(nue(.5) - 1.972654) < 1e-6, f"nu(0.5) = {nu(.5):.6f}, nu_exp(0.5) = {nue(.5):.6f}")
LED = {f: {r["name"]: r for r in U.ledger(f)} for f in FT}
def led(f, n):                                   # ledger row, kernel moved, ledger's own a0 handled through g_bar and g_obs
    r = LED[f][n]; g, o = r["g_bar"], r["g_obs"]; return math.log10(o / (nu(g / A0[f]) * g)), r["r_kpc"], g * (r["r_kpc"] * KPC) ** 2 / G / MS
def U10(f, id, cls, n, s, fh, tot, z, st, q=0): D, r, M = led(f, n); add(f, id, cls, D, s, r, M, fh, tot, z, st, f"hunt_2026/u10_ledger.py ({n})", q)
gals = H.load_sparc(ups_d=.5, ups_b=.7); boot = np.random.default_rng(5)
def bmed(x): x = np.asarray(x); return float(np.median(x)), float(np.std([np.median(x[boot.integers(0, len(x), len(x))]) for _ in range(2000)]))
# ---- Li et al., law alone
LI = R("_external_data", "li2026_wlrotation_zenodo_25262072", "unz", "wlrotation-data", "lensing", "combined")
a = np.genfromtxt(os.path.join(LI, "clean1_delta_sigma.csv"), delimiter=",", names=True); Rl, D1 = a[a.dtype.names[0]], a[a.dtype.names[1]]; C1 = np.load(os.path.join(LI, "clean1_delta_sigma_covariance.npy"))
pop = np.load(R("closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT12R_blind_review", "blind_pop.npz")); lm, qu, zl = pop["lm"], pop["qu"], pop["z"]
Gk = G * MS / (KPC * 1e3) ** 2                    # acceleration (SI) of 1 Msun at 1 Mpc
rr = np.geomspace(1e-3, 100, 2400); lr = np.log(rr); RB = np.geomspace(2e-3, 6, 220)
def esd_law(Mb, a0, deep=False):                  # Msun / pc^2 at Rl, point baryons, halo to 100 Mpc
    M = np.sqrt(Mb * a0 / Gk) * rr if deep else Mb / 2 + np.sqrt(Mb ** 2 / 4 + Mb * a0 * rr ** 2 / Gk)
    ph = M if deep else M - Mb                     # halo part; shells dM at r
    dM = np.diff(ph); rm = np.sqrt(rr[1:] * rr[:-1]); M0 = ph[0]
    c = np.array([M0 + np.sum(dM * np.where(rm <= x, 1.0, 1 - np.sqrt(np.maximum(0, 1 - (x / rm) ** 2)))) for x in RB])   # mass in the cylinder
    lc = np.log(c); s = np.gradient(lc, np.log(RB)); sb = c / (math.pi * RB ** 2); e = sb * (1 - s / 2)                      # mean minus local
    e = e + (0 if deep else Mb / (math.pi * RB ** 2)); return np.exp(np.interp(np.log(Rl), np.log(RB), np.log(e))) / 1e12
v2 = math.sqrt(1e11 * A0["canonical"] / Gk); k5 = esd_law(1e11, A0["canonical"], True) * 1e12 / (v2 / (4 * Rl)); m_ = (Rl > .08) & (Rl < 2.7)
ok("K5", np.max(np.abs(k5[m_] - 1)) < .01, f"deep law projection over v^2/(4GR): {k5[m_].min():.4f} to {k5[m_].max():.4f}")
def li(f, dq):
    lg = np.round(np.log10(10 ** lm * (1 + 10 ** (-.69 * lm + 6.63))) - .010 + np.where(qu, dq, 0.), 1); u, n = np.unique(lg, return_counts=True)
    m = sum(k * esd_law(10 ** x, A0[f]) for x, k in zip(u, n)) / n.sum(); o = {}
    for g, (lo, hi) in dict(li_200=(.15, .25), li_1M=(.5, 1.1)).items():
        i = np.where((Rl >= lo) & (Rl <= hi))[0]; Ci = np.linalg.inv(C1[np.ix_(i, i)]); w = m[i] @ Ci @ m[i]; A = m[i] @ Ci @ D1[i] / w; o[g] = (math.log10(A), 1 / math.sqrt(w) / A / math.log(10), float(np.exp(np.mean(np.log(Rl[i])))) * 1e3)
    return o, 10 ** float(np.median(lg))
LIV = {f: (li(f, 0.), li(f, .15)) for f in FT}
# ---- other lanes' files
FL = json.load(open(R("closure_2026_12_21", "FLP1_flip_shape_galaxies_clusters", "flp1_a1.json")))["footings"]
S2 = json.load(open(R("closure_2026_11_06", "SE2_step_as_systematics", "se2.json")))["footings"]
HC = list(csv.DictReader(open(R("closure_2026_12_08", "HCR1_hud_joint_corner", "hcr1_table.csv"))))
sp = importlib.util.spec_from_file_location("rcr1", R("closure_2026_12_07", "RCR1_rc100_raw_refit", "rcr1.py")); RC = importlib.util.module_from_spec(sp); sp.loader.exec_module(RC); d = RC.Data()
Mb = 10 ** d.lms * (1 + 10 ** RC.log_mu(d.z, d.dms, d.lms)); gb = RC.g_bar(Mb, d.BT, d.Re); rcM = np.median(gb * (d.Re * KPC) ** 2 / G / MS); rcr = float(np.median(d.Re)); rcz = float(np.median(d.z)); rct = float(np.median(Mb)) / rcM; rcst = float(np.median(10 ** d.lms / Mb))
def age(z):
    x = np.linspace(0, 1 / (1 + z), 4001)[1:]; return float(np.trapz(1 / (x * np.sqrt(.3153 / x ** 3 + .6847)), x)) * 977.8 / 67.4   # Gyr
def kpc500(M, z): rc = 3 * (67.4e3 / (1e3 * KPC)) ** 2 * (.3153 * (1 + z) ** 3 + .6847) / (8 * math.pi * G); return (3 * M * MS / (4 * math.pi * 500 * rc)) ** (1 / 3) / KPC
GAS = lambda l: 1 + 10 ** (6.63 - .69 * l)
CL = [("efeds5", .213, .188, 12.52 + .12, .35, .80, .15), ("efeds20", .059, .071, 13.20 + .12, .35, .84, .12), ("xxl", .116, .057, 13.17, .3, .84, .14), ("hsc", .089, .036, 13.60, .3, .86, .12), ("kidscl", .012, .055, 13.27, .25, .85, .13), ("pointed", -.027, .030, 14.1, .2, .88, .10)]
RESB = {}
for i, f in enumerate(FT):
    a0 = A0[f]; law = lambda g: g * nu(g / a0); inn, out, all_, Mi, Mo, ri, ro, gi, go, Mt, si = [[] for _ in range(11)]
    for g in gals:
        res = np.log10(g["gobs"] / law(g["gbar"])); all_ += list(res[g["ev"] / g["vobs"] <= .1]); rd = g.get("Rdisk") or g.get("Rd"); m = g["r"] < 2 * rd
        o = slice(-3, None); Mg = lambda k: float(np.exp(np.mean(np.log(g["gbar"][k] * (g["r"][k] * KPC) ** 2 / G / MS)))); st = lambda k: float(np.mean((.5 * g["vd"][k] ** 2 + .7 * g["vb"][k] ** 2) / np.maximum(.5 * g["vd"][k] ** 2 + .7 * g["vb"][k] ** 2 + g["vg"][k] * abs(g["vg"][k]), 1e-9)))
        if m.sum() >= 2: inn.append(res[m].mean()); Mi.append(Mg(m)); ri.append(np.exp(np.mean(np.log(g["r"][m])))); si.append(st(m))
        out.append(res[o].mean()); Mo.append(Mg(o)); ro.append(np.exp(np.mean(np.log(g["r"][o])))); Mt.append(g["Mb"]); go.append(st(o))
    Z = float(np.mean(all_)); ok(f"K4 {f}", abs(Z - (.027, -.001)[i]) < .03, f"SPARC mean over points {Z:+.3f} (GB1 {(.027, -.001)[i]:+.3f}), {len(gals)} galaxies, {len(inn)} with two points inside 2 R_d")
    for id, D, M, r, s_ in (("sparc_in", inn, Mi, ri, si), ("sparc_out", out, Mo, ro, go)): m, s = bmed(D); add(f, id, "disc", m, s, np.median(r), np.median(M), 0, np.median(Mt) / np.median(M), 0, float(np.clip(np.median(s_), 0, 1)), "real_research/data/sparc_data, COMPUTED")
    U10(f, "diskmass", "disc", "diskmass", .05, 0, 2, 0, .85); U10(f, "mw_kz", "disc", "mw_kz", .05, 0, 1.2, 0, .8)
    dV = (10.4, 8.7)[i] - 1; V = 227.; g = ((V - dV) * 1e3) ** 2 / (14.5 * KPC); gn = g * g / (a0 + g); add(f, "mw_out", "disc", 2 * math.log10(V / (V - dV)), 2 / math.log(10) * math.hypot(1.8, 4.6) / V, 14.5, gn * (14.5 * KPC) ** 2 / G / MS, .02, 1.1, 0, .75, "GAX1_giant_distances/RESULT.md:32; SUN1_solar_motion_test/RESULT.md:46")
    add(f, "rc100", "disc", (-.120, -.136)[i], (.106, .104)[i], rcr, rcM, 0, rct, rcz, rcst, "closure_2026_12_07/RCR1_rc100_raw_refit/RESULT.md:30,33")
    c = "D_B_can_J" if i == 0 else "D_B_alt_J"; Q = [(float(x["Vc_Jcan"]), float(x["D_N_J"]), float(x[c])) for x in HC if x["Vc_Jcan"] and x["D_N_J"] and x[c]]
    y = np.array([1 / ((10 ** (n - b) - .5) ** 2 - .25) for v, n, b in Q]); go_ = y * a0 * 10 ** np.array([n for v, n, b in Q]); rh = (np.array([v for v, n, b in Q]) * 1e3) ** 2 / go_; Mh = y * a0 * rh ** 2 / G / MS
    ok(f"hud table {f}", abs(np.median([b for v, n, b in Q]) - (-.422, -.459)[i]) < .002, f"median {np.median([b for v, n, b in Q]):+.3f}, n {len(Q)}")
    add(f, "hud", "diffuse", (-.422, -.459)[i], .055, np.median(rh) / KPC, np.median(Mh), 0, 1.3, .02, .1, "closure_2026_12_08/HCR1_hud_joint_corner/RESULT.md:58")
    gN = 21.4e3 ** 2 / (9.9 * KPC); add(f, "agc114905", "diffuse", math.log10((26.9e3) ** 2 / (9.9 * KPC) / law(gN)), .119, 9.9, gN * (9.9 * KPC) ** 2 / G / MS, 0, 1.2, .018, .06, "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.py:215-223")
    for id, A, l, s, fh, q in (("kids_late", (1.02, .93)[i], math.log10(5.861e10), .085, .15, 0), ("kids_early", (1.75, 1.60)[i], math.log10(7.079e10), .015, .30, 1)):
        M = 10 ** l; gg = lambda m: float(law(G * m * MS / (200 * KPC) ** 2)); add(f, id, "lens", math.log10(A) - math.log10(gg(M * GAS(l)) / gg(M)), s, 200, M * GAS(l), fh, 1, .25, 1 / GAS(l), "LTP1_late_type_lensing_prediction/evidence (CAG6 KA1)", q)
    for id, n, fh, t, z, q in (("atlas3d", "atlas3d_chabrier", .01, 2, 0, 1), ("pne", "pne_earlytypes", .03, 1.5, 0, 1), ("sluggs_low", "sluggs_lowmass", .02, 1.5, 0, 1), ("sluggs_massive", "sluggs_massive", .15, 1.2, 0, 1), ("slacs", "slacs_lenses", .01, 2, .2, 1)): U10(f, id, "early", n, .05, fh, t, z, 1 - fh, q)
    _, r, M = led(f, "xray_ellipticals"); add(f, "xray_ell", "early", (.210, .189)[i], .076, r, M, .15, 1.1, 0, .85, "closure_2026_11_06/QX18_elliptical_gate/README.md:14", 1)
    (o, ml), (o15, _) = LIV[f]
    for id in ("li_200", "li_1M"): add(f, id, "lens", *o[id], ml, .25, 1, float(np.median(zl)), .85, "li2026 clean1, NWT12R_blind_review/blind_ratio.py case D, COMPUTED", .5)
    U10(f, "pairs", "group", "binary_pairs", .05, .20, 1, .02, .8)
    kt = LED[f]["erass1_groups"]; add(f, "kt_groups", "group", (.196, .154)[i], .10, 300, 10 ** 11.4, .60, 1, .01, .4, "CAG6_cross_scale_lensing_deficit/FROZEN_CRITERIA.md:43")
    U10(f, "erass1_groups", "group", "erass1_groups", .05, .75, 1, .1, .25)
    per = list(FL[f]["per"].values()); T = open(R("real_research", "data", "lovisari2015_groups.tsv")).read().split("\n"); T = [x.split("\t") for x in T if x and x[0] != "#"]; R5, R25 = [float(np.median([float(x[T[0].index(k)]) for x in T[1:]])) for k in ("R500_kpc", "R2500_kpc")]
    Mi_, Mo_ = [float(np.median([p[k]["Mb"] for p in per])) for k in ("in", "out")]
    D25 = {"canonical": .322, "alt": .294}[f]; add(f, "lov2500", "group", D25, .056, R25, Mi_, .75, Mo_ / Mi_, .02, .3, "FLP1_flip_shape_galaxies_clusters/RESULT.md:37")
    e = [p["out"]["E"] for p in per]; add(f, "lov500", "group", float(np.median(e)), 1.25 * float(np.std(e)) / math.sqrt(len(e)), R5, Mo_, .80, 1, .02, .2, "FLP1 flp1_a1.json out.E")
    for id, rs, s, l, z, fh, st in CL:
        M = 6.41 * 10 ** rs * 10 ** l; rk = kpc500(M, z); gn = G * 10 ** l * MS / (rk * KPC) ** 2; add(f, id, "cluster", math.log10(6.41 * 10 ** rs / nu(gn / a0)), s, rk, 10 ** l, fh, 1, z, st, "CLD_ten_cluster_doors/cld_combine.out:50-65; CLD01 cld01.out:85-97"); RESB[id] = rs
    _, r9, M9 = led(f, "xcop_0.9r500"); M5 = M9 * 1.1; r5 = 1107 / .9
    for id, n, fh, s in (("xcop_core", "xcop_cores", .60, .05), ("xcop_02", "xcop_0.2r500", .80, .05)): D, r, M = led(f, n); add(f, id, "cluster", D, s, r, M, fh, M5 / M, .06, 1 - fh, f"hunt_2026/u10_ledger.py ({n})")
    add(f, "xcop_500", "cluster", math.log10((1.618, 1.492)[i]), .03, r5, M5, .87, 1, .06, .1, "LCR1_looks_like_a_cluster/RESULT.md:28")
    U10(f, "clash", "cluster", "clash_lensing", .05, .70, 5, .35, .15); U10(f, "bullet", "cluster", "bullet_bcg1", .05, .70, 4, .3, .15)
    for id, n, k, z in (("lg_field", "lg_field_all", "LG field", 0), ("mw_classical", "mw_classical_dsph", "MW classical", 0), ("m31_bright", "m31_satellites", "bright M31", 0), ("mw_ufd", "mw_ufd", "MW ultra-faint", 0), ("coma_udg", "coma_udgs", "Coma UDGs", .023)):
        p = S2[f]["cells"][k]["post"]; _, r, M = led(f, n); add(f, id, "hosted", p["median"] + (0 if k == "Coma UDGs" else S2[f]["anchor"]), p["sd"], r, M, 0, 2, z, .9, f"closure_2026_11_06/SE2_step_as_systematics/se2.json ({k})")
    x = [led(f, n) for n in ("ngc1052_df2", "ngc1052_df4")]; add(f, "df2_df4", "hosted", (-.84, -.88)[i], .10, np.mean([q[1] for q in x]), math.sqrt(x[0][2] * x[1][2]), 0, 2, .005, 1, "closure_2026_11_09/RB2_form_b_hosted_rows/RESULT.md:19")
    U10(f, "tdg", "hosted", "tidal_dwarfs", .05, 0, 1.5, .01, .2)
    gc = {"canonical": [(1.70, 1.96), (1.96, 1.79), (1.24, 1.65), (.71, 1.41), (.88, 2.17)], "alt": [(1.70, 2.05), (1.96, 1.87), (1.24, 1.72), (.71, 1.41 * 1.045), (.88, 2.26)]}[f]; q = [2 * math.log10(a_ / b_) for a_, b_ in gc]
    LV = (12760, 9380, 13360, 11240, 18890); rhp = (20.16, 19.56, 17.05, 27.63, 15.88); add(f, "gc_outer", "hosted", np.mean(q), np.std(q, ddof=1) / math.sqrt(5), np.exp(np.mean(np.log(rhp))) / 1e3, .8 * np.exp(np.mean(np.log(LV))), 0, 2, 0, 1, "SHO31_review_model_a/sho31.out:66,71,84-91; HSX5 hsx5_clusters.out")
    for r in ROW[f]:
        gl = law(r["gN"]); ag = age(r["z"]) * 3.15576e16; r["V"] = (G * r["Mt"] * MS * a0) ** .25 / 1e3; r["tau"] = math.sqrt(r["r"] * KPC / gl) / ag; r["tau_obs"] = r["tau"] * 10 ** (-r["D"] / 2)
        t = float(gl / (a0 + gl)); r["e"] = 1 / (2 - t); r["DS"] = r["D"] - (.15 * r["e"] * r["st"] if r["q"] == 1 else (o15[r["id"]][0] and r["D"] - o15[r["id"]][0]) if r["q"] == .5 else 0)
    P(f"\n[{f}] {len(ROW[f])} rows (own error; floor and shared errors not included)\n  id              class     D     own    r kpc     lg M_b  V km/s  lg g_N/a0  f_hot  tau")
    for r in ROW[f]: P(f"  {r['id']:15s} {r['cls']:8s} {r['D']:+.3f} {r['s']:.3f} {r['r']:9.3f} {math.log10(r['M']):7.2f} {r['V']:7.1f} {math.log10(r['gN'] / a0):+7.2f} {r['f']:8.2f}  {r['tau']:.5f}")
wb = {f: (2 * math.log10(b / m), 2 / math.log(10) * s / b) for f, b, s, m in (("canonical", 1.1375, .0629, 1.1714), ("alt", 1.1575, .0572, 1.2092))}
P("\nwide binaries (separate, never fitted): " + "; ".join(f"[{f}] D {v[0]:+.3f} +- {v[1]:.3f}" for f, v in wb.items()))
json.dump(dict(rows=ROW, checks=CHK, floor_resid=RESB, wide_binaries=wb), open(os.path.join(HERE, "syn5_rows.json"), "w"), indent=1); open(os.path.join(HERE, "syn5_rows.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
sys.exit(0 if all(CHK.values()) else 2)

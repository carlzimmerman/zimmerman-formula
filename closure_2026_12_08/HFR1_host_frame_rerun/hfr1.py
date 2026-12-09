"""HFR1: MSP1 and MSB1 re-run at the speeds the record's frame rule gives (premise PF, stated not derived), graded on
Carl's 92-cell window (decision 2026-12-09c); information on all 660 cells and the velocity signature (criteria
4e23fc2e4f). Machinery: MSP1's and MSB1's code, loaded unchanged from their files. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41, ell FITTED.   usage: python3 -I -B hfr1.py [--mutate]   (S_v x 10)
"""
import os, sys, json, math, warnings
import numpy as np
warnings.filterwarnings("ignore", message=".*encountered in matmul")   # spurious macOS BLAS warnings (MSB1 RESULT)

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; PLANT = 10.0 if MUT else 1.0
def load(rel):
    path = os.path.join(REPO, rel); src = open(path).read().split('P("== Controls ==")')[0]
    ns = {"__file__": path, "__name__": "hfr1_loaded"}; sys_argv = sys.argv; sys.argv = [path]
    try: exec(compile(src, path, "exec"), ns)
    finally: sys.argv = sys_argv
    return ns
NP = load("closure_2026_12_08/MSP1_moving_sun_planets/msp1.py")
NB = load("closure_2026_12_08/MSB1_moving_system_boost/msb1.py")
ELL, KPC = NB["ELL"], NB["KPC_KAU"]
MSP1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/MSP1_moving_sun_planets/msp1.json")))
MSB1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/MSB1_moving_system_boost/msb1.json")))
V_SUN, V_ISO, V_SAT = 2.298e5, 810.0, (1.5e5, 3.0e5)
R_BIN = [5.0, 10.0, 20.0, 30.0]; R_ISO = [1.0, 3.0, 10.0, 30.0]; R_SAT = [0.3, 1.0, 3.0]
rho = lambda kau: kau / ELL
G = NB["GRID"]; kern = NB["kernels"]
K_BIN = kern(G, [rho(r) for r in R_BIN]); K_BIN2 = kern(G, [rho(r) for r in R_BIN], l2=True)
K_ISO = kern(G, [rho(r * KPC) for r in R_ISO]); K_ISO2 = kern(G, [rho(r * KPC) for r in R_ISO], l2=True)
K_SAT = kern(G, [rho(r * KPC) for r in R_SAT]); K_SAT2 = kern(G, [rho(r * KPC) for r in R_SAT], l2=True)
STATIC = NP["STATIC"]; C = NB["C"]
OUT, RES, CTRL = [], {"mutate": MUT}, {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg): CTRL[name] = bool(ok); P(f"  {name}: {'PASS' if ok else 'FAIL'}  {msg}")
band = NB["band"]

def cell_rows(f, kp, ls, cr, plant=1.0, vsun=V_SUN, vbin=V_SUN, vsat=V_SAT):
    b = band(f); rh = b["rho_min"]
    z, p_ = NP["multipliers"](kp, ls, cr, rh, vsun, plant); M = max(abs(z), abs(p_))
    K0 = kp / (1 - kp); cinf = math.inf if K0 == 0 else C * math.sqrt(ls / K0)
    Bb, Bbp, Bbt = NB["boosts"](kp, ls, cr, rh, vbin, K_BIN, K_BIN2, plant=plant)
    Bi, Bip, Bit = NB["boosts"](kp, ls, cr, rh, V_ISO, K_ISO, K_ISO2, plant=plant)
    sat = {}
    for v in vsat:
        Bs, Bsp, Bst = NB["boosts"](kp, ls, cr, rh, v, K_SAT, K_SAT2, plant=plant); sat[v] = (Bs, Bsp, Bst)
    r = dict(kap=kp, ls=ls, M=M, Mzz=z, Mperp=p_, B_bin=Bb, Bpar_bin=Bbp, Bperp_bin=Bbt, B_iso=Bi, Bpar_iso=Bip, Bperp_iso=Bit,
             B_sat={str(int(v / 1e3)): s[0] for v, s in sat.items()}, Bpar_sat={str(int(v / 1e3)): s[1] for v, s in sat.items()},
             Bperp_sat={str(int(v / 1e3)): s[2] for v, s in sat.items()})
    r["HP1"] = all(STATIC[f][pl] * M <= 1 for pl in STATIC[f]); r["HP2"] = cinf >= vsun
    r["HB"] = all(abs(x - 1) <= 0.10 for x in Bb); r["HGiso"] = all(abs(x - 1) <= 0.10 for x in Bi)
    r["HGsat"] = all(abs(x - 1) <= 0.10 for s in sat.values() for x in s[0])
    r["ok"] = r["HP1"] and r["HP2"] and r["HB"] and r["HGiso"] and r["HGsat"]
    return r

P("== Controls ==")
WIN = {f: NB["sef2_window"](f) for f in ("canonical", "alt")}
W92 = {f: [c for c in WIN[f] if c[1] >= 3.0e-5] for f in WIN}
ok5 = all(len(W92[f]) == 92 and min(c[0] for c in W92[f]) == 1e-12 and abs(max(c[0] for c in W92[f]) - 3.1622776601683795e-07) < 1e-20
          and np.allclose(sorted(set(c[1] for c in W92[f])), [10 ** -4.5, 10 ** -4.25, 1e-4, 10 ** -3.75], rtol=1e-12, atol=0) for f in W92)
check("KH5", ok5, f"92-cell set: {[len(W92[f]) for f in W92]} cells, lambda_s rows {sorted(set(c[1] for c in W92['canonical']))}")
# KH4: analytic j1 at every graded radius
err4 = 0.0
for r in [rho(x) for x in R_BIN] + [rho(x * KPC) for x in R_ISO + R_SAT]:
    W, = kern(G, [r]); num = np.exp(-G ** 2) @ W
    an = math.pi / (2 * r ** 2) * math.erf(r / 2) - math.sqrt(math.pi) / (2 * r) * math.exp(-r ** 2 / 4)
    err4 = max(err4, abs(num - an) / abs(an))
check("KH4", err4 <= 1e-6, f"j1 quadrature vs analytic at 5-30 kAU, 0.3-30 kpc: max rel err {err4:.1e}")
# KH1: MSP1 and MSB1 reproduced at their speeds on first, middle, last cells
K_G600 = kern(G, [rho(r * KPC) for r in [1.0, 3.0, 10.0, 30.0]])
err1 = 0.0
for f in WIN:
    b = band(f); mp = MSP1J[f + "_cells"]; mb = MSB1J[f + "_cells"]
    for i in (0, len(mp) // 2, len(mp) - 1):
        c = mp[i]; z, _ = NP["multipliers"](c["kap"], c["ls"], b["w"], b["rho_min"], 3.7e5); err1 = max(err1, abs(z - c["Mzz"]))
        c = mb[i]
        Bb, _, _ = NB["boosts"](c["kap"], c["ls"], b["w"], b["rho_min"], 3.7e5, K_BIN)
        Bg, _, _ = NB["boosts"](c["kap"], c["ls"], b["w"], b["rho_min"], 6e5, K_G600)
        err1 = max(err1, max(abs(x - y) for x, y in zip(Bb + Bg, c["B_bin"] + c["B_gal"])))
check("KH1", err1 <= 1e-6, f"MSP1 M_zz and MSB1 B at 370 / 600 km/s on 3 cells per footing: max |diff| {err1:.1e}")
# KH2 (v = 0) and KH3 (stiff clock)
kh2 = kh3 = 0.0
for f in WIN:
    b = band(f)
    for kp, ls in WIN[f]:
        z, p_ = NP["multipliers"](kp, ls, b["w"], b["rho_min"], 0.0); kh2 = max(kh2, abs(z - 1), abs(p_ - 1))
        for K_ in (K_BIN, K_ISO, K_SAT):
            B, _, _ = NB["boosts"](kp, ls, b["w"], b["rho_min"], 0.0, K_); kh2 = max(kh2, max(abs(x - 1) for x in B))
    for kp in sorted(set(c[0] for c in WIN[f])):
        z, p_ = NP["multipliers"](kp, 1e3, b["w"], b["rho_min"], V_SUN); kh3 = max(kh3, abs(z - 1), abs(p_ - 1))
        for K_, v in ((K_BIN, V_SUN), (K_ISO, V_ISO), (K_SAT, V_SAT[0]), (K_SAT, V_SAT[1])):
            B, _, _ = NB["boosts"](kp, 1e3, b["w"], b["rho_min"], v, K_); kh3 = max(kh3, max(abs(x - 1) for x in B))
check("KH2", kh2 == 0.0, f"v = 0: max |B - 1|, |M - 1| = {kh2:.1e} over every window cell and radius")
check("KH3", kh3 <= 1e-6, f"lambda_s = 1e3 at every speed and radius: max |B - 1|, |M - 1| = {kh3:.1e}")
RES["controls"] = CTRL

def word(n, t): return "HOST-FRAME WINDOW HOLDS" if n == t else ("HOST-FRAME WINDOW FAILS" if n == 0 else "HOST-FRAME WINDOW HOLDS IN PART")
ROWS = ("HP1", "HP2", "HB", "HGiso", "HGsat")
if not all(CTRL.values()):
    for f in WIN: RES[f] = dict(word="NOT EVALUABLE")
    P("A control failed: NOT EVALUABLE")
else:
    P("\n== Graded: the 92 cells; Sun / binaries 229.8 km/s, isolated galaxies 0.81 km/s, satellites 150 and 300 km/s ==")
    ALL = {}
    for f in WIN:
        b = band(f)
        cells = W92[f] if MUT else WIN[f]
        rows = [cell_rows(f, kp, ls, b["w"], PLANT) for kp, ls in cells]
        g = [r for r in rows if r["ls"] >= 3.0e-5]; ng = sum(r["ok"] for r in g)
        RES[f] = dict(word=word(ng, len(g)), n_pass=ng, n=len(g), **{k: sum(r[k] for r in g) for k in ROWS})
        P(f"[{f}] {RES[f]['word']}: {ng} of {len(g)} (" + ", ".join(f"{k} {RES[f][k]}" for k in ROWS) + ")")
        worst = lambda key: max(abs(x - 1) for r in g for x in (r[key] if isinstance(r[key], list) else [y for v in r[key].values() for y in v]))
        P(f"    worst |B - 1|: binaries {worst('B_bin'):.4f}, isolated {worst('B_iso'):.2e}, satellites {worst('B_sat'):.4f}; "
          f"worst planet M {max(r['M'] for r in g):.5f}")
        ALL[f] = rows
    if not MUT:
        P("\n== Information (i): the same rows on all 660 cells ==")
        for f in WIN:
            rows = ALL[f]; ok = [r for r in rows if r["ok"]]
            first_fail = {k: sorted(set(r["ls"] for r in rows if not r[k])) for k in ROWS}
            RES[f]["info_660"] = dict(n_pass=len(ok), lambda_s_rows=sorted(set(r["ls"] for r in ok)),
                                      lowest=min(r["ls"] for r in ok) if ok else None,
                                      **{k: sum(r[k] for r in rows) for k in ROWS},
                                      cut_by={k: (max(v) if v else None) for k, v in first_fail.items()})
            I = RES[f]["info_660"]
            P(f"  [{f}] {I['n_pass']} of 660 pass; lowest lambda_s {I['lowest']}; rows passing: " + ", ".join(f"{k} {I[k]}" for k in ROWS))
            P(f"    highest lambda_s failing each row: " + ", ".join(f"{k} {I['cut_by'][k]}" for k in ROWS))
            # complete-rows check: is the passing set a lambda_s threshold?
            byl = {}
            for r in rows: byl.setdefault(r["ls"], []).append(r["ok"])
            P("    per lambda_s (pass/cells): " + "; ".join(f"{l:.2e} {sum(v)}/{len(v)}" for l, v in sorted(byl.items()) if l >= 1e-7))
        P("\n== Information (ii): velocity signature on the passing graded cells ==")
        SIG = {}
        for f in WIN:
            g = [r for r in ALL[f] if r["ls"] >= 3.0e-5 and r["ok"]]
            if not g: continue
            d300 = [r["B_sat"]["300"][1] - 1 for r in g]; d150 = [r["B_sat"]["150"][1] - 1 for r in g]
            a300 = [r["Bpar_sat"]["300"][1] - r["Bperp_sat"]["300"][1] for r in g]
            C300 = [d * r["ls"] for d, r in zip(d300, g)]; C150 = [d * r["ls"] * 4 for d, r in zip(d150, g)]
            Cs = C300 + C150; spread = max(Cs) / min(Cs) if min(Cs) > 0 else float("inf")
            one = (min(Cs) > 0 or max(Cs) < 0) and abs(max(Cs) - min(Cs)) <= 0.2 * abs(np.mean(Cs))
            di = [r["B_iso"][-1] - 1 for r in g]; db = [r["B_bin"][-1] - 1 for r in g]
            Cb = [d * r["ls"] for d, r in zip(db, g)]
            SIG[f] = dict(delta_sat300=[min(d300), max(d300)], delta_sat150=[min(d150), max(d150)], aniso_sat300=[min(a300), max(a300)],
                          C_sat=[min(Cs), max(Cs)], C_sat_mean=float(np.mean(Cs)), one_formula=bool(one),
                          delta_iso30kpc=[min(di), max(di)], delta_bin30kAU=[min(db), max(db)], C_bin=[min(Cb), max(Cb)])
            S = SIG[f]
            P(f"  [{f}] satellites 1 kpc: delta(300) {S['delta_sat300'][0]:+.2e} .. {S['delta_sat300'][1]:+.2e}; delta(150) "
              f"{S['delta_sat150'][0]:+.2e} .. {S['delta_sat150'][1]:+.2e}; anisotropy B_par - B_perp (300) {S['aniso_sat300'][0]:+.2e} .. {S['aniso_sat300'][1]:+.2e}")
            P(f"    C_sat = delta lambda_s (300/v)^2: {S['C_sat'][0]:.3e} .. {S['C_sat'][1]:.3e} (mean {S['C_sat_mean']:.3e}); "
              + ("ONE FORMULA: delta = C_sat (v/300 km/s)^2 / lambda_s" if one else "NOT ONE FORMULA"))
            P(f"    isolated 30 kpc delta {S['delta_iso30kpc'][0]:+.1e} .. {S['delta_iso30kpc'][1]:+.1e}; binaries 30 kAU delta "
              f"{S['delta_bin30kAU'][0]:+.2e} .. {S['delta_bin30kAU'][1]:+.2e} (delta lambda_s {S['C_bin'][0]:.2e} .. {S['C_bin'][1]:.2e})")
        RES["signature"] = SIG
        P("\n== Information (iii): speed sensitivity on the 92 cells ==")
        for f in WIN:
            b = band(f); out = {}
            for lab, kw in (("bin180", dict(vbin=1.8e5)), ("bin280", dict(vbin=2.8e5)), ("planets280", dict(vsun=2.8e5)), ("sat450", dict(vsat=(4.5e5,)))):
                rows = [cell_rows(f, kp, ls, b["w"], **kw) for kp, ls in W92[f]]
                out[lab] = sum(r["ok"] for r in rows)
            RES[f]["info_speeds"] = out
            P(f"  [{f}] passing of 92: " + ", ".join(f"{k} {v}" for k, v in out.items()))
        RES["cells"] = {f: ALL[f] for f in ALL}

json.dump(RES, open(os.path.join(HERE, f"hfr1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"hfr1{TAG}.out"), "w").write("\n".join(OUT) + "\n")

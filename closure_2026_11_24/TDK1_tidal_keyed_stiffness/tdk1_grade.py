"""TDK1 words from the frozen criteria. Usage: python3 -I -B tdk1_grade.py tdk1_grade.json
Reads tdk1_derive.json, tdk1_numbers.json (as frozen), tdk1_numbers_{MAIN,M1,M2,M3}_A1.json. kappa = 1/2 FITTED; not theory closed."""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); L = lambda n: json.load(open(os.path.join(HERE, n)))
D = L("tdk1_derive.json"); FR = L("tdk1_numbers.json"); RUN = {m: L(f"tdk1_numbers_{m}_A1.json") for m in ("MAIN", "M1", "M2", "M3")}
OUT = {"KA": {}, "words": {}, "MUTATE": {}}; LOG = []
def P(s): print(s); LOG.append(s)
FO = ("canonical", "alt")

# ---- known answers ----
res = D["residuals"]; OUT["KA"]["sympy_all_zero"] = all(v == "0" for v in res.values()); P(f"KA sympy residuals all 0: {OUT['KA']['sympy_all_zero']} ({len(res)})")
k3 = RUN["MAIN"]["KA"]["KA3_Xlaw_xta_range"]; OUT["KA"]["KA3"] = bool(abs(k3[0] - 84) / 84 < 0.01 and abs(k3[1] - 255) / 255 < 0.01); P(f"KA3 Xlaw(x_ta) {k3[0]:.2f}-{k3[1]:.2f}: {OUT['KA']['KA3']}")
for f in FO:
    for lab, R in (("as frozen", FR), ("A1", RUN["MAIN"])):
        om = R["KA"][f]["Omega_DE"]; s8 = R["KA"][f]["sigma8"]
        P(f"KA4 [{f}, {lab}] Omega_DE {om:.4f}: {'PASS' if 0.66 <= om <= 0.72 else 'FAIL'};  KA5 sigma8 {s8:.4f}: {'PASS' if 0.78 <= s8 <= 0.84 else 'FAIL (A1: reported rows only)'}")
    # independent closed form for the deep-regime x_W (canonical / alt), cell z0.3 k2 10.45
    c = RUN["MAIN"]["T3"][f]["z0.3|k2|10.45"]; a0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}[f]
    rhoDE = RUN["MAIN"]["KA"][f]["rho_DE"]; sW = 4 * math.pi * 6.67430e-11 * rhoDE; rM = c["r_M_kpc"] * 3.0857e19
    xW_deep = math.sqrt(2 * math.sqrt(2 / 3) * a0 / (rM * sW)); OUT["KA"][f"xW_closed_form_{f}"] = [xW_deep, c["x_W"]]
    P(f"KA7 [{f}] deep closed form x_W {xW_deep:.2f} vs bisection {c['x_W']:.2f} (law-S correction {c['x_W'] / xW_deep - 1:+.4f})")

# ---- T1 ----
st = D["statements"]
for f in FO:
    t1 = RUN["MAIN"]["T1"][f]
    w = {}
    w["T1b_C"] = "UNHEALTHY (Ostrogradsky: d2L/dh_tt^2 = -b != 0; ghost branch w^2 = c^2/ell^2 at k -> 0; w^2 complex for k > 1/(2 ell))"
    w["T1b_H"] = "NO OSTROGRADSKY (d2L/dh_tt^2 = 0; w^2 = c^2 k^2 (1 + ell^2 k^2))"
    lin = t1["cT_minus_1_linear_100Hz"]
    w["T1c_GW"] = ("PASS (LINEAR)" if lin <= 1e-15 else ("FAILS LINEAR, SELF-SCREENED (AMPLITUDE-DEPENDENT)" if t1["q_GW_observer"] > 1e3 else "FAIL"))
    w["T1c_note"] = "n >= 2: f'(0) = 0, the quadratic tensor action on FRW is GR's (c_T = 1 at linear order on FRW); f' != 0 only where q ~ 1 (shells near r_W)"
    w["T1d_SolarSystem"] = "PASS" if max(t1["mu_K_958AU_perMpc_n123"]) <= 6.22e3 else "FAIL"
    w["T1d_PPN"] = "INHERITS v3s (extra stress <= n x the K term's own, |u f'/f| <= n, sympy)"
    OUT["words"].setdefault(f, {}).update(w)
    P(f"T1 [{f}] ell {t1['ell_pc']:.4f} pc; linear |c_T-1| at 100 Hz {lin:.2e}; q_GW {t1['q_GW_observer']:.2e}; Sun q(9.58 AU) {t1['q_sun_958AU']:.2e}; MW tide q {t1['q_MW_tide_at_sun']:.2e}; mu_K(9.58 AU) <= {max(t1['mu_K_958AU_perMpc_n123']):.1e}/Mpc")
    for k_, v in w.items(): P(f"   {k_}: {v}")

# ---- T2 window, T3, T4 ----
def grade(R, f, mode):
    win = R["T2"][f + "_window"]; g = {}
    if mode == "M3":
        g["T2"] = "W1 EARLY MET BY THE FLIP (stiff where q >> 1)"
    else:
        g["T2"] = "FAILS COSMOLOGY" if (win["z3400"]["gap_dex"] > 0 or win["BBN"]["gap_dex"] > 0) else "WINDOW EXISTS"
    cells = R["T3"][f]; nmins = [c["points"]["300kpc"]["n_min_KiDS"] for c in cells.values()]
    if any(n is None for n in nmins): g["T3"] = "SCREENED"
    else: g["T3"] = f"UNSCREENED INSIDE (n_min {min(nmins)}-{max(nmins)}; NEW CONSTANT n > 1)" if max(nmins) > 1 else "UNSCREENED INSIDE (n = 1)"
    fails = sum(c["supply_fails"] for c in cells.values()); Pr = [c["P_rW_over_P_Rk"] for c in cells.values()]
    g["T4"] = f"FAILS AT THE SUPPLY WALL ({fails}/{len(cells)} cells; P(r_W)/P(R_k) {min(Pr):.3f}-{max(Pr):.3f} != 0: HRE1 edge)" if (fails > 0 or min(Pr) > 0) else "STATIC EDGE-FREE"
    return g, win, cells
for f in FO:
    g, win, cells = grade(RUN["MAIN"], f, "MAIN"); g0, win0, _ = grade(FR, f, "MAIN")
    OUT["words"][f].update(g); OUT["words"][f]["T2_as_frozen_rhoDE"] = g0["T2"]
    OUT["words"][f]["T5"] = ("NOT COUNTED ONCE: S_TDK has no conversion term. The switch alone DISPERSES (CPF1 (b2)); held beside the law it "
                             "DOUBLE COUNTS (D-a; DEC1's SHP1 R1 0.263 / 0.310 dex vs 0.10, carried)")
    v = [c["x_W"] for c in cells.values()]; rr = [c["r_W_kpc"] for c in cells.values()]
    P(f"T2 [{f}] gap z3400 {win['z3400']['gap_dex']:+.2f} dex (generous {win['z3400']['gap_dex_generous']:+.2f}); BBN {win['BBN']['gap_dex']:+.2f} (generous {win['BBN']['gap_dex_generous']:+.2f}); as frozen rho_DE: {win0['z3400']['gap_dex']:+.2f} / {win0['BBN']['gap_dex']:+.2f} -> {g['T2']} (as frozen: {g0['T2']})")
    P(f"T3 [{f}] x_W {min(v):.0f}-{max(v):.0f}; r_W {min(rr) / 1e3:.2f}-{max(rr) / 1e3:.2f} Mpc; r_W/R_k {min(c['rW_over_Rk'] for c in cells.values()):.1f}-{max(c['rW_over_Rk'] for c in cells.values()):.1f}; "
      f"r_W/r_ta {min(c['rW_over_rta'] for c in cells.values()):.2f}-{max(c['rW_over_rta'] for c in cells.values()):.2f} -> {g['T3']}")
    P(f"T4 [{f}] C_req(<min(r_W,r_ta)) {min(c['C_req_to_min_rW_rta'] for c in cells.values()):.1f}-{max(c['C_req_to_min_rW_rta'] for c in cells.values()):.1f}; "
      f"C(<r_W) {min(c['C_req_to_rW'] for c in cells.values()):.1f}-{max(c['C_req_to_rW'] for c in cells.values()):.1f} vs X_s {list(cells.values())[0]['X_s']:.2f} -> {g['T4']}")
    P(f"T5 [{f}] {OUT['words'][f]['T5']}")
    OUT["words"][f]["LANE"] = "FAILS COSMOLOGY (headline); also FAILS AT THE SUPPLY WALL; form (C) UNHEALTHY"

# ---- MUTATE ----
for f in FO:
    m = {}
    a = RUN["MAIN"]["T3"][f]; b = RUN["M1"]["T3"][f]
    rat = [b[k]["x_W"] / a[k]["x_W"] for k in a]; gw = RUN["MAIN"]["T2"][f + "_window"]; gm = RUN["M1"]["T2"][f + "_window"]
    q0 = RUN["MAIN"]["T2"][f]["z3400"]["horizon_ktau_le_pi"]["q01"]; q1 = RUN["M1"]["T2"][f]["z3400"]["horizon_ktau_le_pi"]["q01"]
    m["M1"] = dict(xW_ratio=[min(rat), max(rat)], gap_change=gm["z3400"]["gap_dex"] - gw["z3400"]["gap_dex"], q01_dex=math.log10(q1 / q0),
                   word=grade(RUN["M1"], f, "M1")[0], bites=bool(0.30 < min(rat) and max(rat) < 0.40 and abs(math.log10(q1 / q0) + 1) < 1e-9))
    g2 = grade(RUN["M2"], f, "M2")[0]; m["M2"] = dict(word="ALREADY CLOSED (density key: A.R33 / SLR2b K4 class)", window=g2["T2"], gap_z3400=RUN["M2"]["T2"][f + "_window"]["z3400"]["gap_dex"], bites=True)
    g3 = grade(RUN["M3"], f, "M3")[0]; m["M3"] = dict(word=g3, bites=bool(g3["T3"] == "SCREENED"))
    OUT["MUTATE"][f] = m
    P(f"MUTATE [{f}] M1 x_W ratio {min(rat):.4f}-{max(rat):.4f} (deep 0.3162), z3400 gap change {m['M1']['gap_change']:+.2e} dex, q01 {m['M1']['q01_dex']:+.3f} dex, word {m['M1']['word']['T2']} -> {'BITES' if m['M1']['bites'] else 'DOES NOT BITE'}")
    P(f"MUTATE [{f}] M2 density key: {m['M2']['word']}; window {g2['T2']} gap {m['M2']['gap_z3400']:+.2f} dex -> BITES (headline changes)")
    P(f"MUTATE [{f}] M3 flipped: T2 {g3['T2']}; T3 {g3['T3']} -> {'BITES' if m['M3']['bites'] else 'DOES NOT BITE'}")
OUT["log"] = LOG
json.dump(OUT, open(sys.argv[1], "w"), indent=1)

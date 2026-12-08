# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA19 (CRITERIA.md): the least radiation any light fermion can carry while filling the X-COP clusters at the top of
PA18's window. Reads PA18's stage 2 json and the text of PA5's script; re-runs neither.

    OMP_NUM_THREADS=1 nice python3 -I -B pa19.py stage1            -> pa19_stage1.out / .json   (controls)
    OMP_NUM_THREADS=1 nice python3 -I -B pa19.py stage1 --mutate   -> pa19_stage1_MUTATE.out    (K4 must fail)
    OMP_NUM_THREADS=1 nice python3 -I -B pa19.py stage2            -> pa19_stage2.out / .json   (once; needs READY)

kappa = 1/2 and 5.41 FITTED; canonical / alt never pooled. SI unless marked. One thread."""
import os, sys, json, math, hashlib, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
PA18_JSON = os.path.join(HERE, "..", "PA18_light_fermion_regrade_measured_ellipticals", "pa18_stage2.json")
PA5_PY = os.path.join(HERE, "..", "PA5_pauli_limited_fermion_medium", "pa5.py")
PIN = {"pa18_stage2.json": "916114cafe5c9543effcefdd92c874f5780359111176d62881455196b3880735",
       "pa5.py": "aef1013573159e3154a09c4a5fed56ed670e968ae5e979f2b935dc18a86c30e5"}
PA5_LINES = ["return g * m ** 4 / (2 * (2 * math.pi) ** (3.0 if twin_T0 else 1.5) * HBAR ** 3)",
             "n0 = 3 * ZETA3 / (4 * math.pi ** 2) * g * (KB * TNU0 * xi / (HBAR * C_SI)) ** 3"]
FEET = ["canonical", "alt"]; SHARE = 5.41; LIMIT = 0.3

# ------------------------------------------------------------------ constants (PA5's values)
HBAR = 1.054571817e-34; KB = 1.380649e-23; C = 299792458.0; G = 6.67430e-11; EVJ = 1.602176634e-19
EVKG = 1.78266192e-36; MPC = 3.0856775814913673e22; ZETA3 = 1.2020569031595942
TCMB = 2.7255; TNU0 = (4 / 11) ** (1 / 3) * TCMB
RHOC_H2 = 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G)


def n0(g=2.0, T=TNU0): return 3 * ZETA3 / (4 * math.pi ** 2) * g * (KB * T / (HBAR * C)) ** 3           # m^-3
def m_abund(omega=0.1196): return omega * RHOC_H2 / n0() * C ** 2 / EVJ                                   # eV
def rho1(): return 7 * math.pi ** 2 / 240 * 2.0 * (KB * TNU0) ** 4 / (HBAR * C) ** 3                      # J m^-3, one thermal species


def coef_pa5(m_eV, g=2.0):
    """PA5's ceiling coefficient: rho_max = coef * sigma^3 (its line, twin off)."""
    m = m_eV * EVKG
    return g * m ** 4 / (2 * (2 * math.pi) ** 1.5 * HBAR ** 3)


def coef_Q(m_eV, g, fm, mutate=False):
    """Ceiling for g states and a largest early occupancy fm. PA5's frozen case is g = 2, fm = 1/2.
    MUTATE: scaled by g only."""
    m = m_eV * EVKG
    return (g / 2.0 if mutate else g * fm) * m ** 4 / ((2 * math.pi) ** 1.5 * HBAR ** 3)


C0 = 0.75 * (6 * math.pi ** 2) ** (1 / 3) * (3 * ZETA3 / (2 * math.pi ** 2)) ** (4 / 3) * 120 / (7 * math.pi ** 2)

# ------------------------------------------------------------------ quadrature
XG, WG = np.polynomial.legendre.leggauss(24)


def quad(fn, a, b, panels):
    e = np.linspace(a, b, panels + 1); h = (e[1:] - e[:-1]) / 2; c = (e[1:] + e[:-1]) / 2
    x = c[:, None] + h[:, None] * XG[None, :]
    return float(np.sum(h[:, None] * WG[None, :] * fn(x)))


def occ(x, eta): return 1.0 / (np.exp(np.clip(x - eta, -700.0, 700.0)) + 1.0)
def I(k, eta=0.0): return quad(lambda x: x ** k * occ(x, eta), 0.0, eta + 80.0, int(8 * (eta + 80.0)))


def c_family(eta):
    """Delta N needed / nu1^(4/3) for a g = 2 thermal shape with chemical potential eta = mu / T, the ceiling tied
    to its own largest occupancy fm = occ(0): (K / K_1) Q^(1/3), Q = 2 fm."""
    K = I(3, eta) / I(2, eta) ** (4 / 3); K1 = I(3) / I(2) ** (4 / 3)
    return K / K1 * (2.0 * float(occ(0.0, eta))) ** (1 / 3)


def floor_SI(m_ref, g, fm, mutate=False):
    """The floor at unit nu1, built step by step: the mass at which this fermion's ceiling equals PA5's at m_ref
    (bisection), the number density that then supplies what PA5's thermal species supplies at m_ref, the filled
    sea's energy density, in units of one thermal species."""
    target = coef_pa5(m_ref); lo, hi = math.log(m_ref) - 5.0, math.log(m_ref) + 5.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if coef_Q(math.exp(mid), g, fm, mutate) < target: lo = mid
        else: hi = mid
    m2 = math.exp(0.5 * (lo + hi)); n = n0() * m_ref / m2                     # equal m n
    pF = HBAR * (6 * math.pi ** 2 * n / (g * fm)) ** (1 / 3)                  # kg m/s
    rho_sea = g * fm * pF ** 4 * C / (8 * math.pi ** 2 * HBAR ** 3)           # J m^-3
    return rho_sea / rho1(), m2


def load():
    b18 = open(PA18_JSON, "rb").read(); b5 = open(PA5_PY, "rb").read()
    return json.loads(b18), b5.decode(), hashlib.sha256(b18).hexdigest(), hashlib.sha256(b5).hexdigest()


def foot_inputs(J, f):
    eg, ec = (J["per_foot"][f][r]["rest"]["edges"] for r in ("G", "C"))
    same = all(abs(eg[e]["R"][k] - ec[e]["R"][k]) < 1e-12 for e in ("m_high", "m_low") for k in eg[e]["R"]) and \
        all(abs(eg[e]["xi"]["xi=1"]["S"] - ec[e]["xi"]["xi=1"]["S"]) < 1e-12 for e in ("m_high", "m_low")) and \
        all(abs(eg[e]["m"] - ec[e]["m"]) < 1e-12 for e in ("m_high", "m_low"))
    return eg, same


def stage1(mutate):
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER); P_(f"PA19 stage 1 (controls){' MUTATE: the ceiling scaled by g only' if mutate else ''}. kappa = 1/2 and 5.41 FITTED. No floor at the real need is printed here.")
    J, t5, h18, h5 = load(); ck = {}; R = dict(banner=BANNER, lane="PA19", stage=1, mutate=mutate)
    # K1
    ck["K1_pins"] = bool(h18 == PIN["pa18_stage2.json"] and h5 == PIN["pa5.py"])
    ck["K1_pa5_lines"] = bool(all(s in t5 for s in PA5_LINES))
    mab = m_abund(); ck["K1_m_abund"] = bool(abs(mab / J["m_abund"]["xi=1"] - 1) <= 1e-9)
    P_(f"K1 pins {'match' if ck['K1_pins'] else 'DO NOT MATCH'}; PA5's two formula lines {'found verbatim' if ck['K1_pa5_lines'] else 'NOT FOUND'}; m_abund(1) {mab:.9f} eV (PA18 json {J['m_abund']['xi=1']:.9f})")
    printed = {"canonical": 0.82, "alt": 0.77}; R["K1"] = {}
    for f in FEET:
        eg, same = foot_inputs(J, f); e = eg["m_high"]; S1 = SHARE * e["m"] / mab; nu1 = e["R_median"] / S1
        okS = abs(S1 / e["xi"]["xi=1"]["S"] - 1) <= 1e-9; okP = round(nu1 ** (4 / 3), 2) == printed[f]
        ck[f"K1_S1_{f}"] = bool(okS); ck[f"K1_thermal_{f}"] = bool(okP); ck[f"K1_rows_agree_{f}"] = bool(same)
        R["K1"][f] = dict(S1=S1, nu1=nu1, thermal_need=nu1 ** (4 / 3))
        P_(f"   [{f}] m_high {e['m']:.4f} eV; S1 {S1:.6f} (json {e['xi']['xi=1']['S']:.6f}) {'PASS' if okS else 'FAIL'}; thermal family needs nu1^(4/3) = {nu1 ** (4 / 3):.4f} (PA18 printed {printed[f]}) {'PASS' if okP else 'FAIL'}; rows G and C {'agree' if same else 'DIFFER'}")
    # K2
    i2, i3 = I(2), I(3); a2, a3 = 1.5 * ZETA3, 7 * math.pi ** 4 / 120
    s2 = quad(lambda x: x ** 2, 0.0, 1.0, 8); s3 = quad(lambda x: x ** 3, 0.0, 1.0, 8)
    Ksea = (2 / (2 * math.pi ** 2)) ** (-1 / 3) * (0.5 * s3) / (0.5 * s2) ** (4 / 3)       # g = 2, fm = 1/2: Q = 1
    K1_ = (2 / (2 * math.pi ** 2)) ** (-1 / 3) * i3 / i2 ** (4 / 3)
    c0q = Ksea / K1_
    ck["K2_I2"] = bool(abs(i2 / a2 - 1) <= 1e-9); ck["K2_I3"] = bool(abs(i3 / a3 - 1) <= 1e-9)
    ck["K2_sea"] = bool(abs(s2 * 3 - 1) <= 1e-9 and abs(s3 * 4 - 1) <= 1e-9); ck["K2_c0"] = bool(abs(c0q / C0 - 1) <= 1e-9)
    P_(f"K2 thermal integrals by quadrature: I2 {i2:.12f} ((3/2) zeta(3) {a2:.12f}), I3 {i3:.12f} (7 pi^4 / 120 {a3:.12f}); sea 1/3, 1/4: {s2:.12f}, {s3:.12f}; c0 from quadratures {c0q:.10f}, closed form {C0:.10f} -> {'PASS' if all(ck[k] for k in ('K2_I2', 'K2_I3', 'K2_sea', 'K2_c0')) else 'FAIL'}")
    R["c0"] = C0
    # K3
    random.seed(19); least = float("inf"); nbelow = 0; N3 = 5000
    for j in range(N3):
        g = random.choice([1, 2, 4, 6, 12]); fm = random.uniform(0.05, 1.0); nb = random.randint(3, 40)
        edges = sorted(random.uniform(0.0, 1.0) for _ in range(nb + 1)); edges[0] = 0.0
        if j % 5 == 0:                                   # near the sea: full low bins, a little above
            k = random.randint(1, nb); vals = [fm if i < k else fm * random.uniform(0.0, 0.05) for i in range(nb)]
        else:
            vals = [random.uniform(0.0, fm) for _ in range(nb)]
        n = g / (2 * math.pi ** 2) * sum(v * (edges[i + 1] ** 3 - edges[i] ** 3) / 3 for i, v in enumerate(vals))
        rho = g / (2 * math.pi ** 2) * sum(v * (edges[i + 1] ** 4 - edges[i] ** 4) / 4 for i, v in enumerate(vals))
        if n <= 0: continue
        ratio = rho / (0.75 * (6 * math.pi ** 2) ** (1 / 3) * n ** (4 / 3) * (g * fm) ** (-1 / 3))
        least = min(least, ratio); nbelow += ratio < 1 - 1e-12
    ck["K3_floor_is_a_floor"] = bool(nbelow == 0)
    P_(f"K3 {N3} random admissible occupancies (one in five near the sea): rho / rho_sea least {least:.6f}; below 1: {nbelow} -> {'PASS' if nbelow == 0 else 'FAIL'}")
    R["K3_least"] = least
    # K4
    cases = [(2, 0.5), (2, 1.0), (1, 1.0), (4, 0.25), (6, 0.1), (12, 1.0)]; vals = []
    mref = J["per_foot"]["canonical"]["G"]["rest"]["edges"]["m_high"]["m"]
    for g, fm in cases:
        v, m2 = floor_SI(mref, g, fm, mutate); vals.append(v)
        P_(f"   K4 (g {g}, f_m {fm}): shifted top mass {m2:.4f} eV; floor at unit nu1 {v:.12f} (c0 {C0:.12f}; ratio {v / C0:.12f})")
    ck["K4_Q_cancels"] = bool(all(abs(v / C0 - 1) <= 1e-12 for v in vals))
    cf0, cf200 = c_family(0.0), c_family(200.0)
    ck["K4_family_mu0"] = bool(abs(cf0 - 1) <= 1e-12); ck["K4_family_mu200"] = bool(abs(cf200 / C0 - 1) <= 1e-3)
    P_(f"K4 Q cancels -> {'PASS' if ck['K4_Q_cancels'] else 'FAIL'}; thermal family with a chemical potential: ratio at mu = 0 {cf0:.12f} ({'PASS' if ck['K4_family_mu0'] else 'FAIL'}); at mu / T = 200 {cf200:.6f} against c0 {C0:.6f} ({'PASS' if ck['K4_family_mu200'] else 'FAIL'})")
    R["K4"] = dict(cases=[list(c) for c in cases], values=vals, family_mu0=cf0, family_mu200=cf200)
    ok = all(ck.values()); R["checks"] = ck; R["ready"] = bool(ok)
    P_(f"checks {ck}")
    P_(f"STAGE 1: {'READY' if ok else 'NOT READY'}" + (" (MUTATE run: NOT READY is the expected outcome; K4_Q_cancels must be False)" if mutate else ""))
    tag = "_MUTATE" if mutate else ""
    open(os.path.join(HERE, f"pa19_stage1{tag}.out"), "w").write("\n".join(OUT) + "\n")
    if not mutate: json.dump(R, open(os.path.join(HERE, "pa19_stage1.json"), "w"), indent=1)


def stage2():
    p2 = os.path.join(HERE, "pa19_stage2.json")
    if os.path.exists(p2): sys.exit("pa19_stage2.json exists: stage 2 runs once.")
    s1 = json.load(open(os.path.join(HERE, "pa19_stage1.json")))
    if not s1.get("ready"): sys.exit("stage 1 is NOT READY: no word.")
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    J, t5, h18, h5 = load(); mab = m_abund(); R = dict(banner=BANNER, lane="PA19", stage=2, c0=C0, limit=LIMIT, per_foot={})
    P_(BANNER); P_("PA19 stage 2 (run once). kappa = 1/2 and 5.41 FITTED; canonical / alt never pooled. A pass would not be an adoption.")
    P_(f"c0 = {C0:.6f}: the filled sea carries {C0:.3f} of the radiation of the thermal shape that supplies the same clusters, for every g and every largest occupancy.")
    etas = [0, 1, 2, 3, 5, 10, 20, 50, 200]; fam = {e: c_family(float(e)) for e in etas}
    F_SIG3 = (2 / 3) ** 1.5; F_DEG = 2 * (2 * math.pi) ** 1.5 * 5 ** 1.5 / (6 * math.pi ** 2)
    ngam = 2 * ZETA3 / math.pi ** 2 * (KB * TCMB / (HBAR * C)) ** 3
    for f in FEET:
        eg, same = foot_inputs(J, f); e = eg["m_high"]; S1 = SHARE * e["m"] / mab; nu1 = e["R_median"] / S1
        fl = C0 * nu1 ** (4 / 3)
        F1 = f"FLOOR EXCEEDS THE LIMIT (factor {fl / LIMIT:.3g})" if fl > LIMIT else f"FLOOR WITHIN THE LIMIT (margin {LIMIT / fl:.3g})"
        per = {k: C0 * (v / S1) ** (4 / 3) for k, v in e["R"].items()}; k7 = sum(v > LIMIT for v in per.values())
        P_(f"[{f}] window top {e['m']:.3f} eV; need (median) {e['R_median']:.3f} per baryon, thermal supply at xi = 1 {S1:.3f}; nu1 {nu1:.4f}; thermal family needs Delta N_eff {nu1 ** (4 / 3):.3f}")
        P_(f"   F1 Delta N_floor = {fl:.4f} against {LIMIT} -> {F1}")
        P_(f"   F2 per cluster: " + ", ".join(f"{k} {v:.3f}" for k, v in sorted(per.items(), key=lambda kv: kv[1])) + f" -> {k7} of 7 above {LIMIT}")
        D = dict(m_high=e["m"], R_median=e["R_median"], S1=S1, nu1=nu1, thermal_need=nu1 ** (4 / 3), floor=fl, F1=F1, exceeds=bool(fl > LIMIT),
                 per_cluster=per, F2_k=int(k7), rows_agree=bool(same))
        # I1
        P_("   I1 thermal shape with a chemical potential (g 2; ceiling tied to its own largest occupancy): mu / T -> Delta N needed: " +
           ", ".join(f"{k}: {fam[k] * nu1 ** (4 / 3):.3f}" for k in etas))
        under = [k for k in etas if fam[k] * nu1 ** (4 / 3) <= LIMIT]
        D["I1"] = {str(k): fam[k] * nu1 ** (4 / 3) for k in etas}; D["I1_least_mu_under"] = (under[0] if under else None)
        # I2
        eta_star = (LIMIT / fl) ** 3
        P_(f"   I2 halos at a fraction eta of the ceiling: floor x eta^(1/3); eta 0.5 -> {fl * 0.5 ** (1 / 3):.3f}; under {LIMIT} needs eta <= {eta_star:.3f} (window top then {e['m'] * eta_star ** -0.25:.2f} eV x Q^(-1/4))")
        D["I2_eta_star"] = eta_star
        # I3
        a_s3, a_deg = fl * F_SIG3 ** (1 / 3), fl * F_DEG ** (1 / 3)
        per_s3 = {k: v * F_SIG3 ** (1 / 3) for k, v in per.items()}; k7s = sum(v > LIMIT for v in per_s3.values())
        P_(f"   I3 PA5's alternatives: sigma = V_c / sqrt(3) -> {a_s3:.3f} ({k7s} of 7 clusters above {LIMIT}; least {min(per_s3.values()):.3f}); degenerate halo shape -> {a_deg:.3f}; g_f 4 and g_f 1 -> {fl:.3f} (unchanged)")
        D["I3"] = dict(sigma_sqrt3=a_s3, sigma_sqrt3_k=int(k7s), sigma_sqrt3_least=min(per_s3.values()), degenerate_halo=a_deg, edges={})
        P4 = J["per_foot"][f]["G"]["W1"]["P4"]
        for key in ("i_D", "ii_U", "ii_D"):
            w = P4.get(key, {}); lo, hi = w.get("m_low"), w.get("m_high")
            if lo is not None and hi is not None and lo <= hi:
                v = C0 * (e["R_median"] / (SHARE * hi / mab)) ** (4 / 3)
                note = "" if key.startswith("i_") else " (need of reading (i) used: reading (ii) has no need in the json)"
                P_(f"      other top edge {key} (row G): {hi:.3f} eV -> floor {v:.3f}{note}"); D["I3"]["edges"][key] = dict(m_high=hi, floor=v)
            else:
                P_(f"      other top edge {key} (row G): no window in PA18's json; not evaluated"); D["I3"]["edges"][key] = None
        # I4
        el = eg["m_low"]; fl_low = C0 * (el["R_median"] / (SHARE * el["m"] / mab)) ** (4 / 3)
        P_(f"   I4 at m_low {el['m']:.3f} eV: floor {fl_low:.3f}"); D["I4_floor_m_low"] = fl_low
        # I5
        D["I5"] = {}
        for Q in (1.0, 2.0):
            n = nu1 * Q ** 0.25 * n0(); m2 = e["m"] * Q ** -0.25
            pFc = HBAR * (6 * math.pi ** 2 * n / Q) ** (1 / 3) * C / EVJ                       # eV today
            P_(f"   I5 Q = g f_m = {Q:.0f}: mass at the top {m2:.2f} eV; number today {n * 1e-6:.1f} cm^-3 = {n / ngam:.3f} per photon; top momentum today {pFc:.3e} eV/c; relativistic by the Pauli principle alone above 1 + z = {m2 / pFc:.3g}")
            D["I5"][f"Q{Q:.0f}"] = dict(m_top=m2, n_cm3=n * 1e-6, per_photon=n / ngam, pF_eV=pFc, one_plus_z_rel=m2 / pFc)
        R["per_foot"][f] = D
    both = all(R["per_foot"][f]["exceeds"] for f in FEET); k_all = [R["per_foot"][f]["F2_k"] for f in FEET]
    if both:
        tail = "ROBUST ACROSS CLUSTERS" if all(k == 7 for k in k_all) else f"FRAGILE ({k_all[0]} / {k_all[1]} of 7)"
        line = f"NO MOMENTUM DISTRIBUTION MEETS BUDGET AND RADIATION TOGETHER; {tail}"
    else:
        feet = [f for f in FEET if not R["per_foot"][f]["exceeds"]]
        line = "A COLD-PACKED RELIC IS NOT STOPPED BY RADIATION on " + ", ".join(feet) + " (least mu / T under the line: " + ", ".join(str(R["per_foot"][f]["I1_least_mu_under"]) for f in feet) + ")"
    R["first_line"] = line
    P_(f"FIRST LINE: {line} (class: halos filled to the fermion's own phase-space ceiling; population present when the 0.3 line is read; clusters hold at most the cosmic share). "
       f"Floor {R['per_foot']['canonical']['floor']:.3f} / {R['per_foot']['alt']['floor']:.3f} against {LIMIT}.")
    json.dump(R, open(p2, "w"), indent=1)
    open(os.path.join(HERE, "pa19_stage2.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("stage1", "stage2"): sys.exit(__doc__)
    if sys.argv[1] == "stage1": stage1("--mutate" in sys.argv)
    else: stage2()

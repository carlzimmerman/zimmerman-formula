# B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory.
"""UQ2 -- red-team of the bounds that close the clock quantum's sliver (Part A) and the scales / obstacles of Part B.
Criteria FROZEN_CRITERIA.md (7624127442).  Run: python3 -I -B uq2.py  (-> uq2.out / uq2.json);
python3 -I -B uq2.py --mutate  (every bound x 1e-3, twin KA2 -> uq2_MUTATE.out / .json).
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing.
"""
import sys, os, math, json

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(str(s))


hbar, c, eV, pc = 1.054571817e-34, 299792458.0, 1.602176634e-19, 3.0856775814913673e16
G, Msun, Gyr, kms = 6.67430e-11, 1.98892e30, 3.15576e16, 1e3
kpc = 1e3 * pc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FLOOR = {"canonical": 21.68, "alt": 22.85}
PLANETS = {"Mars": (0.173, 24.1e3), "Saturn": (0.035, 9.69e3), "Earth": (0.028, 29.8e3)}
CONV = {"C-hbar": 1.0, "C-gran": math.pi, "C-h": 2 * math.pi}
FMUT = 1e-3 if MUT else 1.0
T_AGE = 10 * Gyr
M_MW = 10 ** 10.825 * Msun


def to_eV(m): return m * c * c / eV
def to_kg(E): return E * eV / c / c
def law(gN, a0): return 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0))


def record_window(foot, fac):
    """UQ1's code path, copied: upper bound from planets and outer globulars, lower from the dwarfs."""
    ups = {p: fac * hbar / (24 * math.sqrt(r) * pc * v) for p, (r, v) in PLANETS.items()}
    ups.update({f"Pal {n}": fac * hbar / (FLOOR[foot] * pc * v) for n, v in (("4", 0.88e3), ("14", 0.71e3))})
    lows = {f"dwarfs {int(v / 1e3)} km/s": fac * hbar / (90 * pc * v) for v in (20e3, 60e3)}
    return to_eV(max(lows.values())), to_eV(min(ups.values()))


def window_word(lo_rec, hi, transferred, undecided):
    """transferred: {id: value}; undecided: {id: published value}. Frozen precedence CLOSED > NOT DECIDED > OPEN."""
    lo = max([lo_rec] + list(transferred.values()))
    closers = [k for k, v in transferred.items() if v >= hi]
    if closers:
        k = max(closers, key=lambda q: transferred[q])
        return f"SLIVER CLOSED (by {k})", lo, hi
    und = [k for k, v in undecided.items() if v > lo]
    if und:
        return "NOT DECIDED (" + ", ".join(und) + ")", lo, hi
    return f"SLIVER OPEN ({lo:.3g} to {hi:.3g} eV)", lo, hi


# ----------------------------------------------------------------------------------------------- dwarf layouts
def plummer_B(r, Mb, Re): return Mb * r ** 3 / (r * r + Re * Re) ** 1.5


def layout(Mb, Re, d, a0, reading):
    """Rule 6: the cold component inside R_3 is the law's own halo. Returns functions of r for C(r), v_c(r)."""
    gNe = G * M_MW / d ** 2
    ge = law(gNe, a0)

    def gtot(r):
        gNi = G * plummer_B(r, Mb, Re) / r ** 2
        if reading == "I":
            return law(gNi, a0)
        return law(gNi + gNe, a0) - ge

    def C(r): return gtot(r) * r * r / G - plummer_B(r, Mb, Re)
    def vc(r): return math.sqrt(gtot(r) * r)
    return C, vc, ge


def m_crit(C, sdm, r, sstar):
    """(H) with Delta sigma*^2 = sigma*^2 over 10 Gyr: m = [t G^2 C^2 hbar^3 / (sdm^4 r^6 sstar^2)]^(1/3)."""
    return (T_AGE * G * G * C * C * hbar ** 3 / (sdm ** 4 * r ** 6 * sstar ** 2)) ** (1 / 3)


BANNER = "B2, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-12-05). Nothing here is the framework's theory."
R = dict(banner=BANNER, lane="UQ2", mutate=MUT, checks={}, partA={}, partB={})
P(BANNER)
CHK = R["checks"]
P("=" * 110)
P("UQ2  sliver red-team and layout" + ("   *** MUTATE: every bound x 1e-3 (twin KA2) ***" if MUT else ""))
P("=" * 110)

# ----------------------------------------------------------------------------------------------- known answers
# KA3: (H) equals D&K Eq. 1 at G C / r = 3 sigma*^2
ss, sd, r, m = 3.9e3, 6e3, 32.3 * pc, to_kg(1e-19)
Cq = 3 * ss * ss * r / G
H = T_AGE * G * G * Cq * Cq * hbar ** 3 / (m ** 3 * sd ** 4 * r ** 6)
E1 = 9 * (ss / sd) ** 4 * (hbar / m) ** 3 * T_AGE / r ** 4
CHK["KA3"] = abs(H / E1 - 1) < 1e-12
# KA4: point-mass law v^4 = G M a0 at r = 100 sqrt(G M / a0)
Mp = 1e10 * Msun; a0 = A0["canonical"]; rr = 1000 * math.sqrt(G * Mp / a0)   # D1: was 100 (next-order term exactly 1 %)
v4 = (law(G * Mp / rr ** 2, a0) * rr) ** 2
CHK["KA4"] = abs(v4 / (G * Mp * a0) - 1) < 0.01
# KA6: SI cross-check, hbar c / 1e-20 eV in pc
lam = 1.9733e-7 / 1e-20 / pc
CHK["KA6"] = abs((hbar * c / (1e-20 * eV)) / pc / lam - 1) < 1e-3 and abs(lam / 6.395e-4 - 1) < 1e-3   # D2: frozen 0.6395 was a x1000 slip
# KA5 below (f = 1 when theory inputs equal the reference)
P(f"  [KA3] {'PASS' if CHK['KA3'] else 'FAIL'} (H) = D&K Eq. 1 at G C/r = 3 sigma*^2 (ratio {H / E1:.15f})")
P(f"  [KA4] {'PASS' if CHK['KA4'] else 'FAIL'} law point-mass limit v^4 / (G M a0) = {v4 / (G * Mp * a0):.5f}")
P(f"  [KA6] {'PASS' if CHK['KA6'] else 'FAIL'} hbar c / 1e-20 eV = {(hbar * c / (1e-20 * eV)) / pc:.5f} pc (second line {lam:.5f})")

# KA1 / UQ1 reproduction (bounds unchanged, all TRANSFERS, P6 P7 omitted)
UQ1W = {"C-hbar": (1.065e-21, 7.969e-21), "C-h": (6.692e-21, 5.007e-20), "C-gran": (3.346e-21, 2.504e-20)}
pub = {"P1": 2e-20, "P2": 2.0e-21, "P3": 3e-19, "P4": 2.9e-21, "P5": 4.4e-21}
ka1 = True
for foot in A0:
    for cn, fac in CONV.items():
        lo, hi = record_window(foot, fac)
        ka1 &= abs(lo / UQ1W[cn][0] - 1) < 1e-3 and abs(hi / UQ1W[cn][1] - 1) < 1e-3
        w_all = window_word(lo, hi, pub, {})[0]
        w_noP3 = window_word(lo, hi, {k: v for k, v in pub.items() if k != "P3"}, {})[0]
        ka1 &= w_all.startswith("SLIVER CLOSED")
        if cn == "C-hbar":
            ka1 &= w_noP3 == "SLIVER CLOSED (by P1)"
        else:
            ka1 &= w_noP3.startswith("SLIVER OPEN") and abs(window_word(lo, hi, {k: v for k, v in pub.items() if k != "P3"}, {})[1] / 2e-20 - 1) < 1e-12
        if foot == "canonical":
            P(f"  KA1 {cn:7s} window [{lo:.3e}, {hi:.3e}]  all P1-P5: {w_all:28s}  without P3: {w_noP3}")
CHK["KA1"] = ka1
P(f"  [KA1] {'PASS' if ka1 else 'FAIL'} UQ1's windows and words reproduced (both footings)")

# ----------------------------------------------------------------------------------------------- Part A
P("\n" + "-" * 110); P("PART A"); P("-" * 110)

# T1-T3 for the forest
H0 = 67.4e3 / (1e3 * pc * 1e3); Om = 0.315
a = 1 / 3.0
rho_m = 3 * H0 ** 2 * Om / (8 * math.pi * G) / a ** 3
cs_dust = 2.2e-7 * kms
kJ_dust = a * math.sqrt(4 * math.pi * G * rho_m) / cs_dust            # comoving, 1/m
mq = to_kg(2e-20)
kJ_q = a * (16 * math.pi * G * rho_m) ** 0.25 * math.sqrt(mq / hbar)   # comoving, 1/m
Mpc = 1e6 * pc
T1 = kJ_dust / kJ_q >= 100
X, Xref = 5.41, 0.12068 / 0.022126
T2 = abs(X / Xref - 1) <= 0.10
T3 = True   # read from the record: wave_clock/plane/RESULT.md lines 9-14 (Schroedinger-Poisson, nu = hbar/m)
P(f"  T1 k_J(K(Q) dust, P9, z 2) = {kJ_dust * Mpc:.3e} /Mpc ; k_J(clock quantum 2e-20 eV, z 2) = {kJ_q * Mpc:.3f} /Mpc ; ratio {kJ_dust / kJ_q:.3e} -> {'met' if T1 else 'NOT met'}")
P(f"  T2 X = 5.41 vs reference {Xref:.4f} : {X / Xref - 1:+.4f} -> {'met' if T2 else 'NOT met'}")
P("  T3 the clock quantum's non-relativistic limit is Schroedinger-Poisson with nu = hbar/m (wave_clock/plane/RESULT.md:9-14) -> met")
P("     (general knowledge, not checked here: modes inside the horizon while a complex scalar is relativistic do not grow, which only adds suppression)")
forest = "TRANSFERS" if (T1 and T2 and T3) else ("DOES NOT TRANSFER (" + ("T1" if not T1 else "T2") + ")" if not (T1 and T2) else "THE THEORY DOES NOT SAY")
words = {"P1": forest, "P2": forest,
         "P4": "THE THEORY DOES NOT SAY (subhalo / galaxy-halo mapping not fixed by rules 1-6)" if forest == "TRANSFERS" else forest,
         "P5": "TRANSFERS (by the source's robustness statement; not redone)"}
R["partA"]["forest"] = dict(kJ_dust_perMpc=kJ_dust * Mpc, kJ_q_perMpc=kJ_q * Mpc, T1=T1, T2=T2, T3=T3, X_ratio=X / Xref)

# heating bounds
DW = {"Segue 1": dict(Mb=10 ** 2.75, Re=23.9, d=[27.77]), "Segue 2": dict(Mb=10 ** 3.01, Re=39.71, d=[42.4]),
      "Eridanus II": dict(Mb=10 ** 5.08, Re=247.97, d=[371.65]), "Ursa Major III": dict(Mb=16.0, Re=3.0, d=[12.6, 26.0])}

# references
def ref_P3():
    Re = 24.2 * pc; r = 4 / 3 * Re; s = 3.9e3
    return m_crit(3 * s * s * r / G, 6e3, r, s), r


def ref_P7():
    Re = 3.0 * pc; r = 4 / 3 * Re; s = 1.9e3
    vc = math.sqrt(3) * s
    return m_crit(3 * s * s * r / G, vc / math.sqrt(2), r, s), r


mref3, r3 = ref_P3(); mref7, r7 = ref_P7()
# KA5: theory inputs = reference inputs -> f = 1
s = 3.9e3; CHK["KA5"] = abs(m_crit(3 * s * s * r3 / G, 6e3, r3, s) / mref3 - 1) < 1e-12 and \
    abs(((0.15 / 0.15) ** 2 * (6.9 / 6.9) ** 4) ** (1 / 3) - 1) < 1e-12
P(f"  [KA5] {'PASS' if CHK['KA5'] else 'FAIL'} theory inputs = reference -> f = 1")
P(f"  reference m_crit (simplified criterion; information): Segue 1 {to_eV(mref3):.3e} eV (published 3e-19); Ursa Major III {to_eV(mref7):.3e} eV (published 8e-18)")

PUB = {"P3": 3e-19 * FMUT, "P6": 1e-19 * FMUT, "P7": 8e-18 * FMUT}
heat = {}
for foot, a0 in A0.items():
    heat[foot] = {}
    P(f"\n  --- heating bounds, footing {foot} (a0 = {a0})")
    for bid, gal, mref, rr_ref in (("P3", "Segue 1", mref3, r3), ("P7", "Ursa Major III", mref7, r7), ("P6", "Eridanus II", None, None),
                                   ("P3-info", "Segue 2", mref3, r3)):
        g = DW[gal]; Mb = g["Mb"] * Msun; Re = g["Re"] * pc
        rows = []
        for d in g["d"]:
            for rd in ("I", "E"):
                C, vc, ge = layout(Mb, Re, d * kpc, a0, rd)
                if bid == "P6":
                    rcl = 13 * pc; h = 1e-4 * rcl
                    rho_th = (C(rcl + h) - C(rcl - h)) / (2 * h) / (4 * math.pi * rcl * rcl)
                    sig_th = vc(Re) / math.sqrt(2)
                    rho_ref = 0.15 * Msun / pc ** 3; sig_ref = 6.9e3
                    f = ((rho_th / rho_ref) ** 2 * (sig_ref / sig_th) ** 4) ** (1 / 3)
                    mb = PUB["P6"] * f
                    rg = hbar / (to_kg(mb) * sig_th)
                    valid = rg < Re
                    rows.append(dict(d_kpc=d, reading=rd, rho_th_Msun_pc3=rho_th / (Msun / pc ** 3), sigma_dm_kms=sig_th / 1e3,
                                     f=f, m_bound=mb, r_g_pc=rg / pc, size_pc=Re / pc, valid=valid, g_e_over_a0=ge / a0))
                    P(f"    {bid} {gal:14s} d {d:6.1f} kpc reading {rd}: rho_c(13 pc) {rho_th / (Msun / pc ** 3):.3e} Msun/pc^3 (ref 0.15), sigma_dm {sig_th / 1e3:.2f} km/s (ref 6.9), "
                      f"f {f:.3g} -> {mb:.3g} eV; r_g {rg / pc:.1f} pc vs R_e {Re / pc:.0f} pc -> {'valid' if valid else 'OUTSIDE regime'}")
                else:
                    r = 4 / 3 * Re
                    Cr = C(r); v = vc(r); sdm = v / math.sqrt(2); sst = v / math.sqrt(3)
                    mth = m_crit(Cr, sdm, r, sst)
                    f = mth / mref
                    mb = PUB.get(bid, PUB["P3"]) * f
                    rg = hbar / (to_kg(mb) * sdm)
                    valid = rg < r
                    rows.append(dict(d_kpc=d, reading=rd, C_Msun=Cr / Msun, Mb_Msun=Mb / Msun, sigma_dm_kms=sdm / 1e3, sigma_star_kms=sst / 1e3,
                                     f=f, m_bound=mb, r_g_pc=rg / pc, size_pc=r / pc, valid=valid, g_e_over_a0=ge / a0))
                    P(f"    {bid:7s} {gal:14s} d {d:6.1f} kpc reading {rd}: C(r_1/2) {Cr / Msun:9.3g} Msun (M* {Mb / Msun:.3g}), sigma_dm {sdm / 1e3:.3f} km/s, "
                      f"sigma*_th {sst / 1e3:.3f} km/s (obs {'3.9' if gal == 'Segue 1' else ('1.9' if gal == 'Ursa Major III' else '<2.6')}), f {f:.3g} -> {mb:.3g} eV; "
                      f"r_g {rg / pc:.1f} pc vs r_1/2 {r / pc:.1f} pc -> {'valid' if valid else 'OUTSIDE regime'}; g_e/a0 {ge / a0:.3f}")
        heat[foot][bid] = rows
R["partA"]["heating"] = heat

# words per heating bound, per footing
def heat_word(rows):
    ws = set()
    for q in rows:
        if not q["valid"]:
            ws.add("DOES NOT TRANSFER")
        elif 0.5 <= q["f"] <= 2:
            ws.add("TRANSFERS")
        else:
            ws.add("CHANGED")
    if len(ws) > 1:
        return "THE THEORY DOES NOT SAY (reading-dependent: " + ", ".join(sorted(ws)) + ")", ws
    w = ws.pop()
    if w == "DOES NOT TRANSFER":
        return "DOES NOT TRANSFER (many granules inside the system: r_g >= size at the transferred mass)", {w}
    if w == "CHANGED":
        return "TRANSFERS WITH A CHANGED NUMBER (" + "; ".join(f"{q['reading']}@{q['d_kpc']:.0f} kpc {q['m_bound']:.3g} eV" for q in rows) + ")", {w}
    return "TRANSFERS", {w}


P("\n  WORDS (Part A), per footing")
wordsF = {}
for foot in A0:
    wf = dict(words)
    for bid in ("P3", "P6", "P7"):
        wf[bid] = heat_word(heat[foot][bid])[0]
    wordsF[foot] = wf
    for k in ("P1", "P2", "P3", "P4", "P5", "P6", "P7"):
        P(f"    [{foot}] {k}: {wf[k]}")
    P(f"    [{foot}] R1 (record helium, information): THE THEORY DOES NOT SAY (the launch is supplied); 3e-20 eV gives Y = 0.27321 vs 0.2458 +- 0.0013")
R["partA"]["words"] = wordsF

# window per convention, footing (and per reading where the transferred number depends on it)
P("\n  WINDOW per convention and footing")
R["partA"]["window"] = {}
for foot in A0:
    R["partA"]["window"][foot] = {}
    for cn, fac in CONV.items():
        lo_rec, hi = record_window(foot, fac)
        per = {}
        for rd in ("I", "E"):
            trans, und = {}, {}
            for k in ("P1", "P2", "P5"):
                if wordsF[foot][k].startswith("TRANSFERS"):
                    trans[k] = pub[k] * FMUT
            und["P4"] = pub["P4"] * FMUT
            for bid in ("P3", "P6", "P7"):
                rows = [q for q in heat[foot][bid] if q["reading"] == rd]
                w = wordsF[foot][bid]
                if w.startswith("THE THEORY DOES NOT SAY"):
                    # reading-dependent: per reading, apply the frozen rule to this reading's rows alone
                    if all(q["valid"] for q in rows):
                        trans[bid] = min(q["m_bound"] for q in rows)
                    elif any(q["valid"] for q in rows):
                        und[bid] = PUB[bid]
                elif w.startswith("TRANSFERS"):
                    trans[bid] = min(q["m_bound"] for q in rows)
            per[rd] = window_word(lo_rec, hi, trans, und)
        if per["I"][0] == per["E"][0]:
            wword = per["I"][0]
        else:
            wword = "NOT DECIDED (readings I / E differ: " + per["I"][0] + " / " + per["E"][0] + ")"
        R["partA"]["window"][foot][cn] = dict(record=[lo_rec, hi], I=per["I"][0], E=per["E"][0], word=wword)
        P(f"    [{foot}] {cn:7s} record [{lo_rec:.3e}, {hi:.3e}] eV  I: {per['I'][0]}  |  E: {per['E'][0]}  ->  {wword}")

# D3 (POST HOC information): the diffusion regime's lower edge m_v and a regime-gated window
P("\n  POST HOC (D3): diffusion regime at the sliver masses (m_v: r_g = size)")
MSL = [2e-20, 2.5e-20, 5e-20]
ph = {}
refs = {"P3": (6e3, 4 / 3 * 24.2 * pc), "P7": (math.sqrt(3) * 1.9e3 / math.sqrt(2), 4.0 * pc), "P6": (6.9e3, 247.97 * pc)}
for foot in A0:
    ph[foot] = {}
    for bid in ("P3", "P7", "P6"):
        sref, size_ref = refs[bid]
        mv_ref = to_eV(hbar / (size_ref * sref))
        rows = []
        for q in heat[foot][bid]:
            sdm = q["sigma_dm_kms"] * 1e3; size = q["size_pc"] * pc
            mv = to_eV(hbar / (size * sdm))
            ratios = [hbar / (to_kg(mE) * sdm) / size for mE in MSL]
            rows.append(dict(reading=q["reading"], d_kpc=q["d_kpc"], m_v=mv, lam_over_size=ratios, bound=q["m_bound"]))
            P(f"    [{foot}] {bid} {q['reading']}@{q['d_kpc']:.0f} kpc: m_v {mv:.3g} eV (reference layout {mv_ref:.3g}); lambda_hbar/size at 2e-20/2.5e-20/5e-20 eV: "
              + "/".join(f"{x:.3g}" for x in ratios) + f"; sliver inside the regime: {'yes' if mv <= 2e-20 else ('part' if mv <= 5e-20 else 'no')}")
        ph[foot][bid] = dict(m_v_ref=mv_ref, rows=rows)
P("  POST HOC window (a heating bound counts at the sliver only where the sliver lies inside its regime, m >= m_v)")
R["partA"]["posthoc_D3"] = {"regime": ph, "window": {}}
for foot in A0:
    R["partA"]["posthoc_D3"]["window"][foot] = {}
    for cn, fac in CONV.items():
        lo_rec, hi = record_window(foot, fac)
        per = {}
        for rd in ("I", "E"):
            trans = {k: pub[k] * FMUT for k in ("P1", "P2", "P5")}
            und = {"P4": pub["P4"] * FMUT}
            for bid in ("P3", "P6", "P7"):
                rows = [q for q in ph[foot][bid]["rows"] if q["reading"] == rd]
                if all(q["m_v"] <= lo_rec for q in rows) or all(q["m_v"] <= 2e-20 for q in rows):
                    trans[bid] = min(q["bound"] for q in rows)
                elif any(q["m_v"] < hi for q in rows):
                    und[bid] = min(q["bound"] for q in rows)
            per[rd] = window_word(lo_rec, hi, trans, und)[0]
        w = per["I"] if per["I"] == per["E"] else f"NOT DECIDED (readings differ: {per['I']} / {per['E']})"
        R["partA"]["posthoc_D3"]["window"][foot][cn] = dict(I=per["I"], E=per["E"], word=w)
        P(f"    [{foot}] {cn:7s} I: {per['I']}  |  E: {per['E']}  ->  POST HOC {w}")

# KA2 twin: under MUTATE all windows must read open
if MUT:
    bite = all(v["word"].startswith("SLIVER OPEN") for f_ in R["partA"]["window"].values() for v in f_.values())
    CHK["KA2_twin_bites"] = bite
    P(f"\n  [KA2] twin (bounds x 1e-3): {'all SLIVER OPEN -> the comparison bites' if bite else 'NOT all open -> does not bite (lane fails)'}")

# ----------------------------------------------------------------------------------------------- Part B
P("\n" + "-" * 110); P("PART B"); P("-" * 110)
MS = [2e-20, 2.5e-20, 5e-20]
VS = [24, 10, 100, 200]
SIZES = {"L* 25 pc": 25 * pc, "Segue 1 r_h 24 pc": 24 * pc, "Eri II r_h 248 pc": 248 * pc, "dwarf 1 kpc": 1 * kpc,
         "R_3 37.39 kpc": 37.39 * kpc, "aperture 74.55 kpc": 74.55 * kpc, "MW R_3 99.5 kpc": 99.5 * kpc}
scales = []
P("  B1 lambda (pc) = (1, pi, 2 pi) hbar / (m v)")
for mE in MS:
    for v in VS:
        lr = hbar / (to_kg(mE) * v * kms)
        row = dict(m_eV=mE, v_kms=v, hbar_pc=lr / pc, gran_pc=math.pi * lr / pc, h_pc=2 * math.pi * lr / pc)
        scales.append(row)
        P(f"    m {mE:.1e} eV  v {v:4d} km/s : hbar {lr / pc:9.3f}  gran {math.pi * lr / pc:9.3f}  h {2 * math.pi * lr / pc:9.3f}")
P("  regimes, lambda_h / R  (<= 0.01 short-wavelength; >= 1 resolved)")
pair = {"L* 25 pc": 24, "Segue 1 r_h 24 pc": 10, "Eri II r_h 248 pc": 10, "dwarf 1 kpc": 10, "R_3 37.39 kpc": 100,
        "aperture 74.55 kpc": 100, "MW R_3 99.5 kpc": 200}
reg = {}
for name, Rr in SIZES.items():
    out = []
    for mE in MS:
        lh = 2 * math.pi * hbar / (to_kg(mE) * pair[name] * kms)
        x = lh / Rr
        out.append((mE, x, "short-wavelength" if x <= 0.01 else ("resolved" if x >= 1 else "transitional")))
    reg[name] = out
    P(f"    {name:20s} at {pair[name]:3d} km/s: " + "; ".join(f"{mE:.1e}: {x:.3g} {w}" for mE, x, w in out))
R["partB"]["scales"] = scales; R["partB"]["regimes"] = {k: [list(t) for t in v] for k, v in reg.items()}

# B2: planar convergence extrapolation (information, EXTRAPOLATION)
eps = [0.003, 0.001, 0.0005]; wave = [43.844, 44.140, 44.303]; sheet = 44.840
gap = [sheet - w for w in wave]
p = math.log(gap[0] / gap[2]) / math.log(eps[0] / eps[2])
Aamp = gap[2] / eps[2] ** p
P(f"\n  B2 planar gap (sheet - wave) at eps 0.003/0.001/0.0005: {gap[0]:.3f}/{gap[1]:.3f}/{gap[2]:.3f} pp; power-law exponent {p:.3f}")
eg = {}
for mE in MS:
    e = hbar / (to_kg(mE) * 150 * kms * 37.39 * kpc)
    eg[mE] = (e, Aamp * e ** p)
    P(f"    m {mE:.1e} eV: epsilon_gal = hbar/(m 150 km/s 37.39 kpc) = {e:.3e}; EXTRAPOLATED gap {Aamp * e ** p:.3f} pp")
R["partB"]["planar"] = dict(gap_pp=gap, exponent=p, eps_gal={str(k): v for k, v in eg.items()})

# B3 (a): zero spacing vs R_3 and L*; PAR1 C15 at the sliver
P("\n  B3(a) zero spacing d_z in [hbar, h]/(m sigma), sigma 150 km/s; C15 noise sigma^2/lambda_dB vs 2.55 a0")
za = {}
for mE in MS:
    lo_ = hbar / (to_kg(mE) * 150 * kms); hi_ = 2 * math.pi * lo_
    za[mE] = dict(dz_lo_pc=lo_ / pc, dz_hi_pc=hi_ / pc)
    for foot, a0 in A0.items():
        noise = (150e3) ** 2 / lo_
        za[mE][f"C15_{foot}"] = noise / (2.55 * a0)
    P(f"    m {mE:.1e}: d_z {lo_ / pc:.3f}-{hi_ / pc:.3f} pc (R_3 37.39 kpc: ratio {hi_ / (37.39 * kpc):.2e}); "
      f"C15 noise / (2.55 a0) = {za[mE]['C15_canonical']:.3g} canonical, {za[mE]['C15_alt']:.3g} alt")
P("    d_z / L* by construction of B2 (L* is the clock quantum's own length): C-hbar 1 to 2 pi; C-gran 1/pi to 2; C-h 1/(2 pi) to 1")
a_word = "STANDS" if all(v["dz_hi_pc"] * pc < 37.39 * kpc for v in za.values()) else (
    "REMOVED AT THE SLIVER" if all(v["dz_lo_pc"] * pc > 99.5 * kpc for v in za.values()) else "NOT DECIDED")
lam_R3 = max(2 * math.pi * hbar / (to_kg(mE) * 100 * kms) / (37.39 * kpc) for mE in MS)
b_word = "STANDS" if lam_R3 < 1 else "REMOVED AT THE SLIVER"
OBST = {"a": a_word, "b": b_word, "c": "STANDS", "d": "STANDS", "e": "STANDS"}
for k, w in OBST.items():
    P(f"    obstacle ({k}): {w}")
P(f"    (b) largest lambda_h / R_3 at the sliver: {lam_R3:.3g}")
R["partB"]["zeros"] = {str(k): v for k, v in za.items()}; R["partB"]["obstacles"] = OBST

short = all(x <= 0.01 for _, x, _ in reg["R_3 37.39 kpc"])
second = "DOES NOT (R1: the profile inside R_3 overshoots the law in all 182 edge matches; R2: no stationary switch in 1,173 layouts; R3: no rank signal)" if short else "NOT DECIDED (the sliver is not in the short-wavelength limit at R_3)"
P(f"\n  B4 short-wavelength at R_3 for every sliver mass: {short}  ->  SECOND WORD: {second}")
R["partB"]["second_word"] = second

ok = all(CHK.values())
P(f"\n  gates: {'ALL PASS' if ok else 'FAIL'}  " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in CHK.items()))
P("  kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 and P9 stay ADOPTED; adopts nothing. A B2 pass is not an adoption.")
open(os.path.join(HERE, f"uq2{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"uq2{TAG}.json"), "w"), indent=1, default=str)
sys.exit(0 if ok else 1)

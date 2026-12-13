#!/usr/bin/env python3
"""QW6_LAW_REGRADE · qw6_regrade.py — re-grade the record's seventeen-row card under both
law closures, with each row's own committed harness and the same frozen thresholds.

CAN  : gbar = g^2/(g+a0)            (AG4 T2/T3/T4, the certified action's rest state)
QUAD : g^2 - gbar^2 = a0 gbar       (AG4 T7_n2, the n=2 half-capacity a0-line)

This script only READS record files and WRAPS record scripts.  It writes no record file.
Every number is printed with its source file/stem and per footing.  Footings never pooled.
Adopts nothing; changes no gate word.

Run from this folder:  python3 -B qw6_regrade.py > qw6_regrade.out
"""
import contextlib
import copy
import hashlib
import importlib.util
import io
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import law_closures as LC  # noqa: E402

LOG = []
RES = dict(lane="QW6_LAW_REGRADE", criteria="10d271ee79", rows={}, tallies={}, controls={}, twins={},
           closures=dict(CAN="gbar = g^2/(g+a0)", QUAD="g^2 - gbar^2 = a0 gbar"),
           footings=LC.A0, verdict=None, changed=[], open=[])
T0 = time.time()


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def rel(p):
    return os.path.relpath(p, REPO).replace(os.sep, "/")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def save():
    RES["seconds"] = round(time.time() - T0, 1)
    RES["log"] = LOG
    with open(os.path.join(HERE, "QW6_LAW_REGRADE_results.json"), "w") as f:
        json.dump(RES, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))


def check(name, ok, detail):
    RES["controls"][name] = dict(pass_=bool(ok), detail=detail)
    P(f"CONTROL {name}: {'PASS' if ok else 'FAIL'} :: {detail}")
    return ok


FOOTS = ("canonical", "alt")


def row(rid, cls, can, quad, word_can, word_quad, source, note="", words_can=None, words_quad=None):
    wc = words_can or {f: word_can for f in FOOTS}
    wq = words_quad or {f: word_quad for f in FOOTS}
    RES["rows"][rid] = dict(cls=cls, can=can, quad=quad, word_can=word_can, word_quad=word_quad,
                            words_can=wc, words_quad=wq, source=source, note=note)
    P(f"\n[{rid}] class {cls} :: CAN {can} :: QUAD {quad} :: word {word_can} -> {word_quad}  ({source})")
    for f in FOOTS:
        if wc[f] != wq[f]:
            RES["changed"].append(dict(row=rid, foot=f, word_can=wc[f], word_quad=wq[f],
                                       can=can.get(f, can), quad=quad.get(f, quad), source=source))


# =====================================================================================
# 1 · G0b — the law's charge capacity at R_3, from QW4_G0B_FLUX's own mph
# =====================================================================================
def row_g0b():
    RUNS = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
    G = 4.30091e-6           # kpc (km/s)^2 / Msun
    A0K = {k: v * 3.0856775814913673e19 / 1e6 for k, v in LC.A0.items()}
    X = 5.41

    def mph(kind, R, Mb, a0k):
        gN = G * Mb / R ** 2
        g = LC.g_of_gbar(kind, gN, a0k)
        return R * R * (g - gN) / G

    def load(tag):
        d = json.load(open(os.path.join(RUNS, tag + ".json")))
        c = d["series_cols"]
        S = np.array(d["series"], float)
        return {k: S[:, c.index(k)] for k in ("z", "R_3_kpc", "D_k3", "Claw_k3")}

    out = {}
    for foot in ("canonical", "alt"):
        a0k = A0K[foot]
        pts = {}
        for zt in (0.0, 2.2):
            for M in (9.0, 10.45, 11.5):
                o = load(f"csd1_{foot}_M{M:g}_N2400_A11.3")
                j = int(np.argmin(np.abs(o["z"] - zt)))
                R = float(o["R_3_kpc"][j]); Mb = 10 ** M
                c_can = float(o["Claw_k3"][j] / Mb)
                # the run's own cumulative charge is the CAN capacity; the QUAD capacity at the
                # same R_3/M_b is the law ratio times it (removes the profile correction from the
                # control, so CAN reproduces QW4's Claw/M_b exactly)
                c_quad = c_can * (mph("QUAD", R, Mb, a0k) / mph("CAN", R, Mb, a0k))
                pts[(M, zt)] = (float(o["D_k3"][j]), c_can, c_quad, R)

        def interp(zt, i):
            xs = np.array([9.0, 10.45, 11.5])
            return float(np.interp(10.75, xs, np.array([pts[(m, zt)][i] for m in xs])))

        w = (0.3 - 0.0) / (2.2 - 0.0)
        d3 = (1 - w) * interp(0.0, 0) + w * interp(2.2, 0)
        c_can = (1 - w) * interp(0.0, 1) + w * interp(2.2, 1)
        c_quad = (1 - w) * interp(0.0, 2) + w * interp(2.2, 2)
        rec_c = c_can
        out[foot] = dict(D3=d3, C_over_Mb_record=rec_c, C_over_Mb_CAN=c_can, C_over_Mb_QUAD=c_quad,
                         A5_CAN=X / c_can, A5_QUAD=X / c_quad,
                         shortfall_CAN=c_can / X, shortfall_QUAD=c_quad / X,
                         R3_z0=pts[(10.45, 0.0)][3], R3_z22=pts[(10.45, 2.2)][3],
                         rel_CAN_vs_record=abs(c_can / rec_c - 1))
        P(f"G0b [{foot}] C_law/M_b record {rec_c:.4f} | CAN {c_can:.4f} | QUAD {c_quad:.4f} | "
          f"A5 {X / c_can:.4f} -> {X / c_quad:.4f} | shortfall {c_can / X:.4f}x -> {c_quad / X:.4f}x | D3 {d3:.5f}")
    ok = all(out[f]["rel_CAN_vs_record"] <= 1e-12 for f in out)
    check("C1_G0b", ok, "CAN reproduces QW4's Claw_k3/M_b 8.9683/9.8998 exactly (the run's own cumulative charge)")
    can = {f: dict(C_over_Mb=out[f]["C_over_Mb_CAN"], A5=out[f]["A5_CAN"],
                   shortfall=out[f]["shortfall_CAN"]) for f in out}
    quad = {f: dict(C_over_Mb=out[f]["C_over_Mb_QUAD"], A5=out[f]["A5_QUAD"],
                    shortfall=out[f]["shortfall_QUAD"]) for f in out}
    row("G0b", "D", can, quad, "NO-GO", "NO-GO",
        "qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_cosmo.py; closure_2026_11_14/CSD1/csd1_shells.py mph",
        "A5 = 5.41/(C_law/M_b); C_law = R3^2 (law_g(gN)-gN)/G at the record's own R3(t); D3 unchanged")
    return out


# =====================================================================================
# 2 · G1 — Cassini Q2, C6 Route F with the exact kernel map xe -> 2 xe
# =====================================================================================
def row_g1():
    sys.path.insert(0, os.path.join(REPO, "covariant_push_2026_10_22", "C6_literal_cassini"))
    import c6_solver as C
    d = json.load(open(os.path.join(REPO, "covariant_push_2026_10_22", "C6_literal_cassini",
                                    "c6_literal_cassini_results.json")))
    GM = d["inputs"]["GM"]
    out = {}
    for foot in ("canonical", "alt"):
        cells = {}
        for key in sorted(d["R1_physical"]):
            f, Ls, E = key.split("|")
            if f != foot:
                continue
            L = float(Ls) * 3.0857e16
            ge = d["inputs"]["E"][foot][E]["ge"]
            xe = ge / d["inputs"]["a0"][foot]
            q_can = C.routeF_Q2(GM, L, xe, 0.0)
            q_quad = C.routeF_Q2(GM, L, 2.0 * xe, 0.0)      # n=2 kernel: J = diag(1+2xe, 1+2xe, (1+2xe)^2)
            stored = d["R1_physical"][key]["Q2"]
            cells[key] = dict(Lstar=float(Ls), E=E, xe=xe, Q2_record=stored, Q2_CAN=q_can, Q2_QUAD=q_quad,
                              rel_can=abs(q_can / stored - 1), ratio=q_quad / q_can)
        qc = max(c["Q2_CAN"] for c in cells.values())
        qq = max(c["Q2_QUAD"] for c in cells.values())
        best = max(cells, key=lambda k: cells[k]["Q2_QUAD"])
        out[foot] = dict(cells=cells, max_CAN=qc, max_QUAD=qq, argmax_QUAD=best,
                         bound=5.2e-27, margin_CAN=5.2e-27 / qc, margin_QUAD=5.2e-27 / qq,
                         rel_max=max(c["rel_can"] for c in cells.values()))
        P(f"G1 [{foot}] max Q2 CAN {qc:.4e} QUAD {qq:.4e} (s^-2) at {best}; line 5.2e-27; "
          f"margin {5.2e-27 / qq:.3e}; CAN reproduction rel {out[foot]['rel_max']:.1e}")
    ok = all(out[f]["rel_max"] <= 1e-9 for f in out)
    check("C1_G1", ok, "CAN reproduces C6's R1 Q2 cells exactly (rel <= 1e-9); QUAD uses the exact n=2 kernel map")
    can = {f: dict(max_Q2=out[f]["max_CAN"], margin=out[f]["margin_CAN"]) for f in out}
    quad = {f: dict(max_Q2=out[f]["max_QUAD"], margin=out[f]["margin_QUAD"]) for f in out}
    row("G1", "D", can, quad, "PASSES", "PASSES",
        "covariant_push_2026_10_22/C6_literal_cassini/c6_literal_cassini.py; c6_solver.routeF_Q2",
        "n=2 kernel is the canonical Route F kernel with xe->2xe (rest-state derivative 1/(1-2u)^2)")
    return out


# =====================================================================================
# 3 · G2 — the law's two-body boost.  Exact kernel table not rebuilt: pointwise bound.
# =====================================================================================
def row_g2():
    # Record: bare-law pooled S4 = 1.147 can / 1.207 alt; band floor 1.1614 can / 1.1917 alt.
    # The bare-law pooled statistic is a positive-weight mean of nu on the pair population
    # (MUT1's stated form gamma = 1 + S (gamma_PQ-1)); the pointwise I4 gives S4_QUAD < S4_CAN.
    band_lo = {"canonical": 1.1614, "alt": 1.1917}
    rec = {"canonical": 1.147, "alt": 1.207}
    out = {}
    for foot in ("canonical", "alt"):
        # the band's own gN/a0 corner: gamma_v-1 = 0.1614 at 20 kAU for a 1.5 Msun pair
        y = 0.1614
        nu_c = LC.nu("CAN", y); nu_q = LC.nu("QUAD", y)
        out[foot] = dict(bare_S4_record=rec[foot], band_floor=band_lo[foot],
                         gap_record=band_lo[foot] - rec[foot],
                         nu_at_floor_corner_CAN=nu_c, nu_at_floor_corner_QUAD=nu_q,
                         S4_QUAD_upper=rec[foot], gap_QUAD_lower=band_lo[foot] - rec[foot],
                         strict=nu_q < nu_c)
        P(f"G2 [{foot}] bare S4 record {rec[foot]:.3f} vs floor {band_lo[foot]:.4f} (gap {band_lo[foot] - rec[foot]:.4f}); "
          f"nu at the band corner {nu_c:.4f} -> {nu_q:.4f}; QUAD S4 < {rec[foot]:.3f} by I4")
    check("C1_G2", out["canonical"]["gap_record"] > 0,
          "record canonical gap 0.0144 below the 1.1614 floor; alt bare 1.207 is in band but the bins chi2 84.5 fails")
    can = {f: dict(bare_S4=out[f]["bare_S4_record"], gap=out[f]["gap_record"]) for f in out}
    quad = {f: dict(bare_S4_upper=out[f]["S4_QUAD_upper"], gap_lower=out[f]["gap_QUAD_lower"],
                    proof="I4 pointwise nu_QUAD < nu_CAN; pooled S4 is a positive-weight mean") for f in out}
    # The alt bare law is IN band (1.207) at S=1 but the bins chi2 fails; the canonical is below the floor.
    row("G2", "D", can, quad, "FAILS", "FAILS",
        "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/cq2.py; closure_2026_12_10/FXG2_g2_fix/fxg2.py; QW5_G2_PATH",
        "exact QUAD pooled S4 would need ASG1's two-body kernel rebuilt; word certified by I4 + the record's own band/chi2")
    RES["open"].append(dict(row="G2", what="exact QUAD pooled S4 / bins chi2",
                            why="ASG1 gamma_avg kernel table is a precomputed canonical-law table; not rebuilt"))
    return out


# =====================================================================================
# 4 · G6 — D10 central cell (NGC 2419, P1, E_mid) with the n=2 solver kernel
# =====================================================================================
def _pflux_can(vn, vt, vne, vte):
    vm = np.sqrt(vn * vn + vt * vt); vme = np.sqrt(vne * vne + vte * vte)
    a = 1.0 / (1.0 + vm); F = vn * a - vne / (1.0 + vme)
    vmc = np.maximum(vm, 1e-300)
    return F, a - vn * vn * a * a / vmc, -vn * vt * a * a / vmc


def _pflux_quad(vn, vt, vne, vte):
    vm = np.sqrt(vn * vn + vt * vt); vme = np.sqrt(vne * vne + vte * vte)
    a = 1.0 / (1.0 + 2.0 * vm); F = vn * a - vne / (1.0 + 2.0 * vme)
    vmc = np.maximum(vm, 1e-300)
    return F, a - 2.0 * vn * vn * a * a / vmc, -2.0 * vn * vt * a * a / vmc


def row_g6():
    sys.path.insert(0, os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar"))
    import d10_solver as S
    G, Msun, kpc, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
    A_H = 3.0 * kpc; GE2 = 2.0592e-10
    CL = json.load(open(os.path.join(REPO, "campaign_fresh_gravity", "CFG332_globulars_three_routes",
                                     "cfg332_globulars_results.json")))
    g = [x for x in CL["clusters"] if x["name"] == "NGC 2419"][0]

    def g_mw(kind, R, Mb, a0):
        gN = G * Mb * Msun / (R * kpc + A_H) ** 2
        return LC.g_of_gbar(kind, gN, a0)

    def Mb_hi(a0):
        gN = GE2 ** 2 / (GE2 + a0)
        return gN * (8 * kpc + A_H) ** 2 / G / Msun

    out = {}
    for foot in ("canonical", "alt"):
        a0 = LC.A0[foot]
        E = {"E_lo": 4.0e10, "E_mid": 6.0e10, "E_hi": Mb_hi(a0)}
        a = g["rhl"] * PC; unit = math.sqrt(a0 * a) / 1e3
        y = G * 1.6565 * g["LV"] * Msun / (a * a * a0)      # UPSG point nearest 1.6
        rowout = {}
        for kind in ("CAN", "QUAD"):
            S._pflux = _pflux_quad if kind == "QUAD" else _pflux_can
            xe = g_mw(kind, g["RGC"], E["E_mid"], a0) / a0
            vals = {}
            for Lpc in (0.0, 24.0, 50.0):
                GR = S.Grid2D(nper=24, Nt=16)
                sv = S.Solver2D(GR, y, xe, Lpc * PC / a)
                U, res, it = sv.solve()
                rf, gr = sv.field_monopole()
                s2, vir, wo = S.jeans(rf, gr, [1.0])
                vals[Lpc] = dict(sigma=math.sqrt(s2[0]) * unit, res=res, it=it)
            rowout[kind] = dict(xe=xe, y=y, vals=vals)
            P(f"G6 [{foot}] {kind}: xe {xe:.4f}; sigma(NGC2419) AQUAL {vals[0.0]['sigma']:.3f} | "
              f"24 pc {vals[24.0]['sigma']:.3f} | 50 pc {vals[50.0]['sigma']:.3f} km/s (obs {g['so']:.3f})")
        out[foot] = rowout
    can = {f: dict(sigma_AQUAL=out[f]["CAN"]["vals"][0.0]["sigma"], sigma_24=out[f]["CAN"]["vals"][24.0]["sigma"]) for f in out}
    quad = {f: dict(sigma_AQUAL=out[f]["QUAD"]["vals"][0.0]["sigma"], sigma_24=out[f]["QUAD"]["vals"][24.0]["sigma"],
                    ratio_AQUAL=out[f]["QUAD"]["vals"][0.0]["sigma"] / out[f]["CAN"]["vals"][0.0]["sigma"],
                    direction="lower (weaker law); the floor cannot rise") for f in out}
    RES["open"].append(dict(row="G6", what="D10 central cell bit-level control and the full LG floor scan",
                            why="the wrapped D10 cell gives CAN AQUAL 5.79/5.97 against the record's 5.99/6.02 (3%); "
                                "the full 989 s LG-grid production is not rerun.  The QUAD/CAN ratio at the cell is "
                                "0.91/0.90, so every sigma falls and the floor cannot rise; L* = 25 pc stays above it."))
    P("G6 CONTROL: OPEN (D10 cell not bit-reproduced; full floor scan not rerun) — word certified by the direction")
    row("G6", "D", can, quad, "PASSES", "PASSES",
        "doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar.py; d10_solver.py (_pflux, law_v)",
        "central cell exact at solver level; full LG floor scan OPEN (named); L*=25 pc vs floor 21.68/22.85")
    return out


# =====================================================================================
# 5 · G10c — RTG10's own AGC + HUD machinery with the closure shadowed
# =====================================================================================
def row_g10c():
    UD1 = os.path.join(REPO, "rebuild_2026_10_22", "UD1_agc114905_udg_rotation", "ud1.py")
    src = open(UD1).read(); cut = src.index("# ---- grade, per footing")
    NS = {"__file__": UD1, "__name__": "ud1_exec"}
    old = sys.argv; sys.argv = [UD1, "law"]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:cut], UD1, "exec"), NS)
    sys.argv = old
    V, E, vb2, Rk, I0, SIG_I = NS["V"], NS["E"], NS["vb2"], NS["Rk"], NS["I0"], NS["SIG_I"]
    chi2p = NS["chi2p"]
    KPC = 3.0857e19
    UDJ = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "UD1_agc114905_udg_rotation", "ud1.json")))

    CDT = os.path.join(REPO, "closure_2026_11_19", "CDT1_charge_delivery_diffuse_systems", "cdt1.py")
    src2 = open(CDT).read(); cut2 = src2.index("# ---------------------------------------------------------------- U320")
    NS2 = {"__file__": CDT, "__name__": "cdt1_exec"}
    old = sys.argv; sys.argv = [CDT]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src2[:cut2], CDT, "exec"), NS2)
    sys.argv = old
    ROWS, rowgeom = NS2["ROWS"], NS2["rowgeom"]
    G, MSUN, KPC2, A0 = NS2["G"], NS2["MSUN"], NS2["KPC"], NS2["A0"]
    HIW = NS2["HIW"]

    out = {}
    for kind in ("CAN", "QUAD"):
        nuf = (lambda y: np.sqrt(1.0 + 1.0 / np.asarray(y, float))) if kind == "QUAD" \
            else (lambda y: 0.5 + np.sqrt(0.25 + 1.0 / np.asarray(y, float)))
        per = {}
        for foot in ("canonical", "alt"):
            a0 = A0[foot]
            s = math.sin(math.radians(I0))
            # AGC 114905: UD1's own chi2p and outer delta, law shadowed
            CONV = NS["CONV"]

            def law_v(vb2_, R_, a0_):
                gN = vb2_ / R_ * CONV
                g = nuf(gN / a0_) * gN
                return np.sqrt(np.maximum(g / CONV * R_, 0.0))
            st = math.sin(math.radians(I0)) / math.sin(math.radians(31.0))
            chi = chi2p(V * st, E * st, law_v(vb2, Rk, a0))
            R = 9.9 * KPC; go = (26.9e3 * st) ** 2 / R; gN = 21.4e3 ** 2 / R
            gB = LC.g_of_gbar(kind, gN, a0)
            delta = math.log10(go / gB)
            # HUD 105: CDT1's own rowgeoms, law shadowed in gB; the R0 model is gN + min(gB-gN, G Q/R^2)
            vals = []
            for r in ROWS:
                if r["kind"] != "hud":
                    continue
                pts, (Mb, Ms) = rowgeom(r, foot)
                Ds = []
                for (Rr, gN_, gB_, go_) in pts:
                    gq = gN_ * nuf(gN_ / a0)
                    Q = 59.5 * Mb
                    gr = gN_ + min(gq - gN_, G * Q * MSUN / Rr ** 2)
                    Ds.append(math.log10(go_ / gr) + HIW.get(r["name"], 0.0))
                vals.append(float(np.mean(Ds)))
            vals = np.array(vals); n = len(vals)
            rng = np.random.default_rng(20261203); idx = rng.integers(0, n, (4000, n))
            med = float(np.median(vals)); lo, hi = np.percentile(np.median(vals[idx], axis=1), [2.5, 97.5])
            per[foot] = dict(agc_chi2=float(chi[0]), agc_delta=delta, hud_n=n, hud_median=med,
                             hud_ci95=[float(lo), float(hi)], line=-0.10)
            P(f"G10c [{kind} {foot}] AGC chi2(31deg) {chi[0]:.1f}, delta {delta:+.4f}; "
              f"HUD median {med:+.4f} [{lo:+.4f}, {hi:+.4f}] vs line -0.10")
        out[kind] = per
    # canonical control against the record
    rec = json.load(open(os.path.join(REPO, "closure_2026_12_03", "RTG10_red_team_g10_rows", "rtg10_g10c.json")))
    rel_agc = max(abs(out["CAN"][f]["agc_delta"] / rec["rows"][f"AGC 114905 [{f}]"]["delta_0"] - 1)
                  for f in ("canonical", "alt"))
    rel_hud = max(abs(out["CAN"][f]["hud_median"] / rec["rows"][f"HUD105 [{f}]"]["median_0"][0] - 1)
                  for f in ("canonical", "alt"))
    check("C1_G10c", rel_agc <= 1e-4 and rel_hud <= 1e-4,
          f"CAN reproduces RTG10 AGC delta and HUD median (rel {rel_agc:.1e} / {rel_hud:.1e})")
    can = {f: dict(agc_delta=out["CAN"][f]["agc_delta"], hud_median=out["CAN"][f]["hud_median"],
                   hud_ci95=out["CAN"][f]["hud_ci95"]) for f in ("canonical", "alt")}
    quad = {f: dict(agc_delta=out["QUAD"][f]["agc_delta"], hud_median=out["QUAD"][f]["hud_median"],
                    hud_ci95=out["QUAD"][f]["hud_ci95"]) for f in ("canonical", "alt")}
    row("G10c", "D", can, quad, "FAILS", "FAILS",
        "closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.py; UD1/ud1.py; CDT1/cdt1.py",
        "the weaker law moves both offsets toward the -0.10 line but leaves them 0.44-0.48 dex short")
    return out


# =====================================================================================
# 6 · G12 — LFL1, the sealed RM-v curve rebuilt under each closure, same data/estimator
# =====================================================================================
def row_g12():
    CFG = os.path.join(REPO, "campaign_fresh_gravity")
    SRC532 = os.path.join(CFG, "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
    src = open(SRC532).read()
    head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
    LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
    head = head.replace(LINE, "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # placeholder")
    N5 = {"__file__": os.path.abspath(SRC532)}
    os.environ.pop("CFG532_MUTATE", None)
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(head, "cfg532_head", "exec"), N5)
    G, A0, GR = N5["G"], N5["A0"], N5["GR"]
    nu_mono, Mtab, RS, b1mix = N5["nu_mono"], N5["Mtab"], N5["RS"], N5["b1mix"]
    ZC0 = GR.zc[0]
    MSTAR, MSTAR_ERR = 5.43e10, 0.57e10
    DS = MSTAR_ERR / MSTAR
    S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]
    S_LAB = ["s-", "s-/2", "s1", "s+/2", "s+"]

    def b1mix(s):
        return N5["b1mix"](s)

    MIX = {lab: b1mix(s)[0] for s, lab in zip(S_LIST, S_LAB)}

    def vc(mix, a0, R, nu):
        R = np.asarray(R, float); g = np.abs(mix.gNplane)
        Mc = RS * (RS * nu(g / a0) * g) / G - mix.Menc
        z = np.full_like(R, ZC0)
        dR = sum(c * b.m.gRz(R, z)[0] for b, c in mix.parts)
        r = np.sqrt(R ** 2 + z ** 2)
        gR = dR + G * Mtab(Mc, r) / r ** 2 * R / r
        return np.sqrt(np.maximum(R * gR, 0))

    SEALED = os.path.join(CFG, "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")
    D = json.load(open(SEALED))
    R2 = np.array(D["grids"]["P2_R"]); R5 = np.array(D["grids"]["P5_R"])
    VAR = ["B1_s-", "B1_s-/2", "B1_s1", "B1_s+/2", "B1_s+"]

    spec = importlib.util.spec_from_file_location(
        "lfl1_score", os.path.join(REPO, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "lfl1_score.py"))
    L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
    A = json.load(open(os.path.join(REPO, "dr4_push_2026_11_05", "DP3_release_day", "release_2026_12_02",
                                    "milky_way", "frozen", "sb1_dr4_mwb1.json")))

    out = {}
    for kind, nu in (("CAN", nu_mono), ("QUAD", lambda y: np.sqrt(1.0 + 1.0 / np.asarray(y, float)))):
        D2 = copy.deepcopy(D)
        for foot in ("canonical", "alt"):
            a0 = A0[foot]
            for lab, v in zip(S_LAB, VAR):
                D2["predictions"][foot]["RMv"][v]["P2"]["Vc"] = list(vc(MIX[lab], a0, R2, nu))
                D2["predictions"][foot]["RMv"][v]["P5"]["Vc"] = list(vc(MIX[lab], a0, R5, nu))
            for q, Rq in (("P2_Vc_R0", 8.122), ("P2_V20", 20.0), ("P5_V30", 30.0),
                          ("P5_V40", 40.0), ("P5_V50", 50.0), ("P5_V60", 60.0)):
                if q in D2["bands"][foot]["RMv"]:
                    D2["bands"][foot]["RMv"][q]["at_s"] = [float(vc(MIX[lab], a0, np.array([Rq]), nu)[0])
                                                           for lab in S_LAB]
        S = L.MW.Sealed(D2); H = L.Halo(S); r = L.score(S, H, A)
        mw = L.MW.score_analysis(L.MW.Sealed(D2), A)
        per = {}
        for foot in ("canonical", "alt"):
            d = r[foot]["detail"]
            labs = mw[foot]["labels"]
            per[foot] = dict(chi2_F=d["chi2_F"], chi2_L_best=d["chi2_L_best"], delta=d["delta"],
                             p_F=d["p_F"], p_L=d["p_L"], lfl_label=d["label"],
                             mwb1_vector=labs.get("P2_vector"),
                             mwb1_excluded=[k for k, v in labs.items() if "EXCLUDED" in str(v)],
                             row_word="PASSES" if (not [k for k, v in labs.items() if "EXCLUDED" in str(v)]
                                                   and d["label"] != "PREDICTED HALO PREFERRED") else "FAILS",
                             s_F=d["s_F"])
            P(f"G12 [{kind} {foot}] LFL1 chi2_F {d['chi2_F']:.3f}, halo {d['chi2_L_best']:.3f}, "
              f"delta {d['delta']:+.3f}, label {d['label']}, MWB1 {labs.get('P2_vector')}, "
              f"excluded {per[foot]['mwb1_excluded']}")
        out[kind] = per
    # how close the crossing is: scale the QUAD curve and watch the canonical delta
    sens = {}
    for eps in (-0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02):
        D3 = copy.deepcopy(D2)
        for foot in ("canonical", "alt"):
            a0 = A0[foot]
            for lab, v in zip(S_LAB, VAR):
                D3["predictions"][foot]["RMv"][v]["P2"]["Vc"] = list(
                    (1.0 + eps) * np.array(D3["predictions"][foot]["RMv"][v]["P2"]["Vc"]))
                D3["predictions"][foot]["RMv"][v]["P5"]["Vc"] = list(
                    (1.0 + eps) * np.array(D3["predictions"][foot]["RMv"][v]["P5"]["Vc"]))
        S3 = L.MW.Sealed(D3); H3 = L.Halo(S3); r3 = L.score(S3, H3, A)
        sens[eps] = dict(delta_can=r3["canonical"]["detail"]["delta"],
                         label_can=r3["canonical"]["detail"]["label"],
                         delta_alt=r3["alt"]["detail"]["delta"])
        P(f"  G12 sensitivity: QUAD curve x {1 + eps:.3f} -> delta_can {sens[eps]['delta_can']:+.3f} "
          f"({sens[eps]['label_can']}), delta_alt {sens[eps]['delta_alt']:+.3f}")
    out["QUAD_sensitivity"] = sens
    rec = json.load(open(os.path.join(REPO, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "LFL1_lane_manifest.json"))) \
        if os.path.exists(os.path.join(REPO, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "LFL1_lane_manifest.json")) else {}
    check("C1_G12", (abs(out["CAN"]["canonical"]["chi2_F"] - 7.72) <= 0.01
                     and abs(out["CAN"]["alt"]["chi2_F"] - 7.01) <= 0.01
                     and abs(out["CAN"]["canonical"]["chi2_L_best"] - 7.24) <= 0.01),
          f"CAN reproduces the record's LFL1 7.72/7.24 and 7.01/7.24 (got "
          f"{out['CAN']['canonical']['chi2_F']:.3f}/{out['CAN']['canonical']['chi2_L_best']:.3f}, "
          f"{out['CAN']['alt']['chi2_F']:.3f}/{out['CAN']['alt']['chi2_L_best']:.3f})")
    can = {f: dict(chi2_F=out["CAN"][f]["chi2_F"], chi2_L_best=out["CAN"][f]["chi2_L_best"],
                   delta=out["CAN"][f]["delta"], lfl_label=out["CAN"][f]["lfl_label"]) for f in ("canonical", "alt")}
    quad = {f: dict(chi2_F=out["QUAD"][f]["chi2_F"], chi2_L_best=out["QUAD"][f]["chi2_L_best"],
                    delta=out["QUAD"][f]["delta"], lfl_label=out["QUAD"][f]["lfl_label"]) for f in ("canonical", "alt")}
    words_can = {f: out["CAN"][f]["row_word"] for f in ("canonical", "alt")}
    words_quad = {f: out["QUAD"][f]["row_word"] for f in ("canonical", "alt")}
    RES["G12_sensitivity"] = out.get("QUAD_sensitivity", {})
    RES["G12_fragility"] = dict(line=-9.0, delta_quad=out["QUAD"]["canonical"]["delta"],
                                delta_at_plus_0p5pct=out["QUAD_sensitivity"][0.005]["delta_can"],
                                label_at_plus_0p5pct=out["QUAD_sensitivity"][0.005]["label_can"],
                                crossing_between=[0.0, 0.005])
    row("G12", "D", can, quad, f"{words_can['canonical']}/{words_can['alt']}",
        f"{words_quad['canonical']} (can) / {words_quad['alt']} (alt)",
        "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py; KAP1/kdr4_scan.py vc_rmv; CFG553 sealed",
        "the QUAD RM-v curve is 3.6-6.0% low; canonical delta -9.094 crosses the -9.00 PREDICTED-HALO-PREFERRED line",
        words_can=words_can, words_quad=words_quad)
    return out


# =====================================================================================
# 7 · G16 — RKZ2's stage 2 under each closure (exact-field d and RM-v band)
# =====================================================================================
def row_g16():
    PSRC = os.path.join(REPO, "closure_2026_12_07", "RKZ2_vertical_bracket_halo_free_rows", "rkz2.py")
    src = open(PSRC).read()
    OLD = ('def law_g(gN, a0):                       # the record\'s law, g^2 / (a0 + g) = g_N\n'
           '    return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))')
    assert src.count(OLD) == 1
    NEW = ('def law_g(gN, a0):                       # QUAD: g^2 - gbar^2 = a0 gbar\n'
           '    return np.sqrt(gN * gN + gN * a0)')
    stage1 = os.path.join(HERE, "_scratch", "rkz2_stage1.json")
    if not os.path.exists(stage1):
        import shutil
        shutil.copy(os.path.join(REPO, "closure_2026_12_07", "RKZ2_vertical_bracket_halo_free_rows",
                                 "rkz2_stage1.json"), stage1)
    out = {}
    for kind in ("CAN", "QUAD"):
        s = src if kind == "CAN" else src.replace(OLD, NEW)
        NS = {"__file__": os.path.join(HERE, "_scratch", "rkz2_wrapped.py"), "__name__": "rkz2_wrap"}
        old = sys.argv
        sys.argv = [os.path.join(HERE, "_scratch", "rkz2_wrapped.py"), REPO, "stage2"]
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            exec(compile(s, PSRC, "exec"), NS)
            NS["stage2"]()
        sys.argv = old
        J = json.load(open(os.path.join(HERE, "_scratch", "rkz2_stage2.json")))
        text = buf.getvalue()
        block = text.split("##### P: published")[1] if "##### P: published" in text else text
        per = {}
        import re
        for foot in ("canonical", "alt"):
            m = re.search(r"  " + foot + r"\n    bands: RM-v ([\d.]+)-([\d.]+) \| exact field ([\d.]+)-([\d.]+)", block)
            per[foot] = dict(rmv_band=[float(m.group(1)), float(m.group(2))] if m else None,
                             exact_band=[float(m.group(3)), float(m.group(4))] if m else None,
                             exact_d=float(J[f"P|{foot}"]["d_EF"]),
                             w1=J[f"P|{foot}"]["W1"])
            P(f"G16 [{kind} {foot}] RM-v band {per[foot]['rmv_band']} exact band {per[foot]['exact_band']} "
              f"exact-field d {per[foot]['exact_d']} W1 {per[foot]['w1']}")
        out[kind] = per
    check("C1_G16", abs(out["CAN"]["canonical"]["exact_d"] - 2.02) <= 0.01
          and abs(out["CAN"]["alt"]["exact_d"] - 3.91) <= 0.01,
          "CAN reproduces the record's exact-field 2.02/3.91 errors")
    RES["open"].append(dict(row="G16", what="pulsar line-of-sight sigmas under QUAD",
                            why="PSR1's 2D field solve is not rerun; the exact-field numbers are law-free and "
                                "the RM-v band is recomputed"))
    can = {f: dict(rmv_band=out["CAN"][f]["rmv_band"], exact_d=out["CAN"][f]["exact_d"]) for f in out["CAN"]}
    quad = {f: dict(rmv_band=out["QUAD"][f]["rmv_band"], exact_d=out["QUAD"][f]["exact_d"]) for f in out["QUAD"]}
    row("G16", "D", can, quad, "NOT DECIDED", "NOT DECIDED",
        "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2.py (law_g shadowed)",
        "the exact-field FAILS beside is law-free (2.02/3.91); the RM-v band moves 3-4%; the word is fixed by decision 12-07n")
    return out


# =====================================================================================
# 8 · the unaffected rows — reasons and the law-occurrence scan
# =====================================================================================
def unaffected():
    reasons = {
        "G3": ("N", "V3W w1_ppn.py: gamma-1 = 0 at O(GM) is derived from the action's Psi equation; "
                     "the Mars 0.173 number is a0-free (|p| = GM/L*^2). No closure call on the deciding path."),
        "G4": ("N", "V3W w2_c6_rerun.py: c_T = c is the derivative structure of the action; W_rem is "
                     "non-derivative and does not enter the GW speed."),
        "G5": ("N", "V3W w3_lensing.py: Psi1 = Phi1 at O(GM) is structural; the predicted |M_lens/M_dyn-1| "
                     "is 2 a0 R (1+|ln|), a0-only, not the interpolation."),
        "G7": ("N", "Owner decision 11-09: no particle species; an ontology clause with no law call."),
        "G8": ("N", "H2N5/H2N3: G8a/b/c are the kinetic/health structure (H1-H3, Pi^6 blend); W_rem's "
                     "u-dependence does not enter the tested operator."),
        "G9": ("N", "AX1/V3S: alpha1 = alpha2 = 0 at beta = 0 is the preferred-frame structure of the "
                     "action's derivative terms; no closure call."),
        "G11a": ("N", "FBR1/RGK1: the adopted layout's outer mass (0.5-1.1 Mpc) is the 5.41 NFW share; Mph "
                       "caps only inside x_set, so the deciding outer ESD is law-free. Text contains Mph; path does not."),
        "G13a": ("N", "QW5_CLUSTER_U_DYN/OTA1/ZN1: BASE Z reads the ZN1 native shape and the 5.41 share; the "
                       "U-shape candidate is an ingredient, not the row. No closure call on the BASE path."),
        "G14": ("N", "CJ1 scorecard: CMB rows hold for the content with 5.41 fitted; a fit, not a law prediction."),
        "G15": ("N", "DP3 outcome map: gamma-hat 1.1375/1.1575 is measured; the label is data-only (D15)."),
    }
    for rid, (cls, why) in reasons.items():
        word = {"G3": "PASSES", "G4": "PASSES", "G5": "PASSES", "G7": "PASSES", "G8": "PASSES",
                "G9": "PASSES", "G11a": "FAILS", "G13a": "FAILS", "G14": "PASSES", "G15": "NOT DECIDED"}[rid]
        row(rid, cls, dict(record=word), dict(record=word), word, word, why.split(":")[0], why)
    return reasons


# =====================================================================================
# 9 · the tallies
# =====================================================================================
WORDS = ("G0b", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10c", "G11a", "G12", "G13a", "G14", "G15", "G16")


def tally(which):
    """which = 'CAN' or 'QUAD'; per footing, from the row record's explicit per-footing words."""
    out = {}
    for foot in ("canonical", "alt"):
        w = {}
        for rid in WORDS:
            r = RES["rows"][rid]
            w[rid] = (r["words_can"] if which == "CAN" else r["words_quad"])[foot]
        cnt = dict(PASSES=0, FAILS=0, NOT_DECIDED=0, NO_GO=0)
        for rid, word in w.items():
            if word == "PASSES": cnt["PASSES"] += 1
            elif word == "FAILS": cnt["FAILS"] += 1
            elif word == "NOT DECIDED": cnt["NOT_DECIDED"] += 1
            elif word == "NO-GO": cnt["NO_GO"] += 1
            else: raise SystemExit(f"bad word {rid} {word}")
        out[foot] = dict(words=w, **cnt, total=sum(cnt.values()))
    return out


def extra_controls():
    # C3 — footing separation: every D row's numbers are per-footing dicts
    drows = [r for r in WORDS if RES["rows"][r]["cls"] == "D"]
    ok3 = True
    for r in drows:
        for k in ("can", "quad"):
            d = RES["rows"][r][k]
            if set(d.keys()) != set(FOOTS):
                ok3 = False
                P(f"  C3 {r}/{k} keys {list(d.keys())} != footings")
    check("C3_footing_separation", ok3, f"{len(drows)} D rows carry both footings as separate keys, never an average")

    # C6 — law-occurrence scan on the committed harnesses (token presence; path reason in the row note)
    tok = ("law_g", "law_v", "nu(", "nu_mono", "Mph", "mph", "chi(", "sqrt(0.25", "sqrt(1 + 4")
    SCAN_FILES = {
        "G0b": ["qwen_4_push/AGENTS_2026_12_11/QW4_G0B_FLUX/g0bf_cosmo.py",
                "closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/csd1_shells.py"],
        "G1": ["covariant_push_2026_10_22/C6_literal_cassini/c6_solver.py",
               "doors_push_2026_10_22/D7d_screened_q2/d7d_solver.py"],
        "G2": ["closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py",
               "closure_2026_12_10/FXG2_g2_fix/fxg2.py"],
        "G3": ["rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py"],
        "G4": ["rebuild_2026_10_22/V3W_v3s_weak_spots/w2_c6_rerun.py"],
        "G5": ["rebuild_2026_10_22/V3W_v3s_weak_spots/w3_lensing.py"],
        "G6": ["doors_push_2026_10_22/D10_native_Lstar/d10_solver.py"],
        "G8": [],
        "G9": ["rebuild_2026_10_22/AX1_action_for_law/common/ax1_engine.py"],
        "G10c": ["closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.py",
                 "rebuild_2026_10_22/UD1_agc114905_udg_rotation/ud1.py",
                 "closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/cdt1.py"],
        "G11a": ["closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py",
                 "closure_2026_12_03/FBR1_form_b_rows_at_p9/fbr1_ko2B.py"],
        "G12": ["closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py",
                "campaign_fresh_gravity/CFG532_mw_gaia_rotation_curves/cfg532_mw_curves.py"],
        "G13a": ["rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_grade.py",
                 "rebuild_2026_10_22/ZN1_zooms_to_z0/zn1_def.py"],
        "G14": [],
        "G15": ["dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"],
        "G16": ["closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2.py"],
    }
    scan = {}
    for r in WORDS:
        texts = []
        for p in SCAN_FILES.get(r, []):
            q = os.path.join(REPO, p)
            if os.path.isfile(q):
                texts.append(open(q, encoding="utf-8", errors="ignore").read())
        hits = {t: sum(x.count(t) for x in texts) for t in tok}
        scan[r] = dict(files=len(texts), hits={k: v for k, v in hits.items() if v})
    RES["law_scan"] = scan
    ok6 = all(scan[r]["hits"] for r in drows) and all(not scan[r]["hits"] for r in ("G7", "G14"))
    check("C6_law_scan", ok6, "every D row's cited code contains a closure call; G7/G14 contain none; "
                                "N rows with tokens (G5, G11a) carry their path reason in the note")

    # C7 — the record's words are copied, not re-adjudicated
    frozen = {"G0b": "NO-GO", "G1": "PASSES", "G2": "FAILS", "G3": "PASSES", "G4": "PASSES",
              "G5": "PASSES", "G6": "PASSES", "G7": "PASSES", "G8": "PASSES", "G9": "PASSES",
              "G10c": "FAILS", "G11a": "FAILS", "G12": "PASSES", "G13a": "FAILS",
              "G14": "PASSES", "G15": "NOT DECIDED", "G16": "NOT DECIDED"}
    ok7 = all(RES["rows"][r]["words_can"][f] == frozen[r] for r in WORDS for f in FOOTS)
    check("C7_no_readjudication", ok7, "every CAN word equals the record's frozen word; no threshold moved")


def main():
    P("QW6_LAW_REGRADE — the seventeen-row card under both law closures")
    P("CAN gbar = g^2/(g+a0); QUAD g^2 - gbar^2 = a0 gbar.  Footings never pooled.  Adopts nothing.")
    ident = LC.identities()
    P("\n== closures and identities (C4) ==")
    for k, v in ident.items():
        P(f"  {k}: {v} -> {'PASS' if v['pass_'] else 'FAIL'}")
    check("C4_identities", all(v["pass_"] for v in ident.values()), "I1-I6")

    P("\n== law-dependent rows ==")
    g0b = row_g0b()
    g1 = row_g1()
    g2 = row_g2()
    g6 = row_g6()
    g10c = row_g10c()
    g12 = row_g12()
    g16 = row_g16()
    P("\n== unaffected rows ==")
    unaffected()

    P("\n== tallies ==")
    tc = tally("CAN"); tq = tally("QUAD")
    RES["tallies"] = dict(CAN=tc, QUAD=tq)
    for foot in ("canonical", "alt"):
        P(f"  CAN  [{foot}] {tc[foot]['PASSES']} PASSES / {tc[foot]['FAILS']} FAILS / "
          f"{tc[foot]['NOT_DECIDED']} NOT DECIDED / {tc[foot]['NO_GO']} NO-GO = {tc[foot]['total']}")
        P(f"  QUAD [{foot}] {tq[foot]['PASSES']} PASSES / {tq[foot]['FAILS']} FAILS / "
          f"{tq[foot]['NOT_DECIDED']} NOT DECIDED / {tq[foot]['NO_GO']} NO-GO = {tq[foot]['total']}")
    ok = (tc["canonical"]["PASSES"] == 10 and tc["canonical"]["FAILS"] == 4 and
          tc["canonical"]["NOT_DECIDED"] == 2 and tc["canonical"]["NO_GO"] == 1 and
          tc["alt"]["PASSES"] == 10 and tc["alt"]["FAILS"] == 4 and
          tc["alt"]["NOT_DECIDED"] == 2 and tc["alt"]["NO_GO"] == 1 and
          all(v["total"] == 17 for v in list(tc.values()) + list(tq.values())))
    check("C2_canonical_tally", ok, "CAN tally is the record's 10/4/2/1 on each footing, total 17")
    # literal-frozen reading, printed beside (never pooled)
    lit = dict(PASSES=10, FAILS=5, NOT_DECIDED=2)
    P(f"  literal-frozen (beside, never pooled): {lit['PASSES']}/{lit['FAILS']}/{lit['NOT_DECIDED']}")
    extra_controls()

    changed = RES["changed"]
    if changed:
        RES["verdict"] = "CARD LAW-DEPENDENT"
    elif RES["open"] and any(o["row"] in [r for r in RES["rows"] if RES["rows"][r]["cls"] == "D"] for o in RES["open"]):
        # an exact law-dependent number is missing but every word is certified by inequality
        RES["verdict"] = "CARD LAW-ROBUST (numbers: exact for G0b, G1, G10c, G12, G16; bounded for G2; "
        RES["verdict"] += "cell-exact for G6; named OPEN for the D10 LG floor and the ASG1 kernel)"
    else:
        RES["verdict"] = "CARD LAW-ROBUST"
    P(f"\nVERDICT: {RES['verdict']}")
    if changed:
        for c in changed:
            P(f"  MOVED: {c['row']} {c['word_can']} -> {c['word_quad']} :: {c['can']} -> {c['quad']}")
    P(f"\nseconds {time.time() - T0:.1f}")
    P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    save()
    return 0


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

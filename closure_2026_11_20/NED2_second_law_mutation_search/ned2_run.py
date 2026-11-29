#!/usr/bin/env python3
"""NED2 driver: known answers, calibration (and its twins), the search, the shuffled-gate null.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A search and a screen, not a construction.
Usage (from this folder), each: OMP_NUM_THREADS=1 nice -n 15 python3 ned2_run.py <mode>
  calib               known answers + calibration table  -> calibration.out / calibration.json
  calib --mutate Mx   twin Mx in {M1, M2, M3, M4}        -> calibration_MUTATE_Mx.out / .json
  search              refuses to run unless calibration.json says PASS for the sealed criteria
                      -> search_log.jsonl, search_summary.json, kill_classes.json, search.out
"""
import sys
import json
import math
import time
import hashlib
import itertools
from fractions import Fraction

import numpy as np

import ned2_core as nc
from ned2_core import FOOTS, PRIMS, FORMS, GATES, HERE, REPO

T0 = time.time()
OUT = []
EXPS = [-3.0, -2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 3.0]
SEED, N_DRAW3, N_PARENTS = 20261120, 12000, 30
TAG = ("_" + sys.argv[sys.argv.index("--tag") + 1]) if "--tag" in sys.argv else ""     # re-runs write beside, never over
S4_PRIM = {"th": "TK1; CFG944 Theorem G (B.C15)", "Ac": "AKD1, REL1 (B.C16, B.C17)",
           "tH": "SV5 and the time-only classes (A.C17, A.C23-A.C25, A.C49)"}
S4_EPS = "the clock offset alone (B.C10, B.C11, B.C13, A.C02, A.C05, A.C08, A.C09)"


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def fstr(e):
    fr = Fraction(e).limit_denominator(12)
    return f"{fr.numerator}" if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


def key_str(key):
    return " ".join(f"{p}^{fstr(key[p])}" for p in PRIMS if p in key) or "1"


def fingerprint(key, form):
    items = [(p, key[p]) for p in PRIMS if p in key]
    if form == "STEP" and items:
        s = abs(items[0][1])
        items = [(p, e / s) for p, e in items]
    canon = "|".join(f"{p}^{fstr(e)}" for p, e in items) + "||" + form
    return hashlib.sha256(canon.encode()).hexdigest()[:16], canon


def family(key):
    return " ".join(f"{p}{'+' if key[p] > 0 else '-'}" for p in PRIMS if p in key) or "const"


def s4_class(key):
    hit = [f"{p}: {S4_PRIM[p]}" for p in PRIMS if p in key and p in S4_PRIM]
    if set(key) == {"eps"}:
        hit.append("eps: " + S4_EPS)
    return "; ".join(hit) if hit else None


def write_dead_classes():
    d = dict(note="SLR1 section 4 as this engine's dedup list. kappa = 1/2 FITTED; not theory closed. Adopts nothing.",
             sheet_sha256=sha(HERE.parent / "SLR1_second_law_requirements" / "REQUIREMENTS.md"),
             classes=[
        dict(item="the clock offset Q - 1 alone", lanes="MK1, MK2, DT2, KR1, KR2, KD1, QX6",
             census="B.C10, B.C11, B.C13, A.C02, A.C05, A.C08, A.C09", signature="key is exactly {eps}"),
        dict(item="the clock's expansion theta", lanes="TK1; CFG944 Theorem G", census="B.C15",
             signature="key contains th"),
        dict(item="the clock's acceleration as a falling stiffness, and relative to the baryons", lanes="AKD1, REL1",
             census="B.C16, B.C17", signature="key contains Ac"),
        dict(item="time-only switches of every form", lanes="SV5", census="A.C17, A.C23, A.C24, A.C25, A.C49",
             signature="key contains tH"),
        dict(item="the law's halo density Pi as a flat gate, the specified implementations", lanes="PIK1, PIK2, CP02",
             census="B.C14", signature="none: SLR2a regraded the clamped flat gate as PARTIAL (calibration key C8)"),
        dict(item="the sector's own density", lanes="X22, DF2, DF3", census="A.C15-A.C22; A.R33", signature="OUT OF GRAMMAR"),
        dict(item="potential depth", lanes="PJ1, QX12", census="A.C12, A.C19", signature="OUT OF GRAMMAR"),
        dict(item="every measured host property as a switch", lanes="X19, J1, X58-X64, SK1", census="A.C42-A.C46, B.C42",
             signature="OUT OF GRAMMAR"),
        dict(item="switches multiplying the law, walls and envelopes", lanes="SWT1 class", census="B.C1-B.C5, A.C06, A.C46",
             signature="OUT OF GRAMMAR (the grammar gates the dust term, never the law)"),
        dict(item="late conversion, warm components, late warmth", lanes="SS1-SS4, WM1, GRW1", census="B.C7, B.C9, B.C12",
             signature="OUT OF GRAMMAR"),
        dict(item="couplings to matter or dark energy", lanes="R541A-E, X54, X6, X57", census="B.C29, A.C26, A.C38-A.C40",
             signature="OUT OF GRAMMAR"),
        dict(item="material, contact and edge media", lanes="ELA1, FINAL-7, NBC1, EDG1", census="B.C26, B.C30, B.C31",
             signature="OUT OF GRAMMAR"),
        dict(item="supply routes for the amount", lanes="LFS1, SMF1, VCC1, CSD1, VSH1", census="B.C20, B.C21, B.C25, B.C27",
             signature="OUT OF GRAMMAR"),
        dict(item="listed nonlocal and memory kernels", lanes="FA3", census="A.C51-A.C53", signature="OUT OF GRAMMAR"),
        dict(item="particles, PBHs, compact remnants", lanes="HF1, PB1-PB4, NA2", census="A.C34-A.C37", signature="OUT OF GRAMMAR"),
        dict(item="the fold as a seed", lanes="QSG3, QSG4", census="B.C40", signature="OUT OF GRAMMAR"),
    ])
    json.dump(d, open(HERE / "dead_classes.json", "w"), indent=1)


# ---------------------------------------------------------------- known answers
def known_answers(envs):
    ka = {}
    e = envs["canonical"]
    # KA1 growth
    out, xs = nc.rk4_growth(np.full((1, 2 * e.gN + 1), 12.0), nc.KS * e.h, e.Om, e.FB, e.gx0, 0.0, e.gN)
    dev = float(np.max(np.abs(np.exp(2 * (out[0, :, -1] - e.gref[:, -1])) - 1)))
    o2, x2 = nc.rk4_growth(None, np.array([0.1]), 1.0, e.FB, -math.log(11.0), -math.log(2.0), 240)
    sl = np.diff(o2[0, 0]) / np.diff(x2)
    fb = 0.15712
    o3, x3 = nc.rk4_growth(None, np.array([0.1]), 1.0, fb, math.log(1e-6), math.log(1e-6) + 12.0, 1200, soft_all=True)
    pnum = float((o3[0, 0, -1] - o3[0, 0, -101]) / (x3[-1] - x3[-101]))
    Pq = (1.5 * fb + math.sqrt(2.25 * fb ** 2 + 9 * fb * (1 - fb))) / 2
    pan = (-0.5 + math.sqrt(0.25 + 4 * Pq)) / 2
    ka["KA1"] = dict(stiff_dev=dev, eds_slope_dev=float(np.max(np.abs(sl - 1))), soft_exp=pnum, soft_exp_analytic=pan,
                     ok=bool(dev < 1e-6 and np.max(np.abs(sl - 1)) < 1e-3 and abs(pnum - 0.6095) < 2e-3 and abs(pnum - pan) < 2e-3))
    # KA2 FLD1
    got = {M: [round(e.rfold(z, M), 2) for z in (0, 2, 4)] for M in (9.4, 10.9)}
    r7 = e.rta(0.0, 10.9) / e.rfold(0.0, 10.9)
    ka["KA2"] = dict(rfold=got, rta_over_rfold=r7,
                     ok=bool(all(abs(a - b) <= 0.01 for a, b in zip(got[9.4], (62.17, 21.26, 7.59)))
                             and all(abs(a - b) <= 0.01 for a, b in zip(got[10.9], (196.86, 67.56, 24.51)))
                             and abs(r7 - 378.443 / 196.863) < 1e-3))
    # KA3 phantom
    M = 1e11 * nc.MSUN
    rM = math.sqrt(nc.G * M / e.a0)
    rr = np.geomspace(1e-6 * rM, 60 * rM, 200001)
    rh = nc.rho_ph(M, rr, e.a0) * 4 * math.pi * rr ** 2
    mnum = float(np.sum(0.5 * (rh[1:] + rh[:-1]) * np.diff(rr)) / M)
    ka["KA3"] = dict(numeric=mnum, closed=math.sqrt(3600.25) - 0.5, ok=bool(abs(mnum / (math.sqrt(3600.25) - 0.5) - 1) < 1e-4))
    # KA4
    w = {}
    for f in FOOTS:
        x = envs[f].I0 * 3401.0 ** 3 / (4 * envs[f].muB1a ** 2)
        w[f] = x / (1 + x)
    ka["KA4"] = dict(w=w, ok=bool(all(abs(v / 0.01 - 1) < 1e-5 for v in w.values())))
    # KA5 CP02's two examples through the composite gate (Pi^3 with E at u = 1)
    Cc, q, eps = 1e6, 1.000001, 1e-6
    Sv = math.exp(-1.0)
    rows = []
    for gam in (1e-8, 1e-5):
        D = Cc * eps ** 2 * 3 * Sv - gam
        cc = 1 + gam + Cc * (q ** 2 - 1) * (-3 * Sv)
        A = q ** 2 * 2 * Cc * Sv - cc ** 2 / D
        n = q * 2 * Cc * eps * Sv + (1 + gam - Cc * eps ** 2 * (-3 * Sv))
        good, _, _ = nc.healthy(np.array([math.log(2 * Cc * eps)]), np.array([1.0]), eps, 0.5 * math.log(4 * Cc * gam),
                                gam, "E", 3.0)
        rows.append(dict(gamma=gam, omega2=n / A, healthy=bool(good[0]), ok=bool(good[0] == (n / A > 0))))
    ka["KA5"] = dict(rows=rows, ok=all(r["ok"] for r in rows))
    # KA6 composite derivatives against sympy
    import sympy as sp
    u = sp.symbols("u", positive=True)
    worst = 0.0
    for form, fn in (("E", lambda v: sp.exp(-v)), ("P1", lambda v: 1 / (1 + v)), ("PH", lambda v: (1 + v) ** sp.Rational(-1, 2)),
                     ("FERMI", lambda v: 1 - sp.tanh(v))):
        for a in (1.0, 2.0, 3.0, 0.5):
            ex = fn(u ** sp.nsimplify(a))
            for uv in (0.05, 0.7, 1.3, 3.0):
                lS, l1, l2, s2 = nc.gate_comp(form, a, np.array([uv]))
                t = [float(ex.subs(u, uv)), float(sp.diff(ex, u).subs(u, uv)), float(sp.diff(ex, u, 2).subs(u, uv))]
                mine = [math.exp(lS[0]), -math.exp(l1[0]), float(s2[0]) * math.exp(l2[0])]
                for x_, y_ in zip(mine, t):
                    if abs(y_) > 1e-300:
                        worst = max(worst, abs(x_ / y_ - 1))
    ka["KA6"] = dict(max_rel=worst, ok=bool(worst < 1e-6))
    # KA7 E1's FRW threshold
    lxf = math.log10(1e6 * 3401.0 ** 3 / (e.muB1b * math.sqrt(2.0)))
    r = nc.grade(e, dict(key={"Pi": 1.0}, form="E", mu_list=[e.muB1b]), full=True, want_null=False)
    ka["KA7"] = dict(log10_xi_min=lxf, pole_best=r.get("h12_parts", {}).get("pole_best"), ok=bool(9.45 <= lxf <= 9.55))
    # KA8 reference halo and beta model
    hb = nc.ref_halo(1e12, 0.3)
    from scipy.integrate import quad
    mb = quad(lambda r_: 4 * math.pi * r_ * r_ * (1 + (r_ / 5.0) ** 2) ** (-0.645) / e.beta_norm, 0, 200.0, epsrel=1e-12)[0]
    ka["KA8"] = dict(res_ta=hb["res_ta"], beta_norm_dev=mb - 1, ok=bool(abs(hb["res_ta"]) < 1e-10 and abs(mb - 1) < 1e-6))
    # KA9 K4's lenient band
    lo, hi = e.kids_rb_band["B1_low"]
    zlo, zhi = (lo / nc._RHOB05) ** (1 / 3) - 1, (hi / nc._RHOB05) ** (1 / 3) - 1
    ka["KA9"] = dict(band_Msun_pc3=[lo, hi], z_eq=[zlo, zhi], ok=bool(3.0 <= zlo <= zhi <= 8.3))
    for k, v in ka.items():
        P(f"{k}: {'PASS' if v['ok'] else 'FAIL'}  " + json.dumps({a: b for a, b in v.items() if a != 'ok'}, default=float)[:230])
    return ka


# ---------------------------------------------------------------- calibration
def calib_candidates(envs):
    x14 = json.load(open(REPO / "rebuild_2026_10_22" / "X14_caustic_completion" / "x14_caustic_completion_results.json"))
    win = x14["classes"]["C1"]["FT_window"]
    mu_b = {f: 0.1 * math.sqrt(win["beta_max"]["mu_0.1"] / win["beta_min_conservative(M-1=x)"][f]) for f in FOOTS}
    return [
        ("C1", "K1(a1) the unchanged constant", dict(key={}, form="ONE"), "FAILS AT W1"),
        ("C2", "K1(b) the regularising term's window", dict(key={}, form="ONE", mu_by_foot=mu_b), "FAILS AT H2"),
        ("C3", "K2-N", dict(key={"No": 1.0}, form="STEP"), "FAILS AT H7 / H9"),
        ("C4", "K3", dict(key={"db": 1.0}, form="STEP"), "FAILS AT H7 / H9"),
        ("C5", "K4", dict(key={"rb": -1.0}, form="STEP"), "FAILS AT H6"),
        ("C6", "K5-A (E1)", dict(key={"Pi": 1.0}, form="E"), "FAILS AT H12"),
        ("C7a", "K5-B (P1)", dict(key={"Pi": 1.0}, form="P1"), "FAILS AT H12"),
        ("C7b", "K5-B (PH)", dict(key={"Pi": 1.0}, form="PH"), "FAILS AT H12"),
        ("C8", "K5-C (F3C)", dict(key={"Pi": 3.0}, form="E"), "PARTIAL (W1 ONLY), FRAGILE"),
        ("C9", "K2-T", dict(key={"ts": 1.0}, form="STEP"), "PARTIAL (W1 ONLY); H7, H8 (RC100), H9 NOT DECIDED"),
        ("C10", "K5-A' (FERMI, raw stiffness)", dict(key={"Pi": 1.0}, form="FERMI"), "PARTIAL (W1 ONLY), FRAGILE"),
        ("P1", "cold dust in the linear cosmology", dict(key={}, form="ONE", mu_one=True), "passes today"),
        ("P2", "the law's layout in a slow galaxy", dict(key={}, form="ZERO"), "passes today"),
        ("P3", "the two joined by fiat", dict(key={}, form="FIAT", special="ORACLE"), "none"),
        ("N1", "planted nonsense: the switch inverted", dict(key={"Pi": -1.0}, form="E"), "none"),
        ("N2a", "planted nonsense: random table, STEP", dict(key={"Pi": 1.0}, form="STEP", special="RANDOM", seed=SEED), "none"),
        ("N2b", "planted nonsense: random table, E", dict(key={"Pi": 1.0}, form="E", special="RANDOM", seed=SEED + 1), "none"),
    ]


CAL_WINDOWS = {"C8": {"canonical": (-2.1, 0.4), "alt": (-2.1, 0.6)}, "C10": {"canonical": (-2.3, -0.4), "alt": (-2.3, -0.3)}}


def check_row(cid, f, r, env, cand):
    lab, ff, fl = r["label"], r["first_fail"], " ".join(r["flags"])
    pg = r.get("per_gate", {})
    if cid == "C1":
        return lab == "FAILS AT W1g", ""
    if cid == "C2":
        mu = cand["mu_list"][0]
        x = env.I0 * 3401.0 ** 3 / (4 * mu ** 2)
        return ff in ("H1", "H2") and x / (1 + x) > 0.99, f"mu {mu:.4f}, w(z 3400) {x / (1 + x):.5f}"
    if cid in ("C3", "C4"):
        return lab == "FAILS AT H7/H9", ""
    if cid == "C5":
        return lab == "FAILS AT H6", ""
    if cid in ("C6", "C7a", "C7b"):
        return lab == "FAILS AT H12", ""
    if cid in ("C8", "C10"):
        ok = lab.startswith("PARTIAL (W1 ONLY") and "FRAGILE" in fl
        rg = (r.get("window") or {}).get("ranges") or []
        ex = CAL_WINDOWS[cid][f]
        ok = ok and len(rg) == 1 and abs(rg[0][0] - ex[0]) <= 0.2 + 1e-9 and abs(rg[0][1] - ex[1]) <= 0.2 + 1e-9
        return ok, f"window {rg} (hand {list(ex)})"
    if cid == "C9":
        return lab == "PARTIAL (W1 ONLY; H7/H9, H8rc NOT DECIDED)", ""
    if cid == "P1":
        need = ["H1", "H2", "H3", "H4", "H5", "H6", "H7lin", "H13"]
        return all(pg.get(g, {}).get("any_pass") for g in need), "rows " + ",".join(g for g in need if pg.get(g, {}).get("any_pass"))
    if cid == "P2":
        return all(pg.get(g, {}).get("any_pass") for g in ("W1g", "H10")), ""
    if cid == "P3":
        return lab == "SURVIVOR PENDING AUDIT", f"rows gated and passed: {','.join(g for g in GATES if pg.get(g, {}).get('any_pass'))}"
    if cid == "N1":
        return ff in ("H1", "H2", "H3"), ""
    if cid in ("N2a", "N2b"):
        return lab.startswith("FAILS") or lab.startswith("ILL"), ""
    return False, "?"


def run_calib(mut):
    tag = f"_MUTATE_{mut}" if mut else ""
    if mut == "M1":
        nc.MUT["ceil"] = 1e8
    elif mut == "M2":
        nc.MUT["fsoft_growth"] = 1e7
    elif mut == "M3":
        nc.MUT["swap_edges"] = True
    elif mut == "M4":
        nc.MUT["pole_line"] = 1e-30
    crit = sha(HERE / "FROZEN_CRITERIA.md")
    seal = open(HERE / "SEAL.md").read()
    P(f"NED2 calibration{(' MUTATE ' + mut) if mut else ''}. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    P(f"criteria sha256 {crit} ({'equal to SEAL' if crit in seal else 'DIFFERS FROM SEAL'}); a0kit footings "
      f"{nc.a0kit.footings()} (record {nc.RECORD_A0})")
    sheet = sha(HERE.parent / "SLR1_second_law_requirements" / "REQUIREMENTS.md")
    P(f"sheet sha256 {sheet} ({'equal to its SEAL' if sheet in open(HERE.parent / 'SLR1_second_law_requirements' / 'SEAL.md').read() else 'DIFFERS'})")
    envs = {f: nc.Env(f) for f in FOOTS}
    P(f"[environments built at {time.time() - T0:.1f} s]")
    for f in FOOTS:
        e = envs[f]
        P(f"{f}: a0 {e.a0:.4e}; rho_DE {e.rhoDE:.3e} kg/m^3; mu_B1a {e.muB1a:.3f}, mu_B1b {e.muB1b:.5g}; z_BBN {e.zBBN:.3e}; "
          f"E1 {e.E1}, E4 {e.E4}; KiDS soft-region edges {({k: round(v, 1) for k, v in e.kids_edges.items()})} kpc; "
          f"gas bands (Msun/pc^3) {({k: [float(f'{a:.3g}'), float(f'{b:.3g}')] for k, (a, b) in e.kids_rb_band.items()})}")
    ka = known_answers(envs) if not mut else {}
    res = dict(mutate=mut, criteria_sha256=crit, known_answers=ka, rows=[])
    P("\nid | key | hand label | canonical | alt | as required")
    allok = all(v["ok"] for v in ka.values())
    for cid, name, cand, hand in calib_candidates(envs):
        row = dict(id=cid, name=name, hand=hand, key=key_str(cand["key"]), form=cand["form"])
        oks = []
        for f in FOOTS:
            c = dict(cand)
            if "mu_by_foot" in c:
                c["mu_list"] = [c["mu_by_foot"][f]]
            if c.get("mu_one"):
                c["mu_list"] = [envs[f].muB1b]
            r = nc.grade(envs[f], c, full=cid in ("P1", "P2", "P3", "C2"), want_null=False)
            ok, note = check_row(cid, f, r, envs[f], c)
            oks.append(ok)
            row[f] = dict(label=r["label"], first_fail=r["first_fail"], margin=r["margin"], flags=r["flags"], notg=r["notg"],
                          window=r.get("window"), best=r["best"], note=note, ok=bool(ok), h12_parts=r.get("h12_parts"),
                          per_gate={g: v for g, v in r.get("per_gate", {}).items()},
                          growth=(np.nanmin(r["growth_vals"], axis=(0, 1)).tolist() if "growth_vals" in r else None))
        row["ok"] = bool(all(oks))
        allok = allok and row["ok"]
        res["rows"].append(row)

        def cell(d):
            m = d["margin"]
            s = d["label"] + (f" [{m:+.3g} dex]" if d["first_fail"] and m is not None and np.isfinite(m) else "")
            s += (" " + "; ".join(d["flags"])) if d["flags"] else ""
            return s + (f" ({d['note']})" if d["note"] else "")
        P(f"{cid} | {name}: {row['key']}, {cand['form']} | {hand} | {cell(row['canonical'])} | {cell(row['alt'])} | "
          f"{'yes' if row['ok'] else 'NO'}")
    if mut:
        base = json.load(open(HERE / "calibration.json"))
        b = {r["id"]: r for r in base["rows"]}
        m = {r["id"]: r for r in res["rows"]}
        bite = {}
        for f in FOOTS:
            if mut == "M1":
                bite[f] = m["C1"][f]["first_fail"] != "W1g"
            elif mut == "M2":
                bite[f] = m["C5"][f]["first_fail"] not in ("H5", "H6", "H7lin")
            elif mut == "M3":
                bite[f] = (m["C3"][f]["label"] != b["C3"][f]["label"]) or (m["C4"][f]["label"] != b["C4"][f]["label"])
            elif mut == "M4":
                bite[f] = (m["C6"][f]["first_fail"] != "H12") or (m["C6"][f]["margin"] - b["C6"][f]["margin"] >= 5.0)
        res["bites"] = bite
        P(f"\nTWIN {mut} bites: {bite}")
        P({"M1": "C1", "M2": "C5", "M3": "C3 / C4", "M4": "C6"}[mut] + " under the twin: " +
          " / ".join(f"{m[c][f]['label']} [{m[c][f]['margin']}]" for c in {"M1": ["C1"], "M2": ["C5"], "M3": ["C3", "C4"], "M4": ["C6"]}[mut] for f in FOOTS))
    else:
        res["pass"] = bool(allok)
        P(f"\nCALIBRATION {'PASSES' if allok else 'FAILED'} (known answers {'all pass' if all(v['ok'] for v in ka.values()) else 'SOME FAIL'}; "
          f"rows {sum(r['ok'] for r in res['rows'])} of {len(res['rows'])})")
    res["wall_s"] = round(time.time() - T0, 1)
    P(f"wall {res['wall_s']} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    json.dump(res, open(HERE / f"calibration{tag}.json", "w"), indent=1, default=float)
    open(HERE / f"calibration{tag}.out", "w").write("\n".join(OUT) + "\n")


# ---------------------------------------------------------------- the search
def enumerate_grammar():
    """Arity 1 and 2 exhaustively; 12,000 seeded distinct draws at arity 3."""
    cands = []
    for p in PRIMS:
        for e in EXPS:
            for fm in FORMS:
                cands.append((dict([(p, e)]), fm, "arity1"))
    for p, q in itertools.combinations(PRIMS, 2):
        for e1 in EXPS:
            for e2 in EXPS:
                for fm in FORMS:
                    cands.append(({p: e1, q: e2}, fm, "arity2"))
    rng = np.random.default_rng(SEED)
    seen, n3 = set(), 0
    while n3 < N_DRAW3:
        tri = sorted(rng.choice(len(PRIMS), 3, replace=False).tolist())
        ee = rng.integers(0, len(EXPS), 3).tolist()
        fm = FORMS[int(rng.integers(0, len(FORMS)))]
        k = (tuple(tri), tuple(ee), fm)
        if k in seen:
            continue
        seen.add(k)
        n3 += 1
        cands.append(({PRIMS[i]: EXPS[j] for i, j in zip(tri, ee)}, fm, "arity3_draw"))
    return cands


def grade_both(envs, key, form):
    out = {}
    for f in FOOTS:
        r = nc.grade(envs[f], dict(key=key, form=form))
        out[f] = r
    return out


def line_of(i, key, form, origin, fp, canon, s4, calib, rr):
    rec = dict(i=i, fp=fp, key=key_str(key), form=form, origin=origin, fam=family(key))
    if s4:
        rec["s4"] = s4
    if calib:
        rec["calib"] = calib
    for f, tagf in (("canonical", "c"), ("alt", "a")):
        r = rr[f]
        d = dict(label=r["label"], ff=r["first_fail"], d=r["depth"],
                 m=(None if r["margin"] is None or not np.isfinite(r["margin"]) else round(r["margin"], 4)), n=r["nconfig"])
        if r["best"]:
            d["best"] = [r["best"]["mu_fac"], r["best"]["bracket"], round(r["best"]["log10_Xc"], 2)]
        if r["flags"]:
            d["flags"] = r["flags"]
        if r["first_fail"] is None:
            d["notg"] = r["notg"]
            d["window"] = r.get("window")
        nr = r.get("noref")
        if nr is not None:
            d["noref"] = [nr["first_fail"], nr["depth"]]
        rec[tagf] = d
    return rec


def run_search():
    crit = sha(HERE / "FROZEN_CRITERIA.md")
    cal = json.load(open(HERE / "calibration.json"))
    if not (cal.get("pass") and cal.get("criteria_sha256") == crit and crit in open(HERE / "SEAL.md").read()):
        P("CALIBRATION FAILED or criteria changed: the search is not run.")
        open(HERE / "search.out", "w").write("\n".join(OUT) + "\n")
        sys.exit(1)
    for m in ("M1", "M2", "M3", "M4"):
        tw = json.load(open(HERE / f"calibration_MUTATE_{m}.json"))
        P(f"twin {m} bites: {tw['bites']}")
    P(f"NED2 search. criteria sha256 {crit} (equal to SEAL); calibration PASS. kappa = 1/2 FITTED; not theory closed.")
    write_dead_classes()
    envs = {f: nc.Env(f) for f in FOOTS}
    P(f"[environments built at {time.time() - T0:.1f} s]")
    calfp = {}
    for cid, name, cand, hand in calib_candidates(envs):
        if cid.startswith("C") and cand["key"]:
            calfp[fingerprint(cand["key"], cand["form"])[0]] = cid
    cands = enumerate_grammar()
    P(f"grammar: {sum(1 for c in cands if c[2] == 'arity1')} arity-1, {sum(1 for c in cands if c[2] == 'arity2')} arity-2, "
      f"{sum(1 for c in cands if c[2] == 'arity3_draw')} arity-3 draws (seed {SEED}) before fingerprinting")
    log = open(HERE / f"search_log{TAG}.jsonl", "w")
    seen = {}
    recs = []
    nconf = {f: 0 for f in FOOTS}
    null = {f: dict(open=np.zeros(len(nc.ASSIGN), int), s4=np.zeros(len(nc.ASSIGN), int)) for f in FOOTS}
    ndup = 0

    def do(key, form, origin):
        nonlocal ndup
        fp, canon = fingerprint(key, form)
        if fp in seen:
            ndup += 1
            return None
        s4 = s4_class(key)
        rr = grade_both(envs, key, form)
        rec = line_of(len(recs), key, form, origin, fp, canon, s4, calfp.get(fp), rr)
        for f in FOOTS:
            nconf[f] += rr[f]["nconfig"]
            null[f]["s4" if s4 else "open"] += rr[f]["null"].astype(int)
        seen[fp] = len(recs)
        rec["_key"] = dict(key)
        recs.append(rec)
        log.write(json.dumps({k: v for k, v in rec.items() if k != "_key"}, default=float) + "\n")
        if len(recs) % 1000 == 0:
            log.flush()
            P(f"  graded {len(recs)} (skipped {ndup} repeats) at {time.time() - T0:.0f} s")
        return rec

    for key, form, origin in cands:
        do(key, form, origin)
    n_primary = len(recs)
    stage_primary = time.time() - T0
    P(f"[primary pass done: {n_primary} distinct formulas, {ndup} repeats skipped, {stage_primary:.0f} s]")
    # crossover of the best candidates that are not S4 and not calibration keys
    def rank(r):
        d = min(r["c"]["d"], r["a"]["d"])
        ms = [x for x in (r["c"]["m"], r["a"]["m"]) if x is not None]
        return (-d, -(min(ms) if ms else -1e9), r["fp"])
    pool = sorted([r for r in recs if "s4" not in r and "calib" not in r and min(r["c"]["d"], r["a"]["d"]) >= 0], key=rank)
    parents = pool[:N_PARENTS]
    P("crossover parents (depth on the weaker footing, key, form): " + "; ".join(
        f"{min(p['c']['d'], p['a']['d'])} {p['key']} {p['form']}" for p in parents))
    for a, b in itertools.combinations(parents, 2):
        key = dict(a["_key"])
        for p, e in b["_key"].items():
            key[p] = key.get(p, 0.0) + e
        key = {p: e for p, e in key.items() if abs(e) > 1e-12}
        if not key:
            continue
        for fm in dict.fromkeys([a["form"], b["form"]]):
            do(key, fm, "crossover")
    log.close()
    P(f"[crossover done: {len(recs) - n_primary} new formulas, total {len(recs)}, {time.time() - T0:.0f} s]")
    summarise(recs, nconf, null, n_primary, ndup, stage_primary, crit)


def overall(r):
    lc, la = r["c"]["label"], r["a"]["label"]
    if "s4" in r:
        return "S4"
    if lc.startswith("ILL") or la.startswith("ILL"):
        return "ILL-DEFINED"
    if lc.startswith("FAILS") or la.startswith("FAILS"):
        return "FAILS"
    if lc.startswith("SURVIVOR") and la.startswith("SURVIVOR"):
        return "SURVIVOR PENDING AUDIT"
    return "PARTIAL"


def summarise(recs, nconf, null, n_primary, ndup, stage_primary, crit):
    S = dict(criteria_sha256=crit, n_formulas=len(recs), n_primary=n_primary, n_crossover=len(recs) - n_primary,
             repeats_skipped=ndup, n_configurations=nconf, wall_primary_s=round(stage_primary, 1))
    tally = {}
    for r in recs:
        tally[overall(r)] = tally.get(overall(r), 0) + 1
    S["overall"] = tally
    by_origin = {}
    for r in recs:
        by_origin.setdefault(r["origin"], {}).setdefault(overall(r), 0)
        by_origin[r["origin"]][overall(r)] += 1
    S["by_origin"] = by_origin
    # first failing gate per footing, open (non-S4) formulas
    for tagf, f in (("c", "canonical"), ("a", "alt")):
        rows, rows_nr = {}, {}
        for r in recs:
            if "s4" in r:
                continue
            k = r[tagf]["ff"] or r[tagf]["label"].split(" (")[0]
            rows[k] = rows.get(k, 0) + 1
            nr = r[tagf].get("noref")
            k2 = k if nr is None else (nr[0] or "no gated row fails")
            rows_nr[k2] = rows_nr.get(k2, 0) + 1
        S[f"first_fail_{f}"] = rows
        S[f"first_fail_{f}_REF_LAYOUT_off"] = rows_nr
    # families
    fam = {}
    for r in recs:
        if "s4" in r:
            continue
        d = fam.setdefault(r["fam"], dict(n=0, overall={}, gates_c={}, gates_a={}, best_depth=-9, best=None))
        d["n"] += 1
        d["overall"][overall(r)] = d["overall"].get(overall(r), 0) + 1
        for tagf in ("c", "a"):
            k = r[tagf]["ff"] or "none"
            d["gates_" + tagf][k] = d["gates_" + tagf].get(k, 0) + 1
        dep = min(r["c"]["d"], r["a"]["d"])
        ms = [x for x in (r["c"]["m"], r["a"]["m"]) if x is not None]
        mw = min(ms) if ms else None
        if dep > d["best_depth"] or (dep == d["best_depth"] and mw is not None and (d["best"] is None or d["best"][3] is None or mw > d["best"][3])):
            d["best_depth"] = dep
            d["best"] = [r["key"], r["form"], [r["c"]["label"], r["a"]["label"]], mw]
    S["families"] = fam
    dead = []
    for name, d in sorted(fam.items()):
        if set(d["overall"]) <= {"FAILS", "ILL-DEFINED"}:
            dead.append(dict(family=name, members=d["n"], deciding_gates_canonical=d["gates_c"], deciding_gates_alt=d["gates_a"],
                             deepest_member=d["best"], statement=f"every one of the {d['n']} graded members fails; "
                             f"gates (canonical) {d['gates_c']}"))
    json.dump(dict(note="Families of this grammar in which every graded member fails. A family is a set of quantities with the "
                        "signs of their powers. kappa = 1/2 FITTED; not theory closed. Adopts nothing.", classes=dead),
              open(HERE / f"kill_classes{TAG}.json", "w"), indent=1, default=float)
    S["n_dead_families"], S["n_families"] = len(dead), len(fam)
    # survivors / partials
    S["survivors"] = [dict(key=r["key"], form=r["form"], origin=r["origin"], c=r["c"], a=r["a"]) for r in recs if overall(r) == "SURVIVOR PENDING AUDIT"]
    part = [r for r in recs if overall(r) == "PARTIAL"]
    pf = {}
    for r in part:
        pf.setdefault(r["fam"], []).append(r)
    S["partial_families"] = {k: dict(n=len(v), fragile=sum(1 for r in v if any("FRAGILE" in x for x in r["c"].get("flags", []))),
                                     examples=[[r["key"], r["form"], r["c"]["label"], r["c"].get("flags"), r["c"].get("window"),
                                                r["a"].get("window")] for r in v[:4]]) for k, v in pf.items()}
    # S4 concordance: numeric rows of the section-4 keys
    s4 = {}
    for r in recs:
        if "s4" not in r:
            continue
        cls = "+".join(sorted(p for p in ("th", "Ac", "tH", "eps") if p in r["_key"] and (p != "eps" or set(r["_key"]) == {"eps"})))
        d = s4.setdefault(cls, dict(n=0, numeric_no_fail_both=0, gates_c={}))
        d["n"] += 1
        if r["c"]["ff"] is None and r["a"]["ff"] is None and not r["c"]["label"].startswith("ILL"):
            d["numeric_no_fail_both"] += 1
        k = r["c"]["ff"] or r["c"]["label"].split(" (")[0]
        d["gates_c"][k] = d["gates_c"].get(k, 0) + 1
    S["s4_concordance"] = s4
    # null
    nul = {}
    for f in FOOTS:
        for grp in ("open", "s4"):
            v = null[f][grp]
            oth = np.delete(v, nc.REAL_ASSIGN)
            nul[f"{f}_{grp}"] = dict(real=int(v[nc.REAL_ASSIGN]), shuffled_mean=float(oth.mean()), shuffled_median=float(np.median(oth)),
                                     shuffled_max=int(oth.max()), shuffled_nonzero=int((oth > 0).sum()),
                                     rank_of_real=int((oth >= v[nc.REAL_ASSIGN]).sum()) + 1, n_assignments=len(v),
                                     counts=v.tolist())
    S["null"] = nul
    S["assignments"] = [list(a) for a in nc.ASSIGN]
    S["wall_s"] = round(time.time() - T0, 1)
    json.dump(S, open(HERE / f"search_summary{TAG}.json", "w"), indent=1, default=float)
    P("\n=== summary ===")
    P(f"formulas graded {S['n_formulas']} (primary {n_primary}, crossover {S['n_crossover']}; repeats skipped {ndup}); "
      f"configurations {nconf}")
    P(f"overall: {tally}")
    P(f"by origin: {by_origin}")
    for f in FOOTS:
        P(f"first failing gate, open formulas, {f}: {S[f'first_fail_{f}']}")
        P(f"  with the REF-LAYOUT rows off: {S[f'first_fail_{f}_REF_LAYOUT_off']}")
    P(f"families {len(fam)}, of which every member fails: {len(dead)}")
    P(f"survivors: {len(S['survivors'])}")
    for s in S["survivors"][:40]:
        P(f"  {s['key']} {s['form']} [{s['origin']}] window c {s['c'].get('window')} a {s['a'].get('window')} notg {s['c'].get('notg')}")
    P(f"partial families: " + json.dumps({k: [v['n'], v['fragile']] for k, v in S['partial_families'].items()}))
    P(f"S4 concordance: {json.dumps(s4)}")
    for k, v in nul.items():
        P(f"null {k}: real {v['real']}; shuffled mean {v['shuffled_mean']:.2f}, median {v['shuffled_median']}, max {v['shuffled_max']}, "
          f"nonzero {v['shuffled_nonzero']} of {v['n_assignments'] - 1}; rank of real {v['rank_of_real']}")
    P(f"wall {S['wall_s']} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    open(HERE / f"search{TAG}.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "calib":
        run_calib(sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else "")
    elif mode == "search":
        run_search()
    else:
        print(__doc__)

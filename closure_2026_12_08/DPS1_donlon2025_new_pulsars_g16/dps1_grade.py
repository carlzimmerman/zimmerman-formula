#!/usr/bin/env python3
"""DPS1: G16 kill-only on binary pulsars not among the 69 rows (criteria DPS1_CRITERIA.md, departure D1, circularity
note). kappa = 1/2 FITTED; canonical / alt never pooled. Adopts nothing; changes no gate word.

  python3 -I -B dps1_grade.py <repo root> predict           graded set, predictions, S, K0, K1, MUTATE (no measured value)
  python3 -I -B dps1_grade.py <repo root> grade <sealed>    opens the sealed file (sha256 checked), words, beside rows

Readings per footing on PSR1's four halo-free rows: EF (PSR1's L tables), RM-v and RM-phi (N table + cold mass from
dps1_cold_mass.json), predicted halo H_M085..H_M138 (PSR1 tables). Beside: N, Hfit.
"""
import csv, hashlib, importlib.util, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as CHI2

ROOT = os.path.abspath(sys.argv[1]); MODE = sys.argv[2]
HERE = os.path.dirname(os.path.abspath(__file__))
PSR = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")
LOG = []


def say(s=""):
    print(s); LOG.append(s)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec)
    sys.modules[name] = m; spec.loader.exec_module(m); return m


EV = load("psr1_eval", os.path.join(PSR, "psr1_eval.py"))
G = 4.30091e-6; KPC_M = 3.0856775814913673e19; ACC = 1e6 / KPC_M; R0 = EV.R0
MMSYR = 1e-3 / 3.15576e7                                  # 1 mm/s/yr in m/s^2 (PSR1 departure 1)
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]
MASSES = ["H_M085", "H_M101", "H_M117", "H_M138"]
FOOT = ["canonical", "alt"]
READ = ["RMv", "RMphi", "EF"]
PLINE = 0.0027; PCONS = 0.05
F = EV.load_fields(ROOT)
COLD = json.load(open(os.path.join(HERE, "dps1_cold_mass.json")))
RS = np.array(COLD["r_kpc"])
SEALED_SHA = "1a88093ee746a58ff905b1b866f2c671b38bfb408e92783a4952bc65acec2a5d"

# ---------------------------------------------------------------- exclusion lists (criteria section 2)
OLD = [r["pulsar"] for r in csv.DictReader(open(os.path.join(PSR, "psr1_open_lookup.csv")))]
ALIAS = {"B1259-63": "J1302-6350", "B1534+12": "J1537+1155", "B1913+16": "J1915+1606"}


def norm(n):
    n = n.upper().replace("PSR", "").replace(" ", "").strip()
    for suf in ("A/B", "A", "B"):
        if n.startswith("J0737-3039") and n.endswith(suf):
            return "J0737-3039"
    return n


OLDN = set()
for n in OLD:
    OLDN.add(norm(n))
    if n in ALIAS: OLDN.add(norm(ALIAS[n]))
    for b, j in ALIAS.items():
        if norm(j) == norm(n): OLDN.add(norm(b))
OLDPOS = {}
for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))):
    OLDPOS[r["name"]] = (float(r["l_deg"]), float(r["b_deg"]))


def sep(l1, b1, l2, b2):
    l1, b1, l2, b2 = map(math.radians, (l1, b1, l2, b2))
    c = math.sin(b1) * math.sin(b2) + math.cos(b1) * math.cos(b2) * math.cos(l1 - l2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


# ---------------------------------------------------------------- readings
_MC = {}


def mc(kind, tag, foot):
    return np.array(COLD["rows"][tag][f"Mc_{'v' if kind == 'RMv' else 'phi'}_{foot}"])


def g3(model, tag, foot, x):
    """signed 3-vector field (m/s^2) of a reading at Galactocentric x (kpc)."""
    if model == "EF":
        T = F[f"L_{foot}__{tag}"]
    elif model in ("RMv", "RMphi"):
        T = F[f"N__{tag}"]
    else:
        T = F[f"{model}__{tag}"]
    v = EV._g(T, *x)
    if model in ("RMv", "RMphi"):
        r = float(np.linalg.norm(x))
        if not (RS[0] <= r <= RS[-1]):
            raise ValueError("outside the cold-mass radial table")
        gs = G * float(np.interp(r, RS, mc(model, tag, foot))) / r ** 2 * ACC
        v = v - gs * np.asarray(x) / r
    return v


def geom(l_deg, b_deg, d_kpc, zsun=0.0):
    l, b = math.radians(l_deg), math.radians(b_deg)
    n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)])
    S = np.array([R0, 0.0, zsun]); X = S + d_kpc * n
    return n, S, X


def dalos(model, tag, foot, l, b, d, zsun=0.0, mutate=False):
    n, S, X = geom(l, b, d, zsun)
    D = g3(model, tag, foot, X) - g3(model, tag, foot, S)
    return float(D @ (-n if mutate else n))


def cells(foot):
    """(reading, census tag, table key) for every graded cell of a footing, plus beside models."""
    out = []
    for rd in READ:
        for _, t in ROWS: out.append((rd, t, foot))
    for m in MASSES:
        for _, t in ROWS: out.append((m, t, None))
    for m in ("N", "Hfit"):
        for _, t in ROWS: out.append((m, t, None))
    return out


# ---------------------------------------------------------------- graded set from the open file
def graded_set():
    rows = [r for r in csv.DictReader(open(os.path.join(HERE, "dps1_open_lookup.csv"))) if r["NAME"].strip().startswith(("J", "B"))]
    out = []
    for r in rows:
        nm = r["NAME"].strip(); l, b = float(r["GL"]), float(r["GB"])
        d = float(r["DIST"]) if r["DIST"].strip() else float("nan")
        reason = []
        if norm(nm) in OLDN: reason.append("old (name)")
        close = [o for o, (lo, bo) in OLDPOS.items() if sep(l, b, lo, bo) < 0.2]
        if close and "old (name)" not in reason: reason.append("old (within 0.2 deg of " + ",".join(close) + ")")
        has_pb = r["HAS_ALOS_PB"] == "1"; has_ps = r["HAS_ALOS_PS"] == "1"
        method = "orbital" if has_pb else ("spin" if has_ps else "none")
        sig = float(r["ALOS_PB_ERR"] if has_pb else r["ALOS_PS_ERR"]) * MMSYR if method != "none" else float("nan")
        if method == "none" or not (sig > 0) or not (d > 0): reason.append("no value / error / distance")
        n, S, X = geom(l, b, d if d > 0 else 0.0)
        R, z = math.hypot(X[0], X[1]), X[2]
        grid_ok = 1.0 <= R <= 16.0 and abs(z) <= 5.0 and float(np.linalg.norm(X)) <= RS[-1]
        if not grid_ok: reason.append("outside the field grid")
        far = d > 3.0                                     # D1: excluded from the paper's own fit (within 3 kpc of the Sun)
        out.append(dict(name=nm, l=l, b=b, d=d, R=R, z=z, method=method, sigma=sig, old=bool(reason and reason[0].startswith("old")),
                        drop=";".join(reason), far=far))
    return out


def sets(G_):
    new = [p for p in G_ if not p["old"] and not p["drop"]]
    return {
        "PRIMARY": [p for p in new if not p["far"]],
        "orbital only (calibration-independent)": [p for p in new if not p["far"] and p["method"] == "orbital"],
        "spin only (calibrated)": [p for p in new if not p["far"] and p["method"] == "spin"],
        "all new incl. beyond 3 kpc": new,
        "orbital only incl. beyond 3 kpc": [p for p in new if p["method"] == "orbital"],
    }


def predictions(P_, zsun=0.0, mutate=False):
    out = {}
    for foot in FOOT:
        for (m, t, fo) in cells(foot):
            key = (m, t, foot)
            out[key] = np.array([dalos(m, t, fo or foot, p["l"], p["b"], p["d"], zsun, mutate) for p in P_])
    return out


def chi_p(a, s, pred):
    c = float(np.sum(((a - pred) / s) ** 2)); return c, float(CHI2.sf(c, len(a)))


def words(a, s, PR):
    """per footing: per reading per row (chi2, p); EXCLUDED iff p < PLINE on every row (halo: every row x mass)."""
    W = {}
    for foot in FOOT:
        w = {}
        for rd in READ + ["H"]:
            keys = [(m, t, foot) for m in MASSES for _, t in ROWS] if rd == "H" else [(rd, t, foot) for _, t in ROWS]
            cp = [chi_p(a, s, PR[k]) for k in keys]
            w[rd] = dict(chi2=[c for c, _ in cp], p=[p for _, p in cp], excluded=all(p < PLINE for _, p in cp))
        for rd in ("N", "Hfit"):
            cp = [chi_p(a, s, PR[(rd, t, foot)]) for _, t in ROWS]
            w[rd] = dict(chi2=[c for c, _ in cp], p=[p for _, p in cp], excluded=all(p < PLINE for _, p in cp))
        allx = all(w[r]["excluded"] for r in READ); hx = w["H"]["excluded"]
        g16 = ("FAILS", "SHARED FAIL" if hx else "FORM B ONLY") if allx else ("NOT DECIDED", "ONE SIDE NOT DECIDED" if hx else "SHARED NOT DECIDED")
        pv = w["RMv"]["p"]
        rmv = "CONSISTENT" if any(p >= PCONS for p in pv) else ("EXCLUDED" if all(p < PLINE for p in pv) else "NEITHER")
        w["bracket_excluded"] = allx; w["G16"] = g16; w["RMv_alone"] = rmv
        W[foot] = w
    return W


def S_between(s, PR, k1, k2):
    return float(math.sqrt(np.sum(((PR[k1] - PR[k2]) / s) ** 2)))


def predict():
    say("DPS1 predict: graded set, predictions, S, K0, K1, MUTATE. No measured value of the new catalogue is read. kappa = 1/2 FITTED")
    G_ = graded_set()
    with open(os.path.join(HERE, "dps1_positions.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["name", "l_deg", "b_deg", "d_kpc", "R_kpc", "z_kpc", "method", "sigma_m_s2", "old", "dropped_because", "beyond_3kpc"])
        for p in G_:
            w.writerow([p["name"], p["l"], p["b"], p["d"], f"{p['R']:.4f}", f"{p['z']:.4f}", p["method"], f"{p['sigma']:.6e}", int(p["old"]), p["drop"], int(p["far"])])
    say(f"\ncatalogue rows {len(G_)}; old (among the 69 rows' 29 pulsars) {sum(p['old'] for p in G_)}; new {sum(not p['old'] for p in G_)}")
    for p in G_:
        if p["drop"]: say(f"  dropped {p['name']:<13} {p['drop']}")
    SS = sets(G_)
    for k, v in SS.items():
        say(f"  set {k:<42} N {len(v):2d}: {' '.join(p['name'] + ('(o)' if p['method'] == 'orbital' else '') for p in v)}")
    far_new = [p["name"] for p in G_ if not p["old"] and not p["drop"] and p["far"]]
    say(f"  new pulsars beyond 3 kpc (D1, graded beside only): {', '.join(far_new)}")

    # ---- K0
    say("\n--- K0")
    pos = [r for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))) if r["kept"] == "1"]
    Pp = {(r["compilation"], r["name"], r["table"]): float(r["dalos_m_s2"]) for r in csv.DictReader(open(os.path.join(PSR, "psr1_predictions.csv")))}
    dev = 0.0
    for r in pos:
        for foot in FOOT:
            for _, t in ROWS:
                dev = max(dev, abs(dalos("EF", t, foot, float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"])) - Pp[(r["compilation"], r["name"], f"L_{foot}__{t}")]))
    k0a = dev <= 1e-15; say(f"[{'PASS' if k0a else 'FAIL'}] K0 (a) EF on PSR1's kept rows vs psr1_predictions.csv: max |diff| {dev:.2e} m/s^2 (line 1e-15)")
    meas = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(os.path.join(PSR, "psr1_measured.csv")))}
    mor = [r for r in pos if r["compilation"] == "Moran2024"]
    c = sum(((meas[("Moran2024", r["name"])] - dalos("RMv", "R_Lian_F_Lia", "canonical", float(r["l_deg"]), float(r["b_deg"]), float(r["d_kpc"]))) / float(r["sigma_m_s2"])) ** 2 for r in mor)
    k0b = abs(c - 1011.4) <= 0.1; say(f"[{'PASS' if k0b else 'FAIL'}] K0 (b) RM-v chi2 on Moran2024 (low, canonical, {len(mor)}): {c:.2f} vs RKZ2 1011.4 (line 0.1)")
    k0e = all(dalos(m, t, fo or "canonical", 0.0, 0.0, 0.0) == 0.0 for (m, t, fo) in cells("canonical"))
    say(f"[{'PASS' if k0e else 'FAIL'}] K0 (e) a pulsar at the Sun gives 0 for every reading")
    fo = json.load(open(os.path.join(HERE, "dps1_field_manifest.json")))
    k0cd = "[PASS] K0 (c)" in open(os.path.join(HERE, "dps1_field.out")).read() and "FAIL" not in open(os.path.join(HERE, "dps1_field.out")).read()
    say(f"[{'PASS' if k0cd else 'FAIL'}] K0 (c), (d) from dps1_field.out (cold-mass file sha256 {fo['dps1_cold_mass.json']})")

    # ---- predictions on every set (the primary is the word set)
    out = dict(sets={k: [p["name"] for p in v] for k, v in SS.items()}, S={})
    P = SS["PRIMARY"]; s = np.array([p["sigma"] for p in P])
    PR = predictions(P)
    with open(os.path.join(HERE, "dps1_predictions.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["name", "reading", "census", "footing", "dalos_m_s2"])
        allP = SS["all new incl. beyond 3 kpc"]; PRa = predictions(allP)
        for (m, t, foot), v in PRa.items():
            for p, x in zip(allP, v):
                w.writerow([p["name"], m, t, foot, f"{x:.6e}"])
    say(f"\n--- S between readings on the PRIMARY set (N {len(P)}), PSR1's S = sqrt(sum ((pred1 - pred2)/sigma)^2); p line {PLINE} on chi2_N needs chi2 >= {CHI2.isf(PLINE, len(P)):.1f}")
    for foot in FOOT:
        for lab, t in ROWS:
            sh = [S_between(s, PR, ("RMv", t, foot), (m, t, foot)) for m in MASSES]
            line = (f"  {foot:<9} {lab:<13} S(RM-v, RM-phi) {S_between(s, PR, ('RMv', t, foot), ('RMphi', t, foot)):.2f} | S(RM-v, EF) {S_between(s, PR, ('RMv', t, foot), ('EF', t, foot)):.2f} | "
                    f"S(RM-phi, EF) {S_between(s, PR, ('RMphi', t, foot), ('EF', t, foot)):.2f} | S(RM-v, halo) {min(sh):.2f}-{max(sh):.2f} | S(EF, halo M117) {S_between(s, PR, ('EF', t, foot), ('H_M117', t, foot)):.2f} | S(EF, 0) {float(np.sqrt(np.sum((PR[('EF', t, foot)] / s) ** 2))):.2f}")
            say(line); out["S"][f"{foot}|{t}"] = line
    # ---- K1 planted truth (seeded noise at the real errors; mock values printed only as words)
    say("\n--- K1 planted truth on the PRIMARY set (seed 20261209)")
    rng = np.random.default_rng(20261209); noise = rng.standard_normal(len(P))
    tg = "R_APO_L_Lia"; K1 = {}
    mocks = {f"K1a EF {f}": (PR[("EF", tg, f)] + s * noise, f, "EF") for f in FOOT}
    mocks["K1b H_M117"] = (PR[("H_M117", tg, "canonical")] + s * noise, "canonical", "H")
    mocks["K1c RM-phi canonical"] = (PR[("RMphi", tg, "canonical")] + s * noise, "canonical", "RMphi")
    ok = True
    for nm, (a, foot, rd) in mocks.items():
        W = words(a, s, PR)[foot]; good = not W[rd]["excluded"]; ok &= good
        say(f"[{'PASS' if good else 'FAIL'}] {nm}: {rd} {'EXCLUDED' if W[rd]['excluded'] else 'NOT EXCLUDED'} (p on rows {' '.join(f'{x:.3g}' for x in W[rd]['p'][:4])}); G16 word {W['G16'][0]}")
        K1[nm] = good
    for f in FOOT:
        a1 = PR[("EF", tg, f)] + s * noise; a2 = -PR[("EF", tg, f)] + s * noise
        c1 = chi_p(a1, s, PR[("EF", tg, f)])[0]; c2 = chi_p(a2, s, PR[("EF", tg, f)])[0]; Sf = 2 * float(np.sqrt(np.sum((PR[("EF", tg, f)] / s) ** 2)))
        W2 = words(a2, s, PR)[f]; need = CHI2.isf(PLINE, len(P)) + 3 * math.sqrt(2 * len(P)) - len(P)
        good = c2 > c1; ok &= good
        say(f"[{'PASS' if good else 'FAIL'}] K1d EF sign-flipped ({f}): chi2 under EF {c2:.1f} > K1a's {c1:.1f}; S_flip^2 {Sf ** 2:.1f} vs {need:.1f} needed for an expected EXCLUDED -> EF read {'EXCLUDED' if W2['EF']['excluded'] else 'NOT EXCLUDED'}")
        K1[f"K1d {f}"] = good
    # ---- MUTATE
    say("\n--- MUTATE (separate outputs)")
    a = PR[("EF", tg, "canonical")] + s * noise
    Wm = words(a, s / 100.0, PR)["canonical"]; bite_a = Wm["EF"]["excluded"]
    say(f"[{'PASS' if bite_a else 'FAIL'}] M-a sigma / 100: K1a (canonical) now reads EF {'EXCLUDED (control fails, mutation bites)' if bite_a else 'NOT EXCLUDED (mutation does not bite)'}")
    PRm = predictions(P, mutate=True)
    Wb = words(a, s, PRm)["canonical"]
    say(f"[info] M-b line of sight reversed: K1a (canonical) reads EF {'EXCLUDED (bites)' if Wb['EF']['excluded'] else 'NOT EXCLUDED (does not bite at these errors)'}; p {' '.join(f'{x:.3g}' for x in Wb['EF']['p'])}")
    ready = k0a and k0b and k0e and k0cd and K1["K1a EF canonical"] and K1["K1a EF alt"] and K1["K1b H_M117"] and K1["K1c RM-phi canonical"] and bite_a
    say(f"\nControls: {'READY' if ready else 'NOT READY'}")
    out.update(ready=ready, K1=K1, mutate_a_bites=bite_a, mutate_b_bites=Wb["EF"]["excluded"])
    json.dump(out, open(os.path.join(HERE, "dps1_predict.json"), "w"), indent=1)
    open(os.path.join(HERE, "dps1_predict.out"), "w").write("\n".join(LOG) + "\n")
    return 0 if ready else 1


def grade(sealed):
    h = hashlib.sha256(open(sealed, "rb").read()).hexdigest()
    if h != SEALED_SHA:
        raise SystemExit(f"sealed file hash {h} != {SEALED_SHA}")
    say(f"DPS1 grade (run once). Sealed file sha256 {h} matches. kappa = 1/2 FITTED; footings never pooled; adopts nothing; changes no gate word.")
    meas = {}
    for r in csv.DictReader(open(sealed, newline="")):
        nm = r["NAME"].strip(); v = r["ALOS_PB"].strip() or r["ALOS_PS"].strip()
        try: meas[nm] = float(v) * MMSYR
        except ValueError: pass
    G_ = graded_set(); SS = sets(G_)
    res = {}
    for setname, P in SS.items():
        if not P: continue
        a = np.array([meas[p["name"]] for p in P]); s = np.array([p["sigma"] for p in P])
        variants = [("printed errors", s, 0.0)]
        if setname == "PRIMARY":
            variants += [("printed errors (+) paper's noise xi 1.6 mm/s/yr", np.sqrt(s ** 2 + (1.6 * MMSYR) ** 2), 0.0), ("z_Sun 20.8 pc", s, 0.0208)]
        for vname, sv, zs in variants:
            PR = predictions(P, zsun=zs)
            W = words(a, sv, PR)
            say(f"\n##### set {setname} ({vname}), N {len(P)}")
            for foot in FOOT:
                w = W[foot]
                say(f"  footing {foot}")
                for rd in READ + ["H", "N", "Hfit"]:
                    cs = w[rd]["chi2"]; ps = w[rd]["p"]
                    say(f"    {rd:<6} chi2/N {min(cs) / len(P):6.2f}-{max(cs) / len(P):6.2f} | p {min(ps):.3g}-{max(ps):.3g} | {'EXCLUDED' if w[rd]['excluded'] else 'NOT EXCLUDED'}")
                say(f"    bracket excluded: {w['bracket_excluded']} | G16 (G16-H) {w['G16'][0]}, {w['G16'][1]} | G16 (G16-P) {w['G16'][0]}, {w['G16'][1]} (no equation fixes the round shape: PASSES unreachable) | RM-v alone (information) {w['RMv_alone']}")
            res[f"{setname}|{vname}"] = {f: {k: (v if not isinstance(v, tuple) else list(v)) for k, v in W[f].items()} for f in FOOT}
            if setname == "PRIMARY" and vname == "printed errors":
                # leave-one-out, 5-sigma outliers, line positions, per-pulsar pulls (information)
                flips = []
                for i, p in enumerate(P):
                    m = np.arange(len(P)) != i
                    Wl = words(a[m], sv[m], {k: v[m] for k, v in PR.items()})
                    for foot in FOOT:
                        if Wl[foot]["G16"] != W[foot]["G16"] or any(Wl[foot][r]["excluded"] != W[foot][r]["excluded"] for r in READ + ["H"]):
                            flips.append(f"{p['name']} ({foot})")
                say(f"  leave-one-out: word or a reading's exclusion flips without: {', '.join(flips) if flips else 'none'} -> {'FRAGILE' if flips else 'not fragile'}")
                tabs = [k for k in PR]
                out5 = [P[i]["name"] for i in range(len(P)) if all(abs((a[i] - PR[k][i]) / sv[i]) > 5 for k in tabs)]
                say(f"  more than 5 sigma from every model: {', '.join(out5) if out5 else 'none'}")
                if out5:
                    m = np.array([p["name"] not in out5 for p in P]); W5 = words(a[m], sv[m], {k: v[m] for k, v in PR.items()})
                    for foot in FOOT:
                        say(f"    without them ({foot}): " + " | ".join(f"{r} {'EXCL' if W5[foot][r]['excluded'] else 'not excl'} (chi2/N {min(W5[foot][r]['chi2']) / m.sum():.2f}-{max(W5[foot][r]['chi2']) / m.sum():.2f})" for r in READ + ["H", "N"]) + f" -> G16 {W5[foot]['G16'][0]}")
                    res["PRIMARY|no 5-sigma outliers"] = {f: {k: (v if not isinstance(v, tuple) else list(v)) for k, v in W5[f].items()} for f in FOOT}
                say("  line positions (data between reading A (0) and B (1), error x sqrt(chi2/dof)):")
                for foot in FOOT:
                    for lab, t in ROWS:
                        parts = []
                        for A, B in (("RMv", "EF"), ("RMv", "H_M117"), ("RMphi", "EF")):
                            pa, pb = PR[(A, t, foot)], PR[(B, t, foot)]
                            S2 = float(np.sum(((pb - pa) / sv) ** 2)); lm = float(np.sum((a - pa) * (pb - pa) / sv ** 2)) / S2
                            cm = float(np.sum(((a - pa - lm * (pb - pa)) / sv) ** 2)); er = math.sqrt(max(cm / (len(P) - 1), 1.0) / S2) if len(P) > 1 else float("nan")
                            parts.append(f"{A}->{B} {lm:+.2f} +- {er:.2f}")
                        say(f"    {foot:<9} {lab:<13} " + " | ".join(parts))
                say("  per pulsar (1e-10 m/s^2): measured +- sigma | EF / RM-v / RM-phi / halo M117 on middle upper, canonical")
                t = "R_APO_L_Lia"
                for i, p in enumerate(P):
                    say(f"    {p['name']:<13} {p['method']:<7} d {p['d']:.3f}  {a[i] * 1e10:+8.3f} +- {sv[i] * 1e10:6.3f} | {PR[('EF', t, 'canonical')][i] * 1e10:+7.3f} {PR[('RMv', t, 'canonical')][i] * 1e10:+7.3f} {PR[('RMphi', t, 'canonical')][i] * 1e10:+7.3f} {PR[('H_M117', t, 'canonical')][i] * 1e10:+7.3f}")
    json.dump(res, open(os.path.join(HERE, "dps1_grade.json"), "w"), indent=1)
    open(os.path.join(HERE, "dps1_grade.out"), "w").write("\n".join(LOG) + "\n")
    return 0


if __name__ == "__main__":
    rc = predict() if MODE == "predict" else grade(sys.argv[3])
    sys.exit(rc)

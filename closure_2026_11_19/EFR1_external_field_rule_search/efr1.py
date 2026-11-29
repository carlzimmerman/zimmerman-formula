#!/usr/bin/env python3
"""EFR1: candidate external-field rules for form B against rows 35, 36, 37, the LG field control, 30 and 38.
Criteria: FROZEN_CRITERIA.md (written before this script). TEST lane; every rule is a candidate, NOT ADOPTED.
kappa = 1/2 FITTED; not theory closed; footings never pooled; cold dark energy is a field component, not a particle.

Copied (not imported) from RB2 (closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py): gl, gNp, gB, boot_median, the DF2 / DF4
constants and df_E's estimator. Imported read only: the D10 solver (doors_push_2026_10_22/D10_native_Lstar/d10_solver.py).
Run: OMP_NUM_THREADS=1 python3 -I -B efr1.py  [--mutate]"""
import csv, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar"))
import d10_solver as S  # noqa: E402  (read only)

MUT = "--mutate" in sys.argv
TAG = "efr1_MUTATE" if MUT else "efr1"
OUT = []
def P(s=""):
    print(s); OUT.append(s)
CHK = {}
def check(k, ok, msg):
    CHK[k] = dict(ok=bool(ok), msg=msg); P(f"{k} {'PASS' if ok else 'FAIL'}  {msg}")

FOOTS = ("canonical", "alt")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MSUN, KPC, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
R12 = 4.0 / 3.0                     # Wolf radius in Plummer a units (RB2's dSph convention)

# ------------------------------------------------------------------ RB2 copies
def gl(gN):
    gN = np.asarray(gN, float); return 0.5 * gN + np.sqrt(0.25 * gN * gN + gN)
def gNp(r, y):
    return y * r / (1.0 + r * r) ** 1.5
def gB(r, y, rJ):
    y = np.asarray(y, float); rJ = np.broadcast_to(np.asarray(rJ, float), y.shape)
    gi = gl(gNp(r, y)); fin = np.isfinite(rJ); rJs = np.where(fin, rJ, 1.0)
    gt = gNp(r, y) + (gl(gNp(rJs, y)) - gNp(rJs, y)) * rJs ** 2 / r ** 2
    return np.where(fin & (rJs < r), gt, gi)
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(q[1]), ci95=[float(q[0]), float(q[2])], n=int(n))

# ------------------------------------------------------------------ R4: field-held phantom radius
RG = np.geomspace(1e-6, 1e6, 60001)
def r_hold(y, xe):
    """largest r with g_iso(r) >= x_e (a0 units, a = 1); 0 if the isolated field never reaches x_e; inf if x_e <= 0."""
    if xe <= 0: return np.inf
    g = gl(gNp(RG, y)); ok = np.nonzero(g >= xe)[0]
    return float(RG[ok[-1]]) if len(ok) else 1e-12
def shift_R4(y, xe, r=R12):
    """log10(g_R4 / g_iso) at r: phantom held inside r_h only."""
    rh = r_hold(y, xe)
    return float(np.log10(gB(r, np.array([y]), rh)[0] / gl(gNp(r, y))))

# ------------------------------------------------------------------ D10 solver: Wolf sigma^2 and point field
GRID = S.Grid2D(nper=24, Nt=16)
def solve(y, xe):
    sv = S.Solver2D(GRID, y, 0.0 if xe <= 0 else xe, 0.0, isolated=(xe <= 0)); U, res, it = sv.solve(tol=1e-10)
    rf, gr = sv.field_monopole(); _, vir, wo = S.jeans(rf, gr, [])
    return dict(rf=np.asarray(rf), gr=np.asarray(gr), wo=wo, res=res)
def g_at(d, r):
    return float(np.exp(np.interp(math.log(r), np.log(d["rf"]), np.log(np.abs(d["gr"])))))

# ------------------------------------------------------------------ data
X1D = os.path.join(REPO, "rebuild_2026_10_22", "X1_hosted_recount")
X1 = list(csv.DictReader(open(os.path.join(X1D, "x1_per_system.csv"))))
COMA = list(csv.DictReader(open(os.path.join(REPO, "rebuild_2026_10_22", "S1_v3_hosted_small", "s1_coma_per_galaxy.csv"))))
RB2J = json.load(open(os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json")))
K_ISO, K_EFE, K_N = "Delta[iso AQUAL L*0]", "Delta[AQUAL + EFE L*0 (exact MOND + EFE)]", "Delta[Newton]"
S_ISO, S_EFE, S_N = "sdMC[iso AQUAL L*0]", "sdMC[AQUAL + EFE L*0 (exact MOND + EFE)]", "sdMC[Newton]"
CLASSES = ("MW ultra-faint", "bright M31", "MW classical", "LG field", "M31 dE", "M31 others")

# quoted inputs (FROZEN_CRITERIA): RB2 B results, DSB1 amended intervals, U1's dust-free Coma, RB2 M1 Coma with field
RB2_B = {"canonical": {"MW ultra-faint": 0.634, "bright M31": 0.273, "MW classical": 0.281},
         "alt": {"MW ultra-faint": 0.592, "bright M31": 0.231, "MW classical": 0.241}}
DSB1 = {"canonical": {"MW ultra-faint": (0.572, -0.043, 1.173), "MW classical": (0.167, -0.264, 0.596),
                      "bright M31": (0.171, -0.245, 0.609), "Coma UDGs": (0.258, -0.670, 0.726), "LG field": (-0.086, -0.433, 0.238)},
        "alt": {"MW ultra-faint": (0.542, -0.087, 1.127), "MW classical": (0.134, -0.305, 0.570),
                "bright M31": (0.134, -0.271, 0.547), "Coma UDGs": (0.227, -0.664, 0.691), "LG field": (-0.116, -0.481, 0.212)}}
COMA_FIELD = {"canonical": 1.1203, "alt": 1.0755}       # RB2 M1: the law with Coma's static field
COMA_DUSTFREE = {"canonical": 1.41, "alt": 1.41}         # U1 B0: r_h = 0 for all 9 (quoted)
V_FLOOR = 50.0                                           # km/s: below every record host speed (R6)

# ------------------------------------------------------------------ DF2 / DF4 (RB2 constants)
DFG = {"DF2": dict(Ms=2.0e8, Re=2.0, D=20.0, obs=(8.5, 2.3, 3.1), dproj=79.3, Vrel=179.0),
       "DF4": dict(Ms=1.5e8, Re=1.6, D=20.0, obs=(6.3, 2.5, 1.6), dproj=165.3, Vrel=179.0)}
MH_1052 = 1e11; REV = 1.30477
def df_setup(nm, a0):
    g_ = DFG[nm]; r12 = R12 * g_["Re"] * KPC; aP = r12 / REV
    yv = G * g_["Ms"] * MSUN / (aP ** 2 * a0)
    d = g_["dproj"] * KPC; xe = float(gl(G * MH_1052 * MSUN / d ** 2 / a0))
    return r12, aP, yv, d, xe
def df_E_from_g(nm, g, a0):
    g_ = DFG[nm]; r12 = R12 * g_["Re"] * KPC
    sp = math.sqrt(r12 * g * a0 / 3) / 1e3; so, up, lo = g_["obs"]; e = lo if so > sp else up
    return 2 * math.log(so / sp), 2 * e / so, sp

# ================================================================== per footing
RES = dict(lane="EFR1", tag=TAG, note="TEST lane; candidates NOT ADOPTED; kappa = 1/2 FITTED; not theory closed", footings={})
RULES = ("R0", "R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8", "R8y", "MU1")
P(f"EFR1 {'MUTATE' if MUT else 'MAIN'}. kappa = 1/2 FITTED; not theory closed; footings never pooled; candidates NOT ADOPTED.")

for f in FOOTS:
    a0 = A0[f]; P(f"\n================ {f} (a0 {a0:.4e}) ================")
    rows = [r for r in X1 if r["footing"] == f]
    # ---- DF2 / DF4 with the D10 solver
    DF = {}
    for nm in ("DF2", "DF4"):
        r12, aP, yv, d, xe = df_setup(nm, a0)
        if MUT: xe = 10.0
        iso = solve(yv, 0.0); efe = solve(yv, xe)
        g_iso_an = float(gl(gNp(REV, yv)))
        g_iso_s, g_efe_s = g_at(iso, REV), g_at(efe, REV)
        E_iso, u, sp_iso = df_E_from_g(nm, g_iso_an, a0)
        E_efe, u_e, sp_e = df_E_from_g(nm, g_iso_an * g_efe_s / g_iso_s, a0)
        E_N, u_N, sp_N = df_E_from_g(nm, float(gNp(REV, yv)), a0)
        E_R4, u_4, _ = df_E_from_g(nm, g_iso_an * 10 ** shift_R4(yv, xe, REV), a0)
        # x_e that R1 needs for E + 2u >= 0 (bisection in log x_e)
        lo_, hi_ = -3.0, 3.0
        for _ in range(40):
            mid = 0.5 * (lo_ + hi_); dd = solve(yv, 10 ** mid)
            Em, um, _ = df_E_from_g(nm, g_iso_an * g_at(dd, REV) / g_iso_s, a0)
            lo_, hi_ = (lo_, mid) if Em + 2 * um >= 0 else (mid, hi_)
        xe_need = 10 ** hi_; M_need = xe_need * a0 * d ** 2 / G / MSUN
        vN = math.sqrt(2 * gNp(REV, yv) * a0 * REV * aP) / 1e3
        D = xe / g_iso_an; Dy = xe / float(gNp(REV, yv))
        DF[nm] = dict(y=yv, xe=xe, D=D, Dy=Dy, E_iso=E_iso, u=u, sp_iso=sp_iso, E_efe=E_efe, u_efe=u_e, sp_efe=sp_e, E_N=E_N, u_N=u_N,
                      sp_N=sp_N, E_R4=E_R4, u_R4=u_4, xe_need=xe_need, M_need=M_need, vN=vN,
                      ka2=abs(math.log10(g_iso_s / g_iso_an)), res=max(iso["res"], efe["res"]))
        P(f"{nm}: y {yv:.4f} x_e {xe:.4f} D {D:.3f} D_y {Dy:.2f} | E (ln) iso {E_iso:+.3f} u {u:.3f} | R1 EFE {E_efe:+.3f} "
          f"(sigma {sp_iso:.2f} -> {sp_e:.2f} km/s) | Newton {E_N:+.3f} | R4 {E_R4:+.3f} | R1 needs x_e >= {xe_need:.3f} "
          f"(host M(<d) >= {M_need:.2e} Msun vs law 1e11 baryons) | v_N,esc {vN:.1f} km/s")
    # ---- per-row rule values (central-value shifts for R4; X1 columns for R0 / R1 / Newton)
    per = {}
    for r in rows:
        y, xe = float(r["y_plummer"]), float(r["x_e_mid"])
        if MUT: xe = 10.0
        giso = float(gl(gNp(R12, y)))
        vN = math.sqrt(2 * gNp(R12, y) * a0 * R12 * float(r["rh_pc"]) * PC) / 1e3
        per[r["name"]] = dict(cls=r["cls"], host=r["host"], y=y, xe=xe, D=xe / giso, Dy=xe / float(gNp(R12, y)), vN=vN,
                              R0=(float(r[K_ISO]), float(r[S_ISO])), R1=(float(r[K_EFE]), float(r[S_EFE])) if not MUT else None,
                              N=(float(r[K_N]), float(r[S_N])), sh4=shift_R4(y, xe), s_i=float(r["s_i"]))
        if MUT:   # MU2: x_e = 10 for every row; R1 from the solver at the central y (Wolf ratio)
            dd0, dd1 = solve(y, 0.0), solve(y, xe)
            per[r["name"]]["R1"] = (float(r[K_ISO]) - math.log10(dd1["wo"] / dd0["wo"]), float(r[S_ISO]))
    Dthr = min(DF["DF2"]["D"], DF["DF4"]["D"]); Dythr = min(DF["DF2"]["Dy"], DF["DF4"]["Dy"])
    def rule_val(rule, n):
        p = per[n]; r0, r1, rn = p["R0"], p["R1"], p["N"]
        hosted = p["host"] in ("MW", "M31")
        if rule == "R0": return r0
        if rule == "R1": return r1
        if rule == "R2": return r1 if p["D"] >= 1.0 else r0
        if rule == "MU1": return r1 if p["y"] >= p["xe"] else r0       # MU1: nonsense switch (roles swapped)
        if rule == "R3": return r1                              # every LG host (and the field) is slower than v*
        if rule == "R4": return (r0[0] - p["sh4"], r0[1])
        if rule == "R5": return r0                              # no LG row carries a tidal / collisional tag
        if rule == "R6": return rn if (hosted and p["vN"] < V_FLOOR) else r0
        if rule == "R7": return r1 if p["xe"] >= 1.0 else r0
        if rule == "R8": return r1 if p["D"] >= Dthr else r0
        if rule == "R8y": return r1 if p["Dy"] >= Dythr else r0
    def df_val(rule, nm):
        d = DF[nm]
        if rule in ("R0",): return d["E_iso"], d["u"]
        if rule in ("R1", "R3"): return d["E_efe"], d["u_efe"]
        if rule in ("R2", "MU1"): return (d["E_efe"], d["u_efe"]) if (d["D"] >= 1 if rule == "R2" else d["y"] >= d["xe"]) else (d["E_iso"], d["u"])
        if rule == "R4": return d["E_R4"], d["u_R4"]
        if rule in ("R5", "R6"): return d["E_N"], d["u_N"]
        if rule == "R7": return (d["E_efe"], d["u_efe"]) if d["xe"] >= 1 else (d["E_iso"], d["u"])
        if rule == "R8": return d["E_efe"], d["u_efe"]
        if rule == "R8y": return d["E_efe"], d["u_efe"]
    # Coma: fraction of the 9 UDGs a rule switches, from S1's per-galaxy y and x_e (d_mean)
    cm = [c for c in COMA if c["footing"] == f]
    def coma_frac(rule):
        n = 0
        for c in cm:
            y, xe = float(c["y_plummer"]), float(c["x_e_dmean"]); gi = float(gl(gNp(R12, y)))
            on = {"MU1": y >= xe, "R1": True, "R2": xe >= gi, "R3": False, "R7": xe >= 1.0, "R8": xe / gi >= Dthr, "R8y": xe / float(gNp(R12, y)) >= Dythr}.get(rule)
            n += bool(on)
        return n / len(cm)
    def coma_med(rule):
        b0 = {"canonical": 0.326, "alt": 0.283}[f]
        if rule in ("R0", "R5"): return b0, 0.0
        if rule in ("R4", "R6"): return COMA_DUSTFREE[f], COMA_DUSTFREE[f] - b0
        fr = coma_frac(rule); dlt = fr * (COMA_FIELD[f] - b0); return b0 + dlt, dlt
    # ---- class stats per rule
    FR = {"rows": {}, "classes": {}, "row36": {}, "coma": {}, "DF": DF, "Dthr": Dthr, "Dythr": Dythr}
    base = {}
    for cls in CLASSES:
        names = [n for n in per if per[n]["cls"] == cls]
        base[cls] = boot_median([per[n]["R0"][0] for n in names], [per[n]["R0"][1] for n in names])
    for rule in RULES:
        cs = {}
        for cls in CLASSES:
            names = [n for n in per if per[n]["cls"] == cls]
            vals = [rule_val(rule, n) for n in names]
            st = boot_median([v[0] for v in vals], [v[1] for v in vals])
            st["shift"] = st["median"] - base[cls]["median"]
            st["n_switched"] = sum(1 for n, v in zip(names, vals) if abs(v[0] - per[n]["R0"][0]) > 1e-9)
            if cls in DSB1[f]:
                c, lo, hi = DSB1[f][cls]; st["dsb1_shifted"] = [c + st["shift"], lo + st["shift"], hi + st["shift"]]
                st["dsb1_word"] = "FAILS HIGH" if lo + st["shift"] > 0 else ("FAILS LOW" if hi + st["shift"] < 0 else "NOT EXCLUDED")
            cs[cls] = st
        cmed, cdl = coma_med(rule)
        c, lo, hi = DSB1[f]["Coma UDGs"]
        cs["Coma UDGs"] = dict(median=cmed, shift=cdl, dsb1_shifted=[c + cdl, lo + cdl, hi + cdl],
                               dsb1_word="FAILS HIGH" if lo + cdl > 0 else "NOT EXCLUDED",
                               frac_switched=(coma_frac(rule) if rule not in ("R0", "R4", "R5", "R6") else (1.0 if rule in ("R4", "R6") else 0.0)))
        # row 36
        r36 = {}
        for nm in ("DF2", "DF4"):
            E, u = df_val(rule, nm); r36[nm] = dict(val=E, s=u, rescued=bool(E + 2 * u >= 0), unit="ln")
        for nm in ("NGC 147", "IC 1613"):
            v = rule_val(rule, nm); s = per[nm]["s_i"]; r36[nm] = dict(val=v[0], s=s, rescued=bool(v[0] + 2 * s >= 0), unit="dex")
        nres = sum(v["rescued"] for v in r36.values())
        w36 = "FIXES ROW 36" if nres == 4 else ("PARTIAL" if nres else "NONE")
        breaks = []
        for cls in ("MW ultra-faint", "bright M31"):
            if cs[cls]["dsb1_word"] != "NOT EXCLUDED": breaks.append(f"35 ({cls} {cs[cls]['dsb1_word']})")
        for cls in ("MW classical", "Coma UDGs"):
            if cs[cls]["dsb1_word"] != "NOT EXCLUDED": breaks.append(f"37 ({cls} {cs[cls]['dsb1_word']})")
        if f == "canonical" and rule not in ("R0", "R5") and -0.066 + cdl > 0: breaks.append("37 (Coma, RB2 main widths)")
        if cs["LG field"]["dsb1_word"] != "NOT EXCLUDED": breaks.append(f"LG field control ({cs['LG field']['dsb1_word']})")
        FR["classes"][rule] = cs; FR["row36"][rule] = dict(objects=r36, word=w36, breaks=sorted(set(breaks)))
        P(f"\n[{rule}] row 36: {w36}  " + "; ".join(f"{k} {v['val']:+.3f}{v['unit']} +2s {v['val'] + 2 * v['s']:+.3f} {'rescued' if v['rescued'] else 'LOW'}" for k, v in r36.items()))
        for cls in ("MW ultra-faint", "bright M31", "MW classical", "LG field", "M31 dE"):
            st = cs[cls]; extra = f" | DSB1 shifted {st['dsb1_shifted'][0]:+.3f} [{st['dsb1_shifted'][1]:+.3f}, {st['dsb1_shifted'][2]:+.3f}] {st['dsb1_word']}" if "dsb1_shifted" in st else ""
            P(f"   {cls:15s} meas-only {st['median']:+.3f} [{st['ci95'][0]:+.3f}, {st['ci95'][1]:+.3f}] shift {st['shift']:+.3f} switched {st['n_switched']}/{st['n']}{extra}")
        st = cs["Coma UDGs"]
        P(f"   {'Coma UDGs':15s} median {st['median']:+.3f} shift {st['shift']:+.3f} switched {st['frac_switched']:.2f} | DSB1 shifted [{st['dsb1_shifted'][1]:+.3f}, {st['dsb1_shifted'][2]:+.3f}] {st['dsb1_word']}")
        P(f"   BREAKS: {', '.join(FR['row36'][rule]['breaks']) or 'nothing graded here'}")
    # ---- theorem table: dominance of DF2 / DF4 against the classes
    P(f"\nDominance thresholds: D = x_e / g_iso(r_W): DF2 {DF['DF2']['D']:.3f}, DF4 {DF['DF4']['D']:.3f}; D_y = x_e / y-field: DF2 {DF['DF2']['Dy']:.2f}, DF4 {DF['DF4']['Dy']:.2f}")
    for cls in ("MW ultra-faint", "bright M31", "MW classical", "LG field", "M31 dE"):
        names = [n for n in per if per[n]["cls"] == cls]
        fD = np.mean([per[n]["D"] >= Dthr for n in names]); fDy = np.mean([per[n]["Dy"] >= Dythr for n in names])
        P(f"   {cls:15s} share with D >= min(DF2, DF4): {fD:.2f}; with D_y >=: {fDy:.2f}; max v_N,esc {max(per[n]['vN'] for n in names):.1f} km/s")
    cD = [float(c["x_e_dmean"]) / float(gl(gNp(R12, float(c["y_plummer"])))) for c in cm]
    P(f"   Coma UDGs       share with D >= min(DF2, DF4): {np.mean([x >= Dthr for x in cD]):.2f} (D {min(cD):.2f} to {max(cD):.2f})")
    # NGC 147 / IC 1613: field the R1 rule would need (D10, central y, Wolf ratio)
    for nm in ("NGC 147", "IC 1613"):
        p = per[nm]; d0 = solve(p["y"], 0.0); need = None
        for lx in np.arange(-2.0, 2.01, 0.05):
            dd = solve(p["y"], 10 ** lx)
            if p["R0"][0] - math.log10(dd["wo"] / d0["wo"]) + 2 * p["s_i"] >= 0: need = 10 ** lx; break
        dd = solve(p["y"], p["xe"]); ka6 = abs((p["R0"][0] - math.log10(dd["wo"] / d0["wo"])) - p["R1"][0])
        FR["rows"][nm] = dict(xe=p["xe"], xe_need=need, Newton=p["N"], ka6=ka6)
        P(f"   {nm}: actual x_e {p['xe']:.4f}; R1 rescue needs x_e >= {need if need is None else round(need, 3)} a0; Newton residual "
          f"{p['N'][0]:+.3f} (+2s {p['N'][0] + 2 * p['s_i']:+.3f}); solver vs X1 EFE column at the actual field: {ka6:.4f} dex")
    RES["footings"][f] = FR
    # ---- known answers
    if not MUT:
        k1 = max(abs(base[c]["median"] - RB2_B[f][c]) for c in RB2_B[f])
        check(f"KA1[{f}]", k1 <= 0.01, f"X1 iso class medians vs RB2 B: max |d| {k1:.4f} dex (line 0.01)")
        k2 = max(DF[n]["ka2"] for n in DF)
        check(f"KA2[{f}]", k2 <= 0.01, f"D10 isolated point field vs analytic simple law at r_1/2, DF2 / DF4: max {k2:.4f} dex (line 0.01)")
        if f == "canonical":
            k3 = max(abs(DF["DF2"]["E_iso"] + 1.710), abs(DF["DF4"]["E_iso"] + 2.171))
            check("KA3", k3 <= 1e-3 + 5e-4, f"RB2's DF2 / DF4 E_iso reproduced: {DF['DF2']['E_iso']:+.4f} / {DF['DF4']['E_iso']:+.4f} (|d| {k3:.1e})")
        y0 = per["Draco"]["y"]
        k4a = abs(shift_R4(y0, 0.0)); k4b = abs(shift_R4(y0, 1e9) - math.log10(gNp(R12, y0) / gl(gNp(R12, y0))))
        check(f"KA4[{f}]", k4a == 0 and k4b <= 1e-6, f"R4 limits on Draco's y: x_e 0 -> {k4a:.1e}; x_e 1e9 -> Newton within {k4b:.1e} dex")
        k5 = abs(per["IC 1613"]["R1"][0] - per["IC 1613"]["R0"][0])
        check(f"KA5[{f}]", k5 < 0.01, f"R1 - R0 on IC 1613 (x_e {per['IC 1613']['xe']:.4f}): {k5:.4f} dex")
        k6 = max(FR["rows"][n]["ka6"] for n in ("NGC 147", "IC 1613"))
        check(f"KA6[{f}]", k6 <= 0.02, f"D10 central-y Wolf ratio vs X1 exact EFE column, NGC 147 / IC 1613: max {k6:.4f} dex (line 0.02)")

# ================================================================== summary table
P("\n================ SUMMARY (canonical / alt) ================")
for rule in RULES:
    w = [RES["footings"][f]["row36"][rule]["word"] for f in FOOTS]
    b = [RES["footings"][f]["row36"][rule]["breaks"] for f in FOOTS]
    resc = [",".join(k for k, v in RES["footings"][f]["row36"][rule]["objects"].items() if v["rescued"]) or "-" for f in FOOTS]
    P(f"{rule:4s} row 36 {w[0]} / {w[1]} (rescued {resc[0]} / {resc[1]}) | breaks: {'; '.join(b[0]) or 'none'} / {'; '.join(b[1]) or 'none'}")
RES["checks"] = CHK; RES["out"] = OUT
json.dump(RES, open(os.path.join(HERE, f"{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(OUT) + "\n")
if MUT:
    ok1 = True
    P("MU2 (x_e = 10 everywhere): DF2 / DF4 rescued under R1 on both footings: " +
      str(all(RES["footings"][f]["row36"]["R1"]["objects"][n]["rescued"] for f in FOOTS for n in ("DF2", "DF4"))))
    open(os.path.join(HERE, f"{TAG}.out"), "w").write("\n".join(OUT) + "\n")

#!/usr/bin/env python3
"""ALT1 (criteria ALT1_CRITERIA.md, committed alone before this script): minimal switch count of a one-variable screen
that gives every class its required state. Run: nice python3 -I -B alt1.py   (ALT1_MUTATE=1 for the mutant)."""
import csv, glob, json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("ALT1_MUTATE") == "1"; TAG = "_MUTATE" if MUT else ""
G, MS, AU, PC, KPC = 6.674e-11, 1.989e30, 1.495978707e11, 3.0857e16, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GACT = 1.9e-10                                    # CQ1/CW1 primary actual MW field at the Sun (GPRI)
OUT = []
def P(s=""): print(s); OUT.append(s)
def rel(p): return os.path.join(REPO, p)

# ---------------- D10 Milky Way field (verbatim constants and form, d10_native_lstar.py) ----------------
A_H = 3.0 * KPC; GE2_8KPC = 2.0592e-10
def g_mw(R_kpc, Mb, a0):
    gN = G * Mb * MS / (R_kpc * KPC + A_H) ** 2
    return 0.5 * gN * (1 + math.sqrt(1 + 4 * a0 / gN))
def Mb_hi(a0):
    gN = GE2_8KPC ** 2 / (GE2_8KPC + a0); return gN * (8 * KPC + A_H) ** 2 / G / MS
EBR = {f: [4.0e10, 6.0e10, Mb_hi(a0)] for f, a0 in A0.items()}

# ---------------- globulars from D10's out (3ac0573063) ----------------
GC = {}
for line in open(rel("doors_push_2026_10_22/D10_native_Lstar/d10_native_lstar.out")):
    p = line.split()
    if "sigma_obs" in line and "L_V" in line:
        nm = " ".join(p[:p.index("sigma_obs")])
        GC[nm] = dict(LV=float(p[p.index("L_V") + 1]), rhl=float(p[p.index("r_h,l") + 1]), RGC=float(p[p.index("R_GC") + 1]),
                      Rbin=float(p[p.index("R_bin") + 1]))
UMF = json.load(open(rel("campaign_fresh_gravity/CFG332_globulars_three_routes/cfg332_globulars_results.json")))["route2"]["ups_mf"]
UPS_HI = 1.6 * 10 ** 0.15
def gc_obj(nm, foot):
    g = GC[nm]; a0 = A0[foot]; ulo = min(UMF["K"][nm][0], UMF["S"][nm][0])
    ge = [g_mw(g["RGC"], mb, a0) for mb in EBR[foot]]
    return dict(r=(min(g["Rbin"], g["rhl"]) * PC, max(g["Rbin"], g["rhl"]) * PC), M=(ulo * g["LV"] * MS, UPS_HI * g["LV"] * MS),
                ge=(min(ge), max(ge)), xe=(min(ge) / a0, max(ge) / a0))

# ---------------- dwarfs: CQ1's loader verbatim (selection), 24 objects ----------------
DWR = []
for d in csv.DictReader(open(rel("real_research/data/dsph/mcconnachie2012_dsph.csv"))):
    if not d["e_sigma*"] or float(d["VMag"]) > -8 or d["Name"].startswith(("M32", "NGC", "Sagittarius")): continue
    L = 10 ** (-0.4 * (float(d["VMag"]) - 4.83)); MHI = float(d["M.HI"]) * 1e6 if d["M.HI"] else 0.0
    DWR.append(dict(name=d["Name"], a=float(d["R2"]) * PC, D=float(d["D"]), mw=d["SubG"] == "MW", L=L, MHI=MHI))
assert len(DWR) == 24, len(DWR)

# ---------------- SPARC: CQ1's loader verbatim (cut), outermost passing point ----------------
tab = {}
for line in open(rel("real_research/data/SPARC_Lelli2016c.mrt")):
    p = line.split()
    if len(p) >= 18 and p[1].isdigit(): tab[p[0]] = 1
SPO = []
for fn in sorted(glob.glob(rel("real_research/data/sparc_data/*_rotmod.dat"))):
    nm = os.path.basename(fn).replace("_rotmod.dat", "")
    try: d = np.genfromtxt(fn, comments="#")
    except Exception: continue
    if d.ndim != 2 or d.shape[1] < 6 or len(d) < 3 or nm not in tab: continue
    R, Vo, eV, Vg, Vd, Vb = (d[:, j] for j in range(6)); Bg = Vg * np.abs(Vg); Bs = 0.5 * Vd * np.abs(Vd) + 0.7 * Vb * np.abs(Vb)
    q = (R > 0) & (Vo > 0) & (eV > 0) & (eV / np.maximum(Vo, 1e-9) < 0.1) & (Bg + Bs > 0)
    if q.sum() < 3: continue
    k = np.where(q)[0][-1]; r = R[k] * KPC; v2 = (Bg[k] + Bs[k]) * 1e6
    SPO.append(dict(name=nm, r=r, M=v2 * r / G, gbar=v2 / r))

# ---------------- classes per footing ----------------
def band(vals): vals = [v for v in vals if v is not None]; return (min(vals), max(vals))
def vars_of(r, M, ge):
    """r, M, ge: (lo, hi) tuples (ge may be None). Returns band per variable from the corners."""
    out = {}
    cs = [(ri, Mi) for ri in r for Mi in M]
    out["size"] = (r[0], r[1]); out["mass"] = (M[0], M[1])
    out["density"] = band([3 * Mi / (4 * math.pi * ri ** 3) for ri, Mi in cs])
    out["T"] = band([2 * G * Mi / ri ** 3 for ri, Mi in cs])
    out["g_int"] = band([G * Mi / ri ** 2 for ri, Mi in cs])
    if ge is None: out["g_tot"] = None; out["g_ratio"] = None
    else:
        out["g_tot"] = band([math.hypot(G * Mi / ri ** 2, e) for ri, Mi in cs for e in ge])
        out["g_ratio"] = band([G * Mi / ri ** 2 / e for ri, Mi in cs for e in ge])
    out["N_stars_info"] = None; out["t_orb_info"] = band([2 * math.pi * math.sqrt(ri ** 3 / (G * Mi)) for ri, Mi in cs])
    return out
def merge(bs):
    res = {}
    for k in bs[0]:
        v = [b[k] for b in bs]
        res[k] = None if any(x is None for x in v) else (min(x[0] for x in v), max(x[1] for x in v))
    return res
VARS = ["size", "mass", "density", "T", "g_int", "g_tot", "g_ratio"]

def classes(foot):
    a0 = A0[foot]; C = {}
    C["SS"] = dict(state="N", b=vars_of((0.387 * AU, 9.58 * AU), (MS, MS), (GACT, GACT)), Nst=(1, 1))
    C["WB"] = dict(state="N" if MUT else "L", b=vars_of((2e3 * AU, 3e4 * AU), (0.5 * MS, 2.5 * MS), (GACT, GACT)), Nst=(2, 2))
    for nm, key, st in (("Pal 4", "P4", "N"), ("NGC 2419", "N2419", "FREE"), ("Pal 14", "P14", "NE")):
        o = gc_obj(nm, foot); C[key] = dict(state=st, b=vars_of(o["r"], o["M"], o["ge"]), xe=o["xe"], Nst=(o["M"][0] / MS / 0.5, o["M"][1] / MS / 0.5))
    dw = []
    for d in DWR:
        M = ((2 * d["L"] + 1.33 * d["MHI"]) * MS, (3 * d["L"] + 1.33 * d["MHI"]) * MS)
        ge = None
        if d["mw"]:
            gl = [g_mw(d["D"], mb, a0) for mb in EBR[foot]]; ge = (min(gl), max(gl))
        dw.append(vars_of((d["a"], d["a"]), M, ge))
    C["DW"] = dict(state="L", b=merge(dw), n=len(dw), note="g_tot, g_ratio NOT EVALUABLE (M31 satellites have no field on record)")
    dwmw = [vars_of((d["a"], d["a"]), ((2 * d["L"] + 1.33 * d["MHI"]) * MS, (3 * d["L"] + 1.33 * d["MHI"]) * MS),
                    (min(g_mw(d["D"], mb, a0) for mb in EBR[foot]), max(g_mw(d["D"], mb, a0) for mb in EBR[foot]))) for d in DWR if d["mw"]]
    C["DW_MW"] = dict(state="INFO", b=merge(dwmw), n=len(dwmw))
    sp = [vars_of((s["r"], s["r"]), (s["M"], s["M"]), None) for s in SPO if s["gbar"] < a0]
    C["SP"] = dict(state="L", b=merge(sp), n=len(sp))
    return C

# ---------------- counter ----------------
def lg(x): return math.log10(x)
def count(items):
    """items: list of (name, state, (lo, hi)) with state in N/L. Returns (count or 'NO SCREEN', overlaps, order)."""
    ov = [(a[0], b[0]) for i, a in enumerate(items) for b in items[i + 1:] if a[1] != b[1] and lg(a[2][0]) <= lg(b[2][1]) and lg(b[2][0]) <= lg(a[2][1])]
    order = sorted(items, key=lambda t: (lg(t[2][0]), lg(t[2][1])))
    if ov: return "NO SCREEN", ov, [t[0] for t in order]
    sw = sum(1 for i in range(1, len(order)) if order[i][1] != order[i - 1][1])
    return sw, ov, [t[0] for t in order]

def grade(C, p4state, var, drop=(), extra_free=()):
    items, missing = [], []
    for k in ("SS", "WB", "P4", "N2419", "DW", "SP"):
        if k in drop: continue
        st = p4state if k == "P4" else C[k]["state"]
        if k in extra_free: st = extra_free[k]
        if st not in ("N", "L"): continue
        b = C[k]["b"][var]
        if b is None: missing.append(k); continue
        items.append((k, st, b))
    c, ov, order = count(items)
    partial = bool(missing)
    if c == "NO SCREEN" or c >= 2: status = "DECIDED"
    else: status = "NOT EVALUABLE" if partial else "DECIDED"
    return dict(count=c, overlaps=ov, order=order, missing=missing, status=status)

def word(rows):
    one = [v for v, r in rows.items() if r["status"] == "DECIDED" and r["count"] != "NO SCREEN" and r["count"] <= 1]
    if one: return "ONE-SWITCH VARIABLE EXISTS: " + ", ".join(one)
    if all(r["status"] == "DECIDED" for r in rows.values()): return "ALTERNATES IN EVERY VARIABLE"
    return "NOT EVALUABLE"

# ---------------- run ----------------
RES = dict(lane="ALT1", mutate=MUT, criteria="ALT1_CRITERIA.md", footings={})
P("=" * 100); P("ALT1  one-variable screen switch counts" + ("   *** MUTATE: WB state = NEWTON ***" if MUT else "")); P("=" * 100)
P(f"SPARC galaxies passing CQ1's cut: {len(SPO)}; dwarfs {len(DWR)} ({sum(d['mw'] for d in DWR)} MW)")
ok = True
for foot in A0:
    C = classes(foot); FR = dict(bands={}, readings={})
    P(f"\n---------------- [{foot}] a0 {A0[foot]:.5g} ----------------")
    P(f"  Pal 4 x_e {C['P4']['xe'][0]:.4f}-{C['P4']['xe'][1]:.4f} (D10 out: canonical 0.0747/0.0923/0.1346, alt 0.0678/0.0836/0.1178); SPARC n(g_bar<a0) {C['SP']['n']}")
    P(f"  {'class':6s} {'state':5s} " + " ".join(f"{v:>21s}" for v in VARS + ['t_orb_info']))
    for k in ("SS", "WB", "P4", "N2419", "P14", "DW", "DW_MW", "SP"):
        b = C[k]["b"]; FR["bands"][k] = dict(state=C[k]["state"], **{v: b[v] for v in VARS + ["t_orb_info"]})
        P(f"  {k:6s} {C[k]['state']:5s} " + " ".join(f"{'NE':>21s}" if b[v] is None else f"[{lg(b[v][0]):+8.3f},{lg(b[v][1]):+8.3f}]  " for v in VARS + ["t_orb_info"]))
    P("  (log10 SI; size m, mass kg, density kg/m^3, T s^-2, g m/s^2, t s)")
    for lab, p4 in (("a_G6_central", "N"), ("b_P4R1_corner", "L")):
        rows = {v: grade(C, p4, v) for v in VARS}; rows_noss = {v: grade(C, p4, v, drop=("SS",)) for v in VARS}
        w = word(rows); FR["readings"][lab] = dict(word=w, rows=rows, rows_without_SS=rows_noss)
        P(f"\n  Reading {lab} (Pal 4 = {'NEWTON' if p4 == 'N' else 'LAW'}): {w}")
        for v in VARS:
            r = rows[v]; r2 = rows_noss[v]
            P(f"    {v:8s} count {str(r['count']):10s} [{r['status']}{' partial, missing ' + ','.join(r['missing']) if r['missing'] else ''}]  "
              f"order {' < '.join(r['order'])}  | without SS: {r2['count']}" + (f"  | overlaps {r['overlaps'][:4]}" if r['overlaps'] else ""))
    # controls (reading a)
    c1 = {v: grade(C, "N", v, drop=("P4",)) for v in VARS}; w1 = word(c1)
    P(f"\n  C1 drop Pal 4 (reading a): {w1}  counts " + ", ".join(f"{v} {c1[v]['count']}" for v in VARS))
    FR["C1"] = dict(word=w1, counts={v: c1[v]["count"] for v in VARS})
    if not MUT and not w1.startswith("ONE-SWITCH"): ok = False; P("  C1 FAIL")
    pl = dict(P4=0, SS=1, WB=2, DW=3, SP=4)
    pitems = [(k, "N" if k in ("P4", "SS") else ("N" if (MUT and k == "WB") else "L"), (10.0 ** v, 10.0 ** v)) for k, v in pl.items()]
    c2 = count(pitems); FR["C2"] = dict(count=c2[0], order=c2[2])
    P(f"  C2 planted (P4 extreme): count {c2[0]} order {' < '.join(c2[2])}")
    if not MUT and c2[0] != 1: ok = False; P("  C2 FAIL")
    sens = {v: grade(C, "N", v, extra_free={"N2419": "N"}) for v in VARS}
    FR["N2419_newton_sensitivity"] = {v: sens[v]["count"] for v in VARS}
    P(f"  N2419 = NEWTON sensitivity (reading a): " + ", ".join(f"{v} {sens[v]['count']}" for v in VARS))
    RES["footings"][foot] = FR

# ---------------- Lean integer twins (milli-dex, rounded outward) ----------------
def md(b): return [math.floor(lg(b[0]) * 1000), math.ceil(lg(b[1]) * 1000)]
LI = {}
for foot, FR in RES["footings"].items():
    for lab, R in FR["readings"].items():
        for v, r in R["rows"].items():
            st = {k: ("N" if (k == "P4" and lab.startswith("a")) else "L" if k == "P4" else FR["bands"][k]["state"]) for k in r["order"]}
            LI[f"{foot}|{lab}|{v}"] = dict(order=r["order"], states=[st[k] for k in r["order"]],
                                         iv=[md(FR["bands"][k][v]) for k in r["order"]], count=r["count"])
RES["lean_ints"] = LI; RES["ok"] = ok
P("\nSUMMARY");
for foot, FR in RES["footings"].items():
    for lab, R in FR["readings"].items(): P(f"  [{foot}] {lab}: {R['word']}")
P(f"controls {'PASS' if ok else 'FAIL'}")
json.dump(RES, open(os.path.join(HERE, f"alt1{TAG}.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, f"alt1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ok else 1)

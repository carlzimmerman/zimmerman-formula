#!/usr/bin/env python3
"""AFS1 data builder (section 1, 2, 3 of FROZEN_CRITERIA.md). Every source is read-only: functions are executed from the
record's own files up to a stated marker (as sy1_data.py and cdt1.py do), never edited, and every file's sha256 is stored.
Writes work/data_<foot>.npz (search + validation), work/heldout/heldout_<foot>.npz (held-out, never opened by an engine)
and data_manifest.json (counts and shas only, no target value). Also the incumbent's g on every row (section 8).
    python3 build_data.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing."""
import contextlib, csv, hashlib, io, json, math, os, pickle, sys
sys.dont_write_bytecode = True
import numpy as np
from afs1_common import *
from afs1_common import HEADER

SHA = {}
def rd(path): p = os.path.join(REPO, path); SHA[path] = sha(p); return p
def exec_head(path, marker, name, argv=None, extra=None):
    p = rd(path); src = open(p).read(); cut = src.index(marker) if marker else len(src)
    ns = {"__file__": p, "__name__": name}; ns.update(extra or {}); a = sys.argv; sys.argv = argv or [p]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], p, "exec"), ns)
    finally: sys.argv = a
    return ns

ROWS = []   # dict(cls, sys, gN, gobs, r, Msys, ge, err, inc_by_foot{})
def add(cls, sysname, gN, gobs, r, Msys, ge, err, inc=None):
    ROWS.append(dict(cls=cls, sys=sysname, gN=float(gN), gobs=float(gobs), r=float(r), Msys=float(Msys), ge=float(ge), err=float(err), inc=inc or {}))

def sparc():
    C = pickle.load(open(rd("rebuild_2026_10_22/SL1_symbolic_law_search/cache/sl1_cache.pkl"), "rb")); meta = {g["name"]: g for g in C["gals"]}
    for n in sorted(meta):
        if meta[n]["Q"] >= 3 or meta[n]["inc"] < 30: continue
        t = np.atleast_2d(np.loadtxt(rd(f"real_research/data/sparc_data/{n}_rotmod.dat"), comments="#")); pts = []
        for r, v, e, vg, vd, vb, *_ in t:
            m = abs(vg) * vg + 0.5 * abs(vd) * vd + 0.7 * abs(vb) * vb; R = r * KPC
            if r <= 0 or v <= 0 or m <= 0: continue
            pts.append((m * 1e6 / R, v * v * 1e6 / R, R, 2 * e / (v * math.log(10))))
        if not pts: continue
        Ms = pts[-1][0] * pts[-1][2] ** 2 / G
        for gN, go, R, er in pts: add("SPARC", n, gN, go, R, Ms, 0.0, er)

def xcop():
    ns = exec_head("rebuild_2026_10_22/BF1_exhaustive_law_search/bf1.py", "S = sparc(); X = xcop()", "bf1_head", ["bf1", "real"])
    X = ns["xcop"]()   # rows: g_b, g_hse, ell, f, j ; ell = R a0c/c^2 with BF1's a0
    names = sorted(x for x in os.listdir(os.path.join(REPO, "real_research", "data", "xcop")) if os.path.exists(os.path.join(REPO, "real_research", "data", "xcop", x, f"{x}_mstar.fits")))
    for j in np.unique(X[:, 4]).astype(int):
        S = X[X[:, 4] == j]; R = S[:, 2] * CL ** 2 / ns["A0"]; Ms = S[-1, 0] * R[-1] ** 2 / G
        for (gb, gh, *_), r in zip(S, R): add("XCOP", names[j], gb, gh, r, Ms, 0.0, 0.05)

def lt():
    C = pickle.load(open(rd("rebuild_2026_10_22/SL1_symbolic_law_search/cache/sl1_cache.pkl"), "rb"))
    for g in C["lt"]:
        M = 10 ** g["logMb"] * MS; R = g["R"] * KPC; add("LT", g["name"], G * M / R ** 2, (g["V"] * 1e3) ** 2 / R, R, M, 0.0, 0.075)

def dsph():
    for t in csv.DictReader(open(rd("rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))):
        if t["footing"] != "canonical": continue
        try: s, e, rh, lM, dh = (float(t[k]) for k in ("sigma", "sdMC[Newton]", "rh_pc", "logMstar", "d_host_kpc"))
        except ValueError: continue
        if not all(map(math.isfinite, (s, e, rh, lM, dh))) or s <= 0: continue
        r = 4 / 3 * rh * PC; M = 10 ** lM * MS; Mh = 1e11 if t["host"] == "M31" else 6e10
        add("DSPH", t["name"], G * 0.5 * M / r ** 2, 3 * (s * 1e3) ** 2 / r, r, M, G * Mh * MS / (dh * KPC + 3 * KPC) ** 2, e)

def kids():
    mids = [9.4, 10.45, 10.7, 10.9]; Gpc = 4.52e-30   # QX5's lensing() convention, copied (closure_2026_11_06/QX5_cluster_terms/qx5.py:105-112)
    SHA["closure_2026_11_06/QX5_cluster_terms/qx5.py"] = sha(os.path.join(REPO, "closure_2026_11_06/QX5_cluster_terms/qx5.py"))
    for i, lm in enumerate(mids, 1):
        a = np.loadtxt(rd(f"real_research/data/lensing_rar/brouwer2021_rar/Fig-9_RAR-KiDS-isolated_Massbin-{i}.txt"), comments="#")
        for gb, esd, ex, er, k1, *_ in a:
            go = 4 * Gpc * esd / k1 * PC; e = 4 * Gpc * er / k1 * PC
            if go <= 0: continue
            M = 10 ** lm * MS; R = math.sqrt(G * M / gb); add("KIDS", f"bin{i}", gb, go, R, M, 0.0, e / (go * math.log(10)))

def hud_and_ell(inc):
    ns = exec_head("closure_2026_11_19/CDT1_charge_delivery_diffuse_systems/cdt1.py", "# ---------------------------------------------------------------- UDP1 rows", "cdt1_head", ["cdt1.py"])
    SHA["closure_2026_11_19/UDP1_udg_population_host_field/udp1.py"] = sha(os.path.join(REPO, "closure_2026_11_19/UDP1_udg_population_host_field/udp1.py"))
    rowgeom, g_model, HIW, KPCc, MSc = ns["rowgeom"], ns["g_model"], ns["HIW"], ns["KPC"], ns["MSUN"]
    for r in ns["ROWS"]:
        if r["kind"] not in ("hud", "ud1"): continue
        geo = {f: rowgeom(dict(r), f) for f in FEET}; pts, (Mb, Ms) = geo["canonical"]
        sh = HIW.get(r["name"], 0.0) if r["kind"] == "hud" else 0.0
        for k, (R, gN, gB, go) in enumerate(pts):
            incf = {}
            for f in FEET:
                R2, gN2, gB2, go2 = geo[f][0][k]; incf[f] = float(g_model("R0", R2, gN2, gB2, Mb, Ms, f))
            sm = r.get("s_meas"); add("HUD", r["name"], gN, go * 10 ** sh, R, Mb * MSc, 0.0, float(sm) if sm else 0.10, incf)
    q = exec_head("closure_2026_11_06/QX18_elliptical_gate/qx18.py", "def gas_to_null", "qx18_head", ["qx18.py"])
    for g in q["GAL"]:
        Mt = g["uk"] * g["LK"]
        for m in q["RADII"]:
            rk = m * g["Re"]; r = rk * KPC; Mb = g["Mstar"](rk, g["uk"]); Mo = g["Mobs"](rk)
            add("ELL", g["name"], G * Mb * MS / r ** 2, G * Mo * MS / r ** 2, r, Mt * MS, 0.0, 0.10)

def incumbents():
    """Section 8: law for SPARC, LT, DSPH, ELL; CDT1 R0 for HUD (set at load); KRR1 M3_formB for KiDS; RB1's hot branch for X-COP."""
    notes = {}
    for R in ROWS:
        if R["cls"] in ("SPARC", "LT", "DSPH", "ELL"):
            for f in FEET: R["inc"][f] = float(law(R["gN"], A0[f]))
    try:
        k = exec_head("closure_2026_11_24/KRR1_kids_large_radius_reread/krr1.py", "def M3_formA", "krr1_head", ["krr1.py"])
        MPC = k["MPC"]
        for f in FEET:
            for R in ROWS:
                if R["cls"] != "KIDS": continue
                M3 = k["M3_formB"](f, R["Msys"] / MS, 0.0, 3)   # z: KRR1 rows at their lens z; here z = 0 (stated)
                R["inc"][f] = float(G * M3(R["r"] / MPC) * MS / R["r"] ** 2)
        notes["KIDS"] = "KRR1 M3_formB(f, Mb, z = 0, k = 3, S1)"
    except Exception as e:
        for R in ROWS:
            if R["cls"] == "KIDS":
                for f in FEET: R["inc"][f] = float(law(R["gN"], A0[f]))
        notes["KIDS"] = f"KRR1 execution failed ({type(e).__name__}: {e}); incumbent = the law"
    try:
        b = exec_head("closure_2026_11_09/RB1_form_b_hot_systems/rb1.py", "# ------------------------------------------------------------------ statistics", "rb1_head", ["rb1.py"])
        for f in FEET:
            B = b["footing_bg"](f); T = b["rms_table"](B)
            for s in sorted({R["sys"] for R in ROWS if R["cls"] == "XCOP"}):
                rr = [R for R in ROWS if R["sys"] == s and R["cls"] == "XCOP"]; Msys = rr[0]["Msys"] / MS
                S = b["pd1_system"](B, f, T, Msys)
                for R in rr: R["inc"][f] = float(b["pd1_g_sys"](S, A0[f], R["r"], R["gN"] * R["r"] ** 2 / G / MS, Msys))
        notes["XCOP"] = "RB1 pd1_system (share 5.41) + pd1_g_sys"
    except Exception as e:
        for R in ROWS:
            if R["cls"] == "XCOP":
                for f in FEET: R["inc"][f] = float(law(R["gN"], A0[f]))
        notes["XCOP"] = f"RB1 execution failed ({type(e).__name__}: {e}); incumbent = the law"
    return notes

def split():
    out = {}
    for c in CLASSES:
        ss = sorted({R["sys"] for R in ROWS if R["cls"] == c}, key=lambda s: hashlib.sha256(f"AFS1|{c}|{s}".encode()).hexdigest()); n = len(ss)
        ns_ = max(1, round(0.5 * n)); nv = max(1, round(0.25 * n))
        for i, s in enumerate(ss): out[(c, s)] = 0 if i < ns_ else (1 if i < ns_ + nv else 2)
    return out

def main():
    sparc(); xcop(); lt(); dsph(); kids(); hud_and_ell(None); notes = incumbents(); SP = split()
    os.makedirs(HELD, exist_ok=True); man = dict(header=HEADER, sources=SHA, incumbent_notes=notes, counts={})
    for f in FEET:
        a0 = A0[f]; cols = {k: np.array([R[k] for R in ROWS]) for k in ("gN", "gobs", "r", "Msys", "ge", "err")}
        cls = np.array([CLASSES.index(R["cls"]) for R in ROWS]); sysn = np.array([R["sys"] for R in ROWS]); spl = np.array([SP[(R["cls"], R["sys"])] for R in ROWS])
        inc = np.array([R["inc"][f] for R in ROWS]); L = leaves(cols["gN"], cols["r"], cols["Msys"], cols["ge"], a0, f)
        ok = np.isfinite(inc) & (inc > 0) & np.all([np.isfinite(v) for v in L.values()], axis=0) & (cols["gobs"] > 0) & (cols["gN"] > 0)
        D = dict(cols, cls=cls, sys=sysn, split=spl, inc=inc, **L)
        D = {k: v[ok] for k, v in D.items()}
        sv = D["split"] < 2
        np.savez(os.path.join(WORK, f"data_{f}.npz"), **{k: v[sv] for k, v in D.items()})
        hp = os.path.join(HELD, f"heldout_{f}.npz"); np.savez(hp, **{k: v[~sv] for k, v in D.items()})
        man["counts"][f] = {c: {nm: [int(((D["cls"] == i) & (D["split"] == s)).sum()), len(set(D["sys"][(D["cls"] == i) & (D["split"] == s)]))] for s, nm in enumerate(("search", "validation", "heldout"))} for i, c in enumerate(CLASSES)}
        man["counts"][f]["dropped_nonfinite"] = int((~ok).sum()); man[f"heldout_sha256_{f}"] = sha(hp)
    json.dump(man, open(os.path.join(HERE, "data_manifest.json"), "w"), indent=1)
    print(json.dumps(man["counts"], indent=0)); print(notes)

if __name__ == "__main__": main()

"""LAW1 stage (g): the full card through MUT1's evaluate, wrapped (DEPARTURES D4).  Background, preemptible, checkpointed.
Usage: python3 -B law1_card.py  -> law1_card.json.   Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, json, math, time, signal, copy
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "MUT1_lagrangian_mutation_search"))
import law1_core as L
import mut1_core as MC
T0 = time.time(); CK = os.path.join(HERE, "law1_card_ckpt.json"); OUT = os.path.join(HERE, "law1_card.json")
def P(s=""): print(s, flush=True)
STOP = {"flag": False}
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__("flag", True))

CUR = {"fs": None, "a0": None, "smin": 1.0, "smax": 1.0, "sun_dev": 0.0, "lens_dev": 0.0}
_orig_S = MC.S_member
def X_of(ctx, a0, ge):
    with np.errstate(all="ignore"):
        g = np.asarray(ctx["g"], float) * np.ones(np.broadcast(ctx["r"], ctx["M"]).shape)
        T = np.asarray(ctx["T"], float) * np.ones_like(g); r = np.asarray(ctx["r"], float) * np.ones_like(g)
        Mk = np.asarray(ctx["M"], float) * MC.MSUN * np.ones_like(g)
        return {"Ky": g / a0, "KT": T * L.C_LIGHT ** 2 / a0 ** 2, "KT+": T * L.C_LIGHT ** 2 / a0 ** 2,
                "KP": MC.G * Mk / r / L.C_LIGHT ** 2, "Ke": np.full_like(g, ge / a0)}
def S_wrapped(scr, ctx, a0, ge):
    S = _orig_S(scr, ctx, a0, ge)
    if CUR["fs"]:
        sx = L.S_member(CUR["fs"], X_of(ctx, CUR["a0"], ge)) * np.ones_like(S)
        CUR["smin"] = min(CUR["smin"], float(np.min(sx))); CUR["smax"] = max(CUR["smax"], float(np.max(sx)))
        S = S * sx
    return S
MC.S_member = S_wrapped
_orig_law = MC.law_dev
def law_off(g, foot, a0m=None):
    fs = CUR["fs"]; CUR["fs"] = None
    try: return _orig_law(g, foot, a0m)
    finally: CUR["fs"] = fs

def worst(ws): return MC.worst(ws)
def card(seed, fs, foot, post, words5, a0m=None):
    CUR.update(fs=fs, a0=L.A0[foot] * (1 if a0m is None else a0m / L.A0[foot]), smin=1.0, smax=1.0)
    if a0m is not None: CUR["a0"] = a0m
    MC.law_dev = law_off
    try: res = MC.evaluate(seed, foot, a0m=a0m, full=True)
    finally: MC.law_dev = _orig_law
    smin, smax = CUR["smin"], CUR["smax"]; CUR["fs"] = None
    out = dict(stage=res["stage"], why=res.get("why", ""), S_X_range_at_gate_points=[smin, smax])
    if res["stage"] != "card": return out
    row = dict(res["row"])
    if fs:
        h = post["health"]
        if h["word"] != "HEALTHY": out.update(stage="ii", why=h["why"]); out["diagnostic_row_if_health_ignored"] = True
        lp = res["num"]["lengths_pc"]["SP"] * MC.PC
        g10a_seed = MC.CW[foot][MC.label_down(lp)]["G10a"] if lp <= MC.LMAX * (1 + 1e-9) else "NOT GRADED"
        g10a = worst([g10a_seed, "PASSES" if (words5["all"] and words5["rms"]) else "FAILS"])
        g10c = h["G10c_card"] if h["G10c_card"] == "NOT GRADED" else ("PASSES" if all(words5.values()) else "FAILS")
        bd = "PASSES" if post["sparc_S_dev"] <= 1e-3 else "NOT GRADED"
        row["G10"] = worst([g10a, bd, g10c, bd])
        row["G8"] = worst([row["G8"], h["G8"]]) if h["G8"] != "NOT GRADED" or row["G8"] == "FAILS" else "NOT GRADED"
        if h["G0a"] == "NOT GRADED" and row["G0"] != "FAILS": row["G0"] = "NOT GRADED"
        if abs(post["S_background"] - 1) > 1e-3:
            for k in ("G7", "G14"):
                if row[k] != "FAILS": row[k] = "NOT GRADED"
        if max(f.get("Amax", 1.0) for f in fs) > 1.0 and post.get("lens_S_dev", 0) > 1e-3:
            for k in ("G11", "G13"): row[k] = "NOT GRADED"
        if (smin < 1 - 1e-12 or smax > 1 + 1e-12) and any(f["key"] == "Ky" for f in fs) and row["G1"] == "PASSES" and post.get("sun_S_dev", 0) > 1e-12:
            row["G1"] = "NOT GRADED"
    else:
        # K0: the seed with S_X = 1, G10 through the real G10c grade (line105 fails at S = 1)
        lp = res["num"]["lengths_pc"]["SP"] * MC.PC
        g10a_seed = MC.CW[foot][MC.label_down(lp)]["G10a"] if lp <= MC.LMAX * (1 + 1e-9) else "NOT GRADED"
        row["G10"] = worst([g10a_seed, "PASSES" if all(words5.values()) else "FAILS"])
    t = MC.tally(tuple(row[k] for k in MC.ROWS))
    out.update(row=row, tally=list(t), num={k: res["num"].get(k) for k in ("G1_park", "pal4_maxS", "G2", "ppn")})
    return out

def sparc_dev(fs, foot):
    r = L.rows(foot); X = {k: L.keyval(k, r["g"], r["R"], r["a0"]) for k in ("Ky", "KT", "KT+", "KP")}
    X["Ke"] = np.full(len(r["g"]), L.GE_SP[foot][1] / r["a0"])
    S = L.S_member(fs, X); return float(np.max(np.abs(S[r["sp"]] - 1)))
def lens_dev(fs, foot):
    """S_X over 0.03-3 Mpc around 1e10-1e15 Msun (criteria 2(g))."""
    a0 = L.A0[foot]; dev = 0.0
    for lm in np.arange(10, 15.01, 0.5):
        Mb = 10 ** lm * L.MSUN; R = np.geomspace(0.03, 3, 200) * 1e3 * L.KPC; g = L.G * Mb / R ** 2
        X = {"Ky": g / a0, "KT": 2 * g / R * L.C_LIGHT ** 2 / a0 ** 2, "KT+": (2 * g / R + L.T_HOST) * L.C_LIGHT ** 2 / a0 ** 2,
             "KP": g * R / L.C_LIGHT ** 2, "Ke": np.zeros_like(g)}
        dev = max(dev, float(np.max(np.abs(L.S_member(fs, X) - 1))))
    return dev

if __name__ == "__main__":
    PO = json.load(open(os.path.join(HERE, "law1_post.json")))
    ck = json.load(open(CK)) if os.path.exists(CK) else {}
    SEEDS = {"form B": MC.FORM_B}
    best = json.load(open(os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_main_ckpt.json")))["canonical|run1"]["best"]
    SEEDS["MUT1 11/4/2 seed"] = best if "C" in best else best.get("g", best)
    jobs = []
    for foot in L.FOOT:
        jobs.append((f"{foot}|K0|form B", foot, "form B", None, None))
        jobs.append((f"{foot}|K0|MUT1 11/4/2 seed", foot, "MUT1 11/4/2 seed", None, None))
        jobs.append((f"{foot}|MUTATE|form B a0x10", foot, "form B", None, 10.0 * L.A0[foot]))
        for key, rep in PO[foot]["per_key"].items():
            if rep is None: continue
            for sd in SEEDS:
                jobs.append((f"{foot}|{key}|{sd}", foot, sd, key, None))
    for tag, foot, sd, key, a0m in jobs:
        if tag in ck: continue
        if STOP["flag"]: break
        r = L.rows(foot)
        if key is None:
            w, _ = L.words(r, np.ones(len(r["D"]))); res = card(SEEDS[sd], None, foot, None, w, a0m=a0m)
        else:
            rep = PO[foot]["per_key"][key]; fs = rep["factors"]
            X = {k: L.keyval(k, r["g"], r["R"], r["a0"]) for k in ("Ky", "KT", "KT+", "KP")}
            import law1_search as LS
            X = LS.Xdict(r, foot); w, _ = L.words(r, L.S_member(fs, X))
            post = dict(health=rep["health"], S_background=rep["S_background"], sparc_S_dev=sparc_dev(fs, foot), lens_S_dev=lens_dev(fs, foot))
            res = card(SEEDS[sd], fs, foot, post, w); res["member"] = rep["member"]; res["post"] = post
        ck[tag] = res; json.dump(ck, open(CK + ".tmp", "w"), default=float); os.replace(CK + ".tmp", CK)
        P(f"  {tag}: stage {res['stage']} {res.get('why','')[:120]} tally {res.get('tally')} S_X at gates {res['S_X_range_at_gate_points']}  ({time.time()-T0:.0f} s)")
    if not STOP["flag"]:
        json.dump(ck, open(OUT, "w"), indent=1, default=float); P(f"wrote law1_card.json ({time.time()-T0:.0f} s)")
    else: P("SIGTERM: checkpointed, exiting")

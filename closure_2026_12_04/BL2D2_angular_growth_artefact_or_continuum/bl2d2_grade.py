#!/usr/bin/env python3
"""BL2D2 copy of BL2D1's grading code (BL2D1 FROZEN_CRITERIA.md sections 3-5), unchanged apart from file names,
plus the twin TB check of BL2D2 FROZEN_CRITERIA.md section 3. BL2D1 grading (FROZEN_CRITERIA.md sections 3-5). Reads parts_D.jsonl, parts_E.jsonl and BL3's parts.jsonl;
writes bl2d1_grade.json / bl2d1_grade.out. Usage: python3 -I -B bl2d1_grade.py [GEOM ...] (default: all present).
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
LD = (800, 1600, 3200, 6400, 12800); LE = (800, 1600, 3200)
NTH = {800: 32, 1600: 64, 3200: 128, 6400: 256, 12800: 256}
GEOMS = {"sph": (0.0, 0), "l1": (0.1, 1), "l2": (0.1, 2)}
BL3MAP = {"m4": "control_m4", "m5": "count_m5", "m6": "count_m6", "n3": "control_n3", "v3smax": "control_v3s",
          "form_b0.4": "form_v3s_b0.4", "form_b0.8": "form_v3s_b0.8"}
YARD = {"D": 0.138, "D2": 1.173, "D3": 12.68}
NRAY = 33


def load(fn):
    P = {}
    p = os.path.join(HERE, fn)
    if os.path.exists(p):
        for ln in open(p):
            if ln.strip():
                o = json.loads(ln); P[(o["row"], o["geom"], o["N"])] = o
    return P


PD, PE = load("parts_D.jsonl"), load("parts_E.jsonl")
BL3 = {}
for ln in open(os.path.join(ROOT, "closure_2026_11_06", "BL3_blend_3d", "parts.jsonl")):
    o = json.loads(ln); BL3[(o["name"], o["N"])] = o


def rays(N, key, row, geom):
    """statistic `key` on the 33 sample rays alpha = k pi / 32."""
    st = PD[(row, geom, N)]["stats"][key]; step = NTH[N] // 32
    return np.array(st[::step][:NRAY])


def dgrade(row, geom):
    if not all((row, geom, N) in PD for N in LD): return None
    g = {}
    for k in ("D", "D2", "D3", "D4"):
        A = np.array([rays(N, k, row, geom) for N in LD])  # (rung, ray)
        g[k] = A
        g[k + "inf"] = 2 * A[-1] - A[-2]
        g["r" + ("" if k == "D" else k[1:])] = np.abs(A[-2]) / np.where(A[-1] != 0, np.abs(A[-1]), np.nan)
    D = g["D"]; d1, d2 = np.abs(D[-2] - D[-3]), np.abs(D[-1] - D[-2])
    with np.errstate(divide="ignore", invalid="ignore"):
        g["p"] = np.log2(d1 / d2)
    return g


def slope(T, Ns):
    if any(t is None for t in T): return None
    return float(np.polyfit(np.log(Ns), np.log(T), 1)[0])


def egrade(row, geom):
    if not all((row, geom, N) in PE for N in LE): return None
    Th = [PE[(row, geom, N)]["Th"] for N in LE]; T0 = [PE[(row, geom, N)]["T0"] for N in LE]
    return dict(Th=Th, T0=T0, sig_half=slope(Th, LE), sig_0=slope(T0, LE),
                no_half=all(t is None for t in Th), no_0=all(t is None for t in T0),
                Ttangle=[PE[(row, geom, N)]["T_tangle"] for N in LE], locs=[PE[(row, geom, N)]["locs"] for N in LE])


def analytic(geom):
    eps, l = GEOMS[geom]; th = np.arange(NRAY) * np.pi / 32
    dP = {0: 0 * th, 1: -np.sin(th), 2: -3 * np.cos(th) * np.sin(th)}[l]
    P = {0: 1 + 0 * th, 1: np.cos(th), 2: 0.5 * (3 * np.cos(th) ** 2 - 1)}[l]
    sn = 2.7 * np.sqrt(1 + (eps * dP / (1 + eps * P)) ** 2)
    return -0.01 * 24 * sn ** 4, -0.01 * 6 * sn ** 3


def lines(g, e, yard_n3, yard_m4, yard_m5):
    c = {}
    c["C1_jump"] = bool(np.all(np.abs(g["Dinf"]) <= 0.1 * yard_n3))
    c["C1_order"] = bool(np.all((g["p"] >= 0.8) | (np.abs(g["D"][-1]) <= 1e-6)))
    if e is not None:
        c["C1_half"] = bool(e["no_half"] or (e["sig_half"] is not None and e["sig_half"] >= -0.15))
        c["C1_zero"] = bool(e["no_0"] or (e["sig_0"] is not None and e["sig_0"] > -0.35))
    c["C2"] = bool(np.all(np.abs(g["D2inf"]) <= 0.1 * yard_m4))
    c["C3"] = bool(np.all(np.abs(g["D3inf"]) <= 0.1 * yard_m5))
    return c


def summ(g):
    f = lambda A: [float(np.nanmin(A)), float(np.nanmax(A))]
    return {k: f(g[k]) for k in ("Dinf", "D2inf", "D3inf", "p", "r", "r2", "r3")} | {
        "maxabs_Dinf": float(np.max(np.abs(g["Dinf"]))), "maxabs_D2inf": float(np.max(np.abs(g["D2inf"]))),
        "maxabs_D3inf": float(np.max(np.abs(g["D3inf"]))), "D_top": f(g["D"][-1]), "D2_top": f(g["D2"][-1]),
        "D3_top": f(g["D3"][-1]), "D4inf": f(g["D4inf"])}


def grade_geom(geom):
    out = {"rows": {}, "checks": {}}
    G = {r: dgrade(r, geom) for r in ("form_b0.4", "form_b0.8", "twin_b0.8", "m4", "m5", "m6", "n3", "v3smax")}
    E = {r: egrade(r, geom) for r in ("form_b0.4", "form_b0.8", "m6", "v3smax")}
    if any(G[r] is None for r in ("m4", "m5", "n3")): return dict(missing=True)
    y1 = np.abs(G["n3"]["D"][-1]); y2 = np.abs(G["m4"]["D2inf"]); y3 = np.abs(G["m5"]["D3inf"])
    a3, a2 = analytic(geom)
    for r, g in G.items():
        if g is None: continue
        out["rows"][r] = dict(summ=summ(g), events=E.get(r))
        if r in ("form_b0.4", "form_b0.8", "twin_b0.8", "m6"):
            out["rows"][r]["lines"] = lines(g, E.get(r), y1, y2, y3)
    ck = out["checks"]
    n3 = G["n3"]; ck["n3_kink"] = bool(np.all((n3["r"] >= 0.9) & (n3["r"] <= 1.1) & (np.abs(n3["Dinf"]) >= 0.5 * np.abs(n3["D"][-1]))))
    m4 = G["m4"]; l4 = lines(m4, None, y1, y2, y3)
    ck["m4_C1_finite_D2"] = bool(l4["C1_jump"] and l4["C1_order"] and np.all((m4["r2"] >= 0.8) & (m4["r2"] <= 1.25))
                                and np.all(np.abs(m4["D2inf"]) >= 0.5 * np.abs(m4["D2"][-1])))
    m5 = G["m5"]; l5 = lines(m5, None, y1, y2, y3)
    rat = m5["D3inf"] / a3
    out["rows"]["m5"]["D3inf_over_analytic"] = [float(rat.min()), float(rat.max())]
    out["rows"]["m4"]["D2inf_over_analytic"] = [float((m4["D2inf"] / a2).min()), float((m4["D2inf"] / a2).max())]
    ck["m5_C1_C2_finite_D3"] = bool(l5["C1_jump"] and l5["C1_order"] and l5["C2"]
                                    and np.all((m5["r3"] >= 0.8) & (m5["r3"] <= 1.25))
                                    and np.all(np.abs(m5["D3inf"]) >= 0.5 * np.abs(m5["D3"][-1]))
                                    and np.all(np.abs(rat - 1) <= 0.15))
    lm6 = out["rows"].get("m6", {}).get("lines")
    ck["m6_passes"] = bool(lm6 is not None and len(lm6) == 6 and all(lm6.values()))
    v = E["v3smax"]
    ck["v3smax_collapse"] = bool(v is not None and ((v["sig_half"] is not None and v["sig_half"] <= -0.35) or
                                                    (v["sig_0"] is not None and v["sig_0"] <= -0.35)))
    tw = out["rows"].get("twin_b0.8", {}).get("lines")
    ck["twin_fails_C3"] = bool(tw is not None and not tw["C3"])
    # form-row readings
    for r in ("form_b0.8", "form_b0.4"):
        if G[r] is None or E[r] is None: out["rows"][r] = out["rows"].get(r, {}) | {"reading": "MISSING"}; continue
        L = out["rows"][r]["lines"]; g = G[r]; miss = [k for k, v_ in L.items() if not v_]
        if not miss: out["rows"][r]["reading"] = "PASSES C1 C2 C3"; continue
        sig = {"C1_jump": np.all(g["p"] >= 0.8), "C1_order": False, "C1_half": False, "C1_zero": False,
               "C2": np.all((g["r2"] >= 3.6) & (g["r2"] <= 4.4)), "C3": np.all((g["r3"] >= 1.8) & (g["r3"] <= 2.2))}
        conv = all(bool(sig[k]) for k in miss)
        out["rows"][r]["reading"] = ("MISSES " + ",".join(miss) + (" with smooth-form convergence signature" if conv
                                                                     else " WITHOUT the convergence signature"))
        out["rows"][r]["miss_converging"] = conv
    return out


def ka(out):
    """KA-a: reproduction of BL3 at eps = 0."""
    res = {}; ok = True
    for r, b in BL3MAP.items():
        worst = {}
        for N in LD:
            if (r, "sph", N) not in PD or (b, N) not in BL3: continue
            st = PD[(r, "sph", N)]["stats"]
            for k in ("D", "D2", "D3"):
                ref = BL3[(b, N)][k]; arr = np.array(st[k])
                dev = float(np.max(np.abs(arr - ref))); tol = max(1e-3 * abs(ref), 1e-4 * YARD[k])
                worst[f"{k}_{N}"] = dict(dev=dev, tol=tol, spread=float(arr.max() - arr.min()), ok=dev <= tol)
                ok &= dev <= tol
        for N in LE:
            if (r, "sph", N) not in PE: continue
            o = PE[(r, "sph", N)]; dt = 0.1 * 3.0 / N
            for k in ("Th", "T0"):
                ref = BL3[(b, N)][k]; mine = o[k]
                good = (ref is None and mine is None) or (ref is not None and mine is not None and abs(ref - mine) <= 2 * dt + 1e-12)
                worst[f"E_{k}_{N}"] = dict(mine=mine, bl3=ref, ok=good); ok &= good
        res[r] = worst
    return res, ok


if __name__ == "__main__":
    geoms = sys.argv[1:] or [g for g in GEOMS if any(k[1] == g for k in PD)]
    out = {}
    for g in geoms: out[g] = grade_geom(g)
    words = {}
    if "sph" in out and not out["sph"].get("missing"):
        kar, kaok = ka(out["sph"]); out["sph"]["KA_a"] = kar; out["sph"]["KA_a_ok"] = kaok
        s = out["sph"]; ck = s["checks"]
        f8 = s["rows"].get("form_b0.8", {}).get("reading") == "PASSES C1 C2 C3"
        kab = all(ck.values()) and f8
        out["sph"]["KA_b_ok"] = kab
        words["sph"] = "KNOWN ANSWERS REPRODUCED" if (kaok and kab) else "KNOWN ANSWER FAILED"
    for g in ("l1", "l2"):
        if g not in out or out[g].get("missing"): continue
        s = out[g]; ck = s["checks"]
        if not ck.get("twin_fails_C3"): words[g] = "NOT DECIDED (BLIND)"; continue
        if not all(v for k, v in ck.items() if k != "twin_fails_C3"):
            words[g] = "NOT DECIDED (CONTROL: " + ",".join(k for k, v in ck.items() if not v) + ")"; continue
        graded = ["form_b0.8"] + (["form_b0.4"] if out.get("sph", {}).get("rows", {}).get("form_b0.4", {}).get("reading") == "PASSES C1 C2 C3" else [])
        reads = {r: s["rows"][r].get("reading") for r in graded}
        if all(v == "PASSES C1 C2 C3" for v in reads.values()): words[g] = "WELL-POSED ON THE LADDER"
        elif any(s["rows"][r].get("miss_converging") is False for r in graded):
            words[g] = "ILL-POSED: " + "; ".join(f"{r} {v}" for r, v in reads.items() if v != "PASSES C1 C2 C3")
        else: words[g] = "NOT DECIDED (CONVERGENCE): " + "; ".join(f"{r} {v}" for r, v in reads.items())
        s["graded_rows"] = graded
    # twin TB (BL2D2 section 3): C_s = 0 must reproduce BL2D1's early T0 within 2 dt at 1600 / 3200
    TB = load("parts_TB_E.jsonl"); B1 = {}
    for ln in open(os.path.join(ROOT, "closure_2026_12_04", "BL2D1_blend_nonspherical_switch_crossing", "parts_E.jsonl")):
        o = json.loads(ln); B1[(o["row"], o["geom"], o["N"])] = o
    tb = {}; tb_ok = bool(TB)
    for r in ("m6", "form_b0.8", "form_b0.4"):
        for N in (1600, 3200):
            k = (r, "sph", N)
            if k not in TB: tb_ok = False; continue
            mine, ref = TB[k]["T0"], B1[k]["T0"]; good = mine is not None and abs(mine - ref) <= 2 * 0.1 * 3.0 / N + 1e-12
            tb[f"{r}_{N}"] = dict(T0_TB=mine, T0_BL2D1=ref, T0_BL3=BL3[(BL3MAP[r], N)]["T0"], ok=good); tb_ok &= good
    out["TB"] = tb; out["TB_ok"] = tb_ok
    out["words"] = words
    open(os.path.join(HERE, "bl2d2_grade.json"), "w").write(json.dumps(out, indent=1, default=float) + "\n")
    lines_ = [f"{g}: {w}" for g, w in words.items()]
    for g in geoms:
        s = out[g]
        if s.get("missing"): lines_.append(f"[{g}] incomplete"); continue
        lines_.append(f"[{g}] checks " + json.dumps(s["checks"]))
        for r, v in s["rows"].items():
            lines_.append(f"  {r}: " + json.dumps({k: v[k] for k in v if k != "summ"}, default=float))
            if "summ" in v: lines_.append("     " + json.dumps(v["summ"]))
    if "sph" in out and "KA_a_ok" in out["sph"]:
        lines_.append(f"KA_a_ok {out['sph']['KA_a_ok']}  KA_b_ok {out['sph']['KA_b_ok']}")
        for r, w in out["sph"]["KA_a"].items():
            bad = {k: v for k, v in w.items() if not v["ok"]}
            mx = max((v["dev"] / v["tol"] for v in w.values() if "dev" in v), default=0)
            lines_.append(f"  KA {r}: max dev/tol {mx:.3g}; failing {bad}")
    lines_.append(f"TB (C_s = 0 reproduces BL2D1's early T0): {out['TB_ok']}  " + json.dumps(out["TB"]))
    txt = "\n".join(lines_) + "\n"
    open(os.path.join(HERE, "bl2d2_grade.out"), "w").write(txt); print(txt)

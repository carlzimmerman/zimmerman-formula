#!/usr/bin/env python3
"""SHR1 new known answers and the grading of every known answer and its mutation twin (FROZEN_CRITERIA.md section 6).
  python3 -I -B kas.py s1 | s2 | s3 | c        -> kas_parts.jsonl
  python3 -I -B kas.py twin MUT PART           -> SHK1's ka.py PART under SHR_MUT=MUT, to ka_twin_parts.jsonl
  python3 -I -B kas.py grade                   -> kas.json / kas.out (needs ka.json from `ka.py grade`)
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
PARTS = os.path.join(HERE, "kas_parts.jsonl")
TWPARTS = os.path.join(HERE, "ka_twin_parts.jsonl")


def emit(o, path=PARTS):
    with open(path, "a") as fh: fh.write(json.dumps(o) + "\n")
    print(json.dumps(o)[:2000], flush=True)


def lead_x(sh):
    c = [x for x in sh if x.get("dv") is not None]
    return max(c, key=lambda x: x["d12"]) if c else None


def s1():
    import shk_core as S, shr_detect as D
    A, U = 0.1, 0.05
    tb = 1 / (2 * np.pi * A)
    deltas = (0.01, 0.05, 0.2)
    out = {str(d): [] for d in deltas}
    for N in (1600, 3200, 6400, 12800, 25600):
        rf = np.linspace(0, 1, N + 1)
        s = S.Solver(S.EOS("zero"), "B", "planar", rf, bc_r="periodic")
        s.set_state(np.ones(N), U + A * np.sin(2 * np.pi * s.rc))
        for d in deltas:
            t = tb * (1 + d); s.advance_to(t)
            xs, J, _ = D.burgers_exact(A, U, t)
            P, v, _ = s.prim(); v = v[:, 0]
            sh = D.shocks_x(s.rc, v, np.ones(N), 0.0, 1.0)
            L = lead_x(sh)
            out[str(d)].append(dict(N=N, t=t, exact=J, xs=xs, dv=L["dv"] if L else None, d12=L["d12"] if L else None,
                                    r=L["r"] if L else None))
    emit(dict(part="s1", **out))


def exact_shock_states(states):
    """states: list of (P, u) left to right; the largest compressive jump u_k - u_{k+1}."""
    best = None
    for (P1, u1), (P2, u2) in zip(states[:-1], states[1:]):
        if u1 - u2 > 0 and (best is None or u1 - u2 > best[0]): best = (u1 - u2, P1, P2)
    du, P1, P2 = best
    return dict(dv=du, dPi=(P1 - P2) / (P1 + P2), Pin=P1, Pout=P2)


def s2():
    import shk_core as S, shr_detect as D, riemann as R
    from ka import planar_riemann
    probs = [("R1", "form", 0.8, "A", (0.78, 0.0, 0.36, 0.0)), ("R3", "m6", 0.0, "A", (0.9, 0.0, 0.5, 0.0)),
             ("R3", "m6", 0.0, "B", (0.9, 0.0, 0.5, 0.0)), ("R4", "form", 0.8, "A", (1.2, 0.1, 0.85, -0.1)),
             ("R4", "form", 0.8, "B", (1.2, 0.1, 0.85, -0.1))]
    out = []
    for nm, kind, b, cl, (PL, uL, PR, uR) in probs:
        Ee = S.EOS(kind, b, exact=True)
        if nm == "R1":
            sol = R.hull_solve(Ee, PL, uL, PR, uR)
            st = [(PL, uL)] + [(P, u) for _, P, u in sol[1]] + [(P, u) for _, P, u in sol[3]]
        else:
            sol = R.lax_solve(Ee, cl, PL, uL, PR, uR)
            st = [(PL, uL), (sol["Ps"], sol["us"]), (PR, uR)]
        ex = exact_shock_states(st)
        res = []
        for N in (3200, 6400):
            x, P, v, ok = planar_riemann(S.EOS(kind, b), cl, PL, uL, PR, uR, N)
            r = {}
            for mode in ("x", "x0"):
                L = lead_x(D.shocks_x(x, v, P, -0.5, 0.5, mode=mode))
                r[mode] = dict(dv=L["dv"] if L else None, dPi=L["dPi_rel"] if L else None)
            res.append(dict(N=N, **r))
        out.append(dict(prob=nm, cl=cl, exact=ex, res=res))
    emit(dict(part="s2", probs=out))


def s3():
    import shk_core as S, shr_detect as D, riemann as R
    from ka import planar_riemann
    E = S.EOS("m6", exact=True)
    out = {}
    for cl in ("A", "B"):
        sol = R.lax_solve(E, cl, 0.6, 0.0, 1e-4, -0.4)
        ex = exact_shock_states([(0.6, 0.0), (sol["Ps"], sol["us"]), (1e-4, -0.4)])
        ex["ratio"] = max(ex["Pin"], ex["Pout"]) / min(ex["Pin"], ex["Pout"])
        res = []
        for N in (800, 1600, 3200, 6400):
            x, P, v, ok = planar_riemann(S.EOS("m6"), cl, 0.6, 0.0, 1e-4, -0.4, N)
            L = lead_x(D.shocks_x(x, v, P, -0.5, 0.5))
            sk = S.shocks(x, v, P, -0.5, 0.5); Lk = max(sk, key=lambda z: z["dv"]) if sk else None
            res.append(dict(N=N, dv=L["dv"], dPi=L["dPi_rel"], r=L["r"], shk1_ratio=Lk["pi_ratio"] if Lk else None))
        out[cl] = dict(exact=ex, lax_ok=sol["lax_ok"], W=sol["W"], res=res)
    emit(dict(part="s3", **out))


def c():
    import shr_detect as D
    k = np.arange(5); x = 2.0 ** -k
    lad = {"first_order": 1 + 0.05 * x, "order_2_3": 1 + 0.05 * x ** (2 / 3), "log_drift": 1 + 0.02 * k,
           "slow_0.3": 1 + 0.2 * x ** 0.3, "oscillating": 1 + 0.08 * (-0.5) ** k}
    want = {"first_order": True, "order_2_3": True, "log_drift": False, "slow_0.3": False, "oscillating": False}
    out = {}
    for nm, Q in lad.items():
        r = D.conv(list(Q), 0.05, True)
        d23 = abs(Q[-1] - Q[-2]); twin = bool(d23 <= 0.05 * abs(Q[-1]))
        out[nm] = dict(Q=list(Q), ok=r["ok"], want=want[nm], p=r["p"], E=r["E"], twin_tolerance_only=twin)
    emit(dict(part="c", ladders=out))


def twin(mut, part):
    os.environ["SHR_MUT"] = mut
    import ka
    ka.PARTS = TWPARTS
    orig = ka.emit
    def emit2(o):
        o = dict(o); o["mut"] = mut; o["part"] = mut + ":" + o["part"]; orig(o)
    ka.emit = emit2
    if part.startswith("ka3bc_"): ka.ka3bc(part.split("_")[1], part.split("_")[2])
    elif part.startswith("ka2d_"): ka.ka2d(part.split("_")[1], part.split("_")[2])
    else: getattr(ka, part)()


# ------------------------------------------------------------------------------------------------ grading
def load(path):
    out = {}
    if os.path.exists(path):
        for ln in open(path):
            if ln.strip():
                o = json.loads(ln); out[o["part"]] = o
    return out


def grade():
    import shr_detect as D
    lines, ok, tw = [], {}, {}
    pr = lines.append
    ka = json.load(open(os.path.join(HERE, "ka.json")))
    for k, v in list(ka["checks"].items()) + list(ka["checks2d"].items()):
        ok["SHK1:" + k] = v
    pr(f"SHK1 suite on the copies: {ka['word1']}; {ka['word2']} (lines in ka.out)")
    P = load(PARTS); T = load(TWPARTS)
    # ---- twins of SHK1's suite (same lines as ka.py grade)
    def l1line(e, tol):
        f, m = e[-1], e[-2]
        return f[1] <= tol and f[2] <= tol and f[1] <= 0.8 * m[1] and f[2] <= 0.8 * m[2]
    k = T.get("eos:ka1")
    if k:
        for cl in ("A", "B"):
            tw[f"KA1_{cl}"] = not l1line(k[cl], 5e-3); pr(f"twin eos KA1 {cl}: L1 {[tuple(round(x, 6) for x in r) for r in k[cl]]} -> {'FAILS (bites)' if tw[f'KA1_{cl}'] else 'PASSES (blind)'}")
    k = T.get("eos:ka2")
    if k:
        for nm in ("R1", "R2"):
            tw[f"KA2_{nm}_A"] = not l1line(k[nm]["A"], 1e-2); pr(f"twin eos KA2 {nm} A: {[tuple(round(x, 6) for x in r) for r in k[nm]['A']]} -> {'FAILS (bites)' if tw[f'KA2_{nm}_A'] else 'PASSES (blind)'}")
        for nm in ("R3", "R4"):
            for cl in ("A", "B"):
                e = k[nm][cl]["err"]; tw[f"KA2_{nm}_{cl}"] = not l1line(e, 1e-2)
                pr(f"twin eos KA2 {nm} {cl}: {[tuple(round(x, 6) for x in r) for r in e]} -> {'FAILS (bites)' if tw[f'KA2_{nm}_{cl}'] else 'PASSES (blind)'}")
    k = T.get("eosx:ka3a")
    if k:
        bad = all(not (r["relD"] <= 1e-6 and r["dTh"] <= 1e-9) for row in ("b0.8", "b0.4", "m6") for r in k[row])
        tw["KA3a"] = bad; pr(f"twin eosx KA3a: relD {[r['relD'] for row in ('b0.8', 'b0.4', 'm6') for r in k[row]]} -> {'FAILS (bites)' if bad else 'PASSES somewhere (blind)'}")
    base = load(os.path.join(HERE, "ka_parts.jsonl"))
    for row in ("b0.8", "b0.4", "m6"):
        for cl in ("A", "B"):
            k = T.get(f"eos:ka3bc_{row}_{cl}")
            if k:
                rs = k["res"]; f, m = rs[-1], rs[-2]
                g = f["eP"] <= 2e-3 and f["ev"] <= 2e-3 and f["eP"] <= 0.7 * m["eP"] and f["ev"] <= 0.7 * m["ev"]
                tw[f"KA3b_{row}_{cl}"] = not g
                pr(f"twin eos KA3b {row} {cl}: {[(r['dr'], round(r['eP'], 7), round(r['ev'], 7)) for r in rs]} -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    for cl in ("A", "B"):
        b = base.get(f"ka3bc_m6_{cl}")
        if b:
            rs = b["res"]; r09 = rs[-1]["G_09"] / rs[-2]["G_09"]
            g = r09 <= 1.15 and r09 >= 1.4
            tw[f"KA3c_m6_{cl}"] = not g; pr(f"twin KA3c m6 {cl} (G at 0.9 t_b in both slots: {r09:.3f}, {r09:.3f}) -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    k = T.get("geom:ka4")
    if k:
        for key in ("m6_A", "m6_B", "form_A", "form_B"):
            a, b_ = k[key]
            g = a["max_neg_dvdr"] < 0 and b_["max_neg_dvdr"] < 0 and a["nshock"] == 0 and b_["nshock"] == 0 and b_["err"] <= 1e-3 and b_["err"] < a["err"]
            tw[f"KA4_{key}"] = not g; pr(f"twin geom KA4 {key}: err {a['err']:.2e} / {b_['err']:.2e}, max -dv/dr {b_['max_neg_dvdr']:.3g} -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    k = T.get("geom:ka2dhom")
    if k:
        for cl in ("A", "B"):
            g = k[cl]["max_neg_dvdr"] < 0 and k[cl]["err"] <= 1e-2
            tw[f"KA4_2d_{cl}"] = not g; pr(f"twin geom KA4 2-D {cl}: {k[cl]} -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    k = T.get("cons:ka5")
    if k:
        for cl in ("A", "B"):
            g = k["planar_" + cl]["charge"] <= 1e-12 and k["sph_" + cl]["charge"] <= 1e-12
            tw[f"KA5_{cl}"] = not g; pr(f"twin cons KA5 {cl}: charge planar {k['planar_' + cl]['charge']:.1e} spherical {k['sph_' + cl]['charge']:.1e} -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    for row, cl in (("b0.8", "A"), ("b0.8", "B")):
        k = T.get(f"geom2d:ka2d_{row}_{cl}")
        if k:
            g = k["dPi"] <= 1e-9 and k["dv"] <= 1e-9 and k["vt"] <= 1e-12
            tw[f"KA2D_{row}_{cl}"] = not g; pr(f"twin geom2d 2-D sphere = 1-D {row} {cl}: dPi {k['dPi']:.1e} dv {k['dv']:.1e} -> {'FAILS (bites)' if not g else 'PASSES (blind)'}")
    # ---- KA-S1
    k = P.get("s1")
    if k:
        good, twg = True, True
        for d in ("0.05", "0.2"):
            L = k[d]; ex = L[-1]["exact"]
            cx = D.conv([x["dv"] for x in L], 0.05, True)
            g = abs(L[-1]["dv"] / ex - 1) <= 0.01 and cx["ok"] and abs(cx["Qinf"] / ex - 1) <= 0.01 and abs(L[-1]["r"] - L[-1]["xs"]) <= 1e-3
            c12 = D.conv([x["d12"] for x in L], 0.05, True)
            gt = abs(L[-1]["d12"] / ex - 1) <= 0.01 and c12["ok"] and abs(c12["Qinf"] / ex - 1) <= 0.01
            good &= g; twg &= gt
            pr(f"KA-S1 delta {d}: exact {ex:.6f}; dv_x/exact - 1 {[round(x['dv'] / ex - 1, 5) for x in L]} (orders {[round(p, 2) if p else p for p in cx['orders']]}, Qinf/exact - 1 {cx['Qinf'] / ex - 1:+.5f}, conv {cx['ok']}); r - exact {L[-1]['r'] - L[-1]['xs']:+.1e} -> {'PASS' if g else 'FAIL'}")
            pr(f"   twin (SHK1 d12): {[round(x['d12'] / ex - 1, 5) for x in L]}, conv {c12['ok']} -> {'passes (blind)' if gt else 'fails'}")
        L = k["0.01"]; ex = L[-1]["exact"]
        pr(f"KA-S1 delta 0.01 (information): dv_x/exact - 1 {[round(x['dv'] / ex - 1, 4) for x in L]}; d12 {[round(x['d12'] / ex - 1, 4) for x in L]}")
        ok["KA-S1"] = bool(good); tw["KA-S1"] = bool(not twg)
    # ---- KA-S2
    k = P.get("s2")
    if k:
        good, twg = True, True
        for pb in k["probs"]:
            ex = pb["exact"]; f = pb["res"][-1]
            g = f["x"]["dv"] is not None and abs(f["x"]["dv"] / ex["dv"] - 1) <= 0.01 and abs(f["x"]["dPi"] - ex["dPi"]) <= 0.005
            gt = f["x0"]["dv"] is not None and abs(f["x0"]["dv"] / ex["dv"] - 1) <= 0.01 and abs(f["x0"]["dPi"] - ex["dPi"]) <= 0.005
            good &= g; twg &= gt
            pr(f"KA-S2 {pb['prob']} {pb['cl']}: exact [v] {ex['dv']:.6f} dPi {ex['dPi']:.6f}; x {[(r['N'], round(r['x']['dv'], 6), round(r['x']['dPi'], 6)) for r in pb['res']]} -> {'PASS' if g else 'FAIL'}; twin x0 {[(r['N'], r['x0']['dv'] and round(r['x0']['dv'], 5), r['x0']['dPi'] and round(r['x0']['dPi'], 5)) for r in pb['res']]} -> {'passes' if gt else 'fails'}")
        ok["KA-S2"] = bool(good); tw["KA-S2"] = bool(not twg)
    # ---- KA-S3
    k = P.get("s3")
    if k:
        good, twg = True, True
        for cl in ("A", "B"):
            o = k[cl]; ex = o["exact"]; rs = o["res"]
            cP = D.conv([r["dPi"] for r in rs], 0.02, False)
            g = cP["ok"] and abs(rs[-1]["dPi"] - ex["dPi"]) <= 0.01 and abs(rs[-1]["dv"] / ex["dv"] - 1) <= 0.01
            cr = D.conv([r["shk1_ratio"] for r in rs], 0.05, True)
            gt = cr["ok"] and abs(rs[-1]["shk1_ratio"] / ex["ratio"] - 1) <= 0.05
            good &= g; twg &= gt
            pr(f"KA-S3 {cl}: exact dPi {ex['dPi']:.6f} [v] {ex['dv']:.5f} ratio {ex['ratio']:.1f}; dPi {[round(r['dPi'], 6) for r in rs]} conv {cP['ok']}; dv {[round(r['dv'], 5) for r in rs]} -> {'PASS' if g else 'FAIL'}; twin SHK1 ratio {[round(r['shk1_ratio'], 1) for r in rs]} conv {cr['ok']} -> {'passes' if gt else 'fails'}")
        ok["KA-S3"] = bool(good); tw["KA-S3"] = bool(not twg)
    # ---- KA-C
    k = P.get("c")
    if k:
        g = all(v["ok"] == v["want"] for v in k["ladders"].values())
        gt = all(v["twin_tolerance_only"] == v["want"] for v in k["ladders"].values())
        ok["KA-C"] = bool(g); tw["KA-C"] = bool(not gt)
        for nm, v in k["ladders"].items():
            pr(f"KA-C {nm}: rule {v['ok']} (want {v['want']}; p {v['p']}, E {v['E']}); tolerance-only twin {v['twin_tolerance_only']}")
        pr(f"KA-C -> {'PASS' if g else 'FAIL'}; twin -> {'fails (bites)' if not gt else 'passes (blind)'}")
    # ---- KA-R
    kar = {}
    p = os.path.join(HERE, "parts_1d_kar.jsonl")
    if os.path.exists(p):
        shk = {}
        for ln in open(os.path.join(HERE, "..", "SHK1_blend_post_breaking_shock_capturing", "parts_1d.jsonl")):
            if ln.strip():
                o = json.loads(ln); shk[(o["row"], o["cl"], o["dr"])] = o
        def vals(o):
            ld = lambda tk: max(o["snaps"][tk]["shocks" if "shocks" in o["snaps"][tk] else "shk1"], key=lambda x: x["dv"])["dv"]
            return [o["T_half_w"], o["C_end"], o["front_end"], ld("t1"), ld("t2")]
        good, twg = True, True
        for ln in open(p):
            if not ln.strip(): continue
            o = json.loads(ln); a = vals(o)
            b = vals(shk[(o["row"], o["cl"], 1e-3)]); bt = vals(shk[(o["row"], o["cl"], 5e-4)])
            rel = max(abs(x - y) / max(abs(y), 1e-30) for x, y in zip(a, b)); relt = max(abs(x - y) / max(abs(y), 1e-30) for x, y in zip(a, bt))
            good &= rel <= 1e-12; twg &= relt <= 1e-12
            pr(f"KA-R {o['row']} {o['cl']}: max relative difference to SHK1 dr 1e-3 {rel:.1e} -> {'PASS' if rel <= 1e-12 else 'FAIL'}; twin (against SHK1 dr 5e-4) {relt:.1e}")
            kar[(o["row"], o["cl"])] = rel
        ok["KA-R"] = bool(good and len(kar) == 6); tw["KA-R"] = bool(not twg)
    one_d = [k for k in ok if not k.startswith("SHK1:KA2D") and not k.startswith("SHK1:KA4_2d")]
    two_d = [k for k in ok if k.startswith("SHK1:KA2D") or k.startswith("SHK1:KA4_2d")]
    allok = all(ok.values()); alltw = all(tw.values())
    pr(f"Known answers: {sum(ok.values())}/{len(ok)} hold" + ("" if allok else " -- FAILING: " + ", ".join(k for k, v in ok.items() if not v)))
    pr(f"Mutation twins: {sum(tw.values())}/{len(tw)} bite" + ("" if alltw else " -- BLIND: " + ", ".join(k for k, v in tw.items() if not v)))
    json.dump(dict(checks=ok, twins=tw, all_hold=allok, all_twins_bite=alltw), open(os.path.join(HERE, "kas.json"), "w"), indent=1)
    open(os.path.join(HERE, "kas.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    a = sys.argv
    if a[1] == "twin": twin(a[2], a[3])
    elif a[1] == "grade": grade()
    else: globals()[a[1]]()

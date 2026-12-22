#!/usr/bin/env python3
"""NWT14: is there any non-negative cold mass profile that passes G11a (and then G10a, G13a) at once? CANDIDATES.md; departures in DEPARTURES.md.
Reads cache/response.npz (nwt14_response.py), nwt14_g13a.json (nwt14_g13a.py) and SPARC through nwt14_g10a.py.
    nice -n 10 python3 -B nwt14.py            -> nwt14.out / .json, profiles.npz, certificates.npz, PROFILE_A.tsv, PROFILE_B.tsv
    MUTATE=1 ... python3 -B nwt14.py          -> *_MUTATE (the G11a data are halved); must change the word and exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, time, copy, math
MUT = os.environ.pop("MUTATE", "") == "1"; T0 = time.time()
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nwt14_core import *
import nwt14_core as K, nwt14_g10a as G
TAG = "_MUTATE" if MUT else ""; OUT = []; RES = dict(mutate=MUT, checks={}); PROF = {}; CERT = {}
def P_(s=""): print(s, flush=True); OUT.append(s)
def check(n, ok, v): RES["checks"][n] = bool(ok); P_(f"  CHECK {n}: {'PASS' if ok else 'FAIL'}  {v}")
np.set_printoptions(precision=3, suppress=True, linewidth=170)
G13 = json.load(open(os.path.join(HERE, "nwt14_g13a.json"))); data = Z["d"] * (0.5 if MUT else 1.0)
STRUCT = [("smooth 0.30 dex", 0.3, 0.5, 0.06), ("smooth 0.15 dex", 0.15, 0.5, 0.06)]                     # radial bin, mass nodes, inner edge / r_ta
def frac_smooth(P, ed, nodes, shape, th):
    """M_c(<R)/M_b on SPARC's radii: the same function of r/r_ta and M_b; below the lowest harness mass r_ta goes as M_b^(1/3)"""
    ta = np.zeros((len(nodes), len(ed) - 1)); k = 0
    for g, a, b in shape: ta[g, a:b] = th[k:k + b - a]; k += b - a
    cum = np.hstack([np.zeros((len(nodes), 1)), np.cumsum(ta, 1)]); le = np.log(ed)
    def fr(Rk, Mb):
        l = np.log10(Mb); lr = np.where(l < LGA[0], np.log10(P.rta[0]) + (l - LGA[0]) / 3, np.interp(l, LGA, np.log10(P.rta))); x = np.log(Rk / 1e3) - lr * math.log(10)
        return sum(np.interp(l, nodes, np.eye(len(nodes))[g]) * np.interp(x, le, cum[g]) for g in range(len(nodes)))
    return fr, cum
def pack(b): return [(q["g"], q["sl"].start, q["sl"].stop) for q in b]
def g13(reading, foot):
    for nm in [k for k in G13 if k[0] == reading and k[1:].isdigit()]:
        z = G13[nm][foot]
        if all(abs(v) <= 2 for v in z.values()): return nm, z
    return None, None
def least_out(fun):
    """least outside amount (in 6.41 M_b per galaxy, the same ceiling for every mass) that reaches the line; None if even 1e4 does not"""
    lo, hi = 0.0, 1e4
    if fun(0.0) <= LINE: return 0.0
    if fun(hi) > LINE: return None
    lo = 1e-2
    if fun(lo) <= LINE: return lo
    for _ in range(12):
        m = math.sqrt(lo * hi)
        if fun(m) <= LINE: hi = m
        else: lo = m
    return hi
P_("NWT14: any non-negative cold profile, G10a + G11a + G13a" + ("   *** MUTATE: G11a data halved ***" if MUT else "")); P_("Line 73.68 (KRR B2_ISO1, 48 points). kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. A found profile is a FITTED target, not a theory.")
for q, f in enumerate(FEET):
    P = Prob(q, data=data); R = RES[f] = dict(law=float(P.w @ P.w)); k11 = int(np.searchsorted(RG, 0.11)); P_(f"\n===== {f}: law on the baryons alone, chi2 {R['law']:.2f}; SPARC rms {G.rms(f, 'B', lambda r, m: 0 * r):.4f}")
    if not MUT: check(f"K0_law_{f}", abs(R["law"] - (127.0285, 95.0820)[q]) < 1e-3, f"{R['law']:.4f}")
    pl = np.zeros((NA, NR)); pl[np.arange(NA), np.searchsorted(RG, P.rta * 0.3)] = 2.0; Pp = copy.copy(P); Pp.w = np.einsum("aik,ak->i", P.A, pl); s = solve(Pp, blocksB(Pp, "P0"), tol=1e-5); check(f"plant_{f}", s["chi2"] < 1e-3, f"data = law + a planted shell of 2 M_b: chi2 {s['chi2']:.1e}")
    # ---- reading B, the widest class
    P_("  B (law reads baryons, cold added as Newton says): least chi2 and certified floor")
    R["B"] = {}
    for m, k0 in (("PF", 0), ("P1", 0), ("P0", 0), ("P1", k11), ("P0", k11)):
        s = solve(P, blocksB(P, m, kmin=k0)); nm = f"any shells {m}" + (", none inside 0.11 Mpc" if k0 else ""); R["B"][nm] = dict(chi2=s["chi2"], floor=s["lb"]); CERT[f"{f}|B|{nm}"] = s["y"]; P_(f"    {nm:42s} {s['chi2']:8.2f}  floor {s['lb']:8.2f}"); PROF[f"{f}|B|{nm}"] = s["x"].astype(np.float32)
    s = solve(P, blocksB(P, "P0", rta=np.array([(3 * 6.41 * mb / (4 * math.pi * 9 * math.pi ** 2 / 16 * 6.41 * 0.0493 * 3 * (70e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * 6.6743e-11) * 3.0856775814913673e22 ** 3 / 1.98847e30)) ** (1 / 3) for mb in MB]))); R["B"]["any shells P0, r_ta of z 0"] = dict(chi2=s["chi2"], floor=s["lb"]); P_(f"    {'any shells P0, r_ta of z = 0 (sensitivity)':42s} {s['chi2']:8.2f}  floor {s['lb']:8.2f}")
    best = {}
    for nm, dex, dl, rm in STRUCT + [("smooth 0.30 dex, one f for all masses", 0.3, None, 0.06), ("smooth 0.10 dex", 0.1, 0.5, 0.06), ("smooth 0.05 dex", 0.05, 0.5, 0.06), ("0.30 dex in radius, each mass free", 0.3, 0.05, 0.06), ("smooth 0.30 dex, none inside r_ta/8", 0.3, 0.5, 0.125)]:
        for m in ("P1", "P0", "P0E"):
            b, ed, nd = smooth_blocks(P, m, dex, dl, rmin=rm); s = solve(P, b); th = np.concatenate(s["th"]); R["B"][f"{nm} {m}"] = dict(chi2=s["chi2"], floor=s["lb"]); CERT[f"{f}|B|{nm} {m}"] = s["y"]; best[(nm, m)] = (s, ed, nd, pack(b), th); P_(f"    {nm + ' ' + m:42s} {s['chi2']:8.2f}  floor {s['lb']:8.2f}")
    for nm, dex, dl, rm in STRUCT:
        R["B"][f"{nm} least beyond"] = v = least_out(lambda t: solve(P, smooth_blocks(P, "P0" if t == 0 else "P1", dex, dl, rmin=rm, tout=t)[0], tol=1e-2)["chi2"]); P_(f"    {nm}: least amount beyond r_ta that reaches the line: {'none up to 1e4' if v is None else f'{v:.3g} x 6.41 M_b'}")
    # ---- reading A
    P_("  A (law reads baryons + cold): floor of the relaxed class, then true profiles"); R["A"] = {}
    for m in ("P1", "P0"): s = solve(P, blocksA(P, m)); R["A"][f"relaxed {m}"] = dict(floor=s["lb"]); CERT[f"{f}|A|relaxed {m}"] = s["y"]; P_(f"    {'relaxed, any shells ' + m:42s} {'':8s}  floor {s['lb']:8.2f}")
    P_("    exactly a fraction of the 5.41 M_b inside r_ta, for every mass: certified floor with any shells inside (nothing beyond / anything beyond), and the best smooth 0.30 dex profile found (nothing beyond)"); R["A"]["fraction"] = {}
    for ph in (1.0, 0.5, 0.3, 0.2, 0.1, 0.05):
        o = []
        for by in (False, True): sh, bl = blocksAE(P, ph * X, by); PE = copy.copy(P); PE.w = P.w - sh; s = solve(PE, bl, tol=0.05); o.append(s["lb"]); CERT[f"{f}|A|fraction {ph} {'beyond' if by else 'none beyond'}"] = s["y"]
        a = descendA_smooth(P, "P0E", 0.3, 0.5, rmin=0.06, share=ph * X); R["A"]["fraction"][str(ph)] = dict(floor=o[0], floor_beyond=o[1], smooth=a["chi2"]); P_(f"      fraction {ph:4.2f}: floor {o[0]:8.2f} / {o[1]:8.2f}   smooth {a['chi2']:8.2f}")
    for nm, dex, dl, rm in STRUCT + [("smooth 0.30 dex, one f for all masses", 0.3, None, 0.06), ("smooth 0.30 dex, none inside r_ta/8", 0.3, 0.5, 0.125)]:
        for m in ("P1", "P0", "P0E"):
            a = descendA_smooth(P, m, dex, dl, rmin=rm); rng = np.random.default_rng(7)
            for _ in range(2):
                a2 = descendA_smooth(P, m, dex, dl, rmin=rm, th0=a["th"] * rng.uniform(0.3, 1.0, len(a["th"])) + rng.uniform(0, 0.05, len(a["th"])) * (m != "P0E"))
                if a2["chi2"] < a["chi2"]: a = a2
            R["A"][f"{nm} {m}"] = dict(chi2=a["chi2"]); best[("A", nm, m)] = (a, a["ed"], a["nodes"], a["shape"], a["th"]); P_(f"    {nm + ' ' + m:42s} {a['chi2']:8.2f}")
    low = min(v["chi2"] for k, v in R["A"].items() if k.endswith("P0E") and k.startswith("smooth")); check(f"found_above_floor_A_{f}", low >= R["A"]["fraction"]["1.0"]["floor"] - 1e-6 and all(v["smooth"] >= v["floor"] for v in R["A"]["fraction"].values()), f"least true value with the whole share inside {low:.2f}, floor {R['A']['fraction']['1.0']['floor']:.2f}")
    kt = np.searchsorted(RG, P.rta, side="right"); mx = max(best[("A", n[0], m)][0]["z"][a, :kt[a]].sum() for n in STRUCT for m in ("P0", "P1") for a in range(NA)); out0 = max(best[("A", n[0], "P0")][0]["z"][a, kt[a] + 1:].sum() for n in STRUCT for a in range(NA)); check(f"caps_A_{f}", mx <= X * (1 + 1e-9) and out0 <= 1e-9, f"largest cold amount inside r_ta {mx:.3f} M_b, outside (P0) {out0:.1e}")
    kb = [best[(n[0], "P0")][0]["x"] for n in STRUCT] + [PROF[f"{f}|B|any shells P0, none inside 0.11 Mpc"]]; mb = max(v.sum(1).max() for v in kb); ob = max(v[a, kt[a] + 1:].sum() for v in kb for a in range(NA)); check(f"caps_B_{f}", mb <= X * (1 + 1e-6) and ob <= 1e-9, f"strict set: largest cold amount {mb:.3f} M_b, outside r_ta {ob:.1e}")
    for nm, dex, dl, rm in STRUCT[:1]:
        R["A"][f"{nm} least beyond"] = v = least_out(lambda t: descendA_smooth(P, "P0" if t == 0 else "P1", dex, dl, rmin=rm, tout=t)["chi2"]); P_(f"    {nm}: least amount beyond r_ta that reaches the line: {'none found' if v is None else f'{v:.3g} x 6.41 M_b'}")
    # ---- scatter floor
    P_("  how much no non-negative profile can reach (scatter of the points)"); R["scatter"] = {}
    L = Z["L15"]
    for nm, dex in (("any total mass per bin, any shells", None), ("any total mass per bin, 0.15 dex", 0.15), ("any total mass per bin, 0.30 dex", 0.3)):
        if dex is None: S = np.eye(NR)
        else: e = 10 ** np.arange(-2.5, 1.51, dex); S = np.vstack([np.eye(NR)[:1]] + [spread(e[j], e[j + 1])[None] for j in range(len(e) - 1)])
        LS = L @ S.T; Pt = copy.copy(P); Pt.w = K.Wh @ data[IX]; bl = []
        for ib in range(4): C = np.zeros((60, LS.shape[1])); C[15 * ib:15 * ib + 15] = LS; C = K.Wh @ C[IX]; n = np.linalg.norm(C, axis=0) + 1e-300; bl.append(dict(A=C / n, kind="free", U=None, put=lambda x, t: None))
        s = solve(Pt, bl); R["scatter"][nm] = dict(least=s["fit"], floor=s["lb"]); P_(f"    {nm:42s} {s['fit']:8.2f}  floor {s['lb']:8.2f}")
    # ---- the profile through all three rows, and the words
    for rd in "AB":
        cand = []
        for nm, *_ in STRUCT:
            for m in ("P0", "P1"): cand.append((nm, m))
        rows = {}
        for nm, m in cand:
            o, ed, nd, shp, th = best[("A", nm, m)] if rd == "A" else best[(nm, m)]; x = stepsA(P, o["z"]) if rd == "A" else o["x"]; fr, cum = frac_smooth(P, ed, nd, shp, th); r10 = G.rms(f, rd, fr); ar, z = g13(rd, f); c = P.chi2(x)
            rows[f"{nm} {m}"] = dict(chi2=c, G10a=r10, G13a=z, G13a_arm=ar, groups=groups(P, x), ok=bool(c <= LINE and r10 <= 0.0660 and ar), ed=list(map(float, ed)), nodes=list(map(float, nd)), cum=cum.tolist()); PROF[f"{f}|{rd}|{nm} {m}"] = (o["z"] if rd == "A" else o["x"]).astype(np.float32)
        if rd == "B":
            for m in ("P0", "P1"): n = f"any shells {m}, none inside 0.11 Mpc"; x = PROF[f"{f}|B|{n}"].astype(float); c = P.chi2(x); ar, z = g13("B", f); rows[n] = dict(chi2=c, G10a=G.rms(f, "B", lambda r, mb: 0 * r), G13a=z, G13a_arm=ar, groups=groups(P, x), ok=bool(c <= LINE and ar and G.RMAX_KPC < 110))
        R[f"rows_{rd}"] = rows; P_(f"  reading {rd}, one profile through the three rows (SPARC reaches {G.RMAX_KPC:.0f} kpc)")
        for n, r in rows.items(): P_(f"    {n:42s} G11a {r['chi2']:7.2f}  G10a {r['G10a']:.4f}  G13a {r['G13a_arm']} " + (", ".join(f"{v:+.2f}" for v in r["G13a"].values()) if r["G13a"] else "-") + "  groups " + " ".join(f"{k} {v:+.1f}" for k, v in r["groups"].items()) + ("  ALL THREE" if r["ok"] else ""))
        wd = {}
        fl = {"B": {"P0": R["B"]["any shells P0"]["floor"], "P1": R["B"]["any shells P1"]["floor"]}, "A": {"P0": R["A"]["relaxed P0"]["floor"], "P1": R["A"]["relaxed P1"]["floor"]}}[rd]
        for m in ("P0", "P1"):
            ok = [n for n, r in rows.items() if r["ok"] and (" P0" in n or m == "P1")]; sm = [n for n in ok if n.startswith("smooth")]
            wd[m] = ("PROFILE EXISTS" + ("" if sm else " (thin shells only)")) if ok else "NONE EXISTS" if fl[m] > LINE else "NOT EVALUABLE"
        if wd["P1"].startswith("PROFILE") and wd["P0"] == "NONE EXISTS": wd["P1"] += " only with excess beyond the fair-share radius"
        R[f"word_{rd}"] = wd; P_(f"  WORD {rd} {f}: strict set P0 (all inside r_ta, at most 5.41 M_b): {wd['P0']}; P1 (free beyond r_ta): {wd['P1']}")
    # ---- where the misfit sits
    for rd, x, t in [("law", np.zeros((NA, NR)), "")] + [(rd, stepsA(P, best[("A", STRUCT[0][0], "P0")][0]["z"]) if rd == "A" else best[(STRUCT[0][0], "P0")][0]["x"], " smooth 0.30 dex P0") for rd in "AB"]:
        m = P.m0 + P.lin(x); e = np.sqrt(np.diag(Z["COV"])); r = ((data - m) / e).reshape(4, 15)[:, RR >= 0.08]; cb = []
        for ib in range(4): ii = [i for i in IX if i // 15 == ib]; v = (data - m)[ii]; cb.append(float(v @ np.linalg.solve(Z["COV"][np.ix_(ii, ii)], v)))
        R[f"misfit_{rd}"] = dict(pull=r.tolist(), chi2_bin=cb); P_(f"  misfit {rd}{t}: chi2 of each lens bin alone (12 points) " + " ".join(f"{c:.1f}" for c in cb))
        for ib in range(4): P_(f"      bin {ib + 1} (data - model)/error at " + (" ".join(f"{v:.2f}" for v in RR[RR >= 0.08]) + " Mpc: " if ib == 0 else "the same radii: ") + " ".join(f"{v:+.1f}" for v in r[ib]))
    if not MUT:
        for rd in "AB":
            r = R[f"rows_{rd}"]["smooth 0.30 dex P0"]; ed = np.array(r["ed"]); cum = np.array(r["cum"]); j = [i for i, e in enumerate(ed) if 0.05 < e <= 1.001]; P_(f"  target {rd}, smooth 0.30 dex, strict set: M_c(<r)/M_b at r/r_ta = " + " ".join(f"{ed[i]:.3f}" for i in j))
            for g, n in enumerate(r["nodes"]): P_(f"      lg M_b {n:4.1f}  r_ta {10 ** np.interp(n, LGA, np.log10(P.rta)):.2f} Mpc: " + " ".join(f"{cum[g, i]:.3f}" for i in j))
finite = all(np.isfinite(v).all() for v in PROF.values()); check("finite", finite, "all profiles"); check("G13a_controls", G13["controls_ok"], "law and dust equal the stored values")
words = {f: {rd: RES[f][f"word_{rd}"] for rd in "AB"} for f in FEET}; RES["words"] = words; ok = all(RES["checks"].values())
if MUT:
    b = json.load(open(os.path.join(HERE, "nwt14.json")))["words"]; ch = {m: {f"{f} {rd}": (b[f][rd][m], words[f][rd][m]) for f in FEET for rd in "AB"} for m in ("P0", "P1")}; bite = {m: {k: x != y for k, (x, y) in v.items()} for m, v in ch.items()}
    for m, v in ch.items(): P_(f"\nMUTATE {m}: " + "; ".join(f"{k}: {x} -> {y}" for k, (x, y) in v.items()))
    P_(f"MUTATE: strict-set words changed: {bite['P0']} -> {'BITES' if all(bite['P0'].values()) else 'DOES NOT BITE'}; P1 words changed: {bite['P1']} (DEPARTURES D2: thin shells without a limit fit anything)")
else:
    np.savez_compressed(os.path.join(HERE, "cache", "profiles.npz"), **PROF); np.savez_compressed(os.path.join(HERE, "certificates.npz"), **CERT)
    for rd in "AB":
        with open(os.path.join(HERE, f"PROFILE_{rd}.tsv"), "w") as h:
            h.write(f"# NWT14 reading {rd}: FITTED target, not a theory. M_c(<r)/M_b at r = x r_ta(M_b) (r_ta: the G11a harness's own, z 0.3); straight in ln x and in lg M_b between nodes\nfooting\tset\tlgMb\tx\tMc_over_Mb\n")
            for f in FEET:
                for n, r in RES[f][f"rows_{rd}"].items():
                    if "cum" in r:
                        for g, l in enumerate(r["nodes"]):
                            for x, c in zip(r["ed"], r["cum"][g]): h.write(f"{f}\t{n}\t{l:.1f}\t{x:.4f}\t{c:.5g}\n")
P_(f"\nchecks {sum(RES['checks'].values())} / {len(RES['checks'])} pass"); json.dump(RES, open(os.path.join(HERE, f"nwt14{TAG}.json"), "w"), indent=1, default=float); P_(f"[{time.time() - T0:.0f} s]"); open(os.path.join(HERE, f"nwt14{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if MUT or not ok else 0)

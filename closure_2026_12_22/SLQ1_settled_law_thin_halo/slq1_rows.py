#!/usr/bin/env python3
"""SLQ1, every row but shear (FROZEN_CRITERIA.md section 5), after the known answers 3 and 4.
    nice -n 10 python3 -W ignore -B slq1_rows.py [MUTATE | g13a]   -> slq1_rows[_MUTATE].json, .out; g13a: slq1_g13a.json, .out, cluster shear only (about 7 minutes a line on a busy machine)     (slq1_ax.py first)
Law read from settled matter; S: stars and cold gas everywhere (graded); H: hot gas of groups and clusters feeds it too (the record's way). Reach R_end; "none" = no end. Place of the missing cold component N or W.
MUTATE: a0 doubled; the known answers must fail, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from slq1_lib import *
import time
OUT, RES, BAD = [], {}, []; T0 = time.time(); G13 = "g13a" in sys.argv
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
RK = np.maximum(L.RG, 1e-9)[None] * 1e3; exL = lambda S, r, f: -0.5 * S + np.sqrt(0.25 * S * S + S * L.A0[f] * r * r / RSUN)
def lens(keep, f, Re):
    m = L.lens_vec(L.ev(keep, L.LL[:, None], RK, "lens") * CF * L.LUMPL - exL(L.LMB[:, None], RK, f) + extra(L.LMB[:, None], RK, f, Re), f); g = A.g11a(m); return dict(G11a=float(g["chi2"]), worst=float(g["worst"]), second=float(L.raw(m)[0]))
def g10a(keep, f, Re):
    R = L.S_["R"][:, None]; gb = L.S_["GB"]; law = L.LAWG[f, True] - gb; mine = -0.5 * gb + np.sqrt(0.25 * gb * gb + A0[f] * gb); mine = mine if Re is None else np.where(R <= Re, mine, 0.0); return L.rms_disc(L.ev(keep, L.S_["L"], R, "disc") * L.GC1 - law + mine, f)
def xcop(keep, f, Re, hot):
    o = []
    for p in L.XC: q = L.XS[p["name"]]; M = L.lump_hot(q["g5"]); r = p["r_kpc"]; o.append(math.log10(p["M_obs"] / float(p["M_b"] + extra(p["M_b"] if hot else p["M_b"] - p["M_gas"], r, f, Re) + L.ev(keep, M, r, "cluster") * L.lump(M, r, q["z"]))))
    return float(np.mean(o))
def groups(keep, f, Re, hot, r25=True):
    def E(s=0.75, low=0.0):
        o = {}
        for q in L.GRP: st = L.T27.kvm(q["M5"]) * (s if r25 else max(1.0, s)); Mb = st + q["g25" if r25 else "g5"]; r = q["R25" if r25 else "R5"]; M = L.lump_hot(q["g5"]); o[q["name"]] = math.log10(q["M25" if r25 else "M5"] * (1 - low) / float(Mb + extra(Mb if hot else st, r, f, Re) + L.ev(keep, M, r, "group") * L.lump(M, r, q["z"])))
        return o
    B, w = L.T27.gline(E); return dict(median=B["s 0.75"][0], err=B["s 0.75"][1], word=w)
OLD = "    _law = 0.5 * Mb_ + np.sqrt(0.25 * Mb_ * Mb_ + _a0 * _r ** 2 * Mb_ / GE) if _LFX1[\"law\"] else Mb_\n"
def g13a(keeps, Re, hot, nm):
    """both footings in one run of the harness; keeps: {footing: keep}"""
    assert L.G13.INJ.count("_law = 0.5 * Mb_") == 1; I0 = L.G13.INJ
    I = I0 if hot and Re is None else I0.replace(OLD, f"    _fd = Mb_{'' if hot else ' * FSTAR / (1 + FSTAR)'}; _law = Mb_ + (-0.5 * _fd + np.sqrt(0.25 * _fd * _fd + _a0 * _r ** 2 * _fd / GE)) * (_r <= {1e9 if Re is None else Re} * MPCE / 1e3)\n"); assert (I != I0) == (not (hot and Re is None)); g = L.G13.harness()["cellsf"].__globals__; g["INJ"] = I          # the harness keeps its own globals: setting the returned copy does nothing (DEPARTURES.md D6)
    if not hasattr(L.G13, "_slq"): L.G13._slq = []; w = L.G13._lib["xfile"]; L.G13._lib["xfile"] = lambda cfg: (lambda t: (L.G13._slq.append(t), t)[1])(w(cfg))
    L.G13._slq.clear()
    O = L.G13.run_table({f: L.g13a_table(keeps[f]) for f in FEET}, True, name="slq1_" + nm); want = [l for l in I.split("\n") if "_law = " in l]
    assert len(L.G13._slq) == 1 and len(want) == 1 and want[0].strip() in L.G13._slq[0], "the law line did not reach the harness"
    return {f: L.G13.Zof(O, f) for f in FEET}
W = L.mw(); PUB = list(W["pub"]); BR = [json.load(open(os.path.join(REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
def mw(keep, f):
    o = {}
    for k, pub in (("with", PUB + BR), ("without", PUB)): W["pub"] = pub; q = L.milkyway(keep, f); o[k] = q["word"]; o["V20"] = q["V"][2][1]; o["against_" + k] = q["against"]
    W["pub"] = PUB; return o
P(f"SLQ1 rows{' MUTATE (a0 doubled)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== Known answers")
REF = {"A1": dict(canonical=(0.0559, 96.0, 66.3, 0.047, 0.109), alt=(0.0596, 100.6, 67.6, 0.044, 0.108)), "A2L": dict(canonical=(0.0549, 72.3, None, 0.047, 0.109), alt=(0.0545, 74.2, None, 0.044, 0.108)), "A2M": dict(canonical=(0.0544, 88.9, None, 0.047, 0.109)), "A0": dict(canonical=(0.0541, 127.03, 84.6, None, None), alt=(0.0537, 95.08, 85.1, None, None))}
for n, d in REF.items():
    for f, ref in d.items():
        k = keep_of(n, f, "W"); l = lens(k, f, None); got = (g10a(k, f, None), l["G11a"], l["second"], xcop(k, f, None, True), groups(k, f, None, True)["median"]); ok = all(r is None or abs(g - r) <= t for g, r, t in zip(got, ref, (1.5e-4, 0.1, 0.1, 1e-3, 1e-3))); check(f"KA3 {n} {f}", ok, "G10a, G11a, second stack, X-COP, groups: " + ", ".join(f"{g:.4g} ({'-' if r is None else r})" for g, r in zip(got, ref)))
if G13:
    z = g13a({f: keep_of("A1", f, "W") for f in FEET}, None, True, "KA_A1"); check("KA3 G13a", all(abs(a - b) < 0.02 for f, r in (("canonical", (-1.75, -1.87)), ("alt", (-1.61, -1.72))) for a, b in zip(z[f], r)), str({f: [round(v, 2) for v in z[f]] for f in z})); RES["A1|W|H"] = z
    P("\n== G13a (|Z| at most 2 in both h cells), both footings from one run. A2L, A2M and AX have A1's curve in lumps this big, so A1's line is theirs too")
    for n, pl, Re, hot in (("A1", "W", 1000, False), ("AF", "W", 1000, False), ("A3", "W", None, True), ("A0", "W", 1000, False), ("A3", "W", 1000, False), ("A1", "N", 1000, False), ("A3", "N", 1000, False), ("A0", "N", 1000, False), ("AF", "W", None, True), ("A0", "W", None, True)):
        z = g13a({f: keep_of(n, f, pl, 1000) for f in FEET}, Re, hot, f"{n}_{pl}_{Re}_{'H' if hot else 'S'}"); RES[f"{n}|{pl}|{'H' if hot else 'S'}"] = z
        P(f"{n} {pl} {'H, no end' if hot else 'S, reach 1000'}: " + "; ".join(f"[{f}] {z[f][0]:+.2f}, {z[f][1]:+.2f}{'' if max(map(abs, z[f])) <= 2 else ' *'}" for f in FEET) + f"   ({time.time() - T0:.0f} s)")
        json.dump(dict(RES, bad=BAD), open(os.path.join(HERE, "slq1_g13a.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "slq1_g13a.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(1 if BAD else 0)
sys.path.insert(0, HERE); import slq1_mapcheck as MC
for f in FEET: d = MC.compare(f, balance, CLIQ[f]); check(f"KA4 {f}", d < 0.02, f"my balance solver against the map's own on X-COP and both groups, same centres: largest difference {d:.4f} dex")
if MUT: P(f"known answers failed: {BAD}"); open(os.path.join(HERE, "slq1_rows_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
for f in FEET:
    for hot in (False, True): q = liq(f, hot); P(f"[{f}] liquid, {'groups and clusters' if hot else 'galaxies'}: total over 5.41 x ordinary matter {q['q'].min():.3f} to {q['q'].max():.3f}; share of the counted lump inside R200: " + ", ".join(f"1e{g} {float(liqM(f, hot, 10. ** g, L.pars(10. ** g, 0.0)[1]) / (CF * 10. ** g)):.2f}" for g in ((14, 14.5, 15, 15.4) if hot else (11, 12, 12.5, 13))))
P("\n== New numbers")
for f in FEET:
    for n in NAMES[f]:
        m = None
        for pl in ("W",) if n == "AF" else ("N", "W"):
            for Re in (*REACH[f], None):
                if n == "AX" and Re is None: continue
                k = keep_of(n, f, pl, Re); q = dict(lens(k, f, Re), G10a=g10a(k, f, Re)); m = mw(k, f) if m is None or (n == "AX" and pl == "N") else m; q["MW"] = m
                for h, hot in (("S", False), ("H", True)): q["xcop_" + h] = xcop(k, f, Re, hot); q["groups_" + h] = groups(k, f, Re, hot); q["groups500_" + h] = groups(k, f, Re, hot, False)
                RES[f"{f}|{n}|{pl}|{Re}"] = q; P(f"[{f}] {n:3s} {pl} reach {str(Re):>4s}: G11a {q['G11a']:7.1f} (worst group {q['worst']:.1f} sigma), second {q['second']:7.1f}, G10a {q['G10a']:.4f}, MW {m['with']} (without Brooks {m['without']}, V20 {m['V20']:.0f}) | S: X-COP {q['xcop_S']:+.3f}, groups {q['groups_S']['median']:+.3f} {q['groups_S']['word']} | H: X-COP {q['xcop_H']:+.3f}, groups {q['groups_H']['median']:+.3f} {q['groups_H']['word']}")
RES["bad"] = BAD; P(f"\nknown answers failed: {BAD}; {time.time() - T0:.0f} s"); json.dump(RES, open(os.path.join(HERE, "slq1_rows.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "slq1_rows.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)

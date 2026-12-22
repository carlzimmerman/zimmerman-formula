#!/usr/bin/env python3
"""CLD07: gas centres of the eROSITA rows into the shared joint fit.   python3 -I -B cld07_joint.py -> shifts.json, cld07_joint.out   (about 20 s; after cld07_rows.py)
true row = row - response x lg(true gas / used gas); response 1.15 (form B), the rival's from JCF1's stored gas + 0.05 runs. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import copy, json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); D21 = os.path.dirname(UP); sys.path.insert(0, UP)
import warnings; warnings.filterwarnings("ignore")                          # false matmul alarms of this machine
from cld_joint import joint, NAME
R = json.load(open(os.path.join(HERE, "cld07_rows.json"))); OUT = []; ER = [n for n in NAME if n.startswith(("KiDS", "HSC"))]; EF = ["eFEDS 2e14", "eFEDS 5e13"]; HS = ("0.672", "0.686")
def P(s=""): print(s, flush=True); OUT.append(s)
def rival_resp(h):
    c = lambda s: json.load(open(os.path.join(D21, "JCF1_joint_cluster_fit", "cache", f"rival_{s}_{h}_own.json"))); k, g, e = c("kids"), c("hsc"), c("efeds"); f = lambda v: v[0] if isinstance(v, list) else v
    o = {n: -math.log10(f(k["gas+0.05"][q]) / f(k["base"][q])) / .05 for n, q in zip(ER[:7], ("G-IN-Mall", "G-MID-T1", "G-MID-T2", "G-MID-T3", "G-OUT-M1", "G-OUT-M2", "G-OUT-M3"))}
    o.update({n: -(g["gas+0.05"][q][0] - g["base"][q][0]) / .05 for n, q in zip(ER[7:], ("out", "anc"))}); o.update({n: -(e["gas+0.05"][q][0] - e["base"][q][0]) / .05 for n, q in zip(EF, ("2e+14", "5e+13"))}); return o
RESP = {"formb": {h: {n: 1.15 for n in ER + EF} for h in HS}, "lcdm": {h: rival_resp(h) for h in HS}}
def build(efeds="main", kids=True, wide=False, rel=False, strict=False):
    """lg(true / used) of every row -> shifts. KiDS and HSC predictions already carry gas x 10^0.005; rel: add table / relation for the eFEDS rows (not in the plan; it looks like selection); strict: all gas errors shared, none per row"""
    s0, row = R["shared"], {n: (v["c"] - .005, math.sqrt(max(v["sA"] ** 2 - R["shared"] ** 2, 0) + v["sB"] ** 2 + .015 ** 2)) for n, v in R["rows"].items()}; g0 = sum(row[n][0] - R["rows"][n]["B"] for n in ER) / len(ER)
    if not kids: g0, s0, row = -.022, .032, {n: (-.022, 0.) for n in ER}
    t2, t5 = (R["efeds_table"][n] for n in EF); r2, r5 = (R["relation"][n] if rel else (0., 0.) for n in EF)
    if efeds == "line": c2, s2, c5, s5 = t2[0] + r2[0], math.hypot(t2[1], r2[1]), t5[0] + r5[0], math.hypot(R["slope_err"] * .72, r5[1])
    elif efeds == "main": c2, s2, c5, s5 = R["efeds_flat"][0], math.hypot(R["efeds_flat"][1], .02), R["efeds_flat"][0], .12          # DEPARTURES A4: the two routes agree at 2e14 and conflict at 5e13 (0.0 to +0.25)
    elif efeds == "flat": c2, s2, c5, s5 = R["efeds_flat"][0] + r2[0], math.hypot(R["efeds_flat"][1], r2[1]), R["efeds_flat"][0] + r5[0], r5[1]
    elif efeds == "conversion": c2, s2, c5, s5 = .07 + r2[0], math.hypot(.03, r2[1]), .07 + r5[0], r5[1]
    else: c2, s2, c5, s5 = .031, .046, .031, 0.
    if strict: s0 = math.sqrt(s0 ** 2 + .015 ** 2 + .014 ** 2); row = {n: (c, 0.) for n, (c, _) in row.items()}
    row[EF[0]], row[EF[1]] = (c2, .015 if efeds != "jcf1" else 0.), (c5, math.hypot(s5, .015) if efeds != "jcf1" else 0.); o = {"terms": {"ge": [round(g0, 4), .032 if wide else round(s0, 4)], "de": [round(c2 - g0, 4), .033 if efeds == "jcf1" else round(math.sqrt(max(s2 ** 2 - s0 ** 2, 1e-6)), 4)]}}
    for m in ("formb", "lcdm"): o[m] = {n: {h: [round(-RESP[m][h][n] * (c - (c2 if n in EF else g0)), 4), round(RESP[m][h][n] * e, 4)] for h in HS} for n, (c, e) in row.items()}
    return o, row
def run(lab, F):
    b = [joint(F, "formb", foot=f, h=h) for f in ("canonical", "alt") for h in (.672, .686)]; l = [joint(F, "lcdm", h=h) for h in (.672, .686)]; q = lambda o: f"{o['chi2']:.1f} (p {o['p']:.3f})"
    P(f"  {lab:50s} form B canonical {q(b[0])} / {q(b[1])}, alt {q(b[2])} / {q(b[3])}; standard cosmology {q(l[0])} / {q(l[1])}"); return b, l
if __name__ == "__main__":
    F, row = build(); json.dump(F, open(os.path.join(HERE, "shifts.json"), "w"), indent=1)
    P("CLD07 joint fit: 17 rows, no fitted parameter; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"); P("\nlg(true / used gas) and own size; response form B, standard cosmology (h 0.672)")
    for n in ER + EF: P(f"  {n:26s} {row[n][0]:+.3f} +- {row[n][1]:.3f}   {RESP['formb']['0.672'][n]:.2f}  {RESP['lcdm']['0.672'][n]:.2f}")
    P(f"  shared by all eROSITA rows {F['terms']['ge']}, extra for eFEDS {F['terms']['de']} (JCF1 -0.022 +- 0.032 and +0.053 +- 0.033)"); P("\nchi-square for 17 rows, h 0.672 / 0.686"); run("JCF1 unchanged", []); b, l = run("this lane (shifts.json)", [F])
    for lab, k in (("plan's line for eFEDS (+0.26 at 5e13)", dict(efeds="line")), ("eFEDS +0.144 at both masses, no extra error", dict(efeds="flat")), ("eFEDS conversion only (+0.07 +- 0.03)", dict(efeds="conversion")), ("eFEDS with table / relation added", dict(efeds="line", rel=True)), ("all gas errors shared, none per row", dict(strict=True)), ("KiDS and HSC only, eFEDS as in JCF1", dict(efeds="jcf1")), ("eFEDS only, KiDS and HSC as in JCF1", dict(kids=False)), ("this lane's centres, JCF1's size for the shared scale", dict(wide=True))): run(lab, [build(**k)[0]])
    for lab, o in (("form B canonical, h 0.672", b[0]), ("standard cosmology, h 0.672", l[0])): P(f"\n{lab}, after; pulls " + ", ".join(f"{k} {v:+.1f}" for k, v in o["pulls"].items() if abs(v) >= .7)); [P(f"  {n:26s} {a:+.3f} +- {s:.3f} (own error)   {t:+.3f} +- {e:.3f} (every error, {t / e:+.1f})") for n, a, s, t, e in zip(o["names"], o["raw"], o["own"], o["full"], o["err"])]
    open(os.path.join(HERE, "cld07_joint.out"), "w").write("\n".join(OUT) + "\n")

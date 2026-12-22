"""BRC2: outer star clusters and dwarfs, sharp balls from L up, push from D counted.   python3 -B small.py clusters <canonical|alt> <T12|T1> (T12d: without the push) | floors | dwarfs <T12|T1> <tag> <L canonical> <L alt> | words <tag>=<label> ...   ($BRC2_SCRATCH holds the parts)
D10's likelihood and RB2's program through SYN18's wrappers, read only, as SYN20 ran them; only the round solution of the lone body is replaced (Plummer, no cold matter of its own, D's second factor 1).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import contextlib, io, json, os, sys
from balls import *
SC = os.path.join(os.environ["BRC2_SCRATCH"], "small"); os.makedirs(SC, exist_ok=True); os.environ["SYN18_SCRATCH"] = SC; arg = sys.argv[1:]; sys.argv = ["x"]; S18 = os.path.join(REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN18_action_without_outside_pull"); sys.path.insert(0, S18)
import syn18_small as M
RG = np.geomspace(1e-2, 1e3, 500)
def total(form, y, lcut):
    if form == "T12d": N, p = plummer_total(y, lcut, RG, parts=True); return RG, N + p[0][0][0] + p[1][0][0]      # information: the same law with the push from D struck out
    N, p = plummer_total(y, lcut, RG); return RG, N + p[0] + (p[1] if form == "T12" else 0)
M.SC = SC; M.total = total; M._R.append(type("o", (), {"r": RG})())
if __name__ == "__main__":
    if arg[0] == "clusters":
        G_, ups, LG, old = M.d10(); [G_["A0"].pop(f) for f in list(G_["A0"]) if f != arg[1]]; M.d10 = lambda: (G_, ups, LG, old); M.clusters(arg[2])
    if arg[0] == "dwarfs": M.dwarfs(arg[1], arg[2], float(arg[3]), float(arg[4]))
    if arg[0] == "floors":
        O = open(os.path.join(HERE, "clusters.out"), "w"); J = {}
        def P(t): print(t, flush=True); print(t, file=O, flush=True)
        P("BRC2 outer star clusters: least cut L in pc (D10's likelihood, 95 per cent, line 90 pc). kappa = 1/2 and L* FITTED; footings never pooled")
        for form in ("T12", "T1", "T12d"):
            fl = M.floors(form)[0]; J[form] = fl
            for f in fl:
                v = fl[f]; L = v["P1"][0]; P(f"  {f:<9} { {'T12': 'T1 + T2', 'T1': 'T1 alone', 'T12d': 'information, T1 + T2 without the push from D'}[form]}: least L {L:.1f} pc -> {'PASS' if L <= 90 else 'FAIL'}{' [FRAGILE]' if 81 < L <= 99 else ''}; without Pal 14 {v['without Pal 14'][0]:.1f}; priors P2 {v['P2'][0]:.1f}, P3 {v['P3'][0]:.1f}; other mass estimators: virial {v['virial'][0]:.1f}, Wolf {v['Wolf'][0]:.1f}")
                P("      speeds, km/s, M/L 1.6 to 1.7, no cut / 24 / 30 / 90 pc / Newton: " + "; ".join(f"{n} " + " / ".join(f"{x:.2f}" for x in w) for n, w in v["speeds"].items()))
        G_, ups, LG, old = M.d10(); P("\nWhat a star feels inside the smallest ball (T1 + T2, canonical, M/L 1.6, L = 90 pc): direct pull and push from D, in units of Newton's; the uncut law beside it")
        for g in G_["GC"]:
            rh = g["rhl"]; r = rh * G_["PC"]; y = G_["G"] * 1.6 * g["LV"] * G_["Msun"] / (r * r * 9.3603e-11); x = np.array([.3, 1., 90 / rh * .5, 90 / rh * .95, 90 / rh * 1.3]); N, p = plummer_total(y, 90 / rh, x, parts=True); _, q = plummer_total(y, 0., x); d = p[0][0][0] + p[1][0][0]; k = p[0][1][0] + p[1][1][0]
            P(f"   {g['name']:<9} half-light {rh:.0f} pc, g_N/a0 there {y / 2 ** 1.5:.4f}: " + "; ".join(f"at {a * rh:.0f} pc direct {u / n:.2f}, push {w / n:.2f} (uncut {z / n:.2f})" for a, n, u, w, z in zip(x, N, d, k, q[0] + q[1])))
        json.dump(J, open(os.path.join(HERE, "clusters.json"), "w"), indent=1)
    if arg[0] == "words":
        O = open(os.path.join(HERE, "dwarfs.out"), "w")
        def P(t): print(t, flush=True); print(t, file=O, flush=True)
        RB = os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows"); R = {t.split("=")[0]: json.load(open(f"{SC}/rb2_T12_{t.split('=')[0]}.json")) for t in arg[1:]}; lab = {t.split("=")[0]: t.split("=")[1] for t in arg[1:]}
        get = lambda r, f, c, k: (r["footings"][f]["coma"]["post"][k]["main"]["post"] if c == "Coma UDGs" else r["footings"][f]["classes"][c]["stats"][k]); w = lambda s: "CONSISTENT" if s["ci95"][0] <= 0 <= s["ci95"][1] else "FAILS HIGH" if s["ci95"][0] > 0 else "FAILS LOW"
        S17 = {"MW ultra-faint": "FAILS HIGH", "bright M31": "FAILS HIGH", "Coma UDGs": "CONSISTENT", "MW classical": "CONSISTENT", "M31 others": "FAILS HIGH", "LG field": "CONSISTENT"}; txt = open(os.path.join(S18, "..", "SYN17_no_outside_pull", "syn17_dwarfs.out")).read(); assert all(sum(("   " + c) in l and ("new L*" in l) and (v in l.split("new L*")[1].split("|")[0]) for l in txt.splitlines()) == 2 for c, v in S17.items())
        P("BRC2 dwarfs: measured minus forecast, log10 of the dynamical over the ordinary matter's pull at half light [95 per cent] (RB2's program); SYN17's word at its new L* last. FAILS HIGH: the dwarfs move faster than forecast")
        for f in FOOT:
            worse = {t: [] for t in R}; P(f"\n{f}")
            for c, v in S17.items():
                o = []
                for t in R: s = get(R[t], f, c, "screened"); x = w(s); o.append(f"{lab[t]} {s['median']:+.3f} [{s['ci95'][0]:+.3f}, {s['ci95'][1]:+.3f}] {x}"); worse[t] += [c] if (x != "CONSISTENT" and x != v) else []
                P(f"   {c:<15} " + " | ".join(o) + f" | SYN17 {v}")
            for t in R: P(f"   {lab[t]}: {'PASS, no class word worse than SYN17' if not worse[t] else 'FAIL, worse in ' + ', '.join(worse[t])}")

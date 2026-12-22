"""PKW1, information after the result: what other fields give in the plane on the same McMillan baryons, and what G12's rule says to them. Moves no word."""
import copy, json, os, sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); LOG = []
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations")); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_21/MGR1_milky_way_gate_rescore"))
import disc as D, mw, psr1_eval as EV, psr1_field as FB, g12_rule as GR
def say(s=""): print(s, flush=True); LOG.append(s)
R = np.array([mw.R0, 12., 15., 20., 30., 50.]); p = [D.Gen(FB.rho_stars_mcm, mw.RK, mw.ZK), D.Gen(FB.rho_gas, mw.RK, mw.ZK)]; gN = D.pull(p, [[1., 1.]], [(0, 1., ("N",))], R, D.Res(1), .012, 2400.)[0]
F = EV.load_fields(ROOT); J = json.load(open(os.path.join(HERE, "mw.json"))); d = GR.S.d
say("In-plane speeds on McMillan's baryons (stars x 1), km/s, at R = " + ", ".join(f"{r:g}" for r in R)); f3 = lambda v: " ".join(f"{x:6.1f}" for x in v); say(f"  Newton, this lane        {f3(np.sqrt(R * gN))}")
for f, a in mw.FOOT.items():
    t = F[f"L_{f}__mcm"]; at = [np.sqrt(-float(t["iR"](np.array([[r, 0.]]))[0]) * r / FB.ACC) for r in R[:3]]
    say(f"  {f}: algebraic law     {f3(np.sqrt(R * .5 * (gN + np.sqrt(gN ** 2 + 4 * gN * a))))}"); say(f"  {f}: AQUAL (PSR1)      {f3(at)}")
    for m in (3, 4): say(f"  {f}: peaked law m = {m}  {f3([J[f'curve|{f}|{m}']['V'][str(float(r))][2] for r in R])}")
    for k in ("RMv", "PD"): q = d["predictions"][f][k]["B1_s1"]; say(f"  {f}: sealed {k:<4}       {f3(np.interp(R, GR.S.Rc, q['P2']['Vc'] + q['P5']['Vc']))}")
for a in GR.published(): say(f"  measured: {a['id']}: " + ", ".join(f"{q} {v['value']:.1f} +- {np.hypot(v['sigma_stat'], v.get('sigma_sys', 0)):.1f}" for q, v in a.get("scalars", {}).items()))
br = json.load(open(os.path.join(ROOT, "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/swp1_brooks_cut1.json"))); base = d; e = copy.deepcopy(d)
for f in mw.FOOT: e["predictions"][f]["RMv"] = e["predictions"][f]["PD"]; e["bands"][f]["RMv"] = e["bands"][f]["PD"]
GR.S.d = e; GR.gate.seen.clear(); GR.votes.seen.clear(); A = GR.published()
for f in mw.FOOT: say(f"  G12's rule on the sealed disc-hugging field (PD), {f}: {GR.word(A + [br], f)[0]}, without Brooks et al. {GR.word(A, f)[0]}")
R = np.unique(np.concatenate([GR.S.Rc, [8.122]])); N5 = D.pull(p, [[s, 1.] for s in mw.SC], [(k, 1., ("N",)) for k in range(5)], R, D.Res(1), .012, 2400.)
for nm, kern in (("the record's law", lambda g, a: .5 * (g + np.sqrt(g * g + 4 * g * a))), ("the sealed rows' kernel", lambda g, a: g / -np.expm1(-np.sqrt(g / a)))):
    e = copy.deepcopy(base)
    for f, a in mw.FOOT.items():
        V = [np.sqrt(R * kern(g, a)) for g in N5]; at = lambda r: [float(np.interp(r, R, v)) for v in V]
        for v, var in zip(V, GR.MW.VAR): P = e["predictions"][f]["RMv"][var]; P["P2"]["Vc"] = np.interp(GR.S.R2, R, v).tolist(); P["P5"]["Vc"] = np.interp(GR.S.R5, R, v).tolist()
        for k, r in (("P2_Vc_R0", 8.122), ("P2_V20", 20.), ("P5_V30", 30.), ("P5_V40", 40.), ("P5_V50", 50.), ("P5_V60", 60.)): e["bands"][f]["RMv"][k]["at_s"] = at(r)
    GR.S.d = e; GR.gate.seen.clear(); GR.votes.seen.clear()
    for f in mw.FOOT: b = e["bands"][f]["RMv"]["P2_V20"]["at_s"]; say(f"  G12's rule on {nm} applied to Newton in the plane, {f}: {GR.word(A + [br], f)[0]}, without Brooks et al. {GR.word(A, f)[0]}; V(20) {min(b):.1f} to {max(b):.1f}")
open(os.path.join(HERE, "mw_context.out"), "w").write("\n".join(LOG) + "\n")

"""PKW1: the pull toward the disc at the Sun (RKZ2's census rows and rule) and the Milky Way curve by gate G12's rule (published measurements vote).
kappa = 1/2 FITTED; footings never pooled; adopts nothing; the gate word is not moved: the law's curve only takes form B's place in the scorers' memory."""
import copy, json, math, os, sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations"))
import disc as D, eofu as EU
CONV = 1e6 / 3.0857e19; FOOT = dict(canonical=9.3603e-11 / CONV, alt=1.1312e-10 / CONV); MS = (3, 4, 0); R0 = 8.122; UNIT = 2 * math.pi * D.G * 1e6
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val"), ("McMillan (information)", "mcm")]
SC = [0.8950276243093923, 0.9475138121546961, 1.0, 1.0524861878453038, 1.1049723756906078]
RC = np.unique(np.concatenate([np.arange(5., 27.51, 0.5), [R0, 30., 40., 50., 60.]]))
RK = np.concatenate([[0], np.geomspace(0.01, 1.2, 14), np.arange(2., 30., 1.), np.geomspace(30, 90, 7)]); ZK = np.concatenate([[0], np.geomspace(0.01, 1.2, 14), [1.6, 2., 2.6, 3.5, 4.6, 6., 8., 11., 15., 20.]])


def task(t):
    kind, tag, f = t; import psr1_field as FB
    Es = {m: EU.E(m) for m in MS}; res = D.Res(f); law = [(0, FOOT[x], ("m", m, Es[m])) for x in FOOT for m in MS]
    if kind == "sun":
        rho, _ = FB.census_density(tag); p = [D.Gen(rho, RK, ZK)]; out = {}
        for z in (1.1, 2.0): out[z] = D.pull(p, [[1.]], law + [(0, 1., ("N",))], [R0], res, 0.012, 1200., z0=z)[:, 0] / UNIT
        out["V"] = D.pull(p, [[1.]], law + [(0, 1., ("N",))], [R0], res, 0.012, 1200.)[:, 0] * R0; return t, out
    p = [D.Gen(FB.rho_stars_mcm, RK, ZK), D.Gen(FB.rho_gas, RK, ZK)]; mix = [[s, 1.] for s in SC]
    return t, D.pull(p, mix, [(k, a, l) for k in range(5) for _, a, l in law] + [(k, 1., ("N",)) for k in range(5)], RC, res, 0.012, 2400.)


if __name__ == "__main__":
    LOG = []
    def say(s=""): print(s, flush=True); LOG.append(s)
    T = [("sun", t, 1) for _, t in ROWS] + [("sun", ROWS[1][1], 2), ("curve", "mcm", 1)]
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as p: O = dict(p.map(task, T, chunksize=1))
    say("PKW1 at the Sun and for the Milky Way curve. kappa = 1/2 FITTED; footings never pooled; adopts nothing.\n")
    J = {}; key = [(x, m) for x in FOOT for m in MS]
    K = {t: {z: {k: O[("sun", t, 1)][z][-1] + O[("sun", t, 1)][z][i] for i, k in enumerate(key)} for z in (1.1, 2.0)} for _, t in ROWS}
    say("Pull toward the disc at R 8.122 kpc over 2 pi G, Msun/pc^2, z = 1.1 | 2.0 kpc"); s1 = json.load(open(os.path.join(ROOT, "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2_stage1.json")))["rows"]
    for lab, t in ROWS:
        N = [O[("sun", t, 1)][z][-1] for z in (1.1, 2.0)]; say(f"  {lab:<23} Newton {N[0]:6.2f} | {N[1]:6.2f}   (RKZ2 {s1[t]['N'][0]:.2f} | {s1[t]['N'][1]:.2f})")
        for x in FOOT: say(f"      {x:<9} " + "   ".join(f"m = {m}: {K[t][1.1][x, m]:6.2f} | {K[t][2.0][x, m]:6.2f}" for m in MS) + f"   | AQUAL (RKZ2) {s1[t]['EF|' + x][0]:.2f}, round (RKZ2) {s1[t]['RMv|' + x][0]:.2f}")
    a, b = O[("sun", ROWS[1][1], 1)], O[("sun", ROWS[1][1], 2)]; say(f"  doubled resolution, middle lower row: largest change {max(np.max(np.abs(b[z] / a[z] - 1)) for z in (1.1, 2.0)):.1e} at the two heights, {np.max(np.abs(b['V'] / a['V'] - 1)):.1e} in the plane")
    say("\nRKZ2's rule against 66.4 +- 2.2: d = distance of the value from the band over the four halo-free rows, in units of 2.2; d >= 3 is EXCLUDED")
    for x in FOOT:
        for m in MS:
            v = np.array([K[t][1.1][x, m] for _, t in ROWS[:4]]); d = 0. if v.min() <= 66.4 <= v.max() else min(abs(66.4 - v.min()), abs(66.4 - v.max())) / 2.2; z = (v - 66.4) / 2.2; J[f"sun|{x}|{m}"] = dict(band=[v.min(), v.max()], d=d, z=z.tolist(), word="EXCLUDED" if d >= 3 else "NOT EXCLUDED")
            say(f"  {x:<9} m = {m}: band {v.min():.2f} to {v.max():.2f}, d {d:.2f} -> {J[f'sun|{x}|{m}']['word']}; z by row (low to high) {' '.join(f'{q:+.2f}' for q in z)}, {int(np.sum(np.abs(z) >= 3))} of 4 beyond 3")
    # ---- the curve
    C = O[("curve", "mcm", 1)]; n = len(key); V = {k: np.array([np.sqrt(RC * (C[5 * n + s] + C[s * n + i])) for s in range(5)]) for i, k in enumerate(key)}; at = lambda c, r: float(np.interp(r, RC, c))
    sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")); import g12_rule as GR
    S = GR.S; A = GR.published(); br = json.load(open(os.path.join(ROOT, "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/swp1_brooks_cut1.json"))); base = S.d; VAR = GR.MW.VAR
    ctl = {f: (GR.word(A + [br], f)[0], GR.word(A, f)[0]) for f in FOOT}; say(f"\nMilky Way curve, G12's rule. Control, form B's own curve: with Brooks et al. {ctl['canonical'][0]} / {ctl['alt'][0]}, without {ctl['canonical'][1]} / {ctl['alt'][1]} (canonical / alt)")
    for m in MS:
        d = copy.deepcopy(base)
        for f in FOOT:
            q = {"P2_V20": [], "P2_Vc_R0": [], "P2_slope_15_22": [], "P2_slope_15_27.5": [], "P5_V30": [], "P5_V40": [], "P5_V50": [], "P5_V60": []}
            for s, var in enumerate(VAR):
                c = V[f, m][s]; r1, r2 = np.arange(15, 22.01, .5), np.arange(15, 27.51, .5); sl = lambda r: float(np.polyfit(np.log(r), np.log(np.interp(r, RC, c)), 1)[0]); P = d["predictions"][f]["RMv"][var]
                P["P2"]["Vc"] = [at(c, r) for r in S.R2]; P["P5"]["Vc"] = [at(c, r) for r in S.R5]
                for k, x in (("P2_V20", at(c, 20)), ("P2_Vc_R0", at(c, R0)), ("P2_slope_15_22", sl(r1)), ("P2_slope_15_27.5", sl(r2)), ("P5_V30", at(c, 30)), ("P5_V40", at(c, 40)), ("P5_V50", at(c, 50)), ("P5_V60", at(c, 60))): q[k].append(x)
            for k, x in q.items(): d["bands"][f]["RMv"][k]["at_s"] = x
        S.d = d; GR.gate.seen.clear(); GR.votes.seen.clear()
        for f in FOOT:
            w, rows = GR.word(A + [br], f); w0 = GR.word(A, f)[0]; J[f"curve|{f}|{m}"] = dict(word=w, without_brooks=w0, V={str(r): [at(V[f, m][s], r) for s in range(5)] for r in (6., 7., R0, 10., 12., 15., 20., 25., 30., 40., 50., 60.)}, votes=rows)
            say(f"\n  {f}, m = {m}: **{w}** (without Brooks et al. {w0}); speeds, km/s, lightest to heaviest stars: " + ", ".join(f"R {r:g}: {at(V[f, m][0], r):.1f} to {at(V[f, m][4], r):.1f}" for r in (R0, 12., 20., 30., 50.)))
            for r, v in rows.items(): [say(f"      {r:<18} {i:<20} {y or 'no vote':<12} {h}") for i, y, h in v]
    S.d = base; json.dump(J, open(os.path.join(HERE, "mw.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "mw.out"), "w").write("\n".join(LOG) + "\n")

"""BRC2: the pull toward the disc at the Sun (RKZ2's census rows and rule) and the Milky Way curve by gate G12's rule, for balls round the centre with a counted halo.
  nice -n 10 python3 -B mw.py [fine] -> mw.out, mw.json (fine: cells and radii doubled, Sun only, mw_fine.out)
Scorers read, not rewritten: the law's curve only takes form B's place in their memory, as in PKW1. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import copy, json, os, sys
_v = sys.argv[1:]; sys.argv = ["x"]
from sparc import *
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations")); import psr1_field as FB
FINE = "fine" in _v; k_ = 2 if FINE else 1; LOG = []; J = {}; R0 = 8.122; UNIT = 2 * math.pi * G * 1e6
def P(s=""): print(s, flush=True); LOG.append(s)
ROWS = [("low", "R_Lian_F_Lia"), ("middle lower", "R_Lian_F_Val"), ("middle upper", "R_APO_L_Lia"), ("high", "R_APO_L_Val")]; ed = lambda a, b, n: np.concatenate([[0.], np.geomspace(a, b, n)])
RE, ZE = ed(.01, 60., 220 * k_), ed(.004, 40., 150 * k_); Rc, zc = np.meshgrid(.5 * (RE[1:] + RE[:-1]), .5 * (ZE[1:] + ZE[:-1]), indexing="ij"); VOL = 2 * math.pi * np.diff(RE ** 2)[:, None] / 2 * 2 * np.diff(ZE)[None]; SPH = np.sqrt(Rc ** 2 + zc ** 2).ravel(); ORD = np.argsort(SPH); r = rgrid(LCUT, 4e3, .02 / k_); lr = np.log(r)
def cells(rho): m = rho(Rc, zc) * VOL; return m, np.interp(lr, np.log(SPH[ORD]), np.cumsum(m.ravel()[ORD]), left=0.), moments(Rc, zc, m, r)
def terms(f, M, mo, Mt, cold=True, answered=False):
    a0 = A0K[f]; kb, km = kernels(); C, hm = 0 * r, 0.
    if cold: C, (ha, hmass) = halo(Mt, r)
    T1 = Term(r, M, C, mo, kb, a0, XB, RHOB)
    if answered:                                                                            # OVL1's formula, the halo answering to the cold part's own pull, as in sparc.py
        C0 = C; c0 = G * C0 / r ** 2; gb = G * M / r ** 2
        for _ in range(12): C = .5 * (C + np.maximum.accumulate(C0 * L6.answer(c0 + gb - T1.D * T1.open, c0))); T1 = Term(r, M, C, mo, kb, a0, XB, RHOB)
        hmass = np.diff(np.interp(np.log(np.concatenate([[1e-9], ha])), lr, C, left=0.))
    if cold: hm = shellmoments(ha, hmass, r)
    return C, T1, Term(r, M + C, 0 * r, mo + hm, km, a0, XM, RHOM)
s1 = json.load(open(os.path.join(REPO, "closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2_stage1.json")))["rows"]
P(f"BRC2 at the Sun and on the Milky Way curve{' (doubled cells and radii)' if FINE else ''}. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing\n\nPull toward the disc at R 8.122, z 1.1 kpc, over 2 pi G, Msun/pc^2; measured 66.4 +- 2.2")
K = {}
for lab, t in ROWS:
    m, M, mo = cells(FB.census_density(t)[0]); Mt = m.sum(); N = s1[t]["N"][0]; x = math.hypot(R0, 1.1)
    for f in FOOT:
        C, T1, T2 = terms(f, M, mo, Mt); h = G * np.interp(math.log(x), lr, C) / x ** 2 * 1.1 / x / UNIT; (d, p), (d2, p2) = [[q[1][0] / UNIT for q in T.pull(R0, 1.1, True)] for T in (T1, T2)]; _, A1, _ = terms(f, M, mo, Mt, False); a = A1.pull(R0, 1.1)[1][0] / UNIT; Ca, B1, B2 = terms(f, M, mo, Mt, True, True); ha_ = G * np.interp(math.log(x), lr, Ca) / x ** 2 * 1.1 / x / UNIT; an = N + ha_ + (B1.pull(R0, 1.1)[1][0] + B2.pull(R0, 1.1)[1][0]) / UNIT
        K[f, lab] = dict(N=N, halo=h, T1=d + p, T2=d2 + p2, main=N + h + d + p + d2 + p2, larger=N + h + max(d + p, d2 + p2), halo_only=N + h, T1_alone=N + a, answered=an, D=float(np.interp(math.log(x), lr, T1.D)))
        P(f"  {lab:<13} {f:<9} ordinary matter {Mt / 1e10:.2f}e10, halo M200 {float(L6.m200(Mt)) / 1e12:.2f}e12: Newton {N:.1f} + halo {h:.1f} + T1 {d + p:.1f} (direct {d:.1f}, push {p:.1f}) + T2 {d2 + p2:.2f} = {K[f, lab]['main']:.1f}; halo alone {N + h:.1f}; T1 alone, no halo {N + a:.1f}; information, answering halo (pull {ha_:.1f}) with T1 and T2 {an:.1f}; D {K[f, lab]['D']:.2f}")
P("\nRKZ2's rule: d = distance of 66.4 from the band of the four rows in units of 2.2; 3 or more is EXCLUDED")
for f in FOOT:
    for mem, l in (("main", "MAIN: halo + T1 + T2"), ("larger", "halo + the larger of T1, T2"), ("halo_only", "halo alone, no law"), ("T1_alone", "T1 alone, no halo"), ("answered", "information, answering halo")):
        v = np.array([K[f, a][mem] for a, _ in ROWS]); d = 0. if v.min() <= 66.4 <= v.max() else min(abs(66.4 - v.min()), abs(66.4 - v.max())) / 2.2; z = (v - 66.4) / 2.2; J[f"sun|{f}|{mem}"] = dict(band=[v.min(), v.max()], d=d, z=z.tolist(), word="EXCLUDED" if d >= 3 else "NOT EXCLUDED"); P(f"  {f:<9} {l:<28} band {v.min():.1f} to {v.max():.1f}, d {d:.2f} -> {J[f'sun|{f}|{mem}']['word']}; errors by row, low to high {' '.join(f'{q:+.1f}' for q in z)}, {int((np.abs(z) >= 3).sum())} of 4 at 3 or more")
if FINE: open(os.path.join(HERE, "mw_fine.out"), "w").write("\n".join(LOG) + "\n"); sys.exit()
# ---- the curve: McMillan's stars times five scales, plus gas
SCL = [0.8950276243093923, 0.9475138121546961, 1.0, 1.0524861878453038, 1.1049723756906078]; RC = np.unique(np.concatenate([np.arange(5., 27.51, 0.5), [R0, 30., 40., 50., 60.]])); A = Q8.A; import scipy.sparse.linalg as spla
g = A.Grid(0.02, 3000.0, 240, 96, p=2.0); dep = Q8.Dep(g); lu = spla.splu(A.assemble(g, np.zeros((g.nr, g.nt)), 1., True).tocsc()); nw = lambda rho: Q8.vc2(g, lu.solve(4 * np.pi * A.G * dep(rho).ravel()).reshape(g.nr, g.nt), RC) / RC * G / A.G
Ns, Ng = nw(FB.rho_stars_mcm), nw(FB.rho_gas); import importlib.util
EV_ = importlib.util.spec_from_file_location("psr1_eval", os.path.join(REPO, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations", "psr1_eval.py")); EV = importlib.util.module_from_spec(EV_); EV_.loader.exec_module(EV); T_ = EV.load_fields(REPO)["N__mcm"]; q = RC[(RC >= 5) & (RC <= 16)]; t = np.array([-float(T_["iR"](np.array([[a, 0.]]))[0]) / FB.ACC for a in q]); e = np.abs((Ns + Ng)[(RC >= 5) & (RC <= 16)] / t - 1).max(); P(f"\nMilky Way curve. {'PASS' if e < .01 else 'FAIL'} Newton's pull in the plane, 5 to 16 kpc, against PSR1's table: largest difference {100 * e:.2f} per cent")
ms, Ms, mos = cells(FB.rho_stars_mcm); mg, Mg, mog = cells(FB.rho_gas); V = {}
for f in FOOT:
    for mem in ("main", "larger", "halo_only", "T1_alone", "answered"): V[f, mem] = []
    for s in SCL:
        Mt = s * ms.sum() + mg.sum(); C, T1, T2 = terms(f, s * Ms + Mg, s * mos + mog, Mt); N = s * Ns + Ng; h = G * np.interp(np.log(RC), lr, C) / RC ** 2; a, b = T1.pull(RC)[0], T2.pull(RC)[0]; al = terms(f, s * Ms + Mg, s * mos + mog, Mt, False)[1].pull(RC)[0]; Ca, B1, B2 = terms(f, s * Ms + Mg, s * mos + mog, Mt, True, True); an = N + G * np.interp(np.log(RC), lr, Ca) / RC ** 2 + B1.pull(RC)[0] + B2.pull(RC)[0]
        for mem, y in (("main", N + h + a + b), ("larger", N + h + np.maximum(a, b)), ("halo_only", N + h), ("T1_alone", N + al), ("answered", an)): V[f, mem].append(np.sqrt(RC * y))
    V.update({(f, m_): np.array(V[f, m_]) for m_ in ("main", "larger", "halo_only", "T1_alone", "answered")})
at = lambda c, x: float(np.interp(x, RC, c)); sys.path.insert(0, os.path.join(REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")); import g12_rule as GR
S = GR.S; PUB = GR.published(); br = json.load(open(os.path.join(REPO, "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/swp1_brooks_cut1.json"))); base = S.d; VAR = GR.MW.VAR
c0 = {f: (GR.word(PUB + [br], f)[0], GR.word(PUB, f)[0]) for f in FOOT}; P(f"G12's rule. Control, form B's own curve: with Brooks et al. {c0['canonical'][0]} / {c0['alt'][0]}, without {c0['canonical'][1]} / {c0['alt'][1]} (canonical / alt)")
for mem in ("main", "larger", "halo_only", "T1_alone", "answered"):
    d = copy.deepcopy(base)
    for f in FOOT:
        q = {k: [] for k in ("P2_V20", "P2_Vc_R0", "P2_slope_15_22", "P2_slope_15_27.5", "P5_V30", "P5_V40", "P5_V50", "P5_V60")}
        for s, var in enumerate(VAR):
            c = V[f, mem][s]; r1, r2 = np.arange(15, 22.01, .5), np.arange(15, 27.51, .5); sl = lambda x: float(np.polyfit(np.log(x), np.log(np.interp(x, RC, c)), 1)[0]); PR = d["predictions"][f]["RMv"][var]; PR["P2"]["Vc"] = [at(c, x) for x in S.R2]; PR["P5"]["Vc"] = [at(c, x) for x in S.R5]
            for k, x in (("P2_V20", at(c, 20)), ("P2_Vc_R0", at(c, R0)), ("P2_slope_15_22", sl(r1)), ("P2_slope_15_27.5", sl(r2)), ("P5_V30", at(c, 30)), ("P5_V40", at(c, 40)), ("P5_V50", at(c, 50)), ("P5_V60", at(c, 60))): q[k].append(x)
        for k, x in q.items(): d["bands"][f]["RMv"][k]["at_s"] = x
    S.d = d; GR.gate.seen.clear(); GR.votes.seen.clear()
    for f in FOOT:
        w, rows = GR.word(PUB + [br], f); w0 = GR.word(PUB, f)[0]; J[f"curve|{f}|{mem}"] = dict(word=w, without_brooks=w0, V={str(x): [at(V[f, mem][s], x) for s in range(5)] for x in (6., R0, 12., 20., 30., 40., 50., 60.)}); P(f"\n  {f}, {mem}: **{w}** (without Brooks et al. {w0}); km/s, lightest to heaviest stars: " + ", ".join(f"R {x:g}: {at(V[f, mem][0], x):.1f} to {at(V[f, mem][4], x):.1f}" for x in (R0, 12., 20., 30., 50.)))
        if mem in ("main", "halo_only"): [P(f"      {k:<18} {i:<20} {y or 'no vote':<12} {h}") for k, v in rows.items() for i, y, h in v]
S.d = base; json.dump(J, open(os.path.join(HERE, "mw.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "mw.out"), "w").write("\n".join(LOG) + "\n")

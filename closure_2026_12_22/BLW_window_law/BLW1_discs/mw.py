#!/usr/bin/env python3
"""BLW1: the Milky Way in the window law. Vertical pull at the Sun and PSR1's pulsars (G16 as PSR1 graded it), and the curve in the plane against published DR4 speeds (G12, MGR1's g12_rule.py).
Information only: both are gates of form B. kappa = 1/2, 5.41, L* FITTED; footings never pooled.  mw.py [ball gauss poisson]"""
import copy, csv, io, contextlib, json, sys, time
from blwlib import *
PS = os.path.join(REPO, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations"); sys.path[:0] = [PS, os.path.join(REPO, "closure_2026_12_21/MGR1_milky_way_gate_rescore")]
SHAPES = [a for a in sys.argv[1:] if a in W.SHAPES] or list(W.SHAPES); sys.argv = sys.argv[:1]; OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
import psr1_field as PF, psr1_grade as PG
MC = PF.MC; ACC = PF.ACC; R0 = PF.R0; KU = PF.KZ_UNIT
# ---- components: McMillan thin, thick, HI, H2; census discs F and L with Lian's thin and thick heights; bulge of unit mass as thin layers
e = np.exp; HLI = (MC.LP.H_THIN, MC.LP.H_THICK); lo, rmx = .01, 60.
C = [Comp(0, 0, PF.ZD_THIN, lambda r: PF.S0_THIN * e(-r / PF.RD_THIN), lo, rmx), Comp(0, 0, PF.ZD_THICK, lambda r: PF.S0_THICK * e(-r / PF.RD_THICK), lo, rmx),
     Comp(0, 1, .17, lambda r: PF.S0_HI * e(-4 / r - r / 7), .1, 120.), Comp(0, 1, .09, lambda r: PF.S0_H2 * e(-12 / r - r / 1.5), .3, 40.)] + [Comp(0, 0, h, (lambda r, s=s: s(r) * 1e6), lo, rmx) for s in (MC.sigma_F, MC.sigma_L) for h in HLI]
z, wz = panels([0, .03, .1, .25, .6, 1.3, 3.2], 3); BN = MC.LP._bulge_unit_mass(); C += [Comp(0, 2, zz, (lambda r, zz=zz, w=w: 2 * w * MC.LP._bulge_shape(r, zz) / BN), 1e-3, 7., 1000) for zz, w in zip(z, wz)]; NB = len(z)
INP = PF.INP["census"]; ROWS = [c for _, c in PG.ROWS] + ["mcm"]; MB_MCM = PF.RHO0_B * BN; FT = MC.LP.F_THICK
def row(tag, s=None):
    m = np.zeros(len(C)); m[2] = m[3] = 1.; sp = INP[tag]["spec"]
    if tag == "mcm": s = s or 1.; m[0] = m[1] = s; m[8:] = s * MB_MCM; return m
    _, q = PF.census_density(tag); k = q["s"] * q["norm"]; j = 4 if sp["disc"] == "F" else 6; m[j] = k * sp["Sigma0"] * (1 - FT); m[j + 1] = k * sp["Sigma0"] * FT; m[8:] = k * sp["Mb"]; return m
SEAL = json.load(open(os.path.join(REPO, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json"))); SL = SEAL["settings"]["s_list"]
MIX = np.array([row(t) for t in ROWS] + [row("mcm", s) for s in SL]); P(f"bulge layers {NB}: mass {sum(c.M for c in C[8:]):.4f} (1 wanted); masses of the census rows " + ", ".join(f"{t} {sum(MIX[i][k] * C[k].M for k in range(len(C))):.4e}" for i, t in enumerate(ROWS)))
def newton_plane(R):
    g = [newton_annulus(R, c.dens, 0. if k not in (2, 3) else .1, c.rmax, c.h, c.vt, extra=(3.5, 4., 7.5, 16.5)) for k, c in enumerate(C[:8])]
    for c in C[8:]: g.append(float((c.m * ring_gR(R, c.r, c.h)).sum()))
    return np.array(g)
R2 = np.array(SEAL["grids"]["P2_R"]); R5 = np.array(SEAL["grids"]["P5_R"]); RA = np.unique(np.concatenate([R2, R5, [R0]])); GN = np.array([newton_plane(R) for R in RA])
P("control: algebraic law on this lane's Newton pull against CFG553's sealed RM-v curve (its own nu), s = 1, R 5 / R0 / 20 / 50: " + "; ".join(f"{f} " + " / ".join(f"{math.sqrt(x * nu(g @ MIX[7] / (a / CONV)) * (g @ MIX[7])):.1f}" for x, g in zip(RA, GN) if x in (5., R0, 20., 50.)) + " sealed " + " / ".join(f"{v:.1f}" for v in (SEAL['predictions'][f]['RMv']['B1_s1']['P2']['Vc'][0], SEAL['predictions'][f]['RMv']['B1_s1']['P2']['Vc_R0'], SEAL['predictions'][f]['RMv']['B1_s1']['P2']['V20'], SEAL['bands'][f]['RMv']['P5_V50']['at_s'][2])) for f, a in FOOT.items()))
pos, PRED, FL = PG.predictions(REPO, False, 0.)
mf = os.path.join(PS, "psr1_measured.csv"); meas = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(mf))}
kept = [r for r in pos if r["compilation"] == PG.PRIMARY and r["kept"] == "1" and (PG.PRIMARY, r["name"]) in meas]; ZK = (.2, .5, 1., 1.1, 1.5); J = {}
with contextlib.redirect_stdout(io.StringIO()): import g12_rule as GR
S = GR.S; BR = [json.load(open(os.path.join(REPO, "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]; PUB = GR.published() + BR; sealed = copy.deepcopy(S.d)
P(f"control: PSR1's own D for its AQUAL field, recomputed: " + "; ".join(f"{f} {min(D):+.2f} to {max(D):+.2f}" for f in FOOT for D in [[c[m] - c['L'] for t in ROWS[:4] for c in [PG.chi2s(kept, meas, PRED, PG.PRIMARY, f, t)] for m in PG.MASSES]]))
P("control: MGR1's rule on form B's sealed curve with the same votes (card: canonical NOT DECIDED, alt FAILS): " + "; ".join(f"{f} {GR.word(PUB, f)[0]}" for f in FOOT))
for sh in SHAPES:
    t0 = time.time(); F = Field(C, sh, 2., .09, 2e4); P(f"\n===== {sh}")
    # ---- off the plane
    def field(X, Z, q=1.):                       # (gR, gz) for each census row and member; Newton from PSR1's committed tables
        o = F.pull(X, abs(Z), MIX[:5], zmin=.05, q=q) if Z else F.pull(X, 0., MIX[:5], q=q); sg = 1 if Z >= 0 else -1; N = np.array([[float(FL[f"N__{t}"][k]([[X, Z]])[0]) for k in ("iR", "iz")] for t in ROWS]); w = o[:, 0][:, [0, 2]] * ACC; w[:, 1] *= sg; r = {}
        for f in range(2):
            x = o[:, 1 + f][:, [0, 2]] * ACC; l = o[:, 3 + f][:, [0, 2]] * ACC; x[:, 1] *= sg; l[:, 1] *= sg; r["P", f] = N + x; r["L", f] = N + x - l
        return N, w, r
    sun = field(R0, 0.)[2]; dev = []; KT = {z_: field(R0, z_) for z_ in ZK}
    for z_ in ZK: N, w, r = KT[z_]; dev += list((w[:, 1] / N[:, 1] - 1)) + list(w[:, 0] / N[:, 0] - 1)
    P(f"control N at the Sun, z 0.2 to 1.5 kpc, both components, five census rows: windows over PSR1's Newton table - 1: {min(dev):+.4f} to {max(dev):+.4f}")
    for i, t in enumerate(ROWS):
        P(f"  K_z / 2 pi G (Msun/pc^2) at z 0.2 0.5 1.0 1.1 1.5, {t}: Newton " + " ".join(f"{-KT[z_][0][i, 1] / KU:.1f}" for z_ in ZK) + "".join(f" | {f} {m} " + " ".join(f"{-KT[z_][2][m, k][i, 1] / KU:.1f}" for z_ in ZK) for k, f in enumerate(FOOT) for m in ("P", "L")) + "".join(f" | AQUAL {f} " + " ".join(f"{-float(FL[f'L_{f}__{t}']['iz']([[R0, z_]])[0]) / KU:.1f}" for z_ in ZK) for f in FOOT) + " | halo 1.17e12 " + " ".join(f"{-float(FL[f'H_M117__{t}']['iz']([[R0, z_]])[0]) / KU:.1f}" for z_ in ZK))
    pts = {}
    for r in kept:
        l, b, d = (math.radians(float(r["l_deg"])), math.radians(float(r["b_deg"])), float(r["d_kpc"])); n = np.array([-math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]); X = np.array([R0, 0, 0]) + d * n; Rr = math.hypot(X[0], X[1]); q = field(Rr, X[2])[2]
        for (m, f), v in q.items(): pts[r["name"], m, f] = [float((np.array([v[i, 0] * X[0] / Rr - sun[m, f][i, 0], v[i, 0] * X[1] / Rr, v[i, 1]])) @ n) for i in range(5)]
    J[sh] = {}
    for m in ("P", "L"):
        for f, fn in enumerate(FOOT):
            Q = dict(PRED)
            for r in kept:
                for i, t in enumerate(ROWS): k = (PG.PRIMARY, r["name"], PG.key_of("L", fn, t)); Q[k] = (pts[r["name"], m, f][i],) + tuple(PRED[k][1:])
            c = {t: PG.chi2s(kept, meas, Q, PG.PRIMARY, fn, t) for t in ROWS}; D = [c[t][k] - c[t]["L"] for t in ROWS[:4] for k in PG.MASSES]; wd = PG.word_of(D); J[sh][f"pulsars {m} {fn}"] = dict(D=[min(D), max(D)], word=wd); P(f"  pulsars [{fn}] {m}: D = chi2 halo - chi2 window {min(D):+.1f} to {max(D):+.1f} -> {wd}; chi2/N window " + " ".join(f"{c[t]['L'] / len(kept):.2f}" for t in ROWS) + "; halo 1.17e12 " + " ".join(f"{c[t]['H_M117'] / len(kept):.2f}" for t in ROWS))
    # ---- in the plane
    V = np.zeros((2, 5, len(RA))); nt = []
    for j, R in enumerate(RA):
        o = F.pull(R, 0., MIX[5:]); g = MIX[5:] @ GN[j]; nt += list(-o[:, 0, 0] / g)
        for f in range(2): V[f, :, j] = np.sqrt(R * (g - o[:, 1 + f, 0]))
    P(f"control N in the plane, 5 to 60 kpc: windows over direct {min(nt):.4f} to {max(nt):.4f}"); d = copy.deepcopy(sealed); at = lambda f, k, x: np.interp(x, RA, V[f, k]); sl = lambda f, k, a, b: float(np.polyfit(np.log(np.arange(a, b + .01, .5)), np.log(at(f, k, np.arange(a, b + .01, .5))), 1)[0])
    for f, fn in enumerate(FOOT):
        for k, v in enumerate(GR.MW.VAR): d["predictions"][fn]["RMv"][v]["P2"]["Vc"] = at(f, k, R2).tolist(); d["predictions"][fn]["RMv"][v]["P5"]["Vc"] = at(f, k, R5).tolist()
        for q, fu in (("P2_V20", lambda k: at(f, k, 20.)), ("P2_Vc_R0", lambda k: at(f, k, R0)), ("P2_slope_15_22", lambda k: sl(f, k, 15, 22)), ("P2_slope_15_27.5", lambda k: sl(f, k, 15, 27)), ("P5_V30", lambda k: at(f, k, 30.)), ("P5_V40", lambda k: at(f, k, 40.)), ("P5_V50", lambda k: at(f, k, 50.)), ("P5_V60", lambda k: at(f, k, 60.)), ("P5_mean_30_60", lambda k: float(at(f, k, np.linspace(30, 60, 31)).mean()))): d["bands"][fn]["RMv"][q]["at_s"] = [float(fu(k)) for k in range(5)]
    S.d = d; GR.gate.seen.clear(); GR.votes.seen.clear()
    for f, fn in enumerate(FOOT):
        w, rows = GR.word(PUB, fn); b = d["bands"][fn]["RMv"]; J[sh][f"curve {fn}"] = dict(word=w, V={k: b[k]["at_s"] for k in ("P2_Vc_R0", "P2_V20", "P5_V50")}, votes={k: v for k, v in rows.items()})
        P(f"  curve [{fn}] V (km/s) at R0 / 10 / 15 / 20 / 30 / 50 / 60, stars x1: " + " / ".join(f"{at(f, 2, x):.1f}" for x in (R0, 10, 15, 20, 30, 50, 60)) + f"; bands (stars x 0.895 to 1.105) R0 {min(b['P2_Vc_R0']['at_s']):.1f} to {max(b['P2_Vc_R0']['at_s']):.1f}, 20 kpc {min(b['P2_V20']['at_s']):.1f} to {max(b['P2_V20']['at_s']):.1f}, 50 kpc {min(b['P5_V50']['at_s']):.1f} to {max(b['P5_V50']['at_s']):.1f}; MGR1's rule read on the window curve: **{w}**")
        for q, v in rows.items(): [P(f"     {q:<17} {i:<20} {x or 'no vote':<12} {y}") for i, x, y in v if x]
    S.d = sealed; F.close(); P(f"  [{time.time() - t0:.0f} s]")
json.dump(J, open(os.path.join(HERE, "mw.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "mw.out"), "w").write("\n".join(OUT) + "\n")

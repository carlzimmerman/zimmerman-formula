"""LSM1 grading: candidate screen lengths graded with MUT1's record code (evaluate), both footings.

Members (FROZEN_CRITERIA.md section 3): K0 form B (step 25 pc), K0b AQUAL (no screen), M1a-M1d (step at 1/mu_K for the
record's mu_K bounds), M3env (Jeans length L ~ rho_env^-1/2, calibrated to 25 pc at the solar neighbourhood: Sun / WB
at 0.084 Msun/pc^3, Pal 4 at 3.4e-6 Msun/pc^3, SPARC classes kept at 25 pc), M3cold (cold component at its cosmic
mean for every body = one universal L = form B), M5b (clock accretion radius R_A = 2 G M / w^2, w = 230 km/s).
Checkpoint after every member (lsm1_grade.json); rerun skips finished members. SIGTERM-safe (json written each step).
usage: python3 lsm1_grade.py [--mutate]
"""
import os, sys, json, math, time, signal
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search"))
import numpy as np
import mut1_core as M

MUTATE = "--mutate" in sys.argv
OUTJ = os.path.join(HERE, "lsm1_grade_MUTATE.json" if MUTATE else "lsm1_grade.json")
PC, AU, G, MSUN = M.PC, M.AU, M.G, M.MSUN
MPC = 1e6 * PC
signal.signal(signal.SIGTERM, lambda *a: sys.exit(143))

def P(s=""): print(s, flush=True)

# ---- member definitions
def step_member(L_m): return M.member(scr=M.single(M.factor("B", "step", L=L_m)))
MU_K = {"M1a_BBN": 8.89e6, "M1b_BBN_allrad": 2.30e6, "M1c_cold_z3400": 198.0}
MU_SPARC = {"canonical": 7.08, "alt": 5.62}

RHO_SUN = 0.084; RHO_P4 = 3.4e-6; L_CAL = 25 * PC          # Msun/pc^3 (frozen in criteria)
def jeans_L(rho, sign=-0.5): return L_CAL * (rho / RHO_SUN) ** sign

# M3env needs a per-body L: patch S_member for that member only (the record graders are otherwise untouched).
_S_orig = M.S_member
def make_env_S(sign):
    def S_env(scr, ctx, a0, ge):
        if not (isinstance(scr, dict) and scr.get("mode") == "lsm_env"): return _S_orig(scr, ctx, a0, ge)
        Mb = np.asarray(ctx["M"], float)
        r = np.asarray(ctx["r"], float)
        # body classes as MUT1 grades them: Sun M=1 (GE_SUN), WB pairs (GE_WB), Pal 4 M=3e4, SPARC M>=1e7
        L = np.where(np.isclose(Mb, 3e4), jeans_L(RHO_P4, sign), L_CAL)
        return (r >= L).astype(float) * np.ones(np.broadcast(r, Mb).shape)
    return S_env
M.S_member = make_env_S(+0.5 if MUTATE else -0.5)
for fn in ("sun_grade", "pair_S", "r99", "pal4", "tf_sprime"):
    getattr(M, fn).__globals__["S_member"] = M.S_member

def env_member(): return M.member(scr=dict(mode="lsm_env", gstar=0.0, hi=[M.factor("B", "step", L=L_CAL)], lo=[]))

W_RA = 230e3
def ra_member(): return M.member(scr=M.single(M.factor("B", "step", L=2 * G * MSUN / W_RA ** 2, gamma=1.0)))

def members(foot):
    out = [("K0_formB", M.FORM_B), ("K0b_AQUAL", M.AQUAL)]
    if MUTATE:
        out += [("MUT_a_planted_muK_4e4", step_member(MPC / 4e4)), ("MUT_b_jeans_flipped", env_member())]
        return out
    for k, mu in MU_K.items(): out.append((k, step_member(MPC / mu)))
    out.append(("M1d_SPARC", step_member(MPC / MU_SPARC[foot])))
    out.append(("M3env_jeans", env_member()))
    out.append(("M3cold_universal", step_member(L_CAL)))
    out.append(("M5b_accretion_RA", ra_member()))
    return out

def short(res):
    d = dict(stage=res.get("stage"), why=res.get("why", ""))
    if res.get("stage") == "card":
        d["row"] = res["row"]; d["tally"] = list(res["tally"])
        n = res["num"]
        d["G1_park"] = n.get("G1_park"); d["pal4_maxS"] = n.get("pal4_maxS"); d["lengths_pc"] = n.get("lengths_pc")
        g2 = n.get("G2", {}); d["G2"] = {k: g2.get(k) for k in ("chi2", "chi2_d", "S4", "EXT", "S4_d", "EXT_d")}
        d["planets"] = n.get("planets"); d["ppn"] = n.get("ppn")
    return d

res = json.load(open(OUTJ)) if os.path.exists(OUTJ) else {}
res.setdefault("_info", dict(asg1_selfcheck_fails=M.ASG1_SELFCHECK_FAILS, A0=M.A0, LMAX_pc=M.LMAX / PC,
                              frz_row=str(M.FRZ_ROW)[:400]))
for foot in M.FOOT:
    for name, g in members(foot):
        key = f"{foot}:{name}"
        if key in res: P(f"skip {key} (done)"); continue
        t0 = time.time()
        r = M.evaluate(g, foot)
        res[key] = short(r); res[key]["wall_s"] = round(time.time() - t0, 1)
        if r.get("stage") != "card" and g.get("scr") is not None:
            # stopped before the card by the record's stage logic: print the individual gate reads beside (not a card)
            a0x = M.A0[foot]; scr = g["scr"]
            su = M.sun_grade(scr, foot); g2 = M.g2_grade(scr, foot, a0x, full=False); p4 = M.pal4(scr, foot, a0x)
            lens = {"Sun": M.r99(scr, 1.0, M.GE_SUN, a0x) / PC, "WB": M.r99(scr, 1.5, M.GE_WB, a0x) / PC,
                    "P4": max(M.r99(scr, 3e4, ge, a0x) for ge in M.GE[foot]["P4"]) / PC,
                    "SP": max(M.r99(scr, Mm, ge, a0x) for Mm in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in M.GE[foot]["SP"]) / PC}
            res[key]["beside"] = dict(G1_park=su["park"], worst_planet=su["worst_planet"], G6_pal4_maxS=p4,
                                      G2_bins_chi2_d=g2["chi2_d"], lengths_pc=lens, LMAX_pc=M.LMAX / PC)
        json.dump(res, open(OUTJ, "w"), indent=1, default=float)
        s = res[key]
        P(f"{key}: stage {s['stage']} why '{s.get('why','')}' tally {s.get('tally')} G1 {s.get('G1_park')} pal4 {s.get('pal4_maxS')} "
          f"lengths {s.get('lengths_pc')} ({s['wall_s']} s)")
        if s.get("beside"): P(f"   beside (not a card): {s['beside']}")
        if s.get("row"): P("   row " + " ".join(f"{k}:{v[:4]}" for k, v in s["row"].items()))
P("done")

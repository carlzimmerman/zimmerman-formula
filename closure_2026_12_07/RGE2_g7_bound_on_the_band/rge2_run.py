#!/usr/bin/env python3
"""RGE2 (FROZEN_CRITERIA.md, committed alone first): scorecard row 40, RGE1's G7 bound re-graded on the right column.
The band is LNJ1's: law S at 10^0.25 x M_star through EUC1's engine (lnj1.py: lawhi = m_law(Ms * 10**0.25)), not the
column logM_law_* (the law at 1 x M_star), which RGE1's frozen bound read. RGE1's layout (rge1_layout.py) is imported
read-only. G7 = the bound with RGE1's threshold (max |move| <= 0.02); G7b = LNJ1's own raw-word statistic re-run on
the adopted flags (its functions executed verbatim from lnj1.py's source text, read-only).
  nice -n 15 python3 -I -B rge2_run.py            -> rge2_run.json / .out
  nice -n 15 python3 -I -B rge2_run.py --mutate   -> rge2_run_MUTATE.json / .out (the old column restored; must flip)
kappa = 1/2 and 5.41 FITTED. Adopts nothing, relabels nothing."""
import os, sys, csv, json, math, time, hashlib
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RGE1D = os.path.join(REPO, "closure_2026_11_29", "RGE1_euclid_lens_rows_adopted_rule"); sys.path.insert(0, RGE1D)
import rge1_layout as RL
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
LNJ1_PY = os.path.join(REPO, "closure_2026_11_13", "LNJ1_joint_switch_on_euclid_lenses", "lnj1.py")
LNJ1_JSON = os.path.join(REPO, "closure_2026_11_14", "EUC20_mask_mass_grade_b_reread", "runs", "lnj1", "primary", "lnj1.json")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
RES = dict(lane="RGE2", twin=MUT, note="Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
BAND = 10.0 ** 0.25
A0L = {"canonical": 9.3603e-11, "alt": 1.1312e-10}          # LNJ1's a0 per footing
MODES = (("adopted", 0.0), ("Mm", -0.3), ("Mp", 0.3))

# ------------------------------------------------------------------ LNJ1's statistics, verbatim from its source text
src = open(LNJ1_PY).read()
a = src.index("# ============================================================ statistics"); b = src.index("def evaluate(")
LN = dict(np=np, math=math, SEED=20261113, NBOOT=400, NMIN=20)
exec(compile(src[a:b], "lnj1_statistics_verbatim", "exec"), LN)
RES["lnj1_statistics_sha256"] = hashlib.sha256(src[a:b].encode()).hexdigest()
def raw_word(s, above, jl_ci):
    """LNJ1's raw-word block of evaluate(), on given s and above-band flags; resid.above from the committed run."""
    up = s >= 1
    R = dict(N_above=int(up.sum()), N_below=int((~up).sum()),
             frac_above_band=dict(below=LN["frac_ci"](above[~up], LN["SEED"] + 1), above=LN["frac_ci"](above[up], LN["SEED"] + 2)),
             dfrac_at1=LN["dfrac_at1"](s, above, LN["SEED"] + 5))
    R["break"] = LN["break_fit"](np.log10(s), above.astype(float))
    bk = R["break"]; jl = LN["joint_line"](jl_ci) if R["N_above"] >= LN["NMIN"] else "NONE"
    fb_below = R["frac_above_band"]["below"]["f"]
    if bk["real"]:
        f = bk["fit"]; inside = f["sb_lo"] <= 1.0 <= f["sb_hi"]
        if inside:
            if R["N_above"] < LN["NMIN"]: w = "NO POWER"
            elif jl == "FITS" and fb_below <= 0.20: w = "SWITCH AT THE JOINT'S SPEED"
            elif jl in ("UNDER", "OVER"): w = f"JOINT {jl}-PREDICTS ABOVE THE BOUNDARY"
            else: w = "LAW FAILS BELOW"
        else: w = "SWITCH AT ANOTHER SPEED"
    else:
        if R["N_below"] >= LN["NMIN"] and R["N_above"] >= LN["NMIN"] and R["dfrac_at1"]["hi"] < 0.10: w = "NO SWITCH"
        elif jl in ("UNDER", "OVER"): w = f"JOINT {jl}-PREDICTS ABOVE THE BOUNDARY"
        else: w = "NO POWER"
    R["raw_word"] = w; R["break_real"] = bool(bk["real"]); R["df_lo"] = float(bk["df_lo"])
    return R

# ------------------------------------------------------------------ inputs
P(f"RGE2{' (MUTATE: the old column logM_law_* read as the band)' if MUT else ''}: row 40, G7 on LNJ1's band (law S at 10^0.25 x M_star).")
E = RL.import_euc1(); RL.install(E)
NS = RL.xj1(); G_l, Msun_l, A0_l = NS["S"]["G"], NS["S"]["Msun"], NS["S"]["A0"]
RL.CFG["fast_ids"] = RL.membership()
TB = RL.tables(log=lambda *x: None, cache=os.path.join(HERE, "rge2_tables.npz")); RL.CFG["tables"] = TB
P(f"RGE1's tables ready [{time.time() - T0:.0f} s]; layout a0 {A0_l}")
rows = list(csv.DictReader(open(RL.MEMB_CSV, newline="")))
DATA = os.path.join(REPO, "_external_data", "euclid_dr1_eclipse"); cat, _ = E.load(DATA); E.OUT.clear(); by = {r["id"]: r for r in cat}
smp = [dict(by[r["unique_identifier"]]) for r in rows]
z = np.array([float(r["z_l"]) for r in rows]); lmc = np.array([float(r["log_Mstar_common"]) for r in rows])
obs = np.array([float(r["logM_obs_inf"]) for r in rows]); th = np.array([float(r["theta_E_arcsec"]) for r in rows])
LJ = json.load(open(LNJ1_JSON))
P(f"sample: {len(rows)} lenses (EUC20's LNJ1 rerun file, file order)")
KA = {}; ok_all = {}

for nm, sk, lk, ak in (("canonical", "s_model_can", "logM_law_can", "above_band_can"), ("alt", "s_model_alt", "logM_law_alt", "above_band_alt")):
    s = np.array([float(r[sk]) for r in rows]); ab = np.array([int(r[ak]) for r in rows], bool); lawcol = np.array([float(r[lk]) for r in rows])
    slow, fast = s < 1.0, s >= 1.0
    fb = lambda a, m: float(a[m].mean()) if m.any() else float("nan")
    out = dict(N_slow=int(slow.sum()), N_fast=int(fast.sum())); K = {}
    P(f"\n[{nm}] a0 (LNJ1) {A0L[nm]:.4e}; slow / fast {slow.sum()} / {fast.sum()}")
    # ---- the band through EUC1's engine (law mode)
    eng, zz, RE, Re, n, lm = E.build(smp, z=z, lm=lmc); SAVE = dict(E.FOOT); E.FOOT[nm] = A0L[nm]
    RL.CFG.update(mode="law", shift=0.0, fast=False)
    Mlaw = eng.M2D(BAND, A0L[nm], "S"); band = np.log10(Mlaw / E.MSUN)
    # KA1
    k1 = int(np.sum((obs > band) == ab)); K["KA1"] = dict(reproduced=k1, of=len(rows), ok=(k1 == len(rows)))
    P(f"  KA1 band reproduces above_band flags: {k1} / {len(rows)} -> {'PASS' if K['KA1']['ok'] else 'FAIL'}")
    # KA2: RGE1's frozen G7 code (wrong column), copied
    REl = th * E.ARCSEC * E.EUCLID.DA(z); tw = {}
    for md, sh in MODES:
        lMb = lmc + math.log10(1.78) + sh; Mb = 10.0 ** lMb * Msun_l; rM = np.sqrt(G_l * Mb / A0_l[nm]); u = REl / rM
        dM = Mb * RL.interp3(TB[nm]["Q"], lMb, z, np.log10(u)) * u * u * RL.SIGN[0] / Msun_l
        new = np.where(slow, np.log10(10.0 ** lawcol + dM), lawcol); abn = obs > new
        tw[md] = dict(flips=int((abn != ab).sum()), move=(fb(abn, fast) - fb(abn, slow)) - (fb(ab, fast) - fb(ab, slow)))
    kdef = bool(np.all(ab == (obs > lawcol))); twM = max(abs(tw[m]["move"]) for m in tw)
    twword = "BOUND: CANNOT CHANGE THE READING" if (all(tw[m]["flips"] == 0 for m in tw) or twM <= 0.02) and kdef else "BOUND: COULD CHANGE THE READING"
    exp = {"canonical": ((1271, 1290, 1254), 0.0383), "alt": ((1124, 1138, 1100), 0.0949)}[nm]
    k2 = (not kdef) and tuple(tw[m]["flips"] for m, _ in MODES) == exp[0] and abs(twM - exp[1]) <= 5e-5 and twword.endswith("COULD CHANGE THE READING")
    K["KA2"] = dict(column_check_ok=kdef, flips=[tw[m]["flips"] for m, _ in MODES], max_move=twM, word=twword, ok=bool(k2))
    P(f"  KA2 wrong twin (old column): column check {'ok' if kdef else 'FAILS'}; flips {K['KA2']['flips']}; max |move| {twM:.4f}; {twword} -> {'PASS' if k2 else 'FAIL'}")
    # KA3: LNJ1 replica on the committed flags
    main = LJ["foot"][nm]["configs"]["primary"]["main"]; jl_ci = main["resid"]["above"]
    R0 = raw_word(s, ab, jl_ci)
    dev = max(abs(R0["dfrac_at1"][k] - main["dfrac_at1"][k]) for k in ("d", "lo", "hi"))
    dev = max(dev, max(abs(R0["frac_above_band"][sd][k] - main["frac_above_band"][sd][k]) for sd in ("below", "above") for k in ("f", "lo", "hi")))
    k3 = dev <= 1e-12 and R0["break_real"] == bool(main["break"]["real"]) and R0["raw_word"] == main["raw_word"] == "NO SWITCH"
    K["KA3"] = dict(max_dev=dev, break_real=R0["break_real"], raw_word=R0["raw_word"], ok=bool(k3))
    P(f"  KA3 LNJ1 replica: max dev {dev:.1e}; break real {R0['break_real']}; raw word {R0['raw_word']} (committed {main['raw_word']}) -> {'PASS' if k3 else 'FAIL'}")
    # KA4: null (layout term x 0 through the adopted path)
    sg = RL.SIGN[0]; RL.SIGN[0] = 0.0; RL.CFG.update(mode="adopted", shift=0.0, fast=False)
    b0 = np.log10(eng.M2D(BAND, A0L[nm], "S") / E.MSUN); RL.SIGN[0] = sg
    ab0 = np.where(slow, obs > b0, ab); mv0 = (fb(ab0, fast) - fb(ab0, slow)) - (fb(ab, fast) - fb(ab, slow))
    k4 = int((ab0 != ab).sum()) == 0 and mv0 == 0.0 and float(np.max(np.abs(b0 - band))) == 0.0
    K["KA4"] = dict(flips=int((ab0 != ab).sum()), move=mv0, max_band_dev=float(np.max(np.abs(b0 - band))), ok=bool(k4))
    P(f"  KA4 null: flips {K['KA4']['flips']}, move {mv0}, band dev {K['KA4']['max_band_dev']} -> {'PASS' if k4 else 'FAIL'}")
    # ---- primary route: adopted / Mm / Mp on the band
    bands = {}
    for md, sh in MODES:
        RL.CFG.update(mode="adopted", shift=sh, fast=False)
        bn = np.log10(eng.M2D(BAND, A0L[nm], "S") / E.MSUN)
        if MUT: bn = np.where(slow, np.log10(10.0 ** lawcol + (10.0 ** bn - 10.0 ** band)), lawcol)   # the old column restored
        bands[md] = bn
        abn = np.where(slow, obs > bn, ab)
        mv = (fb(abn, fast) - fb(abn, slow)) - (fb(ab, fast) - fb(ab, slow))
        out[md] = dict(flips=int((abn != ab).sum()), up=int((abn & ~ab).sum()), down=int((~abn & ab).sum()),
                       f_below=(fb(ab, slow), fb(abn, slow)), f_above=(fb(ab, fast), fb(abn, fast)), move=mv,
                       d_band_median=float(np.median((bn - band)[slow])), d_band_max=float(np.max((bn - band)[slow])), flags=abn)
        P(f"  G7 {md}: class changes {out[md]['flips']} (into the band's excess {out[md]['up']}, out {out[md]['down']}); f below v* {out[md]['f_below'][0]:.4f} -> {out[md]['f_below'][1]:.4f}; "
          f"above v* {out[md]['f_above'][0]:.4f} -> {out[md]['f_above'][1]:.4f}; move {mv:+.5f}; band median {out[md]['d_band_median']:+.4f}, max {out[md]['d_band_max']:+.4f} dex")
    # KA5: direct projector hand check on 12 slow lenses (every 500th slow lens), adopted mode
    idx = np.where(slow)[0][::500][:12]; dv = []; si = []
    RL.CFG.update(mode="adopted", shift=0.0, fast=False); Mad = eng.M2D(BAND, A0L[nm], "S")
    for i in idx:
        lM = lmc[i] + 0.25; Mb = 10.0 ** lM * Msun_l; L = RL.layout(nm, lM, float(z[i])); u = RE[i] / L["rM"]
        d = Mb * RL.projector(L["D"], u, 1.0e6 * E.KPC / L["rM"], n=6000)
        dv.append(abs((Mad[i] - Mlaw[i]) - d) / Mlaw[i]); si.append(abs(eng.M[i] / (10.0 ** lmc[i] * 1.98847e30) - 1.0))
    k5 = max(dv) <= 1e-4 and max(si) <= 1e-9
    K["KA5"] = dict(n=len(idx), max_dev_of_law_mass=float(max(dv)), max_si_dev=float(max(si)), ok=bool(k5))
    P(f"  KA5 direct projector on {len(idx)} slow lenses: max |table - direct| / law band mass {max(dv):.2e}; SI stars {max(si):.1e} -> {'PASS' if k5 else 'FAIL'}")
    # ---- reported: fast lenses on RGE1's fast branch (no word)
    RL.CFG.update(mode="adopted", shift=0.0, fast=True); bf = np.log10(eng.M2D(BAND, A0L[nm], "S") / E.MSUN)
    abf = np.where(fast, obs > bf, out["adopted"]["flags"])
    out["reported_fast_branch"] = dict(f_above=fb(abf, fast), f_above_committed=fb(ab, fast), fast_band_median_shift=float(np.median((bf - band)[fast])) if fast.any() else float("nan"))
    P(f"  reported (no word): fast lenses on RGE1's fast branch: band median {out['reported_fast_branch']['fast_band_median_shift']:+.4f} dex; f above v* {fb(ab, fast):.4f} -> {fb(abf, fast):.4f}")
    E.FOOT.clear(); E.FOOT.update(SAVE); RL.CFG.update(mode="law", shift=0.0, fast=True)
    # ---- G7 word
    kas = all(K[k]["ok"] for k in ("KA1", "KA2", "KA4", "KA5")) and (MUT or True)
    M = max(abs(out[m]["move"]) for m, _ in MODES); nofl = all(out[m]["flips"] == 0 for m, _ in MODES)
    if not kas: g7 = "NOT EVALUABLE"
    elif nofl or M <= 0.02: g7 = "BOUND: CANNOT CHANGE THE READING"
    else: g7 = "BOUND: COULD CHANGE THE READING"
    out["G7"] = dict(max_abs_move=M, signed_moves={m: out[m]["move"] for m, _ in MODES}, word=g7)
    P(f"  G7 [{nm}]: {g7} (max |move| {M:.5f} against 0.02)")
    # ---- G7b
    gb = {}
    for md, _ in MODES:
        R = raw_word(s, out[md]["flags"], jl_ci)
        gb[md] = dict(raw_word=R["raw_word"], dfrac_at1=R["dfrac_at1"], break_real=R["break_real"], df_lo=R["df_lo"], N_above=R["N_above"], N_below=R["N_below"],
                      f_below=R["frac_above_band"]["below"], f_above=R["frac_above_band"]["above"])
        P(f"  G7b {md}: N above / below {R['N_above']} / {R['N_below']}; dfrac_at1 {R['dfrac_at1']['d']:+.4f} [{R['dfrac_at1']['lo']:+.4f}, {R['dfrac_at1']['hi']:+.4f}]; "
          f"break real {R['break_real']} (df_lo {R['df_lo']:.3f}); raw word {R['raw_word']}")
    if not K["KA3"]["ok"] or not K["KA1"]["ok"]: g7b = "NOT EVALUABLE"
    else:
        g7b = "READING UNCHANGED" if gb["adopted"]["raw_word"] == main["raw_word"] else "READING CHANGED"
        g7b += ", ROBUST" if all(gb[m]["raw_word"] == gb["adopted"]["raw_word"] for m in ("Mm", "Mp")) else ", FRAGILE"
    gb["label"] = g7b; out["G7b"] = gb
    P(f"  G7b [{nm}]: {gb['adopted']['raw_word']}, {g7b}")
    # ---- row 40
    if g7b.startswith("READING CHANGED"): row = "ROW READING CHANGED UNDER THE ADOPTED RULE"
    elif g7 == "BOUND: CANNOT CHANGE THE READING": row = "ROW READING UNCHANGED UNDER THE ADOPTED RULE"
    else: row = "ROW READING OPEN"
    frag = g7b.endswith("FRAGILE") or True     # LNJ1's committed word (EUC20) is NO SWITCH, FRAGILE on both footings: inherited
    if row != "ROW READING OPEN" and frag: row += ", FRAGILE (inherited from LNJ1's committed word)" + (" and G7b" if g7b.endswith("FRAGILE") else "")
    out["row40"] = row; P(f"  ROW 40 [{nm}]: {row}")
    for md, _ in MODES: out[md].pop("flags")
    out["known_answers"] = K; RES[nm] = out; ok_all[nm] = all(K[k]["ok"] for k in K)

RES["wall_s"] = time.time() - T0
P(f"\nKnown answers all pass: canonical {ok_all['canonical']}, alt {ok_all['alt']}. Compute: wall {RES['wall_s']:.0f} s, one process.")
P("Adopts nothing, relabels nothing, changes no scorecard word. kappa = 1/2 and 5.41 FITTED.")
json.dump(RES, open(os.path.join(HERE, f"rge2_run{TAG}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else str(o)))
open(os.path.join(HERE, f"rge2_run{TAG}.out"), "w").write("\n".join(OUT) + "\n")
bad = (not all(ok_all.values())) or any(RES[f]["G7"]["word"] != "BOUND: CANNOT CHANGE THE READING" for f in ("canonical", "alt"))
sys.exit(1 if bad else 0)

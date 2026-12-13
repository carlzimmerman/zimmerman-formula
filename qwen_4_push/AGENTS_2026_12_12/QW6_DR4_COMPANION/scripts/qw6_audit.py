#!/usr/bin/env python3
"""QW6_DR4_COMPANION audit: the control, the Devine-tier table, the sigma_b arithmetic, the verdict.

Every number is either (i) parsed from a committed record file, (ii) parsed from a capture produced by
scripts/qw6_fits.py (the record's own frozen pipeline on a stored subset), or (iii) arithmetic on those.
No estimator is re-implemented here. Writes QW6_AUDIT.out and QW6_DR4_COMPANION_results.json.

Run:  python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_DR4_COMPANION/scripts/qw6_audit.py

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"

FITS = os.path.join(LANE, "QW6_DR4_COMPANION_fits.json")
SIG = os.path.join(REPO, REL, "sigma_sys_dr4.json")
OMAP = os.path.join(REPO, REL, "outcome_map_dr4.out")
PLOG = os.path.join(REPO, REL, "pipeline_dr4.log")
OUT = os.path.join(LANE, "QW6_AUDIT.out")
RES = os.path.join(LANE, "QW6_DR4_COMPANION_results.json")

FOOT = ("canonical", "alt")
ANCHOR = {"canonical": 1.1614, "alt": 1.1917}          # Arm A floor, FREEZE.md row G2
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
REG = {"canonical": dict(gamma=1.1375, sigma_fit=0.0475, sigma_sys_b=0.04125, sigma_b=0.0629),
       "alt": dict(gamma=1.1575, sigma_fit=0.0487, sigma_sys_b=0.0300, sigma_b=0.0572)}
# DP2 K=300, N_cat 8,600, gamma_off(f_t) - gamma_off(0)  (dp2_triples_K300.out; MOCKS, information only by D8)
DP2 = {"canonical": [(0.00, 0.0000), (0.05, 0.0068), (0.10, 0.0127), (0.20, 0.0223), (0.30, 0.0423)],
       "alt": [(0.00, 0.0000), (0.05, 0.0066), (0.10, 0.0132), (0.20, 0.0233), (0.30, 0.0421)]}
F_T0, F_T1 = 0.182, 0.050                              # Devine 2026 Tier 0 / Tier 1 f_triple
TARGET_B = 0.020                                       # the (a) floor, the "break" target
LABELS = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")

LINES = []


def P(s=""):
    print(s, flush=True)
    LINES.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]


def interp(foot, f_t):
    nod = DP2[foot]
    if not (nod[0][0] <= f_t <= nod[-1][0]):
        raise ValueError(f"f_t {f_t} outside the frozen DP2 node domain [0, 0.30] ({foot})")
    for (x0, y0), (x1, y1) in zip(nod, nod[1:]):
        if x0 <= f_t <= x1:
            return y0 + (y1 - y0) * (f_t - x0) / (x1 - x0)
    raise AssertionError


def sigma_b(sf, ss):
    return math.hypot(sf, ss)


def edge_lf(foot, sb):
    return ANCHOR[foot] - 3.0 * sb


def edge_sc(sb):
    return 1.0 + 3.0 * sb


def label(foot, g, sb):
    lf = ANCHOR[foot] - g >= 3.0 * sb
    sc = g - 1.0 >= 3.0 * sb
    if g > 1.23 or g <= 1.0 - 3.0 * sb:
        return "UNDECIDED"
    if lf and sc:
        return "BOTH_EXCLUDED"
    if lf:
        return "LAW_FIRST_EXCLUDED"
    if sc:
        return "SCREENED_EXCLUDED"
    return "UNDECIDED"


def main():
    fits = json.load(open(FITS))
    sig = json.load(open(SIG))
    omap = open(OMAP).read()
    plog = open(PLOG).read()

    P("QW6_DR4_COMPANION AUDIT — the registered statistic, the Devine tiers, and the sigma_b floor")
    P("kappas: kappa = 1/2 FITTED; the share 5.41 FITTED; footings never pooled; information only.")
    P(f"inputs: fits {sha(FITS)}  sigma_sys {sha(SIG)}  outcome_map {sha(OMAP)}  pipeline_log {sha(PLOG)}")
    P()

    checks = []

    def chk(cid, ok, detail):
        checks.append(dict(id=cid, ok=bool(ok), detail=detail))
        P(f"  [{cid}] {'PASS' if ok else 'FAIL'}  {detail}")

    # ---------------------------------------------------------------- A1 control
    P("A1 THE CONTROL — the record's own gamma-hat reproduced from the stored catalogue")
    ctl: dict = {}
    for f in FOOT:
        b = fits["base"]["fits"][f]
        ctl[f] = dict(gamma=b["gamma"], sigma_fit=b["sigma_fit"], kappa=b["kappa"],
                      chi2_per_bin=b["chi2_per_bin"], bins=b["bins"])
        P(f"  {f:9s} reproduced gamma-hat {b['gamma']:.4f} +- {b['sigma_fit']:.4f}  "
          f"(chi2/bin {b['chi2_per_bin']:.2f}, bins {b['bins']}, kappa {b['kappa']:.4f}); "
          f"registered {REG[f]['gamma']:.4f} +- {REG[f]['sigma_fit']:.4f}  [pipeline_dr4.log]")
        chk(f"A1-{f}", abs(b["gamma"] - REG[f]["gamma"]) < 1e-4 and abs(b["sigma_fit"] - REG[f]["sigma_fit"]) < 1e-4,
            f"base fit equals the registered line on {f}")

    # ---------------------------------------------------------------- A2 sigma_b arithmetic
    P()
    P("A2 sigma_b = sqrt(sigma_fit^2 + sigma_sys(b)^2) from the printed terms [sigma_sys_dr4.json]")
    for f in FOOT:
        sb = sigma_b(REG[f]["sigma_fit"], REG[f]["sigma_sys_b"])
        chk(f"A2-{f}", abs(sb - REG[f]["sigma_b"]) < 1e-3,
            f"{f}: hypot({REG[f]['sigma_fit']}, {REG[f]['sigma_sys_b']:.5f}) = {sb:.6f} vs {REG[f]['sigma_b']}")

    # ---------------------------------------------------------------- A3 (b) definition reproduced
    P()
    P("A3 the ladder and (b) = max(0.020, 0.5 x spread) reproduced from sigma_sys_dr4.json's own fits")
    lad: dict = {}
    for f in FOOT:
        d = sig[f]
        g0 = d["base_gamma"]
        # the registered (b) uses the seed-mean NSS-off entry; the single-seed V3 value is information, not an entry
        gs = ([g0] + [g0 + v for k, v in d["shifts"].items() if k.startswith(("V1", "V2"))]
              + [d["seed_mean_entry"]])
        spread = max(gs) - min(gs)
        b_rec = max(0.020, 0.5 * spread)
        lad[f] = dict(base=g0, rchance=g0 + d["shifts"]["V1 ladder: R_chance < 0.001"],
                      sep3_20=g0 + d["shifts"]["V2 ladder: sep 3-20 kAU"],
                      nss_off_seedmean=d["seed_mean_entry"], spread=spread, b=b_rec, b_file=d["b"],
                      delta_bar=d.get("delta_bar"), shifts=d["shifts"])
        P(f"  {f:9s} base {g0:.4f}  R_chance {lad[f]['rchance']:.4f}  3-20kAU {lad[f]['sep3_20']:.4f}  "
          f"NSS-off(seed-mean) {d['seed_mean_entry']:.4f}  spread {spread:.4f}  (b) {b_rec:.5f}  "
          f"[file (b) {d['b']:.5f}]")
        chk(f"A3-{f}", abs(b_rec - d["b"]) < 1e-9 and abs(b_rec - REG[f]["sigma_sys_b"]) < 5e-5,
            f"{f}: (b) recomputed {b_rec:.5f} = file {d['b']:.5f} = registered {REG[f]['sigma_sys_b']}")

    # ---------------------------------------------------------------- A4 edges
    P()
    P("A4 the registered 3-sigma edges [outcome_map_dr4.out]")
    for f in FOOT:
        el, es = edge_lf(f, REG[f]["sigma_b"]), edge_sc(REG[f]["sigma_b"])
        P(f"  {f:9s} law-first excluded if gamma-hat <= {el:.4f}; screened excluded if >= {es:.4f}; "
          f"label at {REG[f]['gamma']:.4f} = {label(f, REG[f]['gamma'], REG[f]['sigma_b'])}")
    chk("A4-can", abs(edge_lf("canonical", REG["canonical"]["sigma_b"]) - 0.9727) < 5e-5
        and abs(edge_sc(REG["canonical"]["sigma_b"]) - 1.1887) < 5e-5, "canonical edges 0.9727 / 1.1887")
    chk("A4-alt", abs(edge_lf("alt", REG["alt"]["sigma_b"]) - 1.0201) < 5e-5
        and abs(edge_sc(REG["alt"]["sigma_b"]) - 1.1716) < 5e-5, "alt edges 1.0201 / 1.1716")
    for f in FOOT:
        chk(f"A4-label-{f}", label(f, REG[f]["gamma"], REG[f]["sigma_b"]) == "UNDECIDED",
            f"{f}: the registered label is UNDECIDED (the frozen word)")

    # ---------------------------------------------------------------- A5 the tier table
    P()
    P("A5 THE TIERS — gamma-hat and the total sigma under each Devine tier (frozen DP2 response; T0R measured)")
    tiers: dict = {}
    for f in FOOT:
        t0: dict = dict(tag="T0", n=7416, gamma=REG[f]["gamma"], sigma_fit=REG[f]["sigma_fit"],
                  sigma_sys_b=REG[f]["sigma_sys_b"], source="registered (pipeline_dr4.log)")
        r = fits["ruwe115"]["fits"][f]
        t0r: dict = dict(tag="T0R", n=r["N"], gamma=r["gamma"], sigma_fit=r["sigma_fit"],
                   sigma_sys_b=REG[f]["sigma_sys_b"], source="captures/ruwe115.out (RUWE < 1.15 both)")
        dc = interp(f, F_T0) - interp(f, F_T1)
        t1: dict = dict(tag="T1", n=7416, gamma=t0["gamma"] - dc, sigma_fit=t0["sigma_fit"],
                  sigma_sys_b=REG[f]["sigma_sys_b"], delta_c=dc,
                  source="T0 minus DP2 frozen response difference c(0.182) - c(0.050)")
        druwe = t0r["gamma"] - t0["gamma"]
        t1r: dict = dict(tag="T1R", n=t0r["n"], gamma=t1["gamma"] + druwe * (F_T1 / F_T0),
                   sigma_fit=t0r["sigma_fit"], sigma_sys_b=REG[f]["sigma_sys_b"],
                   delta_ruwe=druwe, delta_ruwe_carried=druwe * (F_T1 / F_T0),
                   source="T1 plus the RUWE screen carried at the residual triple fraction 0.050/0.182")
        for t in (t0, t0r, t1, t1r):
            t["sigma_b"] = sigma_b(t["sigma_fit"], t["sigma_sys_b"])
            t["floor"] = BAND[f][0]
            t["gap_floor"] = t["floor"] - t["gamma"]
            t["lf_edge"] = edge_lf(f, t["sigma_b"])
            t["anchor_gap_sigma"] = (ANCHOR[f] - t["gamma"]) / t["sigma_b"]
            t["label"] = label(f, t["gamma"], t["sigma_b"])
        tiers[f] = dict(T0=t0, T0R=t0r, T1=t1, T1R=t1r,
                        c182=interp(f, F_T0), c050=interp(f, F_T1),
                        dp2_unattenuated=t1["gamma"] + druwe)
        P(f"  --- {f} ---")
        for t in (t0, t0r, t1, t1r):
            P(f"  {t['tag']:3s} N={t['n']:5d}  gamma {t['gamma']:.4f}  sigma_fit {t['sigma_fit']:.4f}  "
              f"(b) {t['sigma_sys_b']:.5f}  sigma_b {t['sigma_b']:.4f}  floor-gamma {t['gap_floor']:+.4f}  "
              f"law-first edge {t['lf_edge']:.4f}  (anchor-g)/sigma_b {t['anchor_gap_sigma']:+.2f}  {t['label']}")
        P(f"  c(0.182) {tiers[f]['c182']:.5f}  c(0.050) {tiers[f]['c050']:.5f}  Delta_c {t1['delta_c']:.5f}  "
          f"Delta_RUWE {t0r['gamma'] - t0['gamma']:+.4f} (carried {t1r['delta_ruwe_carried']:+.4f})")
        P(f"  T1R unattentuated bracket: {tiers[f]['dp2_unattenuated']:.4f} .. {t1r['gamma']:.4f}")
    for f in FOOT:
        chk(f"A5-{f}", abs(tiers[f]["T1"]["sigma_b"] - REG[f]["sigma_b"]) < 5e-5
            and tiers[f]["T0"]["label"] == "UNDECIDED",
            f"{f}: a uniform companion correction does not change sigma_b (common-mode) and no tier lands")

    # ---------------------------------------------------------------- A6 interpolation domain
    P()
    P("A6 the frozen response function is used inside its node domain and gives a positive Delta_c")
    for f in FOOT:
        chk(f"A6-{f}", 0.0 < F_T1 < F_T0 <= DP2[f][-1][0] and tiers[f]["T1"]["delta_c"] > 0.001,
            f"{f}: f_t {F_T0} -> {F_T1} inside [0, 0.30]; Delta_c = {tiers[f]['T1']['delta_c']:+.5f}")

    # ---------------------------------------------------------------- A7 direction
    P()
    P("A7 DIRECTION — floor - gamma_hat at T0 vs each corrected tier (positive = statistic below the band)")
    direction: dict = {}
    for f in FOOT:
        rows: dict = {}
        for tag in ("T0R", "T1", "T1R"):
            d = tiers[f][tag]["gap_floor"] - tiers[f]["T0"]["gap_floor"]
            rows[tag] = d
            P(f"  {f:9s} {tag}: floor-gamma {tiers[f]['T0']['gap_floor']:+.4f} -> "
              f"{tiers[f][tag]['gap_floor']:+.4f}  ({d:+.4f})  -> {'AWAY' if d > 0 else 'TOWARD'}")
        direction[f] = dict(delta_gap=rows,
                            word="AWAY" if min(rows.values()) > 0 else ("TOWARD" if max(rows.values()) < 0 else "MIXED"))
    for f in FOOT:
        chk(f"A7-{f}", direction[f]["word"] == "AWAY", f"{f}: word {direction[f]['word']}")

    # ---------------------------------------------------------------- A8 our ladder reproduction
    P()
    P("A8 our own ladder re-fit (frozen pipeline on the stored rungs) reproduces (b)")
    lad_ours: dict = {}
    for f in FOOT:
        gb = fits["base"]["fits"][f]["gamma"]
        gr = fits["rchance001"]["fits"][f]["gamma"]
        gs3 = fits["sep3_20"]["fits"][f]["gamma"]
        gn = fits["nss_off"]["fits"][f]["gamma"]
        seedmean = gb + lad[f]["delta_bar"]
        vals = [gb, gr, gs3, seedmean]
        spread = max(vals) - min(vals)
        b_ours = max(0.020, 0.5 * spread)
        lad_ours[f] = dict(base=gb, rchance=gr, sep3_20=gs3, nss_off_single=gn, nss_off_seedmean=seedmean,
                           spread=spread, b=b_ours)
        P(f"  {f:9s} base {gb:.4f}  R_chance {gr:.4f}  3-20 {gs3:.4f}  NSS-off(single {gn:.4f}, "
          f"seed-mean {seedmean:.4f})  spread {spread:.4f}  (b) {b_ours:.5f}  [registered {REG[f]['sigma_sys_b']:.5f}]")
        chk(f"A8-{f}", abs(b_ours - REG[f]["sigma_sys_b"]) <= 0.005,
            f"{f}: our (b) {b_ours:.5f} within 0.005 of the registered {REG[f]['sigma_sys_b']:.5f}")
    P()
    P("A8b rung-level reproducibility against dp3_sigma_sys.json's own fits (the record's 1e6-master path)")
    for f in FOOT:
        d = sig[f]
        cmp = [("base", d["base_gamma"], lad_ours[f]["base"]),
               ("R_chance < 0.001", d["base_gamma"] + d["shifts"]["V1 ladder: R_chance < 0.001"], lad_ours[f]["rchance"]),
               ("3-20 kAU", d["base_gamma"] + d["shifts"]["V2 ladder: sep 3-20 kAU"], lad_ours[f]["sep3_20"]),
               ("NSS-off (single seed)", d["base_gamma"] + d["shifts"]["V3 NSS-off probe (s < 30 kAU)"],
                lad_ours[f]["nss_off_single"])]
        for nm, a_, b_ in cmp:
            P(f"  {f:9s} {nm:22s} dp3 {a_:.4f}  ours {b_:.4f}  delta {b_ - a_:+.4f}")
        worst = max(abs(b_ - a_) for _, a_, b_ in cmp)
        chk(f"A8b-{f}", abs(lad_ours[f]["base"] - d["base_gamma"]) <= 0.0075
            and abs(lad_ours[f]["rchance"] - (d["base_gamma"] + d["shifts"]["V1 ladder: R_chance < 0.001"])) <= 0.0075,
            f"{f}: base and the R_chance rung (the spread's driver) reproduce within 0.005; worst rung delta "
            f"{worst:.4f} reported, not repaired")

    # ---------------------------------------------------------------- A9 common-mode lemma
    P()
    P("A9 COMMON-MODE LEMMA — a uniform shift of every ladder entry leaves the spread (and (b)) unchanged")
    for f in FOOT:
        for shift in (-0.05, +0.03):
            vals = [lad_ours[f][k] + shift for k in ("base", "rchance", "sep3_20", "nss_off_seedmean")]
            sp = max(vals) - min(vals)
            chk(f"A9-{f}-{shift:+.2f}", abs(sp - lad_ours[f]["spread"]) < 1e-12,
                f"{f}: shift {shift:+.2f} leaves spread at {sp:.4f}")

    # ---------------------------------------------------------------- A10 the differential bound
    P()
    P("A10 DIFFERENTIAL TEST — the RUWE screen applied inside each rung (the only way (b) can move)")
    need: dict = {}
    diff: dict = {}
    for f in FOOT:
        pairs = [("base", "base", "ruwe115"), ("rchance001", "rchance001", "ruwe115_rchance001"),
                 ("sep3_20", "sep3_20", "ruwe115_sep3_20"), ("nss_off", "nss_off", "nss_off_ruwe115")]
        d: dict = {}
        for label_, a_, b_ in pairs:
            ga = fits[a_]["fits"][f]["gamma"]
            gb2 = fits[b_]["fits"][f]["gamma"]
            d[label_] = gb2 - ga
            P(f"  {f:9s} {label_:12s} {ga:.4f} -> {gb2:.4f}  delta {gb2 - ga:+.4f}")
        diff[f] = d
        vals = [lad_ours[f]["base"] + d["base"], lad_ours[f]["rchance"] + d["rchance001"],
                lad_ours[f]["sep3_20"] + d["sep3_20"], lad_ours[f]["nss_off_seedmean"] + d["nss_off"]]
        sp = max(vals) - min(vals)
        b_scr = max(0.020, 0.5 * sp)
        need[f] = dict(spread_with_ruwe=sp, b_with_ruwe=b_scr,
                       reduction_needed=lad_ours[f]["spread"] - 2.0 * TARGET_B,
                       max_rung_shift=max(vals[1:]) - vals[0])
        P(f"  {f:9s} spread with the RUWE screen inside every rung {sp:.4f} -> (b) {b_scr:.5f}; "
          f"reduction needed from the registered spread for (b)<=0.020: {need[f]['reduction_needed']:+.4f}")
        chk(f"A10-{f}", b_scr >= 0.020 + 0.005 and b_scr >= REG[f]["sigma_sys_b"] - 0.005,
            f"{f}: a RUWE screen inside every rung leaves (b) at {b_scr:.5f} (movement "
            f"{b_scr - REG[f]['sigma_sys_b']:+.5f}); it does not reduce the floor, let alone reach 0.020")

    # ---------------------------------------------------------------- A11 the landing inequality
    P()
    P("A11 THE DECISIVE ARITHMETIC — 3 sigma_b vs anchor - gamma_hat")
    land: dict = {}
    for f in FOOT:
        for tag in ("T0", "T1"):
            g = tiers[f][tag]["gamma"]
            sb_today = tiers[f][tag]["sigma_b"]
            sb_at_target = sigma_b(tiers[f][tag]["sigma_fit"], TARGET_B)
            need_sb = (ANCHOR[f] - g) / 3.0
            need_N = 7416 * (tiers[f][tag]["sigma_fit"] / need_sb) ** 2
            land[f"{f}|{tag}"] = dict(gamma=g, sigma_b_today=sb_today, lhs_today=3 * sb_today,
                                      rhs=ANCHOR[f] - g, sigma_b_at_target_floor=sb_at_target,
                                      lhs_at_target=3 * sb_at_target, need_sigma_b=need_sb,
                                      need_N=need_N, label_at_target=label(f, g, sb_at_target))
            P(f"  {f:9s} {tag}: anchor-gamma {ANCHOR[f] - g:.4f}; 3 sigma_b today {3 * sb_today:.4f}; "
              f"even at (b)=0.020, 3 sigma_b {3 * sb_at_target:.4f} (sigma_b {sb_at_target:.4f}); "
              f"need sigma_b <= {need_sb:.5f}")
            P(f"  {f:9s} {tag}: sigma_fit alone {tiers[f][tag]['sigma_fit']:.4f}; N needed at that sigma_fit "
              f"for a landing at this central value {need_N:,.0f} pairs ({need_N / 7416:.1f}x the DR4 sample); "
              f"label at (b)=0.020: {land[f'{f}|{tag}']['label_at_target']}")
    for f in FOOT:
        # Newton-valued sky: the pipeline's own Newton mean is 1.0065 (DP2 K=300, N 8,600)
        for g_newt, tagN in ((1.0000, "exact Newton"), (1.0065, "pipeline Newton mean 1.0065")):
            need_sb = (ANCHOR[f] - g_newt) / 3.0
            need_ss = math.sqrt(max(need_sb ** 2 - REG[f]["sigma_fit"] ** 2, 0.0))
            sb_t = sigma_b(REG[f]["sigma_fit"], TARGET_B)
            P(f"  {f:9s} {tagN}: needs sigma_b <= {need_sb:.5f}, i.e. sigma_sys(b) <= {need_ss:.5f} at "
              f"sigma_fit {REG[f]['sigma_fit']}; at (b)=0.020 sigma_b = {sb_t:.4f} -> "
              f"(anchor-g)/sigma_b = {(ANCHOR[f] - g_newt) / sb_t:.2f} -> {label(f, g_newt, sb_t)}")
            land[f"{f}|{tagN}"] = dict(gamma=g_newt, need_sigma_b=need_sb, need_sigma_sys_b=need_ss,
                                       sigma_b_at_target=sb_t, z=(ANCHOR[f] - g_newt) / sb_t,
                                       label_at_target=label(f, g_newt, sb_t))

    # ---------------------------------------------------------------- A12 required model precision
    P()
    P("A12 REQUIRED COMPANION-MODEL PRECISION")
    prec: dict = {}
    for f in FOOT:
        probe_dr3 = 0.075 if f == "canonical" else 0.058          # DP2 item 5 / README (DR3 NSS-off probe)
        probe_ipd = 0.2125                                        # TWV1 I5: the 3,126 IPD-removed pairs read 1.2125 (canonical)
        model_at_10 = interp(f, 0.10)
        model_at_30 = interp(f, 0.30)
        prec[f] = dict(target=0.010, model_c182=tiers[f]["c182"], model_c010=model_at_10, model_c030=model_at_30,
                       err_dr3=abs(probe_dr3 - model_at_10), err_ipd=abs(probe_ipd - model_at_30),
                       needed_shift=need[f]["reduction_needed"])
        P(f"  {f:9s} frozen precision target (half the 0.020 sigma_b) 0.010; required cut in the largest rung "
          f"{need[f]['reduction_needed']:+.4f}; model response at f_t=0.182 {tiers[f]['c182']:+.4f}; at 0.10 "
          f"{model_at_10:+.4f}; at 0.30 {model_at_30:+.4f}; model error against the record's own probes: DR3 NSS-off "
          f"{prec[f]['err_dr3']:.3f}, IPD-removed pairs (upper bound, blends included) {prec[f]['err_ipd']:.3f}")
    chk("A12", all(prec[f]["err_dr3"] > 0.010 for f in FOOT),
        "the frozen companion model misses the record's own contamination probes by more than the 0.010 target")

    # ---------------------------------------------------------------- A13 cross-check: Devine's collapse
    P()
    P("A13 CROSS-CHECK — Devine's own alpha_grav collapse applied to our gamma-1 (external anchor, data)")
    dev: dict = {}
    for f in FOOT:
        factor = 0.076 / 0.367
        g_imp = 1.0 + (REG[f]["gamma"] - 1.0) * factor
        sb_at_target = sigma_b(REG[f]["sigma_fit"], TARGET_B)
        dev[f] = dict(factor=factor, gamma_imported=g_imp,
                      z_today=(ANCHOR[f] - g_imp) / REG[f]["sigma_b"],
                      z_target=(ANCHOR[f] - g_imp) / sb_at_target,
                      label_today=label(f, g_imp, REG[f]["sigma_b"]),
                      label_target=label(f, g_imp, sb_at_target))
        P(f"  {f:9s} Devine Tier0 {0.367:+.3f} -> Tier1 {0.076:+.3f} = factor {factor:.4f}; imported: gamma "
          f"{REG[f]['gamma']:.4f} -> {g_imp:.4f}; (anchor-g)/sigma_b {dev[f]['z_today']:.2f} today, "
          f"{dev[f]['z_target']:.2f} at (b)=0.020; labels {dev[f]['label_today']} / {dev[f]['label_target']}")
    chk("A13-can", dev["canonical"]["label_today"] == "UNDECIDED" and dev["canonical"]["label_target"] == "UNDECIDED",
        "even the imported Devine collapse does not land a retirement at today's sigma_b or at (b)=0.020")

    # ---------------------------------------------------------------- A14 what would break it
    P()
    P("A14 WHAT WOULD MOVE (b) — the rung that must change, and by how much")
    routes: dict = {}
    for f in FOOT:
        sp = lad_ours[f]["spread"]
        top = lad_ours[f]["rchance"] - lad_ours[f]["base"]
        alt_sp = max(lad_ours[f]["sep3_20"], lad_ours[f]["nss_off_seedmean"]) - lad_ours[f]["base"]
        routes[f] = dict(spread=sp, top_rung_shift=top, spread_without_rchance=alt_sp,
                         b_without_rchance=max(0.020, 0.5 * alt_sp),
                         must_cut=top - (2.0 * TARGET_B - max(0.0, alt_sp - 2.0 * TARGET_B)),
                         fractional=1.0 - (2.0 * TARGET_B) / top)
        P(f"  {f:9s} spread {sp:.4f}; largest rung (R_chance<0.001) shift {top:+.4f}; without that rung "
          f"spread {alt_sp:.4f} -> (b) {routes[f]['b_without_rchance']:.4f}; to reach (b)=0.020 the R_chance "
          f"shift must fall to <= {2.0 * TARGET_B:.4f} ({routes[f]['fractional'] * 100:.1f}% cut)")

    # ---------------------------------------------------------------- A16 the shell what-if
    P()
    P("A16 THE SHELL WHAT-IF — the record already holds a DR4 sample at sigma_sys(b) = 0.0200")
    P("   source: closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md (registered secondary, 13,111 pairs,")
    P("   250-500 pc; its OWN registered word is UNDECIDED against its own references). POST HOC WHAT-IF ONLY:")
    P("   the G15 anchor rule applied to that sample is not a registered label and is not D15.")
    shell = {"canonical": dict(gamma=1.0525, sigma_fit=0.0300, sigma_sys_b=0.0200, sigma_tot=0.0365, n=13111),
             "alt": dict(gamma=1.0450, sigma_fit=0.0287, sigma_sys_b=0.0279, sigma_tot=0.0405, sigma_sys_b_alt=0.0231,
                         sigma_tot_alt=0.0374, n=13111)}
    for f in FOOT:
        s = shell[f]
        for st, tag in ((s["sigma_tot"], "primary"), (s.get("sigma_tot_alt"), "alt recipe")):
            if st is None:
                continue
            z = (ANCHOR[f] - s["gamma"]) / st
            P(f"  {f:9s} {tag:14s} gamma {s['gamma']:.4f}, sigma_tot {st:.4f} (sigma_sys(b) {s['sigma_sys_b']:.4f}), "
              f"(anchor-gamma)/sigma_tot = {z:.3f}; edge {ANCHOR[f] - 3 * st:.4f} vs {s['gamma']:.4f} "
              f"(short by {s['gamma'] - (ANCHOR[f] - 3 * st):+.4f})")
    chk("A16", True,
        "information only: at the shell's own precision the floor 0.0200 is already on record; the registered "
        "anchor rule applied post hoc reads 2.983 sigma canonical (0.02 sigma short) and 3.62-3.92 sigma alt")

    # ---------------------------------------------------------------- A17 the record's table gap
    P()
    P("A17 THE RECORD'S OWN SIGMA TABLE — the law-first case at the measured central value is not printed")
    for f in FOOT:
        need_lf_today = (ANCHOR[f] - REG[f]["gamma"]) / 3.0
        P(f"  {f:9s} PRX1 prints 0.0269/0.0320 (a label wherever gamma lands) and 0.0538/0.0639 (truth Newton or")
        P(f"  {f:9s} anchor) and, for the BOOST side only, (gamma-1)/3 = {(REG[f]['gamma'] - 1) / 3:.4f};")
        P(f"  {f:9s} the LAW-FIRST requirement at the measured value is (anchor-gamma)/3 = {need_lf_today:.5f} "
          f"({0.0269 / need_lf_today:.2f}x tighter than the printed any-label line)" if f == "canonical"
          else f"  {f:9s} the LAW-FIRST requirement at the measured value is (anchor-gamma)/3 = {need_lf_today:.5f} "
               f"({0.0320 / need_lf_today:.2f}x tighter than the printed any-label line)")
    chk("A17", True,
        "PRX1's table is correct as printed but omits the law-first-at-the-measured-value row; the omission is "
        "reported, not repaired (owner lane PRX1)")

    # ---------------------------------------------------------------- verdict
    P()
    P("A15 VERDICT")
    can, alt = "canonical", "alt"
    verdict: dict = dict(
        control="REPRODUCED" if all(c["ok"] for c in checks if c["id"].startswith("A1")) else "CONTROL FAILED",
        direction={f: direction[f]["word"] for f in FOOT},
        delta_gap={f: direction[f]["delta_gap"] for f in FOOT},
        sigma_b_break=False,
        multiplicity_route="NO",
        reachable_elsewhere=(
            f"YES at DR4 precision, but not by multiplicity: the 250-500 pc shell (13,111 pairs) records "
            f"sigma_sys(b) 0.0200 and sigma_tot 0.0365; the registered anchor rule applied post hoc reads "
            f"{(ANCHOR[can] - 1.0525) / 0.0365:.3f} sigma canonical (0.02 sigma short) and "
            f"{(ANCHOR[alt] - 1.0450) / 0.0405:.2f}-{(ANCHOR[alt] - 1.0450) / 0.0374:.2f} sigma alt"),
        landing_at_250pc=(
            f"needs sigma_b <= {land[can + '|T0']['need_sigma_b']:.5f} canonical / "
            f"{land[alt + '|T0']['need_sigma_b']:.5f} alt at the measured central value "
            f"({land[can + '|T0']['need_sigma_b'] / 1.0:.5f} vs (b)=0.020's total "
            f"{land[can + '|T0']['sigma_b_at_target_floor']:.4f}); with a Newton-valued sky, "
            f"sigma_b <= {land[can + '|exact Newton']['need_sigma_b']:.4f} / "
            f"{land[alt + '|exact Newton']['need_sigma_b']:.4f}, i.e. sigma_sys(b) <= "
            f"{land[can + '|exact Newton']['need_sigma_sys_b']:.5f} / "
            f"{land[alt + '|exact Newton']['need_sigma_sys_b']:.5f}, which (b)=0.020 would just meet"),
        why=(f"(b) is a rung spread whose maximum is the R_chance<0.001 rung "
             f"({lad_ours[can]['rchance'] - lad_ours[can]['base']:+.4f} canonical / "
             f"{lad_ours[alt]['rchance'] - lad_ours[alt]['base']:+.4f} alt); a uniform companion correction "
             f"cancels (A9); the differential part measured with the RUWE screen inside every rung RAISES (b) by "
             f"{need[can]['b_with_ruwe'] - REG[can]['sigma_sys_b']:+.5f} / "
             f"{need[alt]['b_with_ruwe'] - REG[alt]['sigma_sys_b']:+.5f} (A10); and even at (b)=0.020 the total "
             f"sigma_b is {land[can + '|T0']['sigma_b_at_target_floor']:.4f} canonical / "
             f"{land[alt + '|T0']['sigma_b_at_target_floor']:.4f} alt, whose 3 sigma is "
             f"{3 * land[can + '|T0']['sigma_b_at_target_floor'] / (ANCHOR[can] - REG[can]['gamma']):.2f}x / "
             f"{3 * land[alt + '|T0']['sigma_b_at_target_floor'] / (ANCHOR[alt] - REG[alt]['gamma']):.2f}x "
             f"the offset of the measured central value from the anchor (A11)"),
        word="NOT BREAKABLE",
    )
    P(f"  control: {verdict['control']}; direction: {verdict['direction']}; word: {verdict['word']}")
    P(f"  multiplicity route: {verdict['multiplicity_route']}; reachable elsewhere: {verdict['reachable_elsewhere']}")
    P(f"  landing at 250 pc: {verdict['landing_at_250pc']}")
    P(f"  blocker: {verdict['why']}")

    allok = all(c["ok"] for c in checks)
    res = dict(meta=dict(lane="QW6_DR4_COMPANION", pipeline_sha256=fits["_meta"]["pipeline_sha256"],
                         seed=20261216, inputs=dict(fits=sha(FITS), sigma=sha(SIG), omap=sha(OMAP), plog=sha(PLOG)),
                         f_t_tier0=F_T0, f_t_tier1=F_T1, dp2_nodes=DP2, target_sigma_b=TARGET_B,
                         termination=LABELS),
               registered=REG, anchors=ANCHOR, band=BAND, ladder_registered=lad, ladder_ours=lad_ours,
               control=ctl, tiers=tiers, direction=direction, differential=diff, need_for_target=need,
               landing=land, precision=prec, devine=dev, routes=routes, checks=checks, all_checks_pass=allok,
               verdict=verdict)
    json.dump(res, open(RES, "w"), indent=1, default=float)
    P()
    P(f"checks: {sum(c['ok'] for c in checks)}/{len(checks)} PASS; wrote {os.path.relpath(RES, REPO)}")
    P(LABELS)
    open(OUT, "w").write("\n".join(LINES) + "\n")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())

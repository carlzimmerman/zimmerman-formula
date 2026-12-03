"""DR4EA1 phase B, step S6: H4-EA for the shell population (draft sections 3.1, 3.3 and 5.1; criteria O4; D-EA1-B01).

As phase A's S6 (ea1a_h4ea.py, imported unchanged): the draft's literature companion population (ea1_power.py executed
unchanged above run_sample: COMP, CUTS, draw_companions, simulate_stars, newton_vt, rb_stat) passed through the MEASURED
injection map (phase B's inj_map.npz: shell field hosts, FAR 3 %, e uniform; a star with an inner companion is flagged with
probability 1 - (1 - FAR)(1 - P_det), a star without one with probability FAR). What is phase B's:
  * the pairs are the DR4CS1 R catalogue's own (non-velocity columns sep_kAU, M1_msun, M2_msun, d_pc of
    catalogue/wide_binaries_cs1_shell_open.csv; usecols asserted, v_perp_kms never read), 8 replicas each, in place of the
    draft's planning shell (the 250 pc pairs moved to volume-uniform distances); the low-acceleration third for the gamma
    proxy is gN < 2.37 a0 (canonical), the draft's edge;
  * population seeds 12 + 100 x scale (the draft's shell seeds); detection draws 20261213 + 100 x scale (phase A's rule);
  * E1 = C1 + E needs C1 in the model (D-EA1-B01): Q1 = both stars' model RUWE <= the q_R = 0.595 quantile (DR4CS1's
    registered q_R, s5_field.json) of a model field's RUWE (stars of the same masses and distances with unconstrained
    companions, passing RUWE < 1.4 and the IPD cut by themselves: the draft's run_sample field; seed 20261214 + 100 x scale);
    Q2 = both stars' blend shift Delta M_G = -2.5 log10((L1 + L2) / L1) > -0.35 mag (companion light only: the field ridge
    scatter removes stars independently of companions and is not modelled).
Rows per multiplicity scale: R (registered cuts as modelled), E (both stars pass the screen), E_complement, C1_model, E1
(C1_model + E). H4-EA(E) and H4-EA(E1) at x 1.0 (central), x 0.5 and x 1.5. No pair velocity is read.
Outputs: s6b_h4ea.json, s6b_h4ea.out beside this file (EA1B_OUT overrides: dry run only).
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import json, os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import ea1a_h4ea as HA                                                           # noqa: E402  (phase A's S6, unchanged)

PHB = Path(os.environ.get("EA1B_DATA", str(REPO / "real_research" / "data" / "widebinaries" / "dr4ea1" / "phaseB")))
OUT = Path(os.environ.get("EA1B_OUT", str(HERE)))
CAT_R = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell" / "catalogue" / "wide_binaries_cs1_shell_open.csv"
FAR = HA.FAR
Q_R = 0.595                       # DR4CS1's registered Q1 field quantile (post_build/out/s5_field.json)
OVERLUM = 0.35
SEED_FIELD_MODEL = 20261214
LOWACC_EDGE = 2.37
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def shell_population(ns):
    names = open(CAT_R).readline().strip().split(",")
    use = [names.index(k) for k in ("sep_kAU", "M1_msun", "M2_msun", "d_pc")]
    cat = np.genfromtxt(CAT_R, delimiter=",", names=True, usecols=use)
    assert "v_perp_kms" not in cat.dtype.names and set(cat.dtype.names) == {"sep_kAU", "M1_msun", "M2_msun", "d_pc"}
    wbp = ns["wbp"]
    gN = wbp.G * (cat["M1_msun"] + cat["M2_msun"]) * wbp.MSUN / (cat["sep_kAU"] * 1e3 * wbp.AU) ** 2
    ns["cat"] = cat
    ns["NP"] = len(cat)
    ns["lowacc"] = gN / wbp.A0_CAN < LOWACC_EDGE
    return cat


def run_b(ns, M, scale, seed):
    """ea1a_h4ea.run's arithmetic (copied line for line) plus the modelled C1 and E1 rows."""
    E, wbp = ns["E"], ns["wbp"]
    cat, R = ns["cat"], ns["R"]
    s_kau, M1c, M2c, dc = cat["sep_kAU"], cat["M1_msun"], cat["M2_msun"], cat["d_pc"]
    NP = len(cat)
    rng = np.random.default_rng(seed)
    idx = np.repeat(np.arange(NP), R)
    d = dc[idx]; s = s_kau[idx]; s_au = s * 1e3
    A = ns["simulate_stars"](M1c[idx], d, s_au, rng, scale)
    B_ = ns["simulate_stars"](M2c[idx], d, s_au, rng, scale)
    vt0, phi = ns["newton_vt"](len(idx), rng)
    Mt_true = A["M_true"] + B_["M_true"]; Mt_est = A["M_est"] + B_["M_est"]
    vc_est = np.sqrt(wbp.G * Mt_est * wbp.MSUN / (s_au * wbp.AU)) / 1e3
    vtrue = vt0 * np.sqrt(wbp.G * Mt_true * wbp.MSUN / (s_au * wbp.AU)) / 1e3
    vx = vtrue * np.cos(phi) + A["dv_x"] - B_["dv_x"]; vy = vtrue * np.sin(phi) + A["dv_y"] - B_["dv_y"]
    vt_obs = np.hypot(vx, vy) / vc_est
    reg = ~(A["reg_fail"] | B_["reg_fail"])
    low = ns["lowacc"][idx]
    yv = (wbp.G * (M1c[idx] + M2c[idx]) * wbp.MSUN / (s_au * wbp.AU) ** 2) / wbp.A0_CAN
    boost = wbp.gamma_of_y(yv, 1.137, wbp.y_extN(wbp.A0_CAN))
    rb_stat = ns["rb_stat"]
    rb1137_low = rb_stat(vt0 * boost, vt0, s, reg & low)
    gam = lambda x: 0.137 * x / rb1137_low
    drng = np.random.default_rng(HA.SEED_DET + int(scale * 100))

    def flagged(S):
        lum = (S["m2"] >= 0.08).astype(int)
        pdet = np.where(S["has"], M(S["m2"], S["P"], lum, S["G"], d), 0.0)
        p = 1 - (1 - FAR) * (1 - pdet)
        return drng.uniform(0, 1, len(p)) < p

    fa, fb = flagged(A), flagged(B_)
    Ep = reg & ~fa & ~fb
    Ec = reg & (fa | fb)
    # modelled C1 (Q1 + Q2) for E1 (D-EA1-B01)
    frng = np.random.default_rng(SEED_FIELD_MODEL + int(scale * 100))
    nF = min(60000, 2 * len(idx))
    Fm = ns["simulate_stars"](np.concatenate([M1c[idx], M2c[idx]])[:nF], np.concatenate([d, d])[:nF], np.full(nF, 5e4), frng, scale)
    fmask = ~(Fm["ruwe_bad"] | Fm["ipd"])
    thr_q1 = float(np.quantile(Fm["ruwe"][fmask], Q_R))
    LG = ns["LG"]

    def q2(S, Mhost):
        L1 = LG(Mhost); L2 = np.where(S["has"], LG(S["m2"]), 0.0)
        return -2.5 * np.log10((L1 + L2) / np.maximum(L1, 1e-300)) > -OVERLUM

    c1m = reg & (A["ruwe"] <= thr_q1) & (B_["ruwe"] <= thr_q1) & q2(A, M1c[idx]) & q2(B_, M2c[idx])
    out = dict(scale=scale, n_model_pairs=int(len(idx)), rb1137_low=rb1137_low, q1_threshold_model_ruwe=thr_q1,
               model_field_stars=int(fmask.sum()))

    def block(mask):
        if mask.sum() < 60:
            return dict(n=int(mask.sum()))
        rb = rb_stat(vt_obs, vt0, s, mask); rbl = rb_stat(vt_obs, vt0, s, mask & low)
        return dict(n=int(mask.sum()), frac_of_registered=float(mask.sum() / reg.sum()), rb_comp=rb, rb_comp_low=rbl,
                    gamma_proxy=gam(rbl), rb_mass_only=rb_stat(vt0 * np.sqrt(Mt_true / Mt_est), vt0, s, mask),
                    frac_pairs_with_companion=float((A["has"] | B_["has"])[mask].mean()))
    out["R"] = block(reg)
    out["E"] = block(Ep)
    out["E_complement"] = block(Ec)
    out["C1_model"] = block(c1m)
    out["E1"] = block(c1m & Ep)
    out["field_like_flag_rate_single"] = FAR
    return out


def main():
    ns = HA.load_power_model()
    cat = shell_population(ns)
    mp = PHB / "inj_map.npz"
    Mp = HA.Map(mp)
    P("DR4EA1 phase B, S6: H4-EA for the DR4CS1 shell from phase B's measured injection map (shell field hosts, FAR 3 %, e uniform) "
      "and the draft's literature population (ea1_power.py, executed unchanged above run_sample) on the R catalogue's own pairs. "
      "No pair velocity is read. kappa = 1/2 FITTED; footings never pooled.")
    P(f"pairs: {len(cat)} (DR4CS1 R, non-velocity columns), x {ns['R']} replicas; low-acceleration (gN < {LOWACC_EDGE} a0): "
      f"{int(ns['lowacc'].sum())}; injection map d edges {Mp.de.tolist()} pc; (G, d) bins filled from data: {int(Mp.filled.sum())} of {Mp.filled.size}")
    res = dict(rule="H4-EA = companion-induced r_b and gamma proxy among model pairs whose two stars pass the screen (E), and among those "
                    "also passing the modelled C1 (E1), from the multiplicity x 1.0 population; x 0.5 and x 1.5 printed",
               FAR=FAR, seed_detection=f"{HA.SEED_DET} + 100 x scale", seed_population="12 + 100 x scale (the draft's shell seeds)",
               seed_model_field=f"{SEED_FIELD_MODEL} + 100 x scale", q_R=Q_R, overlum_mag=OVERLUM, injection_map=str(mp.name),
               injection_map_d_edges=Mp.de.tolist(), n_pairs=int(len(cat)), runs={})
    for scale in (1.0, 0.5, 1.5):
        r = run_b(ns, Mp, scale, 12 + int(scale * 100))
        res["runs"][str(scale)] = r
        P(f"\n[multiplicity x {scale}] model pairs {r['n_model_pairs']}; modelled Q1 threshold (model RUWE, q_R {Q_R}) {r['q1_threshold_model_ruwe']:.4f}")
        for k in ("R", "E", "E_complement", "C1_model", "E1"):
            b = r[k]
            if "rb_comp" not in b:
                P(f"  {k:14s} n {b['n']} (too few)"); continue
            P(f"  {k:14s} n {b['n']:6d} frac {b['frac_of_registered']:.3f}  r_b comp {b['rb_comp']:+.4f}  low-acc {b['rb_comp_low']:+.4f}  "
              f"gamma proxy {b['gamma_proxy']:+.4f}  mass-only {b['rb_mass_only']:+.4f}  with companion {b['frac_pairs_with_companion']:.3f}")
    res["H4_EA"] = {}
    for sn in ("E", "E1"):
        res["H4_EA"][sn] = {k: dict(rb=res["runs"][s][sn].get("rb_comp"), gamma=res["runs"][s][sn].get("gamma_proxy"))
                            for k, s in (("central_x1.0", "1.0"), ("x0.5", "0.5"), ("x1.5", "1.5"))}
    res["information"] = dict(model_C1_fraction_of_registered_x1=res["runs"]["1.0"]["C1_model"].get("frac_of_registered"),
                              DR4CS1_C1_fraction_measured=0.2739, note="information only; the model is not tuned to it")
    for sn in ("E", "E1"):
        h = res["H4_EA"][sn]
        P(f"\nH4-EA ({sn}): x 1.0 r_b {h['central_x1.0']['rb']:+.4f}, gamma {h['central_x1.0']['gamma']:+.4f}; x 0.5 r_b {h['x0.5']['rb']:+.4f}, "
          f"gamma {h['x0.5']['gamma']:+.4f}; x 1.5 r_b {h['x1.5']['rb']:+.4f}, gamma {h['x1.5']['gamma']:+.4f}")
    P(f"information: modelled C1 keeps {res['information']['model_C1_fraction_of_registered_x1']:.3f} of the modelled registered pairs "
      f"(DR4CS1 measured C1 fraction 0.274; not tuned)")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "s6b_h4ea.json").write_text(json.dumps(res, indent=1, default=float))
    (OUT / "s6b_h4ea.out").write_text("\n".join(LINES) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

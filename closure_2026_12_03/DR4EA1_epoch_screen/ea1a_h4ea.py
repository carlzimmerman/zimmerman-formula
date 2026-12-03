"""DR4EA1 phase A, step S6: H4-EA, the companion term that survives the screen (draft sections 3.1 and 5.1; criteria O4).

The literature companion population of draft section 5.1 is the draft's own planning model: every top-level statement of
`ea1_power.py` above `def run_sample` is executed unchanged (read-only, via its source; its network guard included), so
COMP, CUTS, the catalogue's NON-VELOCITY columns (sep_kAU, M1_msun, M2_msun, d_pc; usecols asserted), draw_companions,
simulate_stars, newton_vt and rb_stat are the draft's. What changes (the S6 rule): the planning detector is replaced by the
MEASURED injection map (s5 inj_map.npz, FAR 3 %, e uniform 0-0.8): a modelled star with an inner companion is flagged with
probability 1 - (1 - FAR)(1 - P_det(m2, P, G, d; dark / main sequence)), a star without one with probability FAR; P_det is
bilinear in (log m2, log P), clamped at the grid edges, in the star's G and distance bin (nearest filled bin if empty).
Detection draws use seed 20261213 (D-EA1-03). Multiplicity x 1.0 central, x 0.5 and x 1.5 printed (O4).

Output: s6_h4ea.json and s6_h4ea.out beside this file: per multiplicity scale, the companion-induced r_b and gamma proxy for
R (registered cuts as modelled, no screen), E (both stars pass the screen), E-complement, E x model RUWE terciles.
No pair velocity is read. kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import ast, json, math, os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DRAFT = REPO / "closure_2026_12_03" / "DR4EA1_epoch_astrometry_companion_screen_DRAFT"
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
FAR = 0.03
SEED_DET = 20261213
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def load_power_model():
    src = (DRAFT / "ea1_power.py").read_text()
    tree = ast.parse(src)
    stop = next(n.lineno for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_sample")
    mod = ast.Module(body=[n for n in tree.body if n.lineno < stop], type_ignores=[])
    ns = {"__file__": str(DRAFT / "ea1_power.py"), "__name__": "ea1_power_model"}
    exec(compile(mod, str(DRAFT / "ea1_power.py"), "exec"), ns)
    assert "v_perp_kms" not in ns["cat"].dtype.names
    return ns


class Map:
    def __init__(self, path):
        z = np.load(path)
        fi = list(z["fars"]).index(FAR)
        self.P = z["Pdet"][fi][:, :, 1]                     # (m2, P, lum, G, d), e uniform
        self.lm, self.lp = np.log10(z["m2"]), np.log10(z["P"])
        self.Ge, self.de = z["G_edges"], z["d_edges"]
        nG, nD = len(self.Ge) - 1, len(self.de) - 1
        # fill empty (G, d) bins from the nearest filled G bin in the same d bin, else the pooled map
        cnt = z["count"][:, :, 1].sum(axis=(0, 1, 2))           # (G, d)
        pooled = np.nanmean(self.P, axis=(3, 4))
        self.filled = np.zeros((nG, nD), bool)
        for d in range(nD):
            ok = np.flatnonzero(cnt[:, d] > 0)
            for g in range(nG):
                if cnt[g, d] > 0:
                    self.filled[g, d] = True; continue
                if len(ok):
                    self.P[:, :, :, g, d] = self.P[:, :, :, ok[np.argmin(np.abs(ok - g))], d]
                else:
                    self.P[:, :, :, g, d] = pooled
        self.P = np.nan_to_num(self.P, nan=0.0)

    def __call__(self, m2, Pyr, lum, G, d):
        x = np.clip(np.log10(np.maximum(m2, 1e-6)), self.lm[0], self.lm[-1])
        y = np.clip(np.log10(np.maximum(Pyr, 1e-9)), self.lp[0], self.lp[-1])
        i = np.clip(np.searchsorted(self.lm, x) - 1, 0, len(self.lm) - 2)
        j = np.clip(np.searchsorted(self.lp, y) - 1, 0, len(self.lp) - 2)
        u = (x - self.lm[i]) / (self.lm[i + 1] - self.lm[i]); v = (y - self.lp[j]) / (self.lp[j + 1] - self.lp[j])
        g = np.clip(np.digitize(G, self.Ge) - 1, 0, len(self.Ge) - 2)
        dd = np.clip(np.digitize(d, self.de) - 1, 0, len(self.de) - 2)
        L = lum.astype(int)
        p00 = self.P[i, j, L, g, dd]; p10 = self.P[i + 1, j, L, g, dd]
        p01 = self.P[i, j + 1, L, g, dd]; p11 = self.P[i + 1, j + 1, L, g, dd]
        return (1 - u) * (1 - v) * p00 + u * (1 - v) * p10 + (1 - u) * v * p01 + u * v * p11


def run(ns, M, scale, seed):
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
    drng = np.random.default_rng(SEED_DET + int(scale * 100))

    def flagged(S, Mhost):
        lum = (S["m2"] >= 0.08).astype(int)
        pdet = np.where(S["has"], M(S["m2"], S["P"], lum, S["G"], d), 0.0)
        p = 1 - (1 - FAR) * (1 - pdet)
        return drng.uniform(0, 1, len(p)) < p

    fa, fb = flagged(A, M1c[idx]), flagged(B_, M2c[idx])
    Ep = reg & ~fa & ~fb
    Ec = reg & (fa | fb)
    out = dict(scale=scale, n_model_pairs=int(len(idx)), rb1137_low=rb1137_low)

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
    rmax = np.maximum(A["ruwe"], B_["ruwe"])
    t1, t2 = np.quantile(rmax[Ep], [1 / 3, 2 / 3])
    out["E_ruwe_t1"] = block(Ep & (rmax <= t1)); out["E_ruwe_t2"] = block(Ep & (rmax > t1) & (rmax <= t2)); out["E_ruwe_t3"] = block(Ep & (rmax > t2))
    out["field_like_flag_rate_single"] = FAR
    return out


def main():
    ns = load_power_model()
    M = Map(DATA / "inj_map.npz")
    P("DR4EA1 phase A, S6: H4-EA from the measured injection map (FAR 3 %, e uniform) and the draft's literature population "
      "(ea1_power.py, executed unchanged above run_sample). No pair velocity is read. kappa = 1/2 FITTED; footings never pooled.")
    P(f"injection-map (G, d) bins filled from data: {int(M.filled.sum())} of {M.filled.size}")
    res = dict(rule="H4-EA = companion-induced r_b and gamma proxy among pairs whose two stars pass the screen (E), from the "
                    "multiplicity x 1.0 population; x 0.5 and x 1.5 printed", FAR=FAR, seed_detection=SEED_DET, runs={})
    for scale in (1.0, 0.5, 1.5):
        r = run(ns, M, scale, 11 + int(scale * 100))           # the draft's 250 pc population seeds
        res["runs"][str(scale)] = r
        P(f"\n[multiplicity x {scale}] model pairs {r['n_model_pairs']}")
        for k in ("R", "E", "E_complement", "E_ruwe_t1", "E_ruwe_t2", "E_ruwe_t3"):
            b = r[k]
            if "rb_comp" not in b:
                P(f"  {k:14s} n {b['n']} (too few)"); continue
            P(f"  {k:14s} n {b['n']:6d} frac {b['frac_of_registered']:.3f}  r_b comp {b['rb_comp']:+.4f}  low-acc {b['rb_comp_low']:+.4f}  "
              f"gamma proxy {b['gamma_proxy']:+.4f}  mass-only {b['rb_mass_only']:+.4f}  with companion {b['frac_pairs_with_companion']:.3f}")
    c = res["runs"]["1.0"]["E"]
    res["H4_EA"] = {"central_x1.0": dict(rb=c["rb_comp"], gamma=c["gamma_proxy"]),
                    "x0.5": dict(rb=res["runs"]["0.5"]["E"]["rb_comp"], gamma=res["runs"]["0.5"]["E"]["gamma_proxy"]),
                    "x1.5": dict(rb=res["runs"]["1.5"]["E"]["rb_comp"], gamma=res["runs"]["1.5"]["E"]["gamma_proxy"])}
    res["planning_values_FAR3_x1.0"] = dict(rb_after=0.049, gamma_after=0.090, rb_before=0.063, gamma_before=0.115)
    P(f"\nH4-EA (E, x 1.0): r_b {c['rb_comp']:+.4f}, gamma {c['gamma_proxy']:+.4f}; x 0.5: r_b {res['H4_EA']['x0.5']['rb']:+.4f}, "
      f"gamma {res['H4_EA']['x0.5']['gamma']:+.4f}; x 1.5: r_b {res['H4_EA']['x1.5']['rb']:+.4f}, gamma {res['H4_EA']['x1.5']['gamma']:+.4f} "
      f"(planning model at FAR 3 %, x 1.0: +0.049 / +0.090)")
    (HERE / "s6_h4ea.json").write_text(json.dumps(res, indent=1, default=float))
    (HERE / "s6_h4ea.out").write_text("\n".join(OUT) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

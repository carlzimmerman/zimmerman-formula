#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN profile probe (FROZEN_CRITERIA.md bd27f3caa5, sections 1 and 5 K6).
Builds the record's own cluster profiles through FXG13 A5's READ-ONLY chain route (chain_profiles) and measures,
on the record's own radial grid, for every KiDS/X-COP cluster and each footing:
  r_s, C_rec, the record's charge fraction inside r_s, the baryon fraction inside r_s, f_need,
  the density log-slope d ln rho / d ln r on (r_s, r_ta) (median) and the CHARGE FRACTION carried by
  intervals whose density RISES outward (the only intervals where the lock's relative acceleration is inward),
  and the realization criterion (b), (c) and (e) for the record, U and the alpha = 0.5 blend.
Writes u_dyn_profile.json / u_dyn_profile.out.  Read-only on the record; no other lane's file is written.
Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, resource, sys, time
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
A5 = os.path.join(REPO, "closure_2026_12_10", "FXG13_g13a_fix", "A5")
T0 = time.time(); LOG = []
RES = dict(lane="QW5_CLUSTER_U_DYN", criteria="bd27f3caa5", clusters=[], checks={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    RES["seconds"] = round(time.time() - T0, 1); RES["peak_rss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
    json.dump(RES, open(os.path.join(HERE, "u_dyn_profile.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "u_dyn_profile.out"), "w").write("\n".join(LOG) + "\n")
P("QW5_CLUSTER_U_DYN profile probe: the record's own profiles, read-only via A5's chain route.  Adopts nothing; changes no gate word.")
TXT = open(os.path.join(A5, "fxg13a5.py")).read(); CUT = TXT.index("MUS = (3.0, 1.0, 0.3)")
NS = {"__file__": os.path.join(A5, "fxg13a5.py"), "__name__": "fxg13_a5_lib"}
exec(compile(TXT[:CUT], os.path.join(A5, "fxg13a5.py"), "exec"), NS)
chain_profiles = NS["chain_profiles"]; FEET = tuple(NS["FEET"]); mph = NS["mph"]
G = NS["G"]; MSUN = NS["MSUN"]; MPC = NS["MPC"]; A0 = {ft: NS["A0"][ft] for ft in FEET}
PR, k0 = chain_profiles()
P(f"chain profiles: {sum(len(PR[ft][g]) for ft in FEET for g in ('kids','xcop'))} clusters; K0 {k0}")
RES["checks"]["K0_chain_base"] = dict(pass_=abs(k0["canonical"] - 0.0129) <= 1e-4 and abs(k0["alt"] - 0.0129) <= 1e-4, **k0)

def edge_slope(r, C, rs):
    """local density log-slope at the transfer boundary: narrow shell [0.85 rs, 1.15 rs]."""
    r = np.asarray(r, float); C = np.asarray(C, float)
    m = (r >= 0.85 * rs) & (r <= 1.15 * rs)
    rr = r[m]; CC = C[m]
    if rr.size < 3: return float("nan")
    rho = np.diff(CC) / (rr[1:] ** 3 - rr[:-1] ** 3)
    rc = np.sqrt(rr[1:] * rr[:-1]); ok = rho > 0
    sl = np.diff(np.log(np.where(ok, rho, np.nan))) / np.diff(np.log(rc))
    sl = sl[np.isfinite(sl)]
    return float(np.median(sl)) if sl.size else float("nan")

def stats(r, C, rs, rta):
    """interval density on a monotone C (per 4 pi/3), log-slopes, charge fraction in rising-density intervals."""
    r = np.asarray(r, float); C = np.asarray(C, float)
    m = (r >= rs) & (r <= rta)
    rr = r[m]; CC = C[m]
    if rr.size < 3: return dict(med_slope=float("nan"), rise_frac=float("nan"), rise_mass_frac=float("nan"), n=0)
    rho = np.diff(CC) / (rr[1:] ** 3 - rr[:-1] ** 3)
    rc = np.sqrt(rr[1:] * rr[:-1]); ok = rho > 0
    sl = np.diff(np.log(np.where(ok, rho, np.nan))) / np.diff(np.log(rc))
    slope_ok = sl[np.isfinite(sl)]
    dw = np.diff(CC)
    rise2 = (sl > 0) & np.isfinite(sl)
    rise = np.concatenate([[False], rise2])            # interval i rises where the density rises after it
    tot = float(np.sum(dw))
    rise_mass = float(np.sum(dw[rise])) / tot if tot > 0 else float("nan")
    return dict(med_slope=float(np.median(slope_ok)) if slope_ok.size else float("nan"), rise_frac=float(np.mean(rise)) if sl.size else float("nan"),
                rise_mass_frac=rise_mass, n=int(rr.size), min_slope=float(np.min(slope_ok)) if slope_ok.size else float("nan"),
                max_slope=float(np.max(slope_ok)) if slope_ok.size else float("nan"))

for ft in FEET:
    for grp in ("kids", "xcop"):
        for j, p in enumerate(PR[ft][grp]):
            r = np.asarray(p["r"], float); C = np.asarray(p["Nr"], float)     # Msun, Mpc
            rta = p["rta"]; Ct = p["Ct"]; Mbt = p["Mbt"]; rM = p["rM"]; rs = min(p["rs"], rta)
            # record charge inside rs (the profile is piecewise linear in ln r)
            Crs = float(np.interp(math.log(rs), np.log(r), C)) if rs >= r[0] else float(C[0] * (rs / r[0]) ** 3)
            Mb = np.asarray(p["Mb"], float); Mbs = float(np.interp(math.log(rs), np.log(r), Mb)) if rs >= r[0] else float(Mb[0] * (rs / r[0]) ** 3)
            st = stats(r, C, rs, rta); es = edge_slope(r, C, rs)
            # the U profile on the same grid and the blend a=0.5
            U = np.minimum(Mbt * mph(np.minimum(r, rta) / rM), Ct)
            B = 0.5 * C + 0.5 * U
            def d_at(arr, xt):
                rr_ = xt * rs
                return float(np.interp(math.log(rr_), np.log(r), arr) / np.interp(math.log(rr_), np.log(r), U) - 1.0) if rr_ >= r[0] else float("nan")
            d_rec = [d_at(C, 0.4), d_at(C, 0.8)]; d_bl = [d_at(B, 0.4), d_at(B, 0.8)]
            row = dict(foot=ft, grp=grp, j=j, rta_mpc=rta, xta=rta / rM, share=Ct / Mbt, rs_mpc=rs, rs_over_rta=rs / rta,
                       Crs_frac=Crs / Ct, mb_frac=Mbs / Mbt, f_need=(Ct / (5.41 * Mbs) if Mbs > 0 else float("nan")),
                       med_logslope=st["med_slope"], edge_logslope=es, rise_frac=st["rise_frac"], rise_mass_frac=st["rise_mass_frac"], n_nodes=st["n"],
                       required_transfer=1.0 - Crs / Ct, slope_range=[st["min_slope"], st["max_slope"]],
                       d_record=d_rec, d_blend=d_bl,
                       Crit=dict(b_record=Crs / Ct, b_U=float(np.interp(math.log(rs), np.log(r), U) / Ct),
                                 c_annulus_record=1 - Crs / Ct, c_annulus_U=0.0,
                                 e_record_nonneg=bool(np.all(np.diff(C) >= -1e-12)),
                                 e_U_nonneg=True, e_blend_nonneg=bool(np.all(np.diff(B) >= -1e-12))))
            RES["clusters"].append(row)
            P(f"  {ft}|{grp}{j}: r_s {rs:.3f} Mpc ({rs/rta:.3f} r_ta), share {Ct/Mbt:.2f}, C(<r_s)/C_rec {Crs/Ct:.3f}, M_b(<r_s)/M_b {Mbs/Mbt:.3f}, "
              f"f_need {row['f_need']:.2f}; edge dlnrho/dlnr {es:+.2f}; interval median {st['med_slope']:+.2f}; "
              f"rising-density nodes {st['rise_frac']:.2f}, charge in rising intervals {st['rise_mass_frac']:.3f}; required transfer {row['required_transfer']:.3f}")
    save()

# medians
def med(v): v = [x for x in v if x == x]; return float(np.median(v)) if v else float("nan")
SUM = {}
for ft in FEET:
    for grp in ("kids", "xcop"):
        v = [c for c in RES["clusters"] if c["foot"] == ft and c["grp"] == grp]
        if not v: continue
        SUM[f"{grp}|{ft}"] = dict(n=len(v), rs_mpc=med([c["rs_mpc"] for c in v]), rs_over_rta=med([c["rs_over_rta"] for c in v]),
                                  xta=med([c["xta"] for c in v]),
                                  share=med([c["share"] for c in v]), Crs_frac=med([c["Crs_frac"] for c in v]), mb_frac=med([c["mb_frac"] for c in v]),
                                  f_need=med([c["f_need"] for c in v]), f_need_max=max([c["f_need"] for c in v]),
                                  med_logslope=med([c["med_logslope"] for c in v]), edge_logslope=med([c["edge_logslope"] for c in v]),
                                  edge_logslope_max=max([c["edge_logslope"] for c in v]),
                                  required_transfer=med([c["required_transfer"] for c in v]),
                                  rise_frac=med([c["rise_frac"] for c in v]),
                                  rise_mass_frac=med([c["rise_mass_frac"] for c in v]), rise_mass_frac_max=max([c["rise_mass_frac"] for c in v]))
        P(f"SUMMARY {grp}|{ft}: n {len(v)}; C(<r_s)/C_rec {SUM[f'{grp}|{ft}']['Crs_frac']:.3f}; f_need {SUM[f'{grp}|{ft}']['f_need']:.2f} (max {SUM[f'{grp}|{ft}']['f_need_max']:.2f}); "
          f"edge dlnrho/dlnr {SUM[f'{grp}|{ft}']['edge_logslope']:+.2f} (max {SUM[f'{grp}|{ft}']['edge_logslope_max']:+.2f}); interval median {SUM[f'{grp}|{ft}']['med_logslope']:+.2f}; "
          f"required transfer {SUM[f'{grp}|{ft}']['required_transfer']:.3f}; charge in rising-density intervals {SUM[f'{grp}|{ft}']['rise_mass_frac']:.3f} (max {SUM[f'{grp}|{ft}']['rise_mass_frac_max']:.3f})")
RES["summary"] = SUM
RES["checks"]["K6_edge_density_declines"] = dict(pass_=all(SUM[f"kids|{ft}"]["edge_logslope_max"] < 0 for ft in FEET),
                                                   **{ft: dict(median=SUM[f"kids|{ft}"]["edge_logslope"], max=SUM[f"kids|{ft}"]["edge_logslope_max"]) for ft in FEET},
                                                   note="d ln rho / d ln r at the transfer boundary (0.85-1.15 r_s); needs to be < 0 for the lock's relative push to be outward there")
RES["checks"]["K6_f_need_gt_one"] = dict(pass_=all(SUM[f"kids|{ft}"]["f_need"] > 1.0 for ft in FEET), **{ft: SUM[f"kids|{ft}"]["f_need"] for ft in FEET})
save()
nf = sum(1 for c in RES["checks"].values() if not c["pass_"])
P(f"checks: {len(RES['checks']) - nf} pass, {nf} fail.  done [{time.time()-T0:.0f} s]")
P("Information only; adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED.")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
save()

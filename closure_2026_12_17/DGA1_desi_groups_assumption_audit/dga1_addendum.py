#!/usr/bin/env python3
"""DGA1 addendum: POST HOC diagnostics, written after dga1_results.out was read. Printed only;
nothing here is graded and no lane word depends on it.

  nice -n 15 python3 -B -W ignore dga1_addendum.py   -> dga1_addendum.out / dga1_addendum.json

P1  the corrections of T3, T5 and T6 stacked in one model (how small can the slope be made);
P2  the hot-gas reading in the record's own basis (finder membership, M_b over all rows), where
    the closure note of 2026-12-17 quoted median M_gas / M_* = 5.85 and "+0.03 dex left";
P3  whether the X-ray groups are still in the deep regime once their gas is counted.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import contextlib, io, json, os
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "dga1.py")).read()
cut = src.rindex("for foot, a0 in FOOT.items():", 0, src.index("# ---------------- T0"))
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "dga1.py[defs]", "exec"), globals())
LOG.clear()
P("DGA1 addendum (POST HOC, printed only, not graded). Definitions from dga1.py; criteria b5ab3139ad.")
OUT = {}

# ------------------------------------------------------------------ finder-basis quantities (QW18 recipe)
F = dict(Mb=[], rr=[], sig=[], N=[], F4=[])
for gi in np.where(nspec >= 5)[0]:
    allrows = order[start[gi]:start[gi] + cnt[gi]]; rows = allrows[spec[allrows]]
    zv = COL["Z"][rows]; zg = np.median(zv)
    if not (0.02 <= zg <= 0.25): continue
    v = C * (zv - zg) / (1 + zg); keep = clip3(v)
    if keep.sum() < 5: continue
    sg = gapper(v[keep])
    if not (50 <= sg <= 1500): continue
    ra_v = COL["RA"][rows][keep]; dec_v = COL["DEC"][rows][keep]; m_v = mstar[rows][keep]
    w = m_v if m_v.sum() > 0 else np.ones_like(m_v)
    ra0 = (np.average((ra_v - ra_v[0] + 180) % 360 - 180, weights=w) + ra_v[0]) % 360
    dec0 = np.average(dec_v, weights=w); DA = DA_kpc(zg)
    dx = np.radians((ra_v - ra0 + 180) % 360 - 180) * np.cos(np.radians(dec0)) * DA
    dy = np.radians(dec_v - dec0) * DA
    F["Mb"].append(wm_all[allrows].sum()); F["rr"].append(np.sqrt(np.mean(dx * dx + dy * dy)))
    F["sig"].append(sg); F["N"].append(int(keep.sum()))
    F["F4"].append(np.sum(COL["WEIGHT"][allrows] * COL["QUIESCENT"][allrows]) / np.sum(COL["WEIGHT"][allrows]))
F = {k: np.array(v, float) for k, v in F.items()}
assert len(F["Mb"]) == NG, "finder-basis list differs from the group list"
mgF = np.full(NG, np.nan)
for i in range(NG):
    a = 500.0 / L["DA"][i]
    idx = np.array(Te.query_ball_point(Ug[i], 2 * np.sin(a / 2)), int)
    if not len(idx): continue
    ang = 2 * np.arcsin(np.clip(np.linalg.norm(Ue[idx] - Ug[i], axis=1) / 2, 0, 1)) * L["DA"][i]
    ok = (ang <= 500.0) & (np.abs(EZ[idx] - L["zg"][i]) <= 0.01) & (EMG[idx] > 0)
    if ok.any(): mgF[i] = EMG[idx][ok][np.argmin(ang[ok])]


def boot(x, f, n=1000, seed=0):
    r = np.random.default_rng(SEED + 900 + seed)
    return [f(x[r.integers(0, len(x), len(x))]) for _ in range(n)]


for foot, a0 in FOOT.items():
    P(f"\n================ footing {foot} (a0 = {a0:.4e}) ================")
    O = {}
    # ---------------- P1 stacked corrections
    S0 = model_S(BASE, a0); sel0 = S0["sel"]
    zz = zs_(BASE["zc"], BASE["zc"][sel0])
    cases = {
        "(i) M + lost rows, + z(c), s_q": dict(Mkey="Mfill", extra=[BASE["comp"]]),
        "(ii) as (i), satellites without IS_SAT": dict(Mkey="Mfill", extra=[BASE["comp"]], sqkey="sqf"),
        "(iii) as (ii), groups with c >= 0.9": dict(Mkey="Mfill", extra=[BASE["comp"]], sqkey="sqf", rows=BASE["comp"] >= 0.9),
        "(iv) as (ii), + zc^2 + zc^3": dict(Mkey="Mfill", extra=[BASE["comp"], zz ** 2, zz ** 3], sqkey="sqf"),
        "(v) as (i), colour-defined quiescence": dict(Mkey="Mfill", extra=[BASE["comp"]], sqkey="sqc"),
    }
    P(f"P1 stacked corrections (base Model S s_q {S0['s']:+.4f}, z {S0['z']:+.2f}, n {S0['n']}):")
    O["P1"] = {}
    for name, kw in cases.items():
        f = model_S(BASE, a0, **kw)
        O["P1"][name] = dict(s=f["s"], se=f["se"], z=f["z"], n=f["n"], share_of_base=f["s"] / S0["s"])
        P(f"   {name}: s {f['s']:+.4f} SE {f['se']:.4f} z {f['z']:+.2f} n {f['n']} ({100*f['s']/S0['s']:.0f} % of base)")
    # ---------------- P2 gas in the finder basis
    y = G_SI * F["Mb"] * MSUN / (F["rr"] * KPC) ** 2 / a0
    kept = y < 0.5
    r = np.log10(F["sig"]) - np.log10(sig_law(F["Mb"], a0))
    mt = kept & np.isfinite(mgF); un = kept & ~np.isfinite(mgF)
    ratio = mgF[mt] / F["Mb"][mt]
    lMb = np.log10(F["Mb"]); lN = np.log10(F["N"])
    X = np.column_stack([zs_(lMb, lMb[kept]), zs_(lN, lN[kept]), zs_(L["zg"], L["zg"][kept])])
    _, nn = cKDTree(X[un]).query(X[mt], k=5)
    dlt = r[mt] - r[un][nn].mean(1); D = float(dlt.mean()); Dse = float(np.std(boot(dlt, np.mean, seed=1)))
    rg = np.log10(F["sig"][mt]) - np.log10(sig_law(F["Mb"][mt] + mgF[mt], a0))
    ci = np.percentile(boot(rg, np.median, seed=2), [2.5, 97.5])
    ytot = G_SI * (F["Mb"][mt] + mgF[mt]) * MSUN / (F["rr"][mt] * KPC) ** 2 / a0
    deep = ytot < 0.5
    rho = spearmanr(ratio, F["F4"][mt])
    med_ratio = float(np.median(ratio)); pred = 0.25 * np.log10(1 + med_ratio)
    O["P2"] = dict(n_kept=int(kept.sum()), mean_r_kept=float(r[kept].mean()), n_matched=int(mt.sum()), median_ratio=med_ratio,
                   offset_from_median_ratio=float(pred), mean_r_matched=float(r[mt].mean()), mean_r_unmatched=float(r[un].mean()),
                   delta_r_twins=D, delta_r_se=Dse, median_r_gas=float(np.median(rg)), r_gas_ci=[float(ci[0]), float(ci[1])],
                   median_ytot=float(np.median(ytot)), share_deep_with_gas=float(deep.mean()),
                   median_r_gas_deep=float(np.median(rg[deep])) if deep.sum() >= 10 else None, n_deep=int(deep.sum()),
                   spearman_ratio_F4=float(rho[0]), spearman_p=float(rho[1]),
                   median_lMb_matched=float(np.median(lMb[mt])), median_lMb_unmatched=float(np.median(lMb[un])),
                   median_N_matched=float(np.median(F["N"][mt])), median_N_unmatched=float(np.median(F["N"][un])),
                   median_sig_matched=float(np.median(F["sig"][mt])), median_sig_unmatched=float(np.median(F["sig"][un])))
    q = O["P2"]
    P(f"P2 finder basis (QW18 recipe, no bias term): kept {q['n_kept']}; mean stars-only r {q['mean_r_kept']:+.3f} dex "
      f"(record +0.238 canonical / +0.217 alt)")
    P(f"   X-ray matched {q['n_matched']} ({100*q['n_matched']/q['n_kept']:.1f} %; record 235/236); median M_gas/M_b {med_ratio:.2f} "
      f"(record 5.85) -> offset that ratio would explain 0.25 log10(1 + ratio) = {pred:+.3f} dex")
    P(f"   matched vs unmatched: median log M_b {q['median_lMb_matched']:.2f} vs {q['median_lMb_unmatched']:.2f}; N {q['median_N_matched']:.0f} vs "
      f"{q['median_N_unmatched']:.0f}; sigma {q['median_sig_matched']:.0f} vs {q['median_sig_unmatched']:.0f} km/s")
    P(f"   mean stars-only r: matched {q['mean_r_matched']:+.3f}, unmatched {q['mean_r_unmatched']:+.3f}; matched minus 5 twins "
      f"(same log M_b, N, z): {D:+.3f} +- {Dse:.3f}")
    P(f"   stars + gas in the deep-regime law, matched groups: median r {q['median_r_gas']:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}]")
    P(f"P3 regime with gas counted: median y_tot {q['median_ytot']:.3f} a0; share still below 0.5 a0 {100*q['share_deep_with_gas']:.0f} % "
      f"(n {q['n_deep']}); median r with gas on those {('%+.3f' % q['median_r_gas_deep']) if q['median_r_gas_deep'] is not None else 'n/a'}")
    P(f"   Spearman(M_gas/M_b, F4) {rho[0]:+.3f} (p {rho[1]:.2g})")
    # ---------------- aperture basis: regime with gas, and the slope with gas, on the matched groups
    mA = sel0 & np.isfinite(BASE["Mgas"])
    ytA = G_SI * (BASE["Map"][mA] + BASE["Mgas"][mA]) * MSUN / (BASE["rr"][mA] * KPC) ** 2 / a0
    rgA = np.log10(BASE["sig"][mA]) - np.log10(sig_law(BASE["Map"][mA] + BASE["Mgas"][mA], a0)) - BASE["bias"][mA]
    dA = ytA < 0.5

    def small(Mv):
        rr_ = np.log10(BASE["sig"][mA]) - np.log10(sig_law(Mv, a0)) - BASE["bias"][mA]
        lm = np.log10(Mv)
        Xs = np.column_stack([lm, np.log10(BASE["N"][mA]), zs_(BASE["zc"][mA]), zs_(BASE["sq"][mA])])
        b, se = fit(rr_, Xs, L["pix"][BASE["i"]][mA])
        return float(b[-1]), float(se[-1])
    s1, e1 = small(BASE["Map"][mA]); s2, e2 = small(BASE["Map"][mA] + BASE["Mgas"][mA])
    O["aperture"] = dict(n=int(mA.sum()), median_ytot=float(np.median(ytA)), share_deep_with_gas=float(dA.mean()), n_deep=int(dA.sum()),
                         median_r_gas_deep=float(np.median(rgA[dA])) if dA.sum() >= 10 else None,
                         sq_stars=s1, sq_stars_se=e1, sq_stars_gas=s2, sq_stars_gas_se=e2)
    P(f"   aperture basis, matched {mA.sum()}: median y_tot {np.median(ytA):.3f} a0; still deep {100*dA.mean():.0f} % (n {dA.sum()}); "
      f"median r with gas on those {('%+.3f' % np.median(rgA[dA])) if dA.sum() >= 10 else 'n/a'}")
    P(f"   s_q coefficient on the matched groups (r ~ lM + log N + z(zc) + z(s_q)): stars {s1:+.4f} +- {e1:.4f}; stars + gas {s2:+.4f} +- {e2:.4f}")
    OUT[foot] = O

P("\nPOST HOC, printed only. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
json.dump(clean(OUT), open(os.path.join(HERE, "dga1_addendum.json"), "w"), indent=1)
open(os.path.join(HERE, "dga1_addendum.out"), "w").write("\n".join(LOG) + "\n")

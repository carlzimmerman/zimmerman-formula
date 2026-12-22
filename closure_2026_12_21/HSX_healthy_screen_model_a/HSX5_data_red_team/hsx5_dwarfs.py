#!/usr/bin/env python3
"""HSX5 Q3(b): the smallest Milky Way dwarfs, per object. python3 hsx5_dwarfs.py [MUTATE]
Same model code as hsx5_clusters.py (its header is exec'd from this lane's own file). SHO31's selection: LVD Milky Way table
on disk, M_V fainter than -8, not LMC / SMC / Sagittarius, r_h < 60 pc; Ups_V 2 (4 printed). Per object the line is the
record's log statistic, |z| <= 1.96 (p >= 0.05). EXCLUDES where model A fails and the unscreened law passes; NOT DECISIVE
(BOTH FAIL) where both fail. Upper-limit dwarfs of the same cut are added as information (pass if the prediction is below
the limit). MUTATE: switch removed; model A's extra shortfall must vanish -> exit 1."""
import os, sys, csv, math, json
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "hsx5_clusters.py")).read()
exec(compile(src[:src.index("# ------------------------------------------------------------------ inputs")], "hsx5_clusters.py:header", "exec"))
from scipy.stats import norm
OUT.clear(); P(f"HSX5 dwarfs{TAG}. Information only; footings never pooled; kappa = 1/2, 5.41, L* FITTED")
rows = list(csv.DictReader(open(rel("real_research/data/dsph/lvd_dwarf_mw.csv"))))
D = []; UL = []
for x in rows:
    try: mv, rh, dg = (float(x[c]) for c in ("M_V", "rhalf_physical", "distance_gc"))
    except ValueError: continue
    if mv < -8 or x["name"] in ("LMC", "SMC", "Sagittarius") or rh >= 60: continue
    lum = 10 ** (-.4 * (mv - 4.83))
    try: s, e1, e2 = (float(x[c]) for c in ("vlos_sigma", "vlos_sigma_em", "vlos_sigma_ep")); D.append((x["name"], s, (e1 + e2) / 2, lum, rh, dg, x["ref_vlos"], e1))
    except ValueError:
        if x.get("vlos_sigma_ul"):
            try: UL.append((x["name"], float(x["vlos_sigma_ul"]), lum, rh, dg, x["ref_vlos"]))
            except ValueError: pass
P(f"  {len(D)} dwarfs with a measured dispersion (SHO31's 11), {len(UL)} more with an upper limit only")
def pred(k, f, l, lum, rh, dg, ups, col):
    a0 = A0[k]; X = newt_of_total(float(g_of(f, "E_mid", dg * kpc)) / a0); lp = length_pc(X, l, 30.0, 0.12) if col == "A" else 0.0
    un = math.sqrt(a0 * rh * PC) / 1e3; m = plum(rh, ups * lum, a0); gg = m / RR ** 2 if col == "N" else pull(RR, m, lp / rh, X)
    return math.sqrt(jeans_t(RR, gg, [1.0], 1.0)[1]) * un, X, lp
RES = {}
for k, f, l, _ in FT:
    for ups in (2.0, 4.0):
        P(f"\n== [{f}] Ups_V {ups}: per dwarf z = log10(measured/predicted) / w, w^2 = (err/sigma/ln10)^2 + 0.075^2; line |z| <= 1.96")
        tab = []; c_law = c_A = 0.0
        for nm, s, e, lum, rh, dg, ref, elo in D:
            sl, X, _ = pred(k, f, l, lum, rh, dg, ups, "law"); sa, _, lp = pred(k, f, l, lum, rh, dg, ups, "A"); sn, _, _ = pred(k, f, l, lum, rh, dg, ups, "N")
            w = math.sqrt((e / s / math.log(10)) ** 2 + 0.075 ** 2); zl, za = math.log10(s / sl) / w, math.log10(s / sa) / w
            law_ok, a_ok = abs(zl) <= 1.96, abs(za) <= 1.96
            wd = "EXCLUDES" if (law_ok and not a_ok) else ("NOT DECISIVE (BOTH FAIL)" if not (law_ok or a_ok) else ("BOTH PASS" if a_ok and law_ok else "A PASSES, LAW FAILS"))
            c_law += zl * zl; c_A += za * za
            wa = math.sqrt((elo / s / math.log(10)) ** 2 + 0.075 ** 2); zla, zaa = math.log10(s / sl) / wa, math.log10(s / sa) / wa   # lower error: the side facing the prediction
            wd_asym = "EXCLUDES" if (abs(zla) <= 1.96 and abs(zaa) > 1.96) else ("NOT DECISIVE (BOTH FAIL)" if min(abs(zla), abs(zaa)) > 1.96 else "OTHER")
            tab.append(dict(name=nm, rh=rh, X=X, l_pc=lp, meas=s, err=e, law=sl, A=sa, N=sn, z_law=zl, z_A=za, extra_dex=math.log10(sl / sa), word=wd, ref=ref, z_law_lowerr=zla, z_A_lowerr=zaa, word_lowerr=wd_asym))
            P(f"  {nm:14s} r_h {rh:5.1f} pc X {X:.4f} l {lp:4.1f} pc | {s:.2f} +- {e:.2f} | law {sl:.2f} (z {zl:+.2f}) model A {sa:.2f} (z {za:+.2f}) Newton {sn:.2f} | extra shortfall {math.log10(sl/sa):+.3f} dex | {wd}; with the lower error only: z {zla:+.2f} / {zaa:+.2f} {wd_asym} [{ref}]")
        ex = [t["name"] for t in tab if t["word"] == "EXCLUDES"]
        P(f"  [{f}] Ups {ups}: EXCLUDES at {ex if ex else 'no dwarf'}; BOTH FAIL {sum(t['word'].startswith('NOT DECISIVE') for t in tab)} of {len(tab)}; "
          f"sum z^2 law {c_law:.1f}, model A {c_A:.1f} (extra {c_A-c_law:+.1f}); median extra shortfall {np.median([t['extra_dex'] for t in tab]):+.3f} dex")
        P(f"  [{f}] Ups {ups}, lower-side errors (the side facing the prediction): EXCLUDES at {[t['name'] for t in tab if t['word_lowerr']=='EXCLUDES'] or 'no dwarf'}")
        ulr = []
        for nm, lim, lum, rh, dg, ref in UL:
            sl, X, _ = pred(k, f, l, lum, rh, dg, ups, "law"); sa, _, lp = pred(k, f, l, lum, rh, dg, ups, "A")
            ulr.append(dict(name=nm, limit=lim, law=sl, A=sa, law_ok=sl <= lim, A_ok=sa <= lim, ref=ref))
        P(f"  upper-limit dwarfs (information): " + "; ".join(f"{u['name']} < {u['limit']:.1f}: law {u['law']:.2f} {'ok' if u['law_ok'] else 'ABOVE'}, A {u['A']:.2f} {'ok' if u['A_ok'] else 'ABOVE'}" for u in ulr))
        RES[f"{f}|{ups}"] = dict(rows=tab, excludes=ex, chi2_law=c_law, chi2_A=c_A, upper_limits=ulr)
if not MUT:
    for k, f, l, _ in FT:
        r = RES[f"{f}|2.0"]; check(f"sho31_reproduced_{f}", abs(r["chi2_law"] - {"canonical": 440.0, "alt": 424.7}[f]) < 0.5 and abs(r["chi2_A"] - {"canonical": 548.4, "alt": 540.4}[f]) < 0.5,
                                   f"SHO31's dwarf chi2 law / model A reproduced: {r['chi2_law']:.1f} / {r['chi2_A']:.1f}")
else:
    for k, f, l, _ in FT:
        r = RES[f"{f}|2.0"]; check(f"mutate_extra_{f}", abs(r["chi2_A"] - r["chi2_law"]) > 1.0, f"with the switch removed model A's extra chi2 is {r['chi2_A']-r['chi2_law']:+.2f} (must FAIL: the test bites)")
json.dump(RES, open(os.path.join(HERE, f"hsx5_dwarfs{TAG}.json"), "w"), indent=1, default=float)
P(f"\n{len(FAILS)} FAIL {FAILS}"); open(os.path.join(HERE, f"hsx5_dwarfs{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)

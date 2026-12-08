#!/usr/bin/env python3
"""SFA1 addendum A1: a finer length grid for the Gaussian member (criteria SFA1_A1_CRITERIA.md). Runs once.
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sfa1_a1.py   -> sfa1_a1.json / .out
SFA1's machinery is exec'd from sfa1.py's pinned text up to its stage 1 block; nothing of it is edited."""
import os, sys, json, hashlib, math
HERE = os.path.dirname(os.path.abspath(__file__)); SRCP = os.path.join(HERE, "sfa1.py")
if os.path.exists(os.path.join(HERE, "sfa1_a1.json")): sys.exit("addendum A1 has run once; it is not run again")
src = open(SRCP).read(); assert hashlib.sha256(src.encode()).hexdigest().startswith("ceac6b728fc924dc"), "sfa1.py pin"
pre = src[:src.index("# ================================================================================================ STAGE 1 (controls only)")]
sys.argv = [SRCP, "stage1"]; ns = {"__file__": SRCP, "__name__": "sfa1_pre"}; exec(compile(pre, "sfa1.py:preamble", "exec"), ns)
np = ns["np"]; P, check, FAILS, RES, OUT = ns["P"], ns["check"], ns["FAILS"], ns["RES"], ns["OUT"]
ns["CK"] = os.path.join(HERE, "sfa1_a1_ckpt.json"); ns["R"] = json.load(open(ns["CK"])) if os.path.exists(ns["CK"]) else {}
FOOT, BAND, popF, PL, GP, MSP, RBD, SBD = (ns[k] for k in ("FOOT", "BAND", "popF", "PL", "GP", "MSP", "RBD", "SBD"))
sun_rows, gam, template, chi2, pooled, CHI2DIST, KAU, PC = (ns[k] for k in ("sun_rows", "gam", "template", "chi2", "pooled", "CHI2DIST", "KAU", "PC"))
S2 = json.load(open(os.path.join(HERE, "sfa1_stage2.json")))["rows"]; CRIT = float(CHI2DIST.isf(0.05, 7)); kern = "GA"
ELL = [10 ** (k / 128) for k in range(104, 113)]; ROWS = {}; ka = 0.0; kfit = True
P("\n== SFA1 addendum A1: Gaussian member, nine lengths 6.494 to 7.499 kAU; rows and lines as SFA1's")
for f in FOOT:
    P(f"\n-- footing {f}")
    for ell in ELL:
        s = sun_rows(f, kern, ell); g, clip = gam(f, kern, ell, popF["g_true"], popF["Mt"], PL["G"], PL["MSUN"]); t = template(g, f)
        z = ((RBD - t) / SBD) ** 2; c = float(chi2(t)); tag = f"{kern}|{ell!r}"; gf = lambda pop, ell=ell: gam(f, kern, ell, pop["g_true"], pop["Mt"], GP, MSP)[0]
        m4, e4 = pooled(f, tag, gf); lo, hi = BAND[f]
        r = dict(f=f, ell_kAU=ell, ell_pc=ell * KAU / PC, chi2=c, p=float(CHI2DIST.sf(c, 7)), inner4=float(z[:4].sum()), outer3=float(z[4:].sum()), hees=s["hees"], park=s["park"],
                 planets=s["planets"], worst_planet=s["worst"], S4=m4, S4_each=e4, bins_ok=c <= CRIT, park_ok=s["park"] <= 1, hees_ok=s["hees"] <= 1, pl_ok=s["worst"] <= 1, S4_in=lo <= m4 <= hi)
        if r["bins_ok"] and r["hees_ok"] and r["pl_ok"]:
            me, ee = pooled(f, tag, gf, "EXT"); se = float(np.std(ee, ddof=1) / 4); r.update(EXT=me, EXT_each=ee, EXT_se=se, EXT_in=lo <= me <= hi)
        else: r.update(EXT=None, EXT_se=None, EXT_in=False)
        r["all_hees"] = bool(r["bins_ok"] and r["hees_ok"] and r["pl_ok"] and r["S4_in"] and r["EXT_in"]); r["all_park"] = bool(r["all_hees"] and r["park_ok"])
        if r["all_hees"]:
            r["edge"] = bool(min(r["EXT"] - lo, hi - r["EXT"]) < r["EXT_se"] or min(m4 - lo, hi - m4) < 0.0025 or s["worst"] > 0.9 or c > 13)
        ROWS[f"{f}|{ell!r}"] = r; o = S2.get(f"GA|{f}|{ell!r}")
        if o is not None:
            ka = max(ka, abs(c / o["chi2"] - 1), abs(s["park"] / o["park"] - 1), abs(s["worst"] / o["worst_planet"] - 1)); kfit &= (e4 == o["S4_each"]) and (o["EXT"] is None or r["EXT"] is None or r["EXT_each"] == o["EXT_each"])
        P(f"   ell {ell:6.3f} kAU ({r['ell_pc']:.4f} pc): chi2 {c:7.3f} (p {r['p']:.3f}; in/out {r['inner4']:.2f}/{r['outer3']:.2f}) | Q2 {s['park']:.3f} x Park | worst planet {s['worst']:.3f} | S4 {m4:.4f} | "
          f"EXT {'-' if r['EXT'] is None else format(r['EXT'], '.4f') + ' +- ' + format(r['EXT_se'], '.4f')} | " + " ".join(n_ for n_, ok in (("bins", r["bins_ok"]), ("Park", r["park_ok"]), ("planets", r["pl_ok"]), ("S4", r["S4_in"]), ("EXT", r["EXT_in"])) if ok)
          + (("   <== EVERY LINE" + (" (AT THE EDGE)" if r["edge"] else "")) if r["all_park"] else ("   <== every line but Park" if r["all_hees"] else "")))
check("KA", ka <= 1e-9 and kfit, f"the two ends reproduce SFA1's stage 2 rows: max rel {ka:.1e} (line 1e-9), pooled fits identical: {kfit}")
W = {}
P("\n== Words")
for f in FOOT:
    rs = [ROWS[f"{f}|{ell!r}"] for ell in ELL]; ap = [r for r in rs if r["all_park"]]; ah = [r for r in rs if r["all_hees"]]
    if ap: w = "MEETS EVERY LINE"
    elif ah: w = "MEETS EVERY LINE BUT PARK"
    else:
        names = ("bins_ok", "park_ok", "pl_ok", "S4_in", "EXT_in"); b = max(rs, key=lambda r: (sum(bool(r[n_]) for n_ in names), -r["chi2"]))
        w = "NO WINDOW: " + ", ".join(n_.replace("_ok", "").replace("_in", "") for n_ in names if not b[n_]) + f" fail at the nearest miss (ell {b['ell_kAU']:.3f} kAU)"
    W[f] = dict(word=w, ell=[r["ell_kAU"] for r in ap], edge=[bool(r["edge"]) for r in ap])
    P(f"  [{f}] {w}" + (": ell " + ", ".join(f"{r['ell_kAU']:.3f}{' (AT THE EDGE)' if r['edge'] else ''}" for r in ap) + " kAU" if ap else ""))
common = sorted(set(W["canonical"]["ell"]) & set(W["alt"]["ell"])); W["one_ell"] = common
P("  ONE ELL ON BOTH FOOTINGS: " + (", ".join(f"{e:.3f}" for e in common) + " kAU" + (" (AT THE EDGE on at least one footing)" if any(ROWS[f"{f}|{e!r}"]["edge"] for f in FOOT for e in common) else "") if common else "no"))
ns["kr"](3.5); RES.update(rows=ROWS, words=W, raw_fits=ns["R"], failed=FAILS, peak_rss_gb=ns["peak_gb"]())
P(f"\nfailed checks: {len(FAILS)} {FAILS}; peak RSS {ns['peak_gb']():.3f} GB")
json.dump(RES, open(os.path.join(HERE, "sfa1_a1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "sfa1_a1.out"), "w").write("\n".join(OUT) + "\n")
if os.path.exists(ns["CK"]): os.remove(ns["CK"])

#!/usr/bin/env python3
"""DR4VAR1: compact table of every build in out/ (pair count, sha256, cut-13 cones block, correlation coverage, fit lines),
the difference from the registered fit in units of the registered sigma_fit, and the twin checks. Writes summary.json.
usage (repo root): python3 -I -B closure_2026_12_03/DR4VAR1_registered_reported_variants/summarize.py"""
import json, re
from pathlib import Path

L = Path("closure_2026_12_03/DR4VAR1_registered_reported_variants")
O = L / "out"
REG = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
REG_N, REG_SHA = 7416, "43badf73ec687097dc86704e1d50af59937986f01d47ffe19eec28b4a04727b3"
FIT = re.compile(r"catalog \[a0 (canonical|alt footing)\] +gamma_inf = ([0-9.]+) \+- ([0-9.]+) +\(chi2/bin=([0-9.]+), bins=(\d+), kappa=([0-9.]+)\)")

rows = {}
for b in sorted(O.glob("*.build.out")):
    tag = b.name[:-len(".build.out")]
    t = b.read_text()
    if "build exit" not in t:
        continue                               # build still running
    i, j = t.find("{"), t.rfind("}")
    rep = json.loads(t[i:j + 1]) if i >= 0 else {}
    r = dict(n_pairs=rep.get("n_pairs"), sha256=(O / f"{tag}.sha256").read_text().strip() if (O / f"{tag}.sha256").exists() else None,
             build_exit=t.strip().splitlines()[-1], correlations=rep.get("correlations"), cut13=rep.get("cut13"),
             unimplementable=rep.get("unimplementable"))
    c = rep.get("cut13_cones") or {}
    r["cones"] = {k: c.get(k) for k in ("mode", "n_pairs", "n_covered", "n_missing", "missing_policy", "literal_flagged", "orbit_flagged",
                                        "n_flagged_cones", "n_flagged_fallback", "n_flagged_total")} if c else None
    a17 = O / f"{tag}.a17.json"
    if a17.exists():
        d = json.loads(a17.read_text())
        rd = d["report"]["a17_report"]["readings"].get(d["reading"], {}) if d.get("report") else {}
        r["a17_reading"] = d.get("reading")
        r["a17_rejected_candidates"] = rd.get("n_pairs_rejected")
    r["identical_to_registered"] = (r["sha256"] == REG_SHA)
    p = O / f"{tag}.pipeline.log"
    if p.exists():
        fits = {}
        for m in FIT.finditer(p.read_text()):
            ft = "canonical" if m.group(1) == "canonical" else "alt"
            if ft in fits:
                continue                       # first 'catalog' line per footing is the full-sample fit
            g, s = float(m.group(2)), float(m.group(3))
            g0, s0 = REG[ft]
            fits[ft] = dict(gamma=g, sigma_fit=s, chi2_bin=float(m.group(4)), bins=int(m.group(5)), kappa=float(m.group(6)),
                            delta=round(g - g0, 4), delta_over_sigma_fit_reg=round((g - g0) / s0, 2),
                            abs_delta_gt_sigma_fit=abs(g - g0) > s0)
        r["fits"] = fits
    rows[tag] = r

(L / "summary.json").write_text(json.dumps(rows, indent=1) + "\n")
print(f"{'tag':8s} {'N':>6s} {'dN':>5s} {'same':>5s} {'canonical (D/sf)':>24s} {'alt (D/sf)':>24s}  cones(miss/fb)  corr_uncov")
for tag, r in rows.items():
    f = r.get("fits") or {}
    fc = lambda k: (f"{f[k]['gamma']:.4f}+-{f[k]['sigma_fit']:.4f} ({f[k]['delta_over_sigma_fit_reg']:+.2f})" if k in f else "-")
    cn = r["cones"] or {}
    unc = sum(x.get("n_uncovered", 0) for x in (r["correlations"] or []))
    n = r["n_pairs"] if r["n_pairs"] is not None else -1
    print(f"{tag:8s} {n:6d} {n - REG_N:+5d} {str(r['identical_to_registered']):>5s} {fc('canonical'):>24s} {fc('alt'):>24s}  "
          f"{cn.get('n_missing', '-')}/{cn.get('n_flagged_fallback', '-')}  {unc}")

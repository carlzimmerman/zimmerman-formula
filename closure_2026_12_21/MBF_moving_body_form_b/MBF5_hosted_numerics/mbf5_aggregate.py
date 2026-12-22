#!/usr/bin/env python3
"""MBF5 aggregate: runs/*.json -> F_TABLE.tsv (every run, every graded radius), SYSTEMS.tsv (named systems, graded
set-up), mbf5_aggregate.out (controls H-C1 / H-C2 / H-C2b, words by the H5 lines, wide-binary gamma, cluster ordering).
Graded set-up: start S-EFE, res xlo, r_out 2000, a_body fixed, no variant tag, mu_K = 0. Sun and wide binary at the
graded g_ext 1.778e-10 m/s^2 (2.32e-10 as a sensitivity)."""
import glob
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SYS = json.load(open(os.path.join(HERE, "mbf5_systems.json")))["systems"]
MYR_PER_TM = {k: v["t_M_Myr"] for k, v in SYS.items()}
out = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    out.append(s)


def load():
    R = []
    for f in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
        d = json.load(open(f))
        d["_file"] = os.path.basename(f)
        R.append(d)
    return R


def sys_key(d):
    n = d["args"]["name"]
    base = {"pt_g1778": "Sun", "pt_g232": "Sun", "WB30": "WB"}.get(n, n)
    return f"{base}|{d['args']['footing']}"


def phys_r(d, r, k=None):
    k = k or sys_key(d)
    if k not in SYS:
        return ""
    s = SYS[k]
    if s["kind"] == "point":
        return "%.0f AU" % (float(r) * s["r_M_au"])
    return "%.1f pc" % (float(r) * s["r_M_pc"])


def write_ftable(R):
    cols = ["file", "name", "footing", "effect", "reading", "start", "sign", "x_e", "W", "res", "r_out", "variant",
            "mutate", "r_scaled", "r_phys", "static_extra_over_newton", "f_EFE_avg", "f_EFE_up", "f_EFE_down",
            "f_EFE_across", "f_iso_avg", "t_end", "t_f", "t_f_Myr", "r_s_scaled", "settled", "breakdown", "runtime_s"]
    rows = ["\t".join(cols)]
    for d in R:
        a = d["args"]
        if "series" not in d:
            rows.append("\t".join([d["_file"], a["name"], a["footing"], a["effect"], a["reading"], a["start"],
                                   str(a["sign"]), "%.4g" % a["xe"], "%.4g" % a["W"], a["res"], "%g" % a["rout"],
                                   a.get("tagx", ""), d["mutate"]] + ["START_FAILED: " + d["start_failed"]]))
            continue
        fin = d["final"]
        tm = MYR_PER_TM.get(sys_key(d), float("nan"))
        for r, fe in fin["f_efe"].items():
            ex = d["static"]["extra_over_newton_efe_avg"].get(r, d["static"]["extra_over_newton_efe_avg"].get(
                min(d["static"]["extra_over_newton_efe_avg"], key=lambda k: abs(float(k) - float(r)))))
            rows.append("\t".join([d["_file"], a["name"], a["footing"], a["effect"], a["reading"], a["start"],
                                   str(a["sign"]), "%.4g" % a["xe"], "%.4g" % a["W"], a["res"], "%g" % a["rout"],
                                   (a.get("tagx", "") + (" self" if a.get("amode") == "self" else "")).strip(),
                                   d["mutate"], "%.4f" % float(r), phys_r(d, r), "%.4f" % ex,
                                   "%.4f" % fe["avg"], "%.4f" % fe["up"], "%.4f" % fe["down"], "%.4f" % fe["across"],
                                   "%.4f" % fin["f_iso"][r]["avg"], "%.3g" % fin["t"], "%.3g" % d["t_f"][r],
                                   "%.3g" % (d["t_f"][r] * tm), "" if fin["r_s"] is None else "%.3g" % fin["r_s"],
                                   str(d["settled"]), "" if d["breakdown"] is None else d["breakdown"]["error"][:60],
                                   "%.0f" % d["runtime_s"]]))
    open(os.path.join(HERE, "F_TABLE.tsv"), "w").write("\n".join(rows) + "\n")


def graded(d):
    a = d["args"]
    return (a["start"] == "efe" and a["res"] == "xlo" and abs(a["rout"] - 2000) < 1 and a.get("amode", "fixed") == "fixed"
            and not a.get("tagx") and not a.get("muK") and d["mutate"] == "0" and "series" in d)


def find(R, **kw):
    res = []
    for d in R:
        a = d["args"]
        if all((abs(a[k] - v) < 1e-3 * max(1, abs(v)) if isinstance(v, float) else a[k] == v) for k, v in kw.items()):
            res.append(d)
    return res


def fvals(d, min_extra=0.1):
    """graded radii (static extra > 10 per cent of Newton) -> (f_EFE avg, f_iso avg)."""
    ex = d["static"]["extra_over_newton_efe_avg"]
    out_ = {}
    for r, fe in d["final"]["f_efe"].items():
        e = ex.get(r, ex[min(ex, key=lambda k: abs(float(k) - float(r)))])
        if e > min_extra:
            out_[r] = (fe["avg"], d["final"]["f_iso"][r]["avg"], e)
    return out_


def r_s_inner(d):
    """r_s on the body's own region: smallest fine radius beyond which the direction-averaged f_EFE stays < 0.5 out to
    five times the largest graded radius (beyond that, charge from upstream of the box falling past the body raises f;
    DEPARTURES 20). None if f >= 0.5 at the outer end of that range."""
    ff = d["final"].get("fine_final") or d.get("fine_final")
    if not ff:
        return None
    rmax = 5 * max(float(r) for r in d["final"]["f_efe"])
    rs = None
    for r in sorted((float(k) for k in ff), reverse=True):
        if r > rmax:
            continue
        v = ff[[k for k in ff if abs(float(k) - r) < 1e-9][0]]["f_efe"]["avg"]
        if v < 0.5:
            rs = r
        else:
            break
    return rs


def falling(d, r):
    """True if f_EFE avg at r has not risen over the last fifth of the run."""
    ser = [q for q in d["series"] if q["t"] >= 0.8 * d["final"]["t"]]
    if len(ser) < 2:
        return True
    return ser[-1]["f_efe"][r]["avg"] <= ser[0]["f_efe"][r]["avg"] + 0.01


def sys_word(fv, d=None):
    """H5 lines; a run that lost the hold solve is NOT EVALUABLE; an unsettled run is STRIPPED only if f is already
    below 0.5 and not rising, otherwise NOT SETTLED (KEPT needs a reached state)."""
    if not fv:
        return "NOT GRADED"
    fs = [v[0] for v in fv.values()]
    if d is not None and d.get("breakdown"):
        return "NOT EVALUABLE (hold solve lost at t %.3g t_M)" % d["breakdown"]["t"]
    if d is not None and not d["settled"]:
        if all(f < 0.5 for f in fs) and all(falling(d, r) for r in fv):
            return "STRIPPED"
        return "NOT SETTLED"
    if all(f >= 0.9 for f in fs):
        return "KEPT"
    if all(f < 0.5 for f in fs):
        return "STRIPPED"
    return "WEAKENED"


def main():
    R = load()
    write_ftable(R)
    P("MBF5 aggregate:", len(R), "run files")
    # ---------------- H-C1
    P("\n== H-C1 (host off) against MBF3's stored runs (1e11 Msun canonical, 230 km/s; 10 / 30 / 100 kpc)")
    m3 = os.path.join(HERE, "..", "MBF3_nonlinear_time", "runs")
    ref = {"MS": "point_M1e11_canonical_muK0_held2_w230_lo_rout20000.json",
           "SS": "point_M1e11_canonical_muK0_held1_w230_lo_rout20000_req300.json"}
    for rd, fn in ref.items():
        dd = find(R, effect="hc1", reading=rd)
        dd = [x for x in dd if x["mutate"] == "0"]
        if not dd:
            P(" ", rd, "not run")
            continue
        mine = dd[0]["final"]["f_efe"]
        theirs = json.load(open(os.path.join(m3, fn)))["final"]["f"]
        diffs = []
        for (rk, fe), kpc in zip(mine.items(), ("10.0", "30.0", "100.0")):
            for k in ("avg", "up", "down", "across"):
                diffs.append(abs(fe[k] - theirs[kpc][k]))
            P(f"  {rd} {kpc} kpc: MBF5 avg {fe['avg']:.4f} up {fe['up']:.4f} | MBF3 avg {theirs[kpc]['avg']:.4f} "
              f"up {theirs[kpc]['up']:.4f}")
        P(f"  {rd}: max |delta f| = {max(diffs):.2e} -> {'PASS' if max(diffs) <= 0.05 else 'FAIL'} (line 0.05)")
    for d in find(R, effect="hc1"):
        if d["mutate"] != "0":
            P("  MUTATE twin", d["mutate"], ":", d["breakdown"] and d["breakdown"]["error"][:70], "at t =",
              d["breakdown"] and round(d["breakdown"]["t"], 4), "t_M")
    # ---------------- H-C2
    P("\n== H-C2 (stream off, field on, body held at rest) against the static EFE truncation")
    for d in find(R, effect="hc2"):
        a = d["args"]
        if "series" not in d:
            P(f"  {a['name']} {a['footing']} {a['reading']} {a['start']}: START FAILED {d['start_failed'][:60]}")
            continue
        fv = fvals(d)
        dev = max([abs(v[0] - 1) for v in fv.values()] or [float("nan")])
        word = "REPRODUCES-STATIC" if dev <= 0.05 else "DIFFERS-FROM-STATIC"
        P(f"  {a['name']} {a['footing']} {a['reading']} start {a['start']} res {a['res']} mut {d['mutate']}: "
          f"f_EFE {[round(v[0], 3) for v in fv.values()]} max|f-1| {dev:.3f} -> {word}; t_end {d['final']['t']:.3g}, "
          f"settled {d['settled']}, breakdown {d['breakdown'] and d['breakdown']['error'][:50]}")
    # ---------------- effects, per system
    P("\n== Named systems (graded set-up). f_EFE avg at graded radii (static extra > 10 per cent of Newton)")
    names = ["Sun", "WB", "Pal3", "Pal4", "Pal14", "Crater", "Pyxis", "Draco", "Segue1"]
    rows = ["\t".join(["system", "footing", "reading", "effect", "sign", "start", "r_phys", "static_extra", "f_EFE_avg",
                       "f_iso_avg", "t_f_Myr", "r_s_phys", "settled", "word"])]
    words = {}
    for fo in ("canonical", "alt"):
        for n in names:
            k = f"{n}|{fo}"
            s = SYS[k]
            xe = s["xe_list"][0] if s["kind"] == "point" else s["xe"]
            for rd in ("MS", "SS", "SSm"):
                for eff, sg in (("ii", 1), ("i", 1), ("both", 1), ("both", -1)):
                    for st in ("efe", "iso"):
                        nm = ("pt_g1778" if eff == "ii" and s["kind"] == "point" else n)
                        core = "pass" if (rd != "MS" and eff in ("i", "both")) else "reflect"
                        cand = [d for d in find(R, name=nm, footing=fo, reading=rd, effect=eff, start=st)
                                if (eff == "ii" or d["args"]["sign"] == sg) and d["args"]["res"] == "xlo"
                                and d["args"].get("core", "reflect") == core
                                and abs(d["args"]["rout"] - 2000) < 1 and d["args"].get("amode", "fixed") == "fixed"
                                and d["args"].get("tagx", "") in ("", "long") and d["mutate"] == "0"
                                and abs(d["args"]["xe"] - xe) < 1e-3]
                        if not cand:
                            continue
                        # the longer sign -1 runs (tagx long) replace the short ones where present
                        cand.sort(key=lambda x: 0 if x["args"].get("tagx") == "long" else 1)
                        d = cand[0]
                        note = ""
                        # multi-stream with the stream at the record's W, point masses: run only to t = 3 (DEPARTURES 8);
                        # graded from the effect (ii) run, which it must match at common times
                        if rd == "MS" and eff == "both" and s["kind"] == "point" and "series" in d and not d["settled"]:
                            ref = [x for x in find(R, name="pt_g1778", footing=fo, reading="MS", effect="ii", start=st)
                                   if graded(x) and abs(x["args"]["xe"] - xe) < 1e-3]
                            if ref:
                                tl = d["final"]["t"]
                                sr = min(ref[0]["series"], key=lambda q: abs(q["t"] - tl))
                                dm = max(abs(v["avg"] - sr["f_efe"][min(sr["f_efe"], key=lambda k: abs(float(k) - float(r)))]["avg"])
                                         for r, v in d["final"]["f_efe"].items())
                                note = f" [from effect ii; MS both at t {tl:.3g} differs by <= {dm:.3f}]"
                                d = ref[0]
                        if "series" not in d:
                            rows.append("\t".join([n, fo, rd, eff, str(sg), st, "", "", "START FAILED", "", "", "", "",
                                                   "NOT EVALUABLE"]))
                            continue
                        # radii of this system only (pt runs carry the union of Sun and WB radii)
                        want = set("%.4f" % x for x in s["rgr_scaled"])
                        fv = {r: v for r, v in fvals(d).items() if "%.4f" % float(r) in want}
                        w = sys_word(fv, d) + note
                        if st == "efe":
                            words[(n, fo, rd, eff, sg)] = (w, fv, d)
                        tm = s["t_M_Myr"]
                        rs = r_s_inner(d)
                        rs_phys = "" if rs is None else (("%.0f_AU" % (rs * s["r_M_au"])) if s["kind"] == "point"
                                                         else ("%.1f_pc" % (rs * s["r_M_pc"])))
                        for r, (fe, fi, e) in fv.items():
                            rows.append("\t".join([n, fo, rd, eff, str(sg if eff != "ii" else 0), st,
                                                   phys_r(d, r, k).replace(" ", "_"), "%.3f" % e, "%.3f" % fe,
                                                   "%.3f" % fi, "%.3g" % (d["t_f"][r] * tm), rs_phys,
                                                   str(d["settled"]), w]))
    open(os.path.join(HERE, "SYSTEMS.tsv"), "w").write("\n".join(rows) + "\n")
    # markdown table for RESULT.md: S-EFE start, settled share at each graded radius
    md = ["| system | footing | r | static extra / Newton | MS both (= ii) | SS ii | SS both +1 | SS both -1 | SSm both +1 "
          "| t_f MS (Myr) | r_s MS | word MS / SS both +1 |", "|" + "---|" * 12]
    for fo in ("canonical", "alt"):
        for n in names:
            k = f"{n}|{fo}"
            s_ = SYS[k]
            base_ = words.get((n, fo, "MS", "both", 1)) or words.get((n, fo, "MS", "ii", 1))
            if not base_:
                continue
            _, fv0, d0 = base_
            if "series" not in d0:
                continue
            rs = r_s_inner(d0)
            rs_phys = "n/a" if rs is None else (("%.0f AU" % (rs * s_["r_M_au"])) if s_["kind"] == "point"
                                                 else ("%.1f pc" % (rs * s_["r_M_pc"])))
            for r, (fe, fi, e) in fv0.items():
                cells = []
                for key in ((n, fo, "SS", "ii", 1), (n, fo, "SS", "both", 1), (n, fo, "SS", "both", -1),
                            (n, fo, "SSm", "both", 1)):
                    rk = None
                    if key in words:
                        rk = next((k_ for k_ in words[key][1] if abs(float(k_) - float(r)) < 1e-3 * float(r)), None)
                    if rk is not None:
                        w_, fv_, d_ = words[key]
                        tagn = "" if d_["settled"] and not d_.get("breakdown") else (
                            " (lost t %.2g)" % d_["breakdown"]["t"] if d_.get("breakdown") else " (not settled)")
                        cells.append("%.3f%s" % (fv_[rk][0], tagn))
                    elif key in words:
                        cells.append(words[key][0][:28])
                    else:
                        cells.append("not run")
                w1 = (words.get((n, fo, "MS", "both", 1)) or words.get((n, fo, "MS", "ii", 1)))[0].split(" [")[0]
                w2 = words[(n, fo, "SS", "both", 1)][0] if (n, fo, "SS", "both", 1) in words else "not run"
                md.append(f"| {n} | {fo} | {phys_r(d0, r, k)} | {e:.3f} | {fe:.3f} | " + " | ".join(cells)
                          + f" | {d0['t_f'][r] * s_['t_M_Myr']:.3g} | {rs_phys} | {w1} / {w2} |")
    P("\n== Markdown table of the named systems (S-EFE start)")
    for line_ in md:
        P(line_)
    P("  per-system rows written to SYSTEMS.tsv")
    # lane words per reading / footing / effect
    P("\n== Words by the H5 lines (per reading and footing; KEPT needs f >= 0.9 at every graded radius of every system,"
      " STRIPPED f < 0.5 at every one)")
    for fo in ("canonical", "alt"):
        for rd in ("MS", "SS", "SSm"):
            for eff, sg in (("ii", 1), ("i", 1), ("both", 1), ("both", -1)):
                ws = {n: words[(n, fo, rd, eff, sg)][0] for n in names if (n, fo, rd, eff, sg) in words}
                if not ws:
                    continue
                graded_ws = [w.split(" [")[0] for w in ws.values() if w != "NOT GRADED"]
                bad = [n for n, w in ws.items() if w.startswith("NOT EVALUABLE") or w.startswith("NOT SETTLED")]
                if graded_ws and all(w == "KEPT" for w in graded_ws):
                    lw = "HOSTED-LAW-KEPT"
                elif graded_ws and all(w == "STRIPPED" for w in graded_ws):
                    lw = "HOSTED-LAW-STRIPPED"
                elif bad and all(w in ("STRIPPED",) or w.startswith("NOT ") for w in graded_ws):
                    lw = "NOT EVALUABLE for %s; the rest STRIPPED" % bad
                elif bad:
                    lw = "NOT EVALUABLE for %s; the rest mixed" % bad
                else:
                    lw = "HOSTED-LAW-WEAKENED"
                miss = [n for n in names if (n, fo, rd, eff, sg) not in words]
                P(f"  {fo:9s} {rd:3s} effect {eff:4s} sign {sg:+d}: {lw}  {ws}" + (f"  (not run: {miss})" if miss else ""))
    # wide binary gamma
    P("\n== Wide binaries (H5a): gamma_pred = g / g_N = 1 + f_EFE x (static extra), screen moved below 200 AU; "
      "with L* as adopted gamma_pred = 1 (hedgehog <= 5e-4)")
    DR4 = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
    for fo in ("canonical", "alt"):
        mu, sg_ = DR4[fo]
        for rd in ("MS", "SS", "SSm"):
            for eff, sg in (("ii", 1), ("both", 1), ("both", -1)):
                key = ("WB", fo, rd, eff, sg)
                if key not in words:
                    continue
                w, fv, d = words[key]
                parts = []
                if w.startswith("NOT EVALUABLE"):
                    P(f"  {fo} {rd} {eff} {sg:+d}: {w}; not graded")
                    continue
                for r, (fe, fi, e) in fv.items():
                    gam = 1 + fe * e
                    z = (gam - mu) / sg_
                    tag = "CONSISTENT" if abs(z) <= 2 else ("TENSION" if abs(z) <= 3 else "EXCLUDED")
                    parts.append(f"{phys_r(d, r, 'WB|' + fo)}: {gam:.3f} ({z:+.1f} sigma, {tag})")
                P(f"  {fo} {rd} {eff} {sg:+d}{' [NOT SETTLED]' if w == 'NOT SETTLED' else ''}: " + "; ".join(parts))
        stat = [f"{phys_r(None, r, 'WB|' + fo)} {1 + e:.3f}" for r, (_, _, e) in
                words[("WB", fo, "MS", "ii", 1)][1].items()] if ("WB", fo, "MS", "ii", 1) in words else []
        P(f"  {fo} static EFE truncation (no screen) for reference: {stat}; Newton 1.000 ({(1 - mu) / sg_:+.1f} sigma)")
    # cluster ordering
    P("\n== Clusters (H5c, POST HOC: the needed ordering was known from HSX5): f_EFE at r_h, settled state")
    for fo in ("canonical", "alt"):
        for rd in ("MS", "SS", "SSm"):
            for eff, sg in (("ii", 1), ("both", 1), ("both", -1)):
                vals, flag = {}, {}
                for n in ("Pal3", "Pal4", "Pal14", "Crater", "Pyxis"):
                    key = (n, fo, rd, eff, sg)
                    if key in words:
                        fv = words[key][1]
                        r0 = min(fv, key=float) if fv else None
                        vals[n] = fv[r0][0] if r0 else float("nan")
                        w_ = words[key][0]
                        flag[n] = ("" if not w_.startswith("NOT") else
                                   (" [lost]" if w_.startswith("NOT EVALUABLE") else " [not settled]"))
                if len(vals) < 5:
                    continue
                order = " < ".join(f"{n} {v:.3f}{flag[n]}" for n, v in sorted(vals.items(), key=lambda x: x[1]))
                ok = all(not flag[n] for n in ("Pal3", "Pal4", "Pal14"))
                need = vals["Pal3"] >= 0.5 and vals["Pal4"] < 0.5 and vals["Pal14"] < 0.5
                wd = ("ORDERS-AS-NEEDED" if need else "DOES-NOT-ORDER") if ok else "NOT EVALUABLE (Pal 3/4/14 not settled)"
                P(f"  {fo} {rd} {eff} {sg:+d}: {order} -> {wd}")
    # dwarfs and clusters: implied dispersion ratio at r_h, and time to strip (information)
    P("\n== Dispersion ratio at r_h implied by the settled pull, sqrt(g / g_static,EFE) (dex), and t_f (Myr); information")
    for fo in ("canonical", "alt"):
        for rd in ("MS", "SS", "SSm"):
            for eff, sg in (("ii", 1), ("both", 1), ("both", -1)):
                parts = []
                for n in ("Pal3", "Pal4", "Pal14", "Crater", "Pyxis", "Draco", "Segue1"):
                    key = (n, fo, rd, eff, sg)
                    if key not in words:
                        continue
                    w_, fv, d = words[key]
                    if not fv:
                        continue
                    if w_.startswith("NOT EVALUABLE"):
                        parts.append(f"{n} lost")
                        continue
                    nf = " not settled" if w_.startswith("NOT SETTLED") else ""
                    r0 = min(fv, key=float)
                    fe, fi, e = fv[r0]
                    ratio = math.sqrt(max(1 + fe * e, 1e-9) / (1 + e))
                    parts.append(f"{n} {math.log10(ratio):+.2f} dex (t_f {d['t_f'][r0] * SYS[n + '|' + fo]['t_M_Myr']:.0f}{nf})")
                if parts:
                    P(f"  {fo} {rd} {eff} {sg:+d}: " + "; ".join(parts))
    # ---------------- checks: convergence, core size, self acceleration, mu_K, pericentre, mutations, MS identity
    P("\n== Checks (effect (ii) alone, multi-stream, S-EFE unless stated): f_EFE avg at the graded radii, final")
    def line(d, lab):
        if "series" not in d:
            return f"  {lab}: START FAILED"
        fin = d["final"]["f_efe"]
        return (f"  {lab}: " + " ".join(f"{float(r):.3g}:{v['avg']:.3f}" for r, v in fin.items())
                + f" | t_end {d['final']['t']:.3g} settled {d['settled']} M_in {d['final']['M_in']:.4f}"
                + (f" BREAKDOWN {d['breakdown']['error'][:40]} at t {d['breakdown']['t']:.3g}" if d["breakdown"] else ""))
    for nm, xe in (("pt_g1778", 1.8995), ("Pal4", 0.092)):
        for d in find(R, name=nm, footing="canonical", effect="ii", reading="MS", start="efe"):
            a = d["args"]
            if abs(a["xe"] - xe) > 1e-3:
                continue
            lab = (f"{nm} res {a['res']} rout {a['rout']:g} rin {a['rin']:.3g} amode {a.get('amode', 'fixed')} "
                   f"muK {a.get('muK', 0):.2g} mut {d['mutate']} {a.get('tagx', '')}")
            P(line(d, lab))
    for d in R:
        a = d["args"]
        if a.get("tagx") == "peri":
            P(line(d, f"pericentre x_e {a['xe']:.3f}: {a['name']} {a['footing']}"))
    P("\n== Multi-stream with the stream (effect i alone and both) against effect (ii) alone at common times")
    for d in R:
        a = d["args"]
        if a["reading"] != "MS" or a["effect"] not in ("i", "both") or d["mutate"] != "0" or "series" not in d:
            continue
        nm = "pt_g1778" if a["kind"] == "point" else a["name"]
        ref = [x for x in find(R, name=nm, footing=a["footing"], effect="ii", reading="MS", start="efe")
               if x["args"]["res"] == a["res"] and abs(x["args"]["rout"] - a["rout"]) < 1 and not x["args"].get("tagx")
               and x["mutate"] == "0" and abs(x["args"]["xe"] - a["xe"]) < 1e-3 and "series" in x]
        if a["effect"] == "i":
            dev = max(abs(v["avg"] - 1) for v in d["final"]["f_efe"].values())
            P(f"  {a['name']} {a['footing']} MS effect i W {a['W']:.3g}: max|f - 1| = {dev:.2e} at t {d['final']['t']:.3g}")
            continue
        if not ref:
            continue
        rr = ref[0]
        tl = d["final"]["t"]
        sr = min(rr["series"], key=lambda q: abs(q["t"] - tl))
        dmax = 0.0
        for r, v in d["final"]["f_efe"].items():
            rk = min(sr["f_efe"], key=lambda k: abs(float(k) - float(r)))
            dmax = max(dmax, abs(v["avg"] - sr["f_efe"][rk]["avg"]))
        P(f"  {a['name']} {a['footing']} MS both sign {a['sign']:+d} W {a['W']:.3g}: |f(both) - f(ii)| max {dmax:.3f} "
          f"at t {tl:.3g} (ii at {sr['t']:.3g}); f(both) final " +
          " ".join(f"{float(r):.3g}:{v['avg']:.3f}" for r, v in d["final"]["f_efe"].items()))
    P("\n== Single-stream with the stream, reflecting core (variant; charge piles on the core)")
    for d in R:
        a = d["args"]
        if a["reading"] in ("SS", "SSm") and a["effect"] in ("i", "both") and a.get("core", "reflect") == "reflect" \
                and "series" in d and d["breakdown"]:
            b = d["breakdown"]
            P(f"  {a['name']} {a['footing']} {a['reading']} {a['effect']} {a['sign']:+d}: hold solve lost at t "
              f"{b['t']:.3g} t_M; last f " + " ".join(f"{float(r):.3g}:{v['avg']:.3f}" for r, v in b["f_efe_last"].items())
              + (f"; monopole flux {b['max_monopole_flux']:.3f} + host {b['host_flux']:.3f}; densest at r "
                 f"{b['r_max_density']:.3g}" if "max_monopole_flux" in b else ""))
    open(os.path.join(HERE, "mbf5_aggregate.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

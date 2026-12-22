#!/usr/bin/env python3
"""MBF7 aggregate: reads runs/*.json (this lane) and MBF5's stored runs (read only); applies the frozen lines of
../FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md C4 and C5 as written; writes mbf7_aggregate.out (stdout) and F_TABLE.tsv.

Per-system word (C5): STRIPPED if f_EFE < 0.5 at the graded radius (applied at every graded radius of the system),
KEPT if f_EFE >= 0.9 at every graded radius, settled, over >= 5 plunge t_f; PARTIAL otherwise.
Lane word per reading and footing over the systems whose static extra pull exceeds 10 per cent of Newton at the graded
radius. Information only; adopts nothing; moves no gate word; footings never pooled.
"""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MBF5R = os.path.join(HERE, "..", "MBF5_hosted_numerics", "runs")
SYS = json.load(open(os.path.join(HERE, "mbf7_systems.json")))
NAMES = ["WB", "Pal4", "Pal3", "Draco"]
FOS = ["canonical", "alt"]


def load_runs():
    R = {}
    for f in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
        d = json.load(open(f))
        d["_file"] = os.path.basename(f)
        R[os.path.basename(f)[:-5]] = d
    return R


def mbf5(name):
    p = os.path.join(MBF5R, name)
    return json.load(open(p)) if os.path.exists(p) else None


def rkey(series_entry_fe, r):
    """the key of radius r in a series' f_efe dict (MBF5 keys are rounded)."""
    best = min(series_entry_fe, key=lambda k: abs(float(k) - r))
    return best if abs(float(best) - r) <= 1e-3 * r else None


def f_at(run, r, t, comp="avg", exact=False):
    """f_EFE (component comp) at radius r and time t, linear in time between outputs; None outside the series
    (with exact=True: None unless the run has an output at t)."""
    S = run["series"]
    if not S:
        return None
    k = rkey(S[0]["f_efe"], r)
    if k is None:
        return None
    ts = [s["t"] for s in S]
    if t < ts[0] - 1e-9 or t > ts[-1] + 1e-9:
        return None
    for i in range(len(S)):
        if abs(ts[i] - t) <= 1e-9:
            return S[i]["f_efe"][k].get(comp)
        if ts[i] > t:
            if exact:
                return None
            a, b = S[i - 1], S[i]
            w = (t - a["t"]) / (b["t"] - a["t"])
            return (1 - w) * a["f_efe"][k][comp] + w * b["f_efe"][k][comp]
    return S[-1]["f_efe"][k].get(comp)


def t_end(run):
    return run["series"][-1]["t"] if run.get("series") else 0.0


def sysd(name, fo):
    return SYS["systems"][f"{name}|{fo}"]


def graded(name, fo):
    return sysd(name, fo)["rgr_scaled"]


def label(name, fo, r):
    d = sysd(name, fo)
    for rr, lab in zip(d["rgr_scaled"], d["rgr_lab"]):
        if abs(rr - r) <= 1e-6 * r:
            return lab
    return f"{r:.4g}"


def tf5_plunge(name, fo, r):
    d = sysd(name, fo)
    return d["tf"][label(name, fo, r)]["tf_c5"]


def mbf5_ii(name, fo):
    n = "pt_g1778" if name == "WB" else name
    xe = {"WB": {"canonical": "1.9", "alt": "1.572"}}.get(name, {}).get(fo)
    pat = os.path.join(MBF5R, f"{n}_{fo}_ii_MS_efe_sp1_xe*_W0_xlo_rout2000.json")
    fs = [f for f in glob.glob(pat) if xe is None or f"_xe{xe}_" in f]
    return json.load(open(fs[0])) if len(fs) == 1 else None


def mbf5_ss(name, fo):
    pat = os.path.join(MBF5R, f"{name}_{fo}_both_SS_efe_sp1_xe*_xlo_rout2000_corepass.json")
    fs = glob.glob(pat)
    return json.load(open(fs[0])) if len(fs) == 1 else None


def word(fs, settled, long_enough):
    if all(f is not None and f < 0.5 for f in fs):
        return "STRIPPED"
    if all(f is not None and f >= 0.9 for f in fs) and all(settled) and long_enough:
        return "KEPT"
    return "PARTIAL"


def find(R, **kw):
    out = []
    for tag, d in R.items():
        a = d.get("args", {})
        if d.get("mutate", "0") != kw.get("mutate", "0"):
            continue
        ok = kw.get("hold_maxit", 25) == a.get("hold_maxit", 25) and kw.get("retry", 0) == a.get("retry", 0)
        for k, v in kw.items():
            if k in ("mutate", "hold_maxit", "retry"):
                continue
            if k == "Omega":
                if abs(a.get("Omega", 0.0) - v) > 1e-9 * max(1.0, abs(v)):
                    ok = False
            elif a.get(k) != v:
                ok = False
        if ok:
            out.append(d)
    return out


def one(R, **kw):
    L = find(R, **kw)
    return L[0] if len(L) == 1 else None


def maxdev(run, Rg, comp="avg"):
    m = 0.0
    for s in run["series"]:
        for r in Rg:
            k = rkey(s["f_efe"], r)
            m = max(m, abs(s["f_efe"][k][comp] - 1.0))
    return m


ROWS = []


def row(**kw):
    ROWS.append(kw)


def main():
    R = load_runs()
    P = print
    P("MBF7 circular numerics: aggregate of runs/*.json (information only; adopts nothing; moves no gate word;")
    P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled). Shares f_EFE are direction-averaged Q(<r)/Q_EFE(<r).")
    P("")
    base_kw = dict(res="xlo", rout=2000.0, tagx="")

    # ------------------------------------------------------------------ C-C3 and mutation
    P("== C-C3 held at rest (Omega 0, push off, stream off, nphi 8): line max|f_EFE - 1| <= 0.05 (REPRODUCES-STATIC)")
    cc3_pass = {}
    for name in ("WB", "Pal4"):
        for fo in FOS:
            d = one(R, name=name, footing=fo, tagx="CC3")
            if d is None:
                P(f"  {name} {fo}: not run")
                continue
            Rg = graded(name, fo)
            m = maxdev(d, Rg)
            mc = max(maxdev(d, Rg, c) for c in d["series"][0]["f_efe"][rkey(d["series"][0]["f_efe"], Rg[0])])
            ok = m <= 0.05 and d["stop_reason"] == "tend"
            cc3_pass[(name, fo)] = ok
            P(f"  {name} {fo}: t_end {t_end(d):g} t_M, stop {d['stop_reason']}, max|f_avg - 1| = {m:.2e} "
              f"(any direction {mc:.2e}) -> {'REPRODUCES-STATIC' if ok else 'FAILS'}")
            for s_ in (d["series"][-1],):
                for r in Rg:
                    row(group="CC3", system=name, footing=fo, reading="MS", r=r, t=s_["t"],
                        f=s_["f_efe"][rkey(s_["f_efe"], r)]["avg"], note=f"maxdev {m:.2e}")
    P("== Mutation twin (MBF7_MUTATE=1: +grad Xi dropped) must FAIL C-C3 (max|f - 1| > 0.05 or hold solve lost)")
    for name in ("WB", "Pal4"):
        d = one(R, name=name, footing="canonical", tagx="CC3", mutate="1")
        if d is None:
            P(f"  {name} canonical: not run")
            continue
        Rg = graded(name, "canonical")
        m = maxdev(d, Rg) if d.get("series") else float("nan")
        lost = d["stop_reason"] == "hold solve lost"
        bites = lost or m > 0.05
        P(f"  {name} canonical MUTATE1: t_end {t_end(d):g}, stop {d['stop_reason']}, max|f_avg - 1| = {m:.3g}"
          f"{' (at t = %.4g)' % d['breakdown']['t'] if d.get('breakdown') else ''} -> "
          f"{'FAILS C-C3 as required (mutation bites)' if bites else 'PASSES C-C3: MUTATION DOES NOT BITE'}")
    P("")

    # ------------------------------------------------------------------ C-C1
    P("== C-C1 rotation off: line f_EFE within 0.05 of MBF5's plunge at the graded radii (same time) and the same word")
    cc1_ok = {}
    for fo in FOS:
        for name in NAMES:
            Rg = graded(name, fo)
            for rd in ("MS", "SS"):
                for nph in (1, 8):
                    d = one(R, name=name, footing=fo, reading=rd, tagx="CC1", nphi=nph)
                    if d is None:
                        if nph == 1 or (rd == "MS" and fo == "canonical" and name in ("WB", "Pal4")):
                            P(f"  {name} {fo} {rd} nphi {nph}: not run")
                        continue
                    ref = mbf5_ii(name, fo) if rd == "MS" else mbf5_ss(name, fo)
                    te = t_end(d)
                    if ref is not None:
                        te = min(te, t_end(ref))
                    if rd == "SS":
                        Rg_use = [r for r in d["args"]["rgr"]]
                    else:
                        Rg_use = Rg
                    diffs, fm, f5 = [], [], []
                    for r in Rg_use:
                        a_ = f_at(d, r, te)
                        b_ = f_at(ref, r, te) if ref is not None else None
                        fm.append(a_)
                        f5.append(b_)
                        if a_ is not None and b_ is not None:
                            diffs.append(abs(a_ - b_))
                        row(group="CC1", system=name, footing=fo, reading=rd, nphi=nph, r=r, t=te, f=a_,
                            f_mbf5=b_, diff=(None if a_ is None or b_ is None else a_ - b_))
                    g = graded(name, fo)
                    w7 = word([f_at(d, r, te) for r in g], [True], True)
                    w5 = word([f_at(ref, r, te) for r in g], [True], True) if ref is not None else None
                    mx = max(diffs) if diffs else float("nan")
                    hx = 0.0
                    if ref is not None:
                        for s_ in d["series"]:
                            for r in Rg_use:
                                b_ = f_at(ref, r, s_["t"], exact=True)
                                kk = rkey(s_["f_efe"], r)
                                a_ = s_["f_efe"][kk]["avg"] if kk is not None else None
                                if b_ is not None and a_ is not None:
                                    hx = max(hx, abs(a_ - b_))
                    ok = bool(diffs) and mx <= 0.05 and w7 == w5
                    cc1_ok[(name, fo, rd, nph)] = ok
                    P(f"  {name} {fo} {rd} nphi {nph}: compared at t = {te:g} t_M (MBF7 stop {d['stop_reason']}"
                      f"{', MBF5 ' + str(ref.get('breakdown', {}) and 'hold solve lost at %.4g' % ref['breakdown']['t']) if ref is not None and ref.get('breakdown') else ''}): "
                      f"f MBF7 {['%.4f' % x if x is not None else '-' for x in fm]} MBF5 "
                      f"{['%.4f' % x if x is not None else '-' for x in f5]} max|diff| {mx:.4f} (over the history {hx:.4f}); word {w7} / {w5} -> "
                      f"{'PASS' if ok else 'FAIL'}")
    P("")

    # ------------------------------------------------------------------ physical runs
    P("== Physical rate, effect (ii) (stream off; MS and SS are one computation here) and SS both effects (stream at w)")
    words = {}
    for kind, rd_list in (("ii", ("MS",)), ("both", ("SS",))):
        for fo in FOS:
            for name in NAMES:
                d_s = sysd(name, fo)
                Om = d_s["Omega_scaled"]
                if kind == "ii":
                    d = one(R, name=name, footing=fo, stream="off", push=1, nphi=8, Omega=Om, **base_kw)
                    ref5 = mbf5_ii(name, fo)
                    own = one(R, name=name, footing=fo, reading="MS", tagx="CC1", nphi=8)
                else:
                    d = one(R, name=name, footing=fo, stream="circ", reading="SS", nphi=8, Omega=Om, **base_kw)
                    ref5 = mbf5_ss(name, fo)
                    own = None
                key = (kind, name, fo)
                if d is None:
                    P(f"  [{kind}] {name} {fo}: not run")
                    words[key] = None
                    continue
                Rg = graded(name, fo)
                te = t_end(d)
                fin = d["series"][-1]
                fs, sets, lines = [], [], []
                tf5max = max(tf5_plunge(name, fo, r) for r in Rg)
                long_enough = te >= 5 * tf5max - 1e-9
                for r in Rg:
                    k = rkey(fin["f_efe"], r)
                    fe = fin["f_efe"][k]
                    fi = fin["f_iso"][k]["avg"]
                    st = d["settled"][str(r)] if str(r) in d["settled"] else list(d["settled"].values())[Rg.index(r)]
                    tf5 = d["t_f_c5"].get(str(r)) if str(r) in d["t_f_c5"] else list(d["t_f_c5"].values())[Rg.index(r)]
                    fp5 = f_at(ref5, r, te) if ref5 is not None else None
                    t5ref = None
                    if fp5 is None and ref5 is not None:
                        t5ref = t_end(ref5)
                        fp5 = f_at(ref5, r, t5ref)
                    fpo = f_at(own, r, te) if own is not None else None
                    fs.append(fe["avg"])
                    sets.append(st["settled"])
                    ex = d["static"]["extra_over_newton_efe_avg"]
                    exr = ex.get(str(r), list(ex.values())[Rg.index(r)])
                    lines.append(f"    {label(name, fo, r):>8}: f_EFE {fe['avg']:.4f} (front {fe.get('front', float('nan')):.3f}, "
                                 f"back {fe.get('back', float('nan')):.3f}, +y {fe.get('py', float('nan')):.3f}, "
                                 f"-y {fe.get('my', float('nan')):.3f}, z {fe.get('pz', float('nan')):.3f}); f_iso {fi:.4f}; "
                                 f"settled {st['settled']} (|df| over last plunge t_f {st['df_last_tf']:.4f}); t_f(C5) {tf5}; "
                                 f"plunge MBF5 {('%.4f' % fp5) if fp5 is not None else '-'}"
                                 f"{(' (MBF5 end t = %g)' % t5ref) if t5ref else ''} -> diff "
                                 f"{('%+.4f' % (fe['avg'] - fp5)) if fp5 is not None else '-'}; own rotation-off "
                                 f"{('%.4f' % fpo) if fpo is not None else '-'} -> diff "
                                 f"{('%+.4f' % (fe['avg'] - fpo)) if fpo is not None else '-'}; static extra/Newton {exr:.3f}")
                    row(group="PHYS_" + kind, system=name, footing=fo, reading=("MS=SS" if kind == "ii" else "SS"),
                        r=r, t=te, f=fe["avg"], front=fe.get("front"), back=fe.get("back"), py=fe.get("py"),
                        my=fe.get("my"), pz=fe.get("pz"), f_iso=fi, settled=st["settled"], df_last_tf=st["df_last_tf"],
                        t_f_c5=tf5, r_s=fin.get("r_s"), f_mbf5=fp5, diff=(None if fp5 is None else fe["avg"] - fp5),
                        f_own_plunge=fpo, diff_own=(None if fpo is None else fe["avg"] - fpo), extra_over_newton=exr)
                w = word(fs, sets, long_enough)
                if d["stop_reason"] == "hold solve lost" and w != "STRIPPED":
                    w = "NOT EVALUABLE (hold solve lost at t = %.4g with f_EFE >= 0.5)" % d["breakdown"]["t"]
                elif d["stop_reason"] not in ("tend", "gone and settled") and w != "STRIPPED":
                    w = "NOT EVALUABLE (stopped: %s)" % d["stop_reason"]
                ex_all = d["static"]["extra_over_newton_efe_avg"]
                named = all(v > 0.10 for v in ex_all.values())
                # the whole history: largest |f_circular(t) - f_plunge(t)| over the common output times
                hist = []
                for refx, labx in ((ref5, "MBF5"), (own, "own rotation-off")):
                    if refx is None:
                        continue
                    mx, at = 0.0, None
                    for s_ in d["series"]:
                        for r in Rg:
                            fp_ = f_at(refx, r, s_["t"], exact=True)
                            if fp_ is None:
                                continue
                            dv = abs(s_["f_efe"][rkey(s_["f_efe"], r)]["avg"] - fp_)
                            if dv > mx:
                                mx, at = dv, (s_["t"], label(name, fo, r))
                    hist.append(f"{labx} {mx:.4f} (at the times both runs printed)" + (f" (t = {at[0]:g}, {at[1]})" if at else ""))
                    row(group="HIST_" + kind, system=name, footing=fo, reading=("MS=SS" if kind == "ii" else "SS"),
                        t=(at[0] if at else None), diff=mx, note=f"max over history vs {labx}" + (f" at {at[1]}" if at else ""))
                lines.append("    largest |f_circular - f_plunge| over the history: " + ("; ".join(hist) if hist else "-")
                             + f"; (Omega t_f,settle)^2 = {max(sysd(name, fo)['tf'][label(name, fo, r)]['Omega_tf_settle'] for r in Rg) ** 2:.2e}")
                words[key] = (w, named, d["stop_reason"], te)
                P(f"  [{kind}] {name} {fo}: t_end {te:g} t_M (5 plunge t_f = {5 * tf5max:g}; stop {d['stop_reason']}"
                  f"{'; ' + d['breakdown']['error'] if d.get('breakdown') else ''}); r_s {fin.get('r_s')}; "
                  f"runtime {d['runtime_s']:.0f} s; word {w}{'' if named else ' (static extra <= 10% of Newton: not named)'}")
                for ln in lines:
                    P(ln)
    P("")
    P("== Lane words (C5), per reading and footing, over the systems whose static extra exceeds 10% of Newton")
    for fo in FOS:
        lws = {}
        for rd, kinds in (("MS", ("ii",)), ("SS", ("ii", "both"))):
            per = []
            missing = []
            for name in NAMES:
                ws = [words.get((k, name, fo)) for k in kinds]
                if any(w is None for w in ws):
                    missing.append(f"{name} ({', '.join(k for k, w in zip(kinds, ws) if w is None)})")
                    continue
                if not all(w[1] for w in ws):
                    continue
                lost = [k for k, w in zip(kinds, ws) if w[2] == "hold solve lost"]
                per.append((name, [w[0] for w in ws], lost))
            sw = [x for n, ws, lost in per for x in ws]
            if missing:
                lw = "NOT EVALUABLE (missing: " + "; ".join(missing) + ")"
            elif any(x.startswith("NOT EVALUABLE") for x in sw):
                lw = "NOT EVALUABLE (" + "; ".join(f"{n}: {x}" for n, ws, lost in per for x in ws
                                                   if x.startswith("NOT EVALUABLE")) + ")"
            elif sw and all(x == "STRIPPED" for x in sw):
                lw = "CIRCULAR-STRIPPED"
            elif sw and all(x == "KEPT" for x in sw):
                lw = "CIRCULAR-LAW-KEPT"
            else:
                lw = "CIRCULAR-PARTIAL"
            lws[rd] = lw
            P(f"  {fo:9s} {rd}: {lw}   per system ({'/'.join(kinds)}): " + "; ".join(
                f"{n} {'/'.join(ws)}{(' (hold solve lost in ' + ','.join(lost) + ')') if lost else ''}"
                for n, ws, lost in per))
        pair = {lws.get("MS"), lws.get("SS")}
        if pair == {"CIRCULAR-STRIPPED", "CIRCULAR-LAW-KEPT"}:
            P(f"  {fo:9s} -> SPLIT-BY-READING")
        else:
            P(f"  {fo:9s} -> not SPLIT-BY-READING (MS {lws.get('MS')}, SS {lws.get('SS')})")
    P("")

    # ------------------------------------------------------------------ solver check of a lost hold solve
    P("== Solver check of the lost hold solves (information): the same run with 200 hold iterations in place of 25")
    for d in [x for x in R.values() if x.get("args", {}).get("hold_maxit", 25) != 25]:
        a = d["args"]
        g = one(R, **{k: a[k] for k in ("name", "footing", "stream", "reading", "nphi", "res", "rout", "tagx")},
                Omega=a["Omega"])
        bt = d["breakdown"]["t"] if d.get("breakdown") else None
        gt = g["breakdown"]["t"] if g is not None and g.get("breakdown") else None
        P(f"  {a['name']} {a['footing']} {a['reading']} stream {a['stream']}: hold_maxit {a['hold_maxit']}: stop "
          f"{d['stop_reason']} at t = {bt} ({d['breakdown']['error'] if d.get('breakdown') else ''}); graded run "
          f"(25): stop {g['stop_reason'] if g else '-'} at t = {gt}; monopole flux needed "
          f"{d['breakdown'].get('max_monopole_flux', float('nan')):.3f} at r = {d['breakdown'].get('r_max_flux', float('nan')):.3g} "
          f"r_M, host share {d['breakdown'].get('host_flux', float('nan')):.3f} (cap 1 = a0)")
    P("")

    P("== Solver check of the lost hold solves (information): where stages 1-3 fail, retry with MBF5's plain Newton")
    P("   from the last step's solution (--retry 1; identical to the graded run until the first failure)")
    for d in [x for x in R.values() if x.get("args", {}).get("retry", 0)]:
        a = d["args"]
        g = one(R, **{k: a[k] for k in ("name", "footing", "stream", "reading", "nphi", "res", "rout", "tagx")},
                Omega=a["Omega"])
        gt = g["breakdown"]["t"] if g is not None and g.get("breakdown") else None
        same = None
        if g is not None:
            dd = 0.0
            for s_ in g["series"]:
                for s2 in d["series"]:
                    if abs(s2["t"] - s_["t"]) < 1e-9:
                        for k in s_["f_efe"]:
                            if k in s2["f_efe"]:
                                dd = max(dd, abs(s_["f_efe"][k]["avg"] - s2["f_efe"][k]["avg"]))
            same = dd
        P(f"  {a['name']} {a['footing']} {a['reading']} stream {a['stream']} nphi {a['nphi']}{' ' + a['tagx'] if a.get('tagx') else ''}: "
          f"stop {d['stop_reason']} at t = {d['series'][-1]['t']:.4g} t_M (retries {d['stats'].get('retry', 0)}, "
          f"recovered {d['stats'].get('retry_ok', 0)}); graded run stop {g['stop_reason'] if g else '-'} at t = {gt}; "
          f"largest |f diff| to it before its stop {same if same is None else '%.1e' % same}")
        Rg = [float(k) for k in d["series"][-1]["f_efe"]]
        P(f"     end f_EFE " + ", ".join(f"{r:.3g} r_M: {d['series'][-1]['f_efe'][rkey(d['series'][-1]['f_efe'], r)]['avg']:.4f}" for r in Rg)
          + "; t_f (C5) " + ", ".join(f"{(d.get('t_f_c5') or {}).get(k)}" for k in d["series"][-1]["f_efe"])
          + "; settled " + ", ".join(f"{((d.get('settled') or {}).get(k) or {}).get('settled') if isinstance((d.get('settled') or {}).get(k), dict) else (d.get('settled') or {}).get(k)}" for k in d["series"][-1]["f_efe"]))
        if a.get("tagx") == "CC1" and a["reading"] == "SS":
            ref = mbf5_ss(a["name"], a["footing"])
            if ref is not None:
                hx, nt = 0.0, 0
                for s_ in d["series"]:
                    for k in s_["f_efe"]:
                        b_ = f_at(ref, float(k), s_["t"], exact=True)
                        if b_ is not None:
                            hx, nt = max(hx, abs(s_["f_efe"][k]["avg"] - b_)), nt + 1
                P(f"     against MBF5's stored plunge (stream along the push): largest |f diff| over the history {hx:.4f} "
                  f"({nt} comparisons, to t = {ref['series'][-1]['t']:.3g} t_M)")
    P("")

    P("== Runs stopped by hand (no JSON; printed history in stopped_logs/, information only)")
    for fn, what in (("Pal4_canonical_SS_circ_np16_holdcheck.txt", "Pal 4 canonical, SS with both effects, nphi 16 (solver/grid check)"),
                     ("WB_canonical_boostN2.txt", "wide binary canonical, boost N = 2 (Omega_b 1.571, P_b 4 t_M)")):
        pth = os.path.join(HERE, "stopped_logs", fn)
        if not os.path.exists(pth):
            continue
        rows_ = [ln.split() for ln in open(pth) if ln.startswith("t ")]
        P(f"  {what}: printed to t = {rows_[-1][1]} t_M")
        for w in rows_:
            if float(w[1]) in (3.0, 3.5, 4.0, 4.5, 5.0, 5.5):
                P(f"     t = {w[1]}: f_EFE (graded radii) " + " / ".join(w[w.index('f_avg') + 1:]))
    P("")

    # ------------------------------------------------------------------ MS with the stream (wide binary)
    P("== MS with the host's charge streaming at w (wide binary, canonical): the stream's share")
    d = one(R, name="WB", footing="canonical", stream="circ", reading="MS", **base_kw)
    dii = one(R, name="WB", footing="canonical", stream="off", push=1, nphi=8,
              Omega=sysd("WB", "canonical")["Omega_scaled"], **base_kw)
    if d is None:
        P("  not run")
    else:
        te = t_end(d)
        diffs = [(r, f_at(d, r, te), f_at(dii, r, te) if dii else None) for r in graded("WB", "canonical")]
        P(f"  t_end {te:g} (stop {d['stop_reason']}): " + "; ".join(
            f"{label('WB', 'canonical', r)} with stream {a_:.4f}, effect (ii) {b_:.4f}, diff {a_ - b_:+.2e}"
            for r, a_, b_ in diffs if a_ is not None and b_ is not None))
        if dii is not None:
            hx, th, rh = 0.0, None, None
            for s_ in d["series"]:
                for r in graded("WB", "canonical"):
                    b_ = f_at(dii, r, s_["t"], exact=True)
                    kk = rkey(s_["f_efe"], r)
                    if b_ is not None and kk is not None and abs(s_["f_efe"][kk]["avg"] - b_) > hx:
                        hx, th, rh = abs(s_["f_efe"][kk]["avg"] - b_), s_["t"], r
            P(f"  largest |with stream - effect (ii)| at the times both printed: {hx:.4f} (t = {th}, "
              f"{label('WB', 'canonical', rh) if rh else '-'})")
    P("")

    # ------------------------------------------------------------------ boost scan
    P("== Boost scan (information only): P_b = N t_f,plunge, push g_ext, R0_b = g_ext / Omega_b^2, C and K on, T off")
    for key in ("WB|N20", "WB|N6", "WB|N2", "Pal4|N20", "Pal4|N6", "Pal4|N2"):
        b = SYS["boost"][key]
        name = key.split("|")[0]
        d = one(R, name=name, footing="canonical", tagx=f"boostN{b['N']}", Omega=b["Omega_b"])
        if d is None:
            P(f"  {key}: not run")
            continue
        te = t_end(d)
        fin = d["series"][-1]
        Rg = graded(name, "canonical")
        parts = []
        for r in Rg:
            k = rkey(fin["f_efe"], r)
            gs = d["static"]["g_static_efe"].get(str(r), list(d["static"]["g_static_efe"].values())[Rg.index(r)])
            om_r = math.sqrt(gs["avg"] / r)
            st = list(d["settled"].values())[Rg.index(r)]
            tf5 = list(d["t_f_c5"].values())[Rg.index(r)]
            ref = mbf5_ii(name, "canonical")
            fp = f_at(ref, r, te)
            if fp is None:
                fp = f_at(ref, r, t_end(ref))
            parts.append(f"{label(name, 'canonical', r)} f_EFE {fin['f_efe'][k]['avg']:.4f} (plunge MBF5 {fp:.4f}), "
                         f"settled {st['settled']}, t_f(C5) {tf5}, Omega_b/omega(r) {b['Omega_b'] / om_r:.3g}")
            row(group="BOOST", system=name, footing="canonical", reading="MS=SS", r=r, t=te,
                f=fin["f_efe"][k]["avg"], f_mbf5=fp, settled=st["settled"], t_f_c5=tf5,
                note=f"N {b['N']} Omega_b {b['Omega_b']:.4g} Omega_b/omega {b['Omega_b'] / om_r:.3g}")
        P(f"  {key}: Omega_b {b['Omega_b']:.4g}, P_b {b['P_b']:g}, R0_b {b['R0_b']:.4g}; ran {te:g} t_M = "
          f"{te / b['P_b']:.2f} P_b (stop {d['stop_reason']}; r_s {fin.get('r_s')}): " + "; ".join(parts))
    P("")

    # ------------------------------------------------------------------ C-C2, C-C4
    P("== C-C2 push off at the physical rate: line max|f_EFE - 1| <= 0.02")
    for name in ("WB", "Pal4", "Draco"):
        d = one(R, name=name, footing="canonical", tagx="CC2")
        if d is None:
            P(f"  {name}: not run")
            continue
        Rg = graded(name, "canonical")
        m = maxdev(d, Rg)
        P(f"  {name} canonical: t_end {t_end(d):g} t_M (physical run length {t_end(one(R, name=name, footing='canonical', stream='off', push=1, nphi=8, Omega=sysd(name, 'canonical')['Omega_scaled'], **base_kw) or {'series': []}):g}), "
          f"stop {d['stop_reason']}, max|f_avg - 1| = {m:.2e} -> {'PASS' if m <= 0.02 else 'FAIL'}")
    P("== C-C4 mirror Omega -> -Omega: line same f (direction average) to 1e-3 at equal times")
    for lab, tagm, Om, tagp in (("physical", "CC4", sysd("WB", "canonical")["Omega_scaled"], ""),
                                ("boost N = 6", "CC4boostN6", SYS["boost"]["WB|N6"]["Omega_b"], "boostN6")):
        dm = one(R, name="WB", footing="canonical", tagx=tagm, Omega=-Om)
        dp = one(R, name="WB", footing="canonical", tagx=tagp, Omega=Om, stream="off", push=1, nphi=8, res="xlo",
                 rout=2000.0)
        if dm is None or dp is None:
            P(f"  {lab}: not run")
            continue
        m, mside = 0.0, 0.0
        for s in dm["series"]:
            for r in graded("WB", "canonical"):
                fp = f_at(dp, r, s["t"])
                if fp is None:
                    continue
                m = max(m, abs(s["f_efe"][rkey(s["f_efe"], r)]["avg"] - fp))
                fpy = f_at(dp, r, s["t"], "py")
                mside = max(mside, abs(s["f_efe"][rkey(s["f_efe"], r)]["my"] - fpy))
        P(f"  {lab}: compared to t = {t_end(dm):g} t_M: max|f(-Omega) - f(+Omega)| = {m:.2e} -> "
          f"{'PASS' if m <= 1e-3 else 'FAIL'} (mirror of the sides: max|f_-y(-Omega) - f_+y(+Omega)| = {mside:.2e})")
    P("")

    # ------------------------------------------------------------------ convergence
    P("== Convergence (canonical, MS, physical rate): line |delta f| <= 0.03 against production at the compared radius")
    for name, rc in (("WB", graded("WB", "canonical")[1]), ("Pal4", graded("Pal4", "canonical")[0])):
        base_ = one(R, name=name, footing="canonical", stream="off", push=1, nphi=8,
                    Omega=sysd(name, "canonical")["Omega_scaled"], **base_kw)
        for lab, kw in (("nphi 16", dict(nphi=16, res="xlo", rout=2000.0)), ("lo (dln r 0.08, 32 theta)", dict(nphi=8, res="lo", rout=2000.0)),
                        ("box r_out 4000", dict(nphi=8, res="xlo", rout=4000.0))):
            d = one(R, name=name, footing="canonical", tagx="CONV", **kw)
            if d is None:
                if not (lab.startswith("box") and name != "WB"):
                    P(f"  {name} {lab}: not run")
                continue
            if base_ is None:
                P(f"  {name} {lab}: production run missing")
                continue
            te = min(t_end(d), t_end(base_))
            parts = []
            for r in graded(name, "canonical"):
                a_, b_ = f_at(d, r, te), f_at(base_, r, te)
                parts.append(f"{label(name, 'canonical', r)} {a_:.4f} vs {b_:.4f} (delta {a_ - b_:+.4f})")
                row(group="CONV", system=name, footing="canonical", reading="MS=SS", r=r, t=te, f=a_, f_prod=b_,
                    diff=a_ - b_, note=lab)
            dc = abs(f_at(d, rc, te) - f_at(base_, rc, te))
            hx, th = 0.0, None
            for s_ in d["series"]:
                if s_["t"] > te + 1e-9:
                    continue
                b_ = f_at(base_, rc, s_["t"], exact=True)
                kk = rkey(s_["f_efe"], rc)
                if b_ is not None and kk is not None and abs(s_["f_efe"][kk]["avg"] - b_) > hx:
                    hx, th = abs(s_["f_efe"][kk]["avg"] - b_), s_["t"]
            P(f"  {name} {lab} at t = {te:g} t_M: " + "; ".join(parts) + f" -> compared radius |delta| {dc:.4f} "
              f"{'PASS' if dc <= 0.03 else 'FAIL'} (largest over the history at the compared radius {hx:.4f}, t = {th})")
    P("")

    # ------------------------------------------------------------------ core scan
    P("== Core scan (information): wide binary, canonical, physical rate, against MBF5's plunge core scan")
    for rin, f5 in ((0.15, "pt_g1778_canonical_ii_MS_efe_sp1_xe1.9_W0_xlo_rout2000_rin015.json"),
                    (0.1, "pt_g1778_canonical_ii_MS_efe_sp1_xe1.9_W0_xlo_rout2000_rin010.json")):
        d = one(R, name="WB", footing="canonical", tagx=f"rin{rin:g}")
        if d is None:
            P(f"  r_in {rin}: not run")
            continue
        ref = mbf5(f5)
        te = t_end(d)
        if ref is not None:
            te = min(te, t_end(ref))
        parts = []
        for r in graded("WB", "canonical"):
            a_ = f_at(d, r, te)
            b_ = f_at(ref, r, te) if ref else None
            parts.append(f"{label('WB', 'canonical', r)} {a_:.4f} (plunge {('%.4f' % b_) if b_ is not None else '-'})")
        P(f"  r_in {rin} r_M at t = {te:g} (stop {d['stop_reason']}): " + "; ".join(parts))
    P("")

    # ------------------------------------------------------------------ table
    cols = ["group", "system", "footing", "reading", "nphi", "r", "t", "f", "front", "back", "py", "my", "pz", "f_iso",
            "settled", "df_last_tf", "t_f_c5", "r_s", "f_mbf5", "diff", "f_own_plunge", "diff_own", "f_prod",
            "extra_over_newton", "note"]
    with open(os.path.join(HERE, "F_TABLE.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for rw in ROWS:
            vals = []
            for c in cols:
                v = rw.get(c)
                if isinstance(v, float):
                    v = f"{v:.6g}"
                vals.append("" if v is None else str(v))
            fh.write("\t".join(vals) + "\n")
    P(f"F_TABLE.tsv: {len(ROWS)} rows")


if __name__ == "__main__":
    sys.exit(main())

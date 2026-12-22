#!/usr/bin/env python3
"""MBF9 aggregate: reads runs/*.json and applies the frozen words of FROZEN_CRITERIA_START_AND_ISOLATED_ADDENDUM.md
part A (A3, A4) mechanically, as CANDIDATES section 4 states. Writes mbf9_aggregate.out and mbf9_aggregate.json
(mbf9_aggregate_MUTATE.* for the mutation twin's runs). Information only; kappa = 1/2, 5.41 and L* FITTED; footings
never pooled."""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SYS = json.load(open(os.path.join(HERE, "mbf9_systems.json")))["systems"]
# MBF5's S-REL targets at the graded radius (MBF5 RESULT: selfb point 0.240 at 10 kAU canonical, fixed-a alt 0.202;
# Pal 4 and Pal 3 bare 0.000 on both footings); word STRIPPED for all
REL_TARGET = {("WB", "canonical"): 0.237, ("WB", "alt"): 0.202, ("Pal4", "canonical"): 0.000,
              ("Pal4", "alt"): 0.000, ("Pal3", "canonical"): 0.000, ("Pal3", "alt"): 0.000}
GAMMA_STATIC = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
DR4 = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
OUT = []


def say(*x):
    OUT.append(" ".join(str(v) for v in x))


def hosted_word(f):
    if f is None:
        return "n/a"
    return "KEPT" if f >= 0.9 else ("STRIPPED" if f < 0.5 else "WEAKENED")


def form_word(f):
    if f is None:
        return "n/a"
    return "FORMATION-GATHERS" if f >= 0.5 else ("FORMATION-PARTIAL" if f >= 0.1 else "FORMATION-EMPTY")


def key_of(a):
    return (a["sys"], a["screen"], a["footing"], a["reading"], a["start"], a.get("R", "rtlaw"), a.get("pert", "none"),
            float(a.get("T", 10.0)), a.get("bracket", "i"), bool(a.get("stream", False)), a.get("res", "xlo"),
            float(a.get("rin_fac", 0.0)), a.get("tagx", ""))


def near(dct, r):
    """value of a {radius-string: value} map at the key nearest to r (relative 1e-3)"""
    if not dct:
        return None
    best = min(dct, key=lambda k: abs(float(k) - r))
    return dct[best] if abs(float(best) - r) <= 1e-3 * max(1.0, r) else None


def load(mut):
    runs = {}
    for p in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
        b = os.path.basename(p)
        if b.startswith("relax_") or "_test" in b or "_diag" in b or "_firsttry" in b or "_t0" in b:
            continue
        if ("_MUTATE" in b) != mut:
            continue
        d = json.load(open(p))
        runs[key_of(d["args"])] = d
    return runs


def status(d):
    if d.get("start_failed"):
        return "START FAILED: " + d["start_failed"]
    if d.get("not_constructible"):
        return "NOT CONSTRUCTIBLE: " + d["reason"]
    if d.get("breakdown"):
        return "BREAKDOWN at t %.3g: %s" % (d["breakdown"].get("t", -1), d["breakdown"].get("error"))
    return "ok"


def sysd(d):
    return SYS[f'{d["args"]["sys"]}|{d["args"]["footing"]}']


def run_len_tf(d):
    s = d.get("series") or []
    if not s:
        return 0.0
    return s[-1]["t"] / sysd(d)["t_f"]


def graded(d):
    return sysd(d)["r_graded"]


def fefe_end(d, r=None):
    s = d.get("series") or []
    if not s:
        return None
    return near(s[-1]["f_efe"], graded(d) if r is None else r)


def cof_word(d):
    """A3 per-system word for an S-COF run; returns (word, numbers)"""
    st = status(d)
    if st != "ok" and not st.startswith("BREAKDOWN"):
        return "S-COF NOT CONSTRUCTED (" + st + ")", {}
    info = d.get("info", {})
    R = info.get("R")                 # the nominal R: the run samples f_rel at R/2 and R (R_eff is D's grid face)
    s = d["series"]
    sd = sysd(d)
    rin = d["grid"]["r_in"] if isinstance(d.get("grid"), dict) and "r_in" in d["grid"] else None
    core2 = 2 * rin if rin else None
    radii = [R / 2, R] + [r for r in sd["rgr_scaled"] if r < R]
    fr_min = {}
    for r in radii:
        vals = [near(rec.get("f_rel") or {}, r) for rec in s]
        vals = [v for v in vals if v is not None]
        fr_min[r] = min(vals) if vals else None
    fr_end = {r: near(s[-1].get("f_rel") or {}, r) for r in radii}
    tf = sd["t_f"]
    T = s[-1]["t"]
    re_end = s[-1].get("r_e")
    re_prev = None
    for rec in s:
        if rec["t"] <= T - tf + 1e-9:
            re_prev = rec.get("r_e")
    t_half = {}
    for r in radii:
        th = None
        for rec in s:
            v = near(rec.get("f_rel") or {}, r)
            if v is not None and v < 0.5:
                th = round(rec["t"] / tf, 2)
                break
        t_half[f"{r:.4g}"] = th
    nums = dict(R=R, run_tf=round(T / tf, 2), t_f_rel_below_half_in_tf=t_half,
                f_rel_min={f"{r:.4g}": fr_min[r] for r in radii},
                f_rel_end={f"{r:.4g}": fr_end[r] for r in radii}, r_e_end=re_end, r_e_one_tf_before=re_prev,
                two_core_radii=core2, a_over_gext_end=s[-1].get("a_over_gext"), status=st)
    # fine radii at the end, beyond 2 core radii
    ff = d.get("fine_final") or {}
    beyond = [v["f_rel"] for k, v in ff.items() if core2 and float(k) > core2 and v.get("f_rel") is not None]
    nums["fine_f_rel_beyond_2core_max"] = max(beyond) if beyond else None
    long_enough = T / tf >= 10 - 1e-6
    if st == "ok" and long_enough and all(fr_min[r] is not None and fr_min[r] >= 0.9 for r in radii):
        return "COFALLING-PERSISTS", nums
    if beyond and max(beyond) < 0.5:
        return "COFALLING-UNSTABLE", nums
    if fr_end[R] is not None and fr_end[R] < 0.5 and re_end is not None and re_prev is not None and core2:
        settled = abs(re_end - re_prev) <= 0.1 * re_end
        nums["r_e_settled"] = settled
        nums["r_e_rate_per_tf"] = re_end - re_prev
        if settled and re_end >= core2:
            return f"COFALLING-ERODES-TO-r (r_e* = {re_end:.4g})", nums
    return "no A3 word", nums


def stability(base, pert):
    """A3 stability class from a perturbed run against the unperturbed S-COF run"""
    if base is None or pert is None:
        return "NOT RUN", {}
    if status(pert) not in ("ok",) and not status(pert).startswith("BREAKDOWN"):
        return "NOT EVALUABLE (" + status(pert) + ")", {}
    R = base["info"].get("R")
    radii = [R / 2, R, graded(base)]
    bt = {round(rec["t"], 3): rec for rec in base["series"]}
    deltas = []          # (t, {radius: abs change of f_rel against the unperturbed run})
    for rec in pert["series"]:
        b = bt.get(round(rec["t"], 3))
        if b is None:
            continue
        dd = {}
        for r in radii:
            x, y = near(rec.get("f_rel") or {}, r), near(b.get("f_rel") or {}, r)
            if x is not None and y is not None:
                dd[r] = abs(x - y)
        if dd:
            deltas.append((rec["t"], dd))
    if not deltas:
        return "NOT EVALUABLE (no common times)", {}
    d0 = deltas[0][1]
    # growth: a change above 0.1 that is larger than the kick itself at that radius (the kick at t = 0 is not growth)
    grow = [(t, r, v) for t, dd in deltas[1:] for r, v in dd.items() if v > 0.1 and v > d0.get(r, 0.0)]
    dmax = max(grow, key=lambda x: x[2])[2] if grow else max(max(dd.values()) for _, dd in deltas[1:] or deltas)
    dlast = max(deltas[-1][1].values())
    wb, _ = cof_word(base)
    wp, _ = cof_word(pert)
    new_erosion = wb.startswith("COFALLING-PERSISTS") and not wp.startswith("COFALLING-PERSISTS")
    tf = sysd(base)["t_f"]
    nums = dict(kick_at_t0={f"{r:.4g}": round(v, 4) for r, v in d0.items()},
                largest_growth=(None if not grow else dict(t_tf=round(max(grow, key=lambda x: x[2])[0] / tf, 2),
                                                           r=round(max(grow, key=lambda x: x[2])[1], 4),
                                                           delta=round(dmax, 4))),
                last_delta=round(dlast, 4), last_common_t_tf=round(deltas[-1][0] / tf, 2), word_base=wb, word_pert=wp)
    if grow or new_erosion:
        return "UNSTABLE", nums
    if dlast <= 0.02:
        return "STABLE", nums
    return "MARGINAL", nums


def hold_check(d):
    if d is None:
        return None, "NOT RUN"
    if status(d) != "ok":
        return None, status(d)
    dev = 0.0
    for rec in d["series"]:
        for r in sysd(d)["rgr_scaled"]:
            v = near(rec["f_efe"], r)
            if v is not None:
                dev = max(dev, abs(v - 1.0))
    return dev, ("PASS" if dev <= 0.02 and run_len_tf(d) >= 10 - 1e-6 else "FAIL")


def main(mut=False):
    runs = load(mut)
    res = dict(controls={}, cof={}, stability={}, formation={}, slow={}, lane={}, gamma_pred=[], checks={}, info={})
    say("MBF9 phase 1 aggregate" + (" (MUTATION TWIN: +grad Xi force on the charge dropped)" if mut else ""))
    say("runs read:", len(runs))
    systems = [("WB", "bare"), ("Pal4", "bare"), ("Pal4", "Lstar"), ("Pal3", "Lstar")]
    for reading in ("MS", "SS"):
        for fo in ("canonical", "alt"):
            say("")
            say(f"==================== reading {reading}, footing {fo} ====================")
            ends = []   # (system label, start label, f_EFE at graded radius at the end, status)
            missing = []
            rel_word = {}
            for sysn, scr in systems + [("Pal3", "bare")]:
                lab = f"{sysn} {scr}"
                k = lambda start, R="rtlaw", pert="none", T=10.0, br="i": (sysn, scr, fo, reading, start, R, pert, T,
                                                                          br, False, "xlo", 0.0, "")
                hold = runs.get(k("hold"))
                rel = runs.get(k("rel"))
                if hold is not None or rel is not None:
                    dev, hw = hold_check(hold)
                    fr = fefe_end(rel) if rel is not None and status(rel) == "ok" else None
                    tgt = REL_TARGET.get((sysn, fo)) if scr == "bare" and reading == "MS" else None
                    ctrl = None
                    if tgt is not None and fr is not None:
                        ctrl = "PASS" if abs(fr - tgt) <= 0.05 and hosted_word(fr) == hosted_word(tgt) else "FAIL"
                    rel_word[lab] = hosted_word(fr)
                    say(f"[{lab}] held at rest: max |f_EFE - 1| at graded radii = "
                        f"{dev if dev is None else round(dev, 4)} -> {hw}; S-REL f_EFE(graded, end) = "
                        f"{None if fr is None else round(fr, 4)} ({hosted_word(fr)}), run {run_len_tf(rel) if rel else 0:.2f}"
                        f" t_f" + (f"; MBF5 target {tgt:.3f}: control {ctrl}" if tgt is not None else "")
                        + ("" if rel is None or status(rel) == "ok" else f"; S-REL {status(rel)}"))
                    res["controls"][f"{reading}|{fo}|{lab}"] = dict(hold_dev=dev, hold=hw, rel_f=fr, rel_target=tgt,
                                                                   rel_control=ctrl, rel_word=hosted_word(fr))
                if sysn == "Pal3" and scr == "bare":
                    continue
                # S-COF per R
                for R in ("rtlaw", "rt"):
                    d = runs.get(k("cof", R))
                    if d is None:
                        say(f"[{lab}] S-COF R={R}: NOT RUN")
                        missing.append(f"{lab} S-COF R={R} not run")
                        continue
                    w, nums = cof_word(d)
                    fe = fefe_end(d) if status(d) == "ok" else None
                    resid = d.get("info", {}).get("residual")
                    rstiff = d.get("info", {}).get("residual_with_stiffness")
                    if rstiff is None and scr == "Lstar":
                        pz = os.path.join(HERE, "runs", d["tag"] + "_stiffres_t0.json")
                        if os.path.exists(pz):
                            rstiff = json.load(open(pz))["info"].get("residual_with_stiffness")
                    say(f"[{lab}] S-COF R={R}: {w}; f_EFE(graded, end) = {fe if fe is None else round(fe, 4)}; "
                        f"{json.dumps(nums)}")
                    if resid:
                        say(f"      residual at release (in g_ext): {json.dumps(resid)}; a_body0 formula "
                            f"{d['info'].get('a_body0_formula')}, back-reaction a0 {d['info'].get('backreaction_a0')}")
                    if rstiff:
                        say(f"      residual at release with the stiffness force (in g_ext): {json.dumps(rstiff)}")
                    res["cof"][f"{reading}|{fo}|{lab}|{R}"] = dict(word=w, nums=nums, f_efe_end=fe, residual=resid,
                                                                   residual_with_stiffness=rstiff)
                    if fe is not None:
                        ends.append((lab, f"S-COF R={R}", fe))
                    elif not w.startswith("S-COF NOT CONSTRUCTED"):
                        missing.append(f"{lab} S-COF R={R}: {status(d)}")
                    else:
                        ends.append((lab, f"S-COF R={R} (not constructed)", None))
                prim = "rtlaw" if scr == "bare" else "rt"
                base = runs.get(k("cof", prim))
                for pert in ("p1", "p2"):
                    pd = runs.get(k("cof", prim, pert))
                    if base is not None and status(base) != "ok":
                        sw, sn = "NOT EVALUABLE (S-COF not constructed)", {}
                    else:
                        sw, sn = stability(base, pd)
                    say(f"[{lab}] stability {pert} (R={prim}): {sw} {json.dumps(sn)}")
                    res["stability"][f"{reading}|{fo}|{lab}|{pert}"] = dict(word=sw, nums=sn)
                if reading == "MS":
                    d = runs.get(k("cofr", prim))
                    if d is not None:
                        w, nums = cof_word(d)
                        fe = fefe_end(d) if status(d) == "ok" else None
                        say(f"[{lab}] S-COF-R (relaxed 0.25 t_f, R={prim}): {w}; f_EFE(graded, end) = {fe}; "
                            f"residual after relaxation {json.dumps(d.get('info', {}).get('residual_after_relax'))}")
                        res["cof"][f"{reading}|{fo}|{lab}|{prim}|relaxed"] = dict(word=w, nums=nums, f_efe_end=fe)
                        if fe is not None:
                            ends.append((lab, "S-COF-R", fe))
                for T in (10.0, 30.0):
                    d = runs.get(k("slow", T=T))
                    if d is None:
                        if T == 10.0:
                            missing.append(f"{lab} S-SLOW T=10 not run")
                        continue
                    fe = fefe_end(d) if status(d) == "ok" else None
                    say(f"[{lab}] S-SLOW T={T:g} t_f: f_EFE(graded, end) = {fe if fe is None else round(fe, 4)} "
                        f"({hosted_word(fe)}), a/g_ext end {d['series'][-1].get('a_over_gext') if d.get('series') else None}"
                        + ("" if status(d) == "ok" else f"; {status(d)}"))
                    res["slow"][f"{reading}|{fo}|{lab}|T{T:g}"] = dict(f_efe_end=fe, status=status(d))
                    if fe is not None:
                        ends.append((lab, f"S-SLOW T={T:g}", fe))
                    else:
                        missing.append(f"{lab} S-SLOW T={T:g}: {status(d)}")
                for st, br in (("form1", "i"), ("form2", "i"), ("form2", "ii")):
                    for T in (10.0, 30.0):
                        if st == "form2" and T == 30.0:
                            continue
                        d = runs.get(k(st, T=T, br=br))
                        if d is None:
                            if T == 10.0:
                                missing.append(f"{lab} {st} {br} not run")
                            continue
                        fe = fefe_end(d) if status(d) == "ok" else None
                        lbl = f"S-FORM1 T={T:g}" if st == "form1" else f"S-FORM2 bracket {br}"
                        say(f"[{lab}] {lbl}: f_EFE(graded, end) = {fe if fe is None else round(fe, 4)} -> "
                            f"{form_word(fe)}" + ("" if status(d) == "ok" else f"; {status(d)}"))
                        res["formation"][f"{reading}|{fo}|{lab}|{lbl}"] = dict(f_efe_end=fe, word=form_word(fe),
                                                                              status=status(d))
                        if fe is not None:
                            ends.append((lab, lbl, fe))
                        else:
                            missing.append(f"{lab} {lbl}: {status(d)}")
            # lane word
            keeps = [(l, s_, f) for (l, s_, f) in ends if f is not None and f >= 0.5]
            keeps_dep = [(l, s_, f) for (l, s_, f) in keeps if rel_word.get(l) == "STRIPPED"]
            # an R choice that cannot be built is reported; S-COF of a system is missing only if no R choice was built
            notcon = []
            for l in sorted(set(l for (l, s_, f) in ends)):
                cof_rows = [(s_, f) for (ll, s_, f) in ends if ll == l and s_.startswith("S-COF R=")]
                if cof_rows and all(f is None for _, f in cof_rows):
                    notcon.append((l, "S-COF: no R choice can be built (" + ", ".join(s_ for s_, _ in cof_rows) + ")"))
            built_not = [f"{l} {s_}" for (l, s_, f) in ends if f is None]
            if built_not:
                say("not constructed (reported): " + "; ".join(built_not))
            if keeps_dep:
                lw = "START-DEPENDENT: " + "; ".join(f"{l} {s_} f_EFE {f:.3f}" for l, s_, f in keeps_dep)
            elif missing or notcon:
                lw = ("NOT EVALUABLE: missing " + "; ".join(missing + [f"{l} {s_}" for l, s_ in notcon])
                      + ("; every start that ran ends with f_EFE < 0.5 at the graded radius" if not keeps else ""))
            elif not keeps:
                lw = "START-INDEPENDENT-STRIPPED"
            else:
                lw = "NOT EVALUABLE: a start keeps the law where S-REL is not STRIPPED: " + str(keeps)
            say(f"LANE WORD ({reading}, {fo}): {lw}")
            res["lane"][f"{reading}|{fo}"] = lw
            # A4
            for (l, s_, f) in keeps:
                if l.startswith("WB"):
                    lo, hi = GAMMA_STATIC[fo]
                    mu, sg = DR4[fo]
                    g_lo, g_hi = 1 + f * (lo - 1), 1 + f * (hi - 1)
                    z = [abs(g - mu) / sg for g in (g_lo, g_hi)]
                    gw = ["CONSISTENT" if zz <= 2 else ("TENSION" if zz <= 3 else "EXCLUDED") for zz in z]
                    say(f"A4 POST HOC ({reading}, {fo}, {s_}): gamma_pred(10 kAU) = [{g_lo:.4f}, {g_hi:.4f}] "
                        f"against DR4 {mu} +- {sg}: {gw}")
                    res["gamma_pred"].append(dict(reading=reading, footing=fo, start=s_, f_efe=f,
                                                  gamma=[g_lo, g_hi], words=gw))
    # checks and information runs
    say("")
    say("==================== convergence checks and information runs ====================")
    for kk, d in sorted(runs.items(), key=lambda x: str(x[0])):
        sysn, scr, fo, reading, start, R, pert, T, br, stream, resn, rinf, tagx = kk
        if resn == "xlo" and rinf == 0.0 and not stream:
            continue
        fe = fefe_end(d) if status(d) == "ok" else None
        base = runs.get((sysn, scr, fo, reading, start, R, pert, T, br, False, "xlo", 0.0, ""))
        fb = fefe_end(base) if base is not None and status(base) == "ok" else None
        extra = ""
        if start in ("cof", "cofr"):
            w, nums = cof_word(d)
            extra = f"; word {w}; f_rel_end {nums.get('f_rel_end')}"
        say(f"[{sysn} {scr} {fo} {reading} {start} R={R} res={resn} rin_fac={rinf:g} stream={stream}] "
            f"f_EFE(graded, end) = {fe}, default run {fb}, run {run_len_tf(d):.2f} t_f; {status(d)}{extra}")
        res["checks"][str(kk)] = dict(f_efe_end=fe, default=fb, status=status(d))
    suf = "_MUTATE" if mut else ""
    with open(os.path.join(HERE, f"mbf9_aggregate{suf}.out"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    with open(os.path.join(HERE, f"mbf9_aggregate{suf}.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("\n".join(OUT))


if __name__ == "__main__":
    main(mut=(len(sys.argv) > 1 and sys.argv[1] == "mutate"))

#!/usr/bin/env python3
"""MBF11 B-3 aggregate: reads runs/*.json (written by mbf11_calib.py / mbf11_run.py) and checks the drain against the
B-2 scalings t_f = 2.3 sqrt(2 r / g_X) and r_s = r_X (CANDIDATES.md section 3), within a factor 2.
Writes mbf11_calib_aggregate.out / .json. Information only: B-3 changes no B3 word. mu_K = 0; P9 not evaluated.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; the charge is cold dark energy, never a particle."""
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.dont_write_bytecode = True
sys.path.insert(0, HERE)
import mbf11_calib as CB  # noqa: E402

OUT = open(os.path.join(HERE, "mbf11_calib_aggregate.out"), "w")


def say(s=""):
    print(s)
    OUT.write(str(s) + "\n")


GYR_S = 3.15576e16
C_TF = 2.3
runs = {}
for fn in sorted(glob.glob(os.path.join(HERE, "runs", "*.json"))):
    d = json.load(open(fn))
    runs[d["tag"]] = d
say("MBF11 B-3 calibration aggregate (CANDIDATES.md section 3; MBF5's core and driver, copied)")
say(f"runs read: {len(runs)}")
RES = dict(runs={}, scaling={}, mutation={}, audit={})


def body_of(d):
    return d["args"]["name"], d["args"]["footing"]


def tM_gyr(name, foot):
    return CB.body_params(name, foot)["tM_Myr"] / 1000.0


for tag, d in runs.items():
    a = d["args"]
    name, foot = body_of(d)
    xe = a["xe"]
    Rg = [float(r) for r in a["rgr"]]
    rX = Rg[2]
    S = d["series"]
    tm = tM_gyr(name, foot)
    held = d["static"]["held_charge_efe"]
    row = dict(body=name, footing=foot, mode=a["amode"], res=a["res"], rout=a["rout"], mutate=d["mutate"], xe=xe,
               t_M_Gyr=tm, tend=a["tend"], tend_Gyr=a["tend"] * tm, held_charge=held, T3_rate=1.0 / (1.0 + held),
               runtime_s=d.get("runtime_s"), breakdown=d.get("breakdown"), t_last=S[-1]["t"], radii={})
    for k, r in zip(("0.25", "0.5", "1", "2", "3"), Rg):
        key = str(r)
        tf_pred = C_TF * math.sqrt(2.0 * r / xe)
        first = next((s["t"] for s in S if s["f_efe"][key]["avg"] < 0.5), None)
        fmin = min(s["f_efe"][key]["avg"] for s in S)
        fin = d["final"]["f_efe"][key]["avg"]

        def f_at(tg):
            if tg > S[-1]["t"]:
                return None
            s = min(S, key=lambda s_: abs(s_["t"] - tg))
            return s["f_efe"][key]["avg"]
        row["radii"][k] = dict(r=r, r_over_rX=r / rX, tf_pred=tf_pred, tf_pred_Gyr=tf_pred * tm, first_below_half=first,
                               tf_run_settle=d["t_f"][key] if fin < 0.5 else None, f_min=fmin, f_final=fin,
                               f_10Gyr=f_at(10.0 / tm), f_3Gyr=f_at(3.0 / tm))
    ab = [s["a_body"] / xe for s in S]
    row["a_body_over_g"] = dict(first=ab[0], min=min(ab), final=ab[-1], mean_last_quarter=sum(ab[3 * len(ab) // 4:]) / len(ab[3 * len(ab) // 4:]))
    row["r_s_final"] = d["final"]["r_s"]
    row["V_over_xe_t_final"] = d["final"]["V"] / (xe * d["final"]["t"])
    if "P_charge" in S[-1]:
        # momentum audit (added after the main runs kept the charge; DEPARTURES): U1 T3 says the unit of baryons and
        # their own charge gains momentum M_b g t (M_b = 1, all at rest at t = 0); fluid 0 is the galaxy's own charge,
        # fluid 1 the uniform cosmic charge filling the box (rho_unif), whose momentum is reported apart
        au = []
        for s in S[1:]:
            gt = xe * s["t"]
            au.append(dict(t=s["t"], unit=(s["P_baryons"] + s["P_charge"][0]) / gt, baryons=s["P_baryons"] / gt,
                           own_charge=s["P_charge"][0] / gt, uniform_charge=s["P_charge"][1] / gt,
                           v_own_over_T3=(s["P_charge"][0] / s["own_charge_in_box"]) / (gt / (1 + held)),
                           shift_note=None))
        # displacement of the baryons and of the own charge's centre of momentum (trapezoid over the outputs)
        xb, xc = 0.0, 0.0
        for s0, s1 in zip(S[:-1], S[1:]):
            dt = s1["t"] - s0["t"]
            xb += 0.5 * dt * (s0["V"] + s1["V"])
            vc0 = s0["P_charge"][0] / s0["own_charge_in_box"]
            vc1 = s1["P_charge"][0] / s1["own_charge_in_box"]
            xc += 0.5 * dt * (vc0 + vc1)
        row["audit"] = au
        row["travel_end"] = dict(baryons=xb, own_charge_mean=xc, rX=rX)
        # the uniform charge's momentum against the frame speed V: a fixed share of M_uniform V is a lag of the uniform
        # stream on the grid (a discretisation effect, uniform, so it does not gravitate), not a force
        Mu = d["rho_unif"] * 4.0 / 3.0 * math.pi * (d["grid"]["r_out"] ** 3 - d["grid"]["r_in"] ** 3)
        sh = [s["P_charge"][1] / (Mu * s["V"]) for s in S[1:]]
        row["uniform_lag_share"] = dict(M_uniform=Mu, min=min(sh), max=max(sh))
    RES["runs"][tag] = row

say("")
say("PER RUN (f_EFE direction-averaged; t in t_M; graded radii r_X x 0.25, 0.5, 1, 2, 3)")
for tag, row in RES["runs"].items():
    say("")
    say(f"{tag}")
    say(f"  {row['body']} {row['footing']}: mode {row['mode']}, res {row['res']}, box {row['rout']:.0f} r_M, mutate {row['mutate']}, "
        f"x_e {row['xe']:.5f}, t_M {row['t_M_Gyr'] * 1000:.2f} Myr, run to {row['tend']:.0f} t_M = {row['tend_Gyr']:.2f} Gyr, "
        f"wall {row['runtime_s']:.0f} s, breakdown {row['breakdown']}")
    say(f"  held charge at t = 0: {row['held_charge']:.3f} M_b; T3 fall rate of the whole unit M_b/(M_b + M_tau) = {row['T3_rate']:.4f} g")
    say(f"  a_body / g: start {row['a_body_over_g']['first']:.4f}, min {row['a_body_over_g']['min']:.4f}, "
        f"mean of the last quarter {row['a_body_over_g']['mean_last_quarter']:.4f}, final {row['a_body_over_g']['final']:.4f}; "
        f"V / (g t) at the end {row['V_over_xe_t_final']:.4f}; r_s at the end {row['r_s_final']}")
    say(f"  {'r/r_X':>6s} {'r':>8s} {'tf_pred':>8s} {'(Gyr)':>7s} {'first f<0.5':>12s} {'f_min':>7s} {'f(3Gyr)':>8s} {'f(10Gyr)':>9s} {'f_final':>8s}")
    for k, v in row["radii"].items():
        fx = lambda x: "  -   " if x is None else f"{x:.3f}"
        say(f"  {v['r_over_rX']:6.2f} {v['r']:8.3f} {v['tf_pred']:8.1f} {v['tf_pred_Gyr']:7.2f} {str(v['first_below_half']):>12s} "
            f"{v['f_min']:7.3f} {fx(v['f_3Gyr']):>8s} {fx(v['f_10Gyr']):>9s} {v['f_final']:8.3f}")
    if "audit" in row:
        au = row["audit"]
        pick = [au[i] for i in sorted({0, 4, len(au) // 16, len(au) // 8, len(au) // 4, len(au) // 2, 3 * len(au) // 4, len(au) - 1})]
        say("  momentum audit, in units of M_b g t (U1 T3: the unit of baryons and own charge gains exactly 1):")
        for p in pick:
            say(f"    t {p['t']:6.1f}: unit {p['unit']:.4f} (baryons {p['baryons']:.4f}, own charge {p['own_charge']:.4f}); "
                f"own charge's mean speed / T3's {p['v_own_over_T3']:.3f}; uniform cosmic charge in the box {p['uniform_charge']:+.3f}")
        dev = [abs(p["unit"] - 1) for p in au if p["t"] <= 100.0]
        say(f"    largest |unit - 1| up to 100 t_M: {max(dev):.4f}; at the end {abs(au[-1]['unit'] - 1):.4f}")
        ul = row["uniform_lag_share"]
        say(f"    the uniform charge's momentum is {ul['min']:.5f} to {ul['max']:.5f} of M_uniform V at every output (M_uniform = {ul['M_uniform']:.0f} M_b "
            f"in the box): a fixed lag of the uniform stream on the grid, proportional to the frame speed, not a force")
        tr = row["travel_end"]
        say(f"    distance travelled by the end: baryons {tr['baryons']:.1f} r_M ({tr['baryons'] / tr['rX']:.2f} r_X), the own charge's mean "
            f"{tr['own_charge_mean']:.1f} r_M ({tr['own_charge_mean'] / tr['rX']:.2f} r_X); a point falling at g the whole time: "
            f"{0.5 * row['xe'] * row['tend'] ** 2:.0f} r_M")

# ---------------------------------------------------------------- the scaling check (main runs)
say("")
say("=" * 110)
say("THE SCALING CHECK: t_f(run)/t_f(pred) in [0.5, 2] at graded radii >= r_X where f drains below 0.5; the main runs are")
say("the frozen calibration (released at 1.191e-12 m/s^2); the others are information")
say("r_s(run)/r_X in [0.5, 2]")
say("=" * 110)
INFO = ("_readingI", "_sparcmed", "_fixed", "_between")
for tag, row in sorted(RES["runs"].items(), key=lambda kv: (not kv[0].endswith("_main"), kv[0])):
    if not (tag.endswith("_main") or tag.endswith(INFO)) or row["mutate"] != "0":
        continue
    probs, notes, dirs = [], [], set()
    for k in ("1", "2", "3"):
        v = row["radii"][k]
        if v["first_below_half"] is None:
            ratio_lo = row["t_last"] / v["tf_pred"]
            probs.append(f"r = {k} r_X: f never below 0.5 (min {v['f_min']:.3f}) by {row['t_last']:.0f} t_M = {ratio_lo:.1f} t_f(pred)")
            if ratio_lo >= 2:
                dirs.add("kept")
        else:
            rt = v["first_below_half"] / v["tf_pred"]
            if 0.5 <= rt <= 2:
                notes.append(f"r = {k} r_X: first f < 0.5 at {rt:.2f} t_f(pred)")
            else:
                probs.append(f"r = {k} r_X: first f < 0.5 at {rt:.2f} t_f(pred)")
                dirs.add("faster" if rt < 0.5 else "slower")
    rs = row["r_s_final"]
    inner = row["radii"]["0.5"]
    if inner["first_below_half"] is not None:
        probs.append(f"r = 0.5 r_X: f < 0.5 from {inner['first_below_half']:.0f} t_M (deeper than the r_t edge)")
        dirs.add("deeper")
    if rs is None:
        probs.append("r_s: none at the end (f is not below 0.5 all the way out)")
    elif not (0.5 <= rs / row["radii"]["1"]["r"] <= 2):
        probs.append(f"r_s / r_X = {rs / row['radii']['1']['r']:.2f}")
    if not probs:
        word = "SCALING-HOLDS"
    elif "kept" in dirs and not (dirs - {"kept"}):
        word = "SCALING-FAILS (the charge is kept: the drain is slower and shallower than the bound)"
    elif row["breakdown"] is not None and not any(row["radii"][k]["first_below_half"] for k in ("1", "2", "3")):
        word = f"NOT SETTLED (the run stopped at t = {row['breakdown']['t']:.1f} t_M, before f fell below 0.5)"
    elif dirs:
        word = "SCALING-FAILS (" + ", ".join(sorted(dirs)) + ")"
    else:
        word = "SCALING-FAILS (r_s not defined)" if rs is None else "SCALING-FAILS"
    if row["breakdown"] is not None and not word.startswith("NOT SETTLED"):
        word += f"; run stopped at {row['breakdown']['t']:.1f} t_M ({row['breakdown']['error'][:40]})"
    which = "graded calibration" if tag.endswith("_main") else "information"
    RES["scaling"][tag] = dict(word=word, failures=probs, within=notes, kind=which)
    say(f"  [{which}] {row['body']} {row['footing']:9s} x_e {row['xe']:.5f} ({row['mode']}, held charge {row['held_charge']:.2f} M_b): {word}")
    for p in probs + notes:
        say(f"      {p}")

# ---------------------------------------------------------------- checks
say("")
say("CHECKS (canonical, Milky-Way-like unless stated)")
base = next((r for t, r in RES["runs"].items() if r["body"] == "MW" and r["footing"] == "canonical" and t.endswith("_main")), None)
for tag, row in RES["runs"].items():
    if tag.endswith("_main") or base is None:
        continue
    if row["mutate"] != "0":
        continue
    if row["body"] != base["body"] or row["footing"] != base["footing"] or abs(row["xe"] - base["xe"]) > 1e-9:
        continue
    d = {k: row["radii"][k]["f_final"] - base["radii"][k]["f_final"] for k in row["radii"]}
    say(f"  {tag}: f_final minus the main run's: " + ", ".join(f"{k} r_X {v:+.4f}" for k, v in d.items())
        + f"; held charge {row['held_charge']:.3f}; a_body/g final {row['a_body_over_g']['final']:.4f}")
    RES.setdefault("checks", {})[tag] = d

say("")
say("MUTATION 2 (grad Xi_ext dropped from the charge's force law, in the body frame the charge falls with the body): f must stay >= 0.99")
for tag, row in RES["runs"].items():
    if row["mutate"] == "0":
        continue
    fmin = min(v["f_min"] for v in row["radii"].values())
    bit = fmin >= 0.99
    RES["mutation"][tag] = dict(f_min=fmin, bites=bit)
    say(f"  {tag}: lowest f at any graded radius {fmin:.4f} over {row['tend']:.0f} t_M: " + ("THE MUTATION BITES (no drain without the push)" if bit else "DID NOT BITE"))
json.dump(RES, open(os.path.join(HERE, "mbf11_calib_aggregate.json"), "w"), indent=1, default=float)
OUT.close()

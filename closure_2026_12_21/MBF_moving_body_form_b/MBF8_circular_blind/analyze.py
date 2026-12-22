#!/usr/bin/env python3
"""MBF8: tables from out/*.json -> RESULT_TABLES.md and summary.json (small, committed)."""
import glob, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
AU, PC, YR = 1.495978707e11, 3.0856775814913673e16, 3.15576e7

R = {}
for f in sorted(glob.glob(os.path.join(OUT, "*.json"))):
    try:
        d = json.load(open(f))
    except Exception:
        continue
    if "tag" in d:
        R[d["tag"]] = d


def plunge_tag(tag):
    parts = tag.split("_")
    if parts[0] == "C" and len(parts) >= 4:
        rd = parts[3]
        rd = "MS" if rd.startswith("MS") else rd
        return f"P_{parts[1]}_{parts[2]}_{rd}"
    return None


def series(d, i):
    t = np.array(d["record"]["t"])
    f = np.array([x[i] for x in d["record"]["f_efe"]])
    return t, f


def settled(d, window):
    ci = d["inputs"]["compared"]
    out = []
    for i in range(len(d["f_efe_final"])):
        t, f = series(d, i)
        if f[-1] < 0.05:
            out.append(True)
            continue
        m = t >= t[-1] - window
        out.append(bool(np.max(np.abs(f[m] - f[-1])) <= 0.02))
    return out



def same_t_diff(d1, d2, i):
    """max abs(f1 - f2) over common times, evaluated at the times of the sparser record (its own values, not
    interpolated) with the denser record interpolated: long runs keep 400 records, and the charge's oscillation
    (period about 0.1 t_M at the wide binary) is aliased if a sparse record is interpolated."""
    t1, f1 = series(d1, i)
    t2, f2 = series(d2, i)
    sp1 = np.median(np.diff(t1)) if len(t1) > 1 else 0
    sp2 = np.median(np.diff(t2)) if len(t2) > 1 else 0
    if sp1 >= sp2:
        tt = t1[t1 <= t2[-1]]
        return float(np.max(np.abs(np.interp(tt, t1, f1) - np.interp(tt, t2, f2)))) if len(tt) else None
    tt = t2[t2 <= t1[-1]]
    return float(np.max(np.abs(np.interp(tt, t1, f1) - np.interp(tt, t2, f2)))) if len(tt) else None

def phys_t(d, t):
    return None if t is None else t * d["inputs"]["tM_s"] / YR


def phys_r(d, r):
    if r is None:
        return None
    rm = d["inputs"]["rM_m"]
    return r * rm / (1e3 * AU) if d["inputs"]["system"] == "WB" else r * rm / PC


def word(d, window, t_f_plunge, prefix="CIRCULAR-"):
    ci = d["inputs"]["compared"]
    f = d["f_efe_final"]
    st = settled(d, window)
    if f[ci] < 0.5:
        return prefix + "STRIPPED"
    if all(x >= 0.9 for x in f) and all(st) and (t_f_plunge is None or d["t_end"] >= 5 * t_f_plunge):
        return prefix + "LAW-KEPT"
    return prefix + "PARTIAL"


rows = []
summary = {}
for tag, d in R.items():
    S = d["inputs"]
    ci = S["compared"]
    pt = plunge_tag(tag)
    tfp = None
    if pt and pt in R and R[pt]["t_f"][ci] is not None:
        tfp = R[pt]["t_f"][ci]
    if tag.startswith("P_") and d["t_f"][ci] is not None:
        tfp = d["t_f"][ci]
    window = tfp if tfp is not None else S["t_est"]
    st = settled(d, window)
    w = word(d, window, tfp, prefix="plunge " if tag.startswith("P_") else "CIRCULAR-")
    r_min = d["r_list"][0]
    rs_note = None
    if d["r_s"] is not None and abs(d["r_s"] - r_min) < 1e-9:
        rs_note = "at or below the smallest listed radius (charge below half at every listed radius)"
    elif d["r_s"] is not None and d.get("r_s_over_core") is not None and d["r_s_over_core"] < 2:
        rs_note = "set by the core (r_s < 2 r_c)"
    diff = None
    if pt and pt in R:
        diff = [a - b for a, b in zip(d["f_efe_final"], R[pt]["f_efe_final"])]
        # difference at the same times (interpolated), over the common span
        dmax = [same_t_diff(d, R[pt], i) for i in range(len(d["f_efe_final"]))]
    else:
        dmax = None
    ent = dict(tag=tag, system=S["system"], footing=S["footing"], reading=d["spec"]["reading"], mode=d["spec"]["mode"],
               stream=d["spec"].get("stream"), grid=d["grid_shape"], radii=S["radii"],
               radii_phys=[phys_r(d, r) for r in S["radii"]],
               f_efe=d["f_efe_final"], f_iso=d["f_iso_final"], settled=st, t_f=d["t_f"],
               t_f_yr=[phys_t(d, x) for x in d["t_f"]], t_f_over_test=d["t_f_over_test"],
               r_s=d["r_s"], r_s_phys=phys_r(d, d["r_s"]), r_s_over_core=d.get("r_s_over_core"), r_s_note=rs_note,
               r_min_phys=phys_r(d, r_min), stalled=d.get("stalled"),
               t_end=d["t_end"], t_end_over_tfp=(d["t_end"] / tfp if tfp else None), t_f_plunge=tfp,
               word=w if tag.startswith(("C_", "CV_", "CORE", "B6", "CC4", "P_")) else None,
               f_minus_plunge_final=diff, max_abs_f_minus_plunge_same_t=dmax,
               core_share=[d["Q_core_share"][j] for j in [int(np.argmin(abs(np.array(d["r_list"]) - r))) for r in S["radii"]]],
               static_extra_over_newton=d["static_extra_over_newton"], absorbed=d["absorbed"], outflow=d["outflow"],
               hold_unsolvable_steps=d.get("hold_unsolvable_steps"), hold_unsolvable_t=d.get("hold_unsolvable_t"),
               wall_s=d["wall_s"], steps=d["steps"], Omega=S["Omega"], w=S["w"], t_est=S["t_est"],
               Omega_SI=S["Omega_SI"], P_Myr=S["P_s"] / YR / 1e6, w_kms=S["w_SI"] / 1e3, tM_yr=S["tM_s"] / YR,
               rhoG_SI=S["rhoG_SI"], mutate=d.get("mutate"))
    if d["record"].get("stream_share"):
        ent["stream_share_max"] = float(np.max(np.abs(np.array(d["record"]["stream_share"]))))
    if tag.startswith("CC3"):
        F = np.array(d["record"]["f_efe"])
        ent["max_abs_f_minus_1"] = float(np.max(np.abs(F - 1)))
    if tag.startswith("CC2"):
        F = np.array(d["record"]["f_efe"])
        ent["max_abs_f_minus_1"] = float(np.max(np.abs(F - 1)))
    summary[tag] = ent

# pair comparisons
pairs = {}


def cmp(a, b):
    if a not in R or b not in R:
        return None
    out = [same_t_diff(R[a], R[b], i) for i in range(len(R[a]["f_efe_final"]))]
    fin = []
    for i in range(len(R[a]["f_efe_final"])):
        t1, f1 = series(R[a], i)
        t2, f2 = series(R[b], i)
        te = min(t1[-1], t2[-1])
        fin.append(float(np.interp(te, t1, f1) - np.interp(te, t2, f2)))
    te = min(R[a]["record"]["t"][-1], R[b]["record"]["t"][-1])
    return {"max_abs_delta_same_t": out, "delta_at_common_end": fin, "common_end_over_test": te / R[a]["inputs"]["t_est"]}


pairs["mirror_phys_WB"] = cmp("C_WB_can_MS", "CC4_WB_can_MS_mirror")
pairs["mirror_boost_PAL4"] = cmp("B6_PAL4_can_MS", "B6_PAL4_can_MS_mirror")
pairs["fine_WB"] = cmp("CV_fine_WB_can_MS", "C_WB_can_MS")
pairs["fine_PAL4"] = cmp("CV_fine_PAL4_can_MS", "C_PAL4_can_MS")
pairs["box2_WB"] = cmp("CV_box2_WB_can_MS", "C_WB_can_MS")
pairs["core015_vs_core025_fine_WB"] = cmp("CORE015_fine_WB_can_MS", "CV_fine_WB_can_MS")
pairs["dt05_WB"] = cmp("DT05_WB_can_MS", "C_WB_can_MS")
pairs["MSstream_vs_mirror_WB"] = cmp("C_WB_can_MSstream", "CC4_WB_can_MS_mirror")
pairs["stream_MS_WB"] = cmp("C_WB_can_MSstream", "C_WB_can_MS")
for sysn in ("WB", "PAL4"):
    for foot in ("can", "alt"):
        pairs[f"MS_vs_SSoff_{sysn}_{foot}"] = cmp(f"C_{sysn}_{foot}_MS", f"C_{sysn}_{foot}_SSoff")
summary["_pairs"] = pairs

# a run stopped by hand has no JSON; its log line every ~20 s carries t/t_est and f_EFE at the graded radii
import re


def log_series(tag):
    p = os.path.join(OUT, "logs", tag + ".log")
    if not os.path.exists(p):
        return None
    T, F = [], []
    for line in open(p, errors="ignore"):
        m = re.match(r"step \d+ t/t_est ([0-9.]+) .*?f_EFE \[([^\]]+)\]", line)
        if m:
            T.append(float(m.group(1)))
            F.append([float(x) for x in m.group(2).split()])
    return (np.array(T), np.array(F)) if T else None


if "CORE015_fine_WB_can_MS" not in R and "CV_fine_WB_can_MS" in R:
    ls = log_series("CORE015_fine_WB_can_MS")
    if ls is not None:
        tl, fl = ls
        ref = R["CV_fine_WB_can_MS"]
        tr = np.array(ref["record"]["t"]) / ref["inputs"]["t_est"]
        fr = np.array(ref["record"]["f_efe"])
        m = tl <= tr[-1]
        dm = [float(np.max(np.abs(fl[m, i] - np.interp(tl[m], tr, fr[:, i])))) for i in range(fl.shape[1])]
        tf = []
        for i in range(fl.shape[1]):
            k = np.where(fl[:, i] < 0.5)[0]
            tf.append(float(tl[k[0]]) if len(k) else None)
        pairs["core015_vs_core025_fine_WB_from_log"] = {
            "max_abs_delta_same_t": dm, "delta_at_common_end": [float(fl[m][-1, i] - np.interp(tl[m][-1], tr, fr[:, i]))
                                                                for i in range(fl.shape[1])],
            "common_end_over_test": float(tl[m][-1]), "t_f_over_test_core015": tf, "f_core015_last": fl[-1].tolist(),
            "t_last_over_test": float(tl[-1]), "note": "smaller-core run stopped by hand; values from its log"}

# boost: Omega_b / omega(r) for any kept charge
if "B6_PAL4_can_MS" in R:
    d = R["B6_PAL4_can_MS"]
    rl = np.array(d["r_list"])
    Mb = []
    a = d["inputs"].get("plummer_a")
    Mb = rl ** 3 / (rl ** 2 + a ** 2) ** 1.5
    g = (Mb + np.array(d["Q_efe"])) / rl ** 2
    om = np.sqrt(g / rl)
    summary["_boost"] = {"Omega_b": d["spec"]["Omega_b"], "P_b": d["spec"]["P_b"], "t_f_plunge": d["spec"]["t_f_plunge"],
                         "Omega_b_over_omega_at_graded": [float(d["spec"]["Omega_b"] / np.interp(r, rl, om)) for r in d["inputs"]["radii"]],
                         "t_end_over_Pb": d["t_end"] / d["spec"]["P_b"]}

json.dump(summary, open(os.path.join(HERE, "summary.json"), "w"), indent=1)


def fmt(x, n=3):
    if x is None:
        return "-"
    if isinstance(x, (list, tuple)):
        return "/".join(fmt(y, n) for y in x)
    if isinstance(x, bool):
        return "yes" if x else "no"
    if isinstance(x, float):
        return f"{x:.{n}f}" if abs(x) >= 10 ** -n or x == 0 else f"{x:.2e}"
    return str(x)


L = ["# MBF8 tables (generated by analyze.py from out/*.json)", "",
     "f per graded radius: WB 5/10/20 kAU (10 kAU compared), Pal 4 r_h/2 r_h (r_h compared). t in units of t_est = "
     "sqrt(2 r_compared / g_ext); t_f also in years. r_s in kAU (WB) or pc (Pal 4).", "",
     "| run | grid | f_EFE end | f_iso end | settled | t_f / t_est | t_f (yr) | r_s | r_s/r_c | t_end / t_f,plunge | f - f_plunge (end) | max abs(f - f_plunge) same t | word | hold unsolvable steps |",
     "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
for tag in sorted(summary):
    if tag.startswith("_"):
        continue
    e = summary[tag]
    L.append(f"| {tag} | {'x'.join(map(str, e['grid']))} | {fmt(e['f_efe'])} | {fmt(e['f_iso'])} | {fmt(e['settled'])} | "
             f"{fmt(e['t_f_over_test'], 2)} | {fmt([x if x is None else float(f'{x:.3g}') for x in e['t_f_yr']], 0)} | "
             f"{('<= ' if e['r_s_note'] and e['r_s_note'].startswith('at or below') else '') + fmt(e['r_s_phys'], 2)} | {fmt(e['r_s_over_core'], 2)} | {fmt(e['t_end_over_tfp'], 2)} | "
             f"{fmt(e['f_minus_plunge_final'])} | {fmt(e['max_abs_f_minus_plunge_same_t'])} | {e['word'] or '-'} | "
             f"{e['hold_unsolvable_steps']} |")
L += ["", "## Controls", ""]
for tag in sorted(summary):
    e = summary[tag]
    if tag.startswith(("CC3", "CC2")):
        L.append(f"- {tag}: max abs(f_EFE - 1) = {fmt(e['max_abs_f_minus_1'], 4)} over t_end/t_est = {fmt(e['t_end']/e['t_est'], 2)}; "
                 f"hold unsolvable steps {e['hold_unsolvable_steps']}")
L += ["", "## Pairs (first minus second: max abs delta f over their common times; delta at the common end)", ""]
for k, v in pairs.items():
    if v:
        L.append(f"- {k}: max {fmt(v['max_abs_delta_same_t'], 4)}; at the common end ({v['common_end_over_test']:.2f} t_est) "
                 f"{fmt(v['delta_at_common_end'], 4)}")
if "_boost" in summary:
    L += ["", "## Boost", "", "- " + json.dumps(summary["_boost"])]
L += ["", "## Inputs printed by the code", ""]
seen = set()
for tag in sorted(summary):
    if tag.startswith("_"):
        continue
    e = summary[tag]
    key = (e["system"], e["footing"])
    if key in seen:
        continue
    seen.add(key)
    L.append(f"- {e['system']} {e['footing']}: Omega = {e['Omega_SI']:.4e} /s, P = {e['P_Myr']:.1f} Myr, w = {e['w_kms']:.1f} km/s, "
             f"t_M = {e['tM_yr']:.4g} yr, t_est = {e['t_est']:.3f} t_M, Omega t_est = {e['Omega']*e['t_est']:.4f}, "
             f"rho_G = {e['rhoG_SI']:.3e} kg/m^3, static extra/Newton at graded r = {fmt(e['static_extra_over_newton'])}, "
             f"held-core share of Q_EFE = {fmt(e['core_share'])}")
open(os.path.join(HERE, "RESULT_TABLES.md"), "w").write("\n".join(L) + "\n")
print("\n".join(L))

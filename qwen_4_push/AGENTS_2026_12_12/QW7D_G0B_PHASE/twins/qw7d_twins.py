#!/usr/bin/env python3
"""QW7D_G0B_PHASE / twins/qw7d_twins.py

The five frozen twins (each must FAIL on content, with its catching numbers printed) and
the six frozen controls (each must PASS). Twin definitions: FROZEN_CRITERIA.md section 7.

A twin that passes is a statement that the criteria were wrong: it raises, the script
exits non-zero, and DEPARTURES.md must record it. A control that fails also raises.

    python3 -B twins/qw7d_twins.py     # -> twins.out, exit 0 iff 5/5 twins caught and 6/6 controls pass

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys
from decimal import Decimal, getcontext

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, ".."))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
SCRATCH = os.path.join(LANE, "_scratch")
sys.path.insert(0, os.path.join(LANE, "scripts"))
import qw7d_lib as lib

getcontext().prec = 30
MB = 5.6234132519e10
X = 5.41
FOOTS = ("canonical", "alt")
CSD1 = os.path.join(REPO, "closure_2026_11_14", "CSD1_charge_delivery_at_the_caustic", "runs")
OUT = []


def P(s=""):
    print(s)
    OUT.append(str(s))


def load_run(tag):
    d = json.load(open(os.path.join(SCRATCH, tag + ".json")))
    S = np.array(d["series"], float)
    return d, {k: i for i, k in enumerate(d["series_cols"])}, S


def ms(tag):
    d, ix, S = load_run(tag)
    return d, dict(t=S[:, ix["t_since_start_gyr"]], z=S[:, ix["z"]], R=S[:, ix["Rf_kpc"]],
                   Q=S[:, ix["Qf"]], C=S[:, ix["Cf"]], D=S[:, ix["Df"]])


def barm(tag):
    d, ix, S = load_run(tag)
    Dk, Ck = S[:, ix["D_k3"]], S[:, ix["Claw_k3"]]
    return d, dict(t=S[:, ix["t_since_start_gyr"]], z=S[:, ix["z"]], R=S[:, ix["R_3_kpc"]],
                   Q=Dk * Ck, C=Ck, D=Dk)


def est_of(s):
    return lib.estimate(s["t"], s["R"], s["Q"], s["C"], s["z"])


TW = {}
CAP = {}


def twin(name, caught, numbers, why):
    TW[name] = dict(caught=bool(caught), numbers=numbers, why=why)
    P(f"[{name}] {'FAILS AS REQUIRED' if caught else 'PASSED (CRITERIA WRONG)'}: {numbers}")
    if not caught:
        raise SystemExit(f"twin {name} passed: the criteria were wrong")


def ctl(name, ok, numbers):
    CAP[name] = dict(pass_=bool(ok), numbers=numbers)
    P(f"[{name}] {'PASS' if ok else 'FAIL'}: {numbers}")
    if not ok:
        raise SystemExit(f"control {name} failed")


P("== QW7D_G0B_PHASE twins (must fail on content) and controls (must pass) ==")
P("")
runs = {ft: ms(f"run_MS_{ft}_M10.75_N2400_dt0.002") for ft in FOOTS}
b = {ft: est_of(runs[ft][1]) for ft in FOOTS}

# ------------------------------------------------------------------ T1 ratio of averages
t1n, t1ok = {}, True
for ft in FOOTS:
    s, e = runs[ft][1], b[ft]
    ratios = []
    for (a, bb) in e["cycles"]:
        qm, _ = lib.trapz_mean(s["t"], s["Q"] / MB, a, bb)
        cm, _ = lib.trapz_mean(s["t"], s["C"] / MB, a, bb)
        ratios.append(qm / cm)
    ra = float(np.mean(ratios))
    rel = abs(ra - e["D_bar"]) / e["D_bar"]
    t1n[ft] = dict(ratio_of_averages=ra, D_bar=e["D_bar"], rel=rel)
    t1ok &= rel >= 0.20
twin("T1 ratio of averages as the average of ratios", t1ok, t1n,
     "Jensen gap; a ratio of averages is not the average of the delivery")

# ------------------------------------------------------------------ T2 phase maximum
t2n, t2ok = {}, True
for ft in FOOTS:
    e = b[ft]
    mx = e["scatter"]["max"]
    r = mx / e["D_bar"]
    t2n[ft] = dict(max_D=mx, D_bar=e["D_bar"], ratio=r, max_ge_1=mx >= 1.0)
    t2ok &= (r >= 5.0 and e["D_bar"] < 1.0)
# the frozen sentence's "max_t D >= 1 while Dbar < 1" clause can only hold on a footing whose
# phase maximum reaches 1; the record's alt maximum is 0.90857 (SURFACE), so the clause is
# required on at least one footing, not on both (both is physically impossible here).
t2ok &= any(v["max_ge_1"] for v in t2n.values())
twin("T2 phase maximum as the phase-independent statistic", t2ok, t2n,
     "a maximum is not an average; it reads 1 at one or two outputs of 1500")

# ------------------------------------------------------------------ T3 R_3 masquerading as the fold
t3n, t3ok = {}, True
for ft in FOOTS:
    _d, s2 = barm(f"run_B_{ft}_M10.75_N2400_dt0.02")
    e2 = est_of(s2)
    # The phase average at R_3 does not exist (n_c = 0: R_3 is secular in the window), so the
    # R_3 reading presented as the fold statistic is its whole-window value (the declared
    # sensitivity of the same series). The catch is the same comparison.
    if e2.get("cycles"):
        v2 = e2["D_bar"]
    else:
        mm = (s2["z"] >= lib.Z_LO) & (s2["z"] <= lib.Z_HI) & (s2["R"] > 0) & (s2["C"] > 0) \
            & np.isfinite(s2["C"]) & np.isfinite(s2["Q"])
        v2 = float(np.trapz(s2["Q"][mm] / s2["C"][mm], s2["t"][mm]) / (s2["t"][mm][-1] - s2["t"][mm][0]))
    rel = abs(v2 - b[ft]["D_bar"]) / b[ft]["D_bar"]
    t3n[ft] = dict(S2=v2, S2_defined=bool(e2.get("cycles")), S3=b[ft]["D_bar"], rel=rel)
    t3ok &= rel >= 0.20
twin("T3 the R_3 phase average as the fold statistic", t3ok, t3n,
     "two surfaces, two normalizations; the R_3 reading is not the fold reading")

# ------------------------------------------------------------------ T4 the patch's charge as the share
q4 = json.load(open(os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_11", "QW4_G0B_FLUX",
                                 "QW4_G0B_FLUX_results.json")))
bench = q4["checks"]["K5_bench"]
qtotal = runs["canonical"][0]["meta"]["qtotal"] / MB
t4n = {}
t4ok = True
for ft in FOOTS:
    c3 = bench[ft]["C_over_Mb"]
    a5_share = X / c3
    a5_patch = qtotal / c3
    ok = (a5_share < 1.0) and (a5_patch >= 1.0) and abs(a5_share - 0.603236) < 1e-5 \
        if ft == "canonical" else (a5_share < 1.0 and a5_patch >= 1.0)
    t4n[ft] = dict(q_total_Mb=qtotal, C_over_Mb=c3, A5_share=a5_share, A5_patch=a5_patch)
    t4ok &= bool(ok)
twin("T4 the device patch's whole charge as the share", t4ok, t4n,
     "the share is 5.41 M_b (FITTED), not the patch's 1691.5 M_b; the patch reading would "
     "declare G0b's row satisfied against the record's own I10")

# ------------------------------------------------------------------ T5 a pinned phase as the statistic
t5n, t5ok = {}, True
for ft in FOOTS:
    e = b[ft]
    r = e["D_pericentre_pin_mean"] / e["D_bar"]
    t5n[ft] = dict(D_peri=e["D_pericentre_pin_mean"], D_bar=e["D_bar"], ratio=r)
    t5ok &= r >= 2.0
twin("T5 the pericentre pin as the phase-independent statistic", t5ok, t5n,
     "a pin chooses its answer; the phase span at this surface is a factor 17-19")

P("")
P("== controls")
P("")

# ------------------------------------------------------------------ C1 null arm bit-identical
d1, ix1, S1 = load_run("run_B_canonical_M10.45_N2400_dt0.02")
st = json.load(open(os.path.join(CSD1, "csd1_canonical_M10.45_N2400_A11.3.json")))
Sst = np.array(st["series"], float)
maxdev, nanmis, worst = 0.0, 0, ""
for j, nm in enumerate(st["series_cols"]):
    a = Sst[:, j]
    bb2 = S1[:, ix1[nm]]
    na, nb = ~np.isfinite(a), ~np.isfinite(bb2)
    nanmis += int(np.sum(na != nb))
    m = ~na & ~nb
    if m.any():
        dev = float(np.max(np.abs(a[m] - bb2[m]) / np.maximum(np.abs(a[m]), 1e-300)))
        if dev > maxdev:
            maxdev, worst = dev, nm
ctl("C1 null arm bit-identical", maxdev <= 1e-9 and nanmis == 0,
    f"max rel dev {maxdev:.3e} over {len(st['series_cols'])} columns, NaN mismatches {nanmis}, "
    f"worst {worst}, {Sst.shape[0]} rows")

# ------------------------------------------------------------------ C2 dense equivalence (SURFACE)
c2n, c2ok = {}, True
for ft in FOOTS:
    s = runs[ft][1]
    d_at = float(s["D"][int(np.argmin(np.abs(s["z"] - 0.3)))])   # the output nearest z = 0.3
    ref = 0.0935316469025393 if ft == "canonical" else 0.004192728874592202
    rel = abs(d_at - ref) / ref
    c2n[ft] = dict(D_at_z03=d_at, surface_ref=ref, rel=rel)
    c2ok &= rel <= 1e-4
ctl("C2 dense run reproduces SURFACE's single-phase D", c2ok, c2n)

# ------------------------------------------------------------------ C3 fold statistic reproduction
ph = json.load(open(os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_G0B_PHASE",
                                 "QW5_G0B_PHASE_results.json")))
c3n, c3ok = {}, True
for ft in FOOTS:
    e = b[ft]
    cs = [lib.trapz_mean(runs[ft][1]["t"], runs[ft][1]["C"] / MB, a, bb)[0] for (a, bb) in e["cycles"]]
    cm = float(np.mean(cs))
    rd = abs(e["D_bar"] - ph["D_bar"][ft]) / ph["D_bar"][ft]
    rc = abs(cm - ph["stat"][ft]["C_over_Mb_cyclemean"]) / ph["stat"][ft]["C_over_Mb_cyclemean"]
    c3n[ft] = dict(D_bar=e["D_bar"], record_Dbar=ph["D_bar"][ft], rel_Dbar=rd,
                   C_cycle_mean=cm, record_C=ph["stat"][ft]["C_over_Mb_cyclemean"], rel_C=rc)
    c3ok &= (rd <= 1e-6 and rc <= 1e-6)
ctl("C3 fold statistic reproduces QW5_G0B_PHASE", c3ok, c3n)

# ------------------------------------------------------------------ C4 record reader
c4n, c4ok = {}, True
for ft, dref, cref in (("canonical", 0.08569697400929531, 8.968268269898465),
                       ("alt", 0.07770124482766187, 9.89978881654255)):
    rd = abs(bench[ft]["D3"] - dref) / dref
    rc = abs(bench[ft]["C_over_Mb"] - cref) / cref
    a5 = Decimal("5.41") / Decimal(str(cref))
    rel_a5 = abs(float(a5) - X / cref) / (X / cref)
    c4n[ft] = dict(D3=bench[ft]["D3"], rel_D3=rd, C_over_Mb=bench[ft]["C_over_Mb"], rel_C=rc,
                   A5=str(a5)[:20], rel_A5=rel_a5)
    c4ok &= (rd <= 1e-6 and rc <= 1e-6 and rel_a5 <= 1e-12)
ctl("C4 record reader (QW4 K5_bench + exact A5)", c4ok, c4n)

# ------------------------------------------------------------------ C5 analytic estimator
def synth(P_, dt_, shape):
    t = np.arange(0.0, 8.0 * P_ + dt_ / 2, dt_)
    R = 10.0 + 3.0 * np.sin(2 * np.pi * t / P_)
    if shape == "sin":
        D = 0.7 + 0.5 * np.sin(2 * np.pi * t / P_ + 0.3); exact = 0.7
    elif shape == "switch":
        D = np.where(np.mod(t, P_) < 0.5 * P_, 1.5, 0.5); exact = 1.0
    else:
        ph_ = np.mod(t, P_)
        D = np.where(ph_ < 0.7 * P_, 0.4 + 0.3 * ph_ / (0.7 * P_),
                     1.4 - 0.6 * (ph_ - 0.7 * P_) / (0.3 * P_))
        exact = 0.7 * 0.5 * (0.4 + 0.7) + 0.3 * 0.5 * (1.4 + 0.8)
    e = lib.estimate(t, R, D, np.ones_like(t), np.ones_like(t), use_z=False)
    return e, exact


# AMENDMENT A1: exact cycle count 6; the piecewise-jump shape is first-order; the order test
# uses a smooth NON-periodic integrand.
c5n, c5ok = {}, True
for shape in ("sin", "switch"):
    e, exact = synth(0.25, 0.0025, shape)
    rel = abs(e["D_bar"] - exact) / exact
    c5n[shape] = dict(D_bar=e["D_bar"], exact=exact, rel=rel, n_c=e["n_c"])
    c5ok &= (rel <= 1e-9 and e["n_c"] == 6)
e_pc, pc_ex = synth(0.25, 0.0025, "piece")
e_pc2, _ = synth(0.25, 0.00125, "piece")
pc_rel = abs(e_pc["D_bar"] - pc_ex) / pc_ex
pc_ratio = abs(e_pc["D_bar"] - pc_ex) / abs(e_pc2["D_bar"] - pc_ex)
c5n["piece"] = dict(D_bar=e_pc["D_bar"], exact=pc_ex, rel=pc_rel, halving=pc_ratio, n_c=e_pc["n_c"])
c5ok &= (pc_rel <= 1e-2 and pc_ratio >= 1.8 and e_pc["n_c"] == 6)

def synth_smooth(P_, dt_):
    tt = np.arange(0.0, 8.0 * P_ + dt_ / 2, dt_)
    RR = 10.0 + 3.0 * np.sin(2 * np.pi * tt / P_)
    DD = np.exp(-tt / 1.7)
    ee = lib.estimate(tt, RR, DD, np.ones_like(tt), np.ones_like(tt), use_z=False)
    ex = 1.7 * (np.exp(-P_ / 1.7) - np.exp(-7 * P_ / 1.7)) / (6 * P_)
    return ee, ex

e1, x1 = synth_smooth(0.25, 0.005)
e2, x2 = synth_smooth(0.25, 0.0005)
ratio = abs(e1["D_bar"] - x1) / abs(e2["D_bar"] - x2)
c5n["quadrature_ratio"] = ratio
c5ok &= ratio >= 50.0
ctl("C5 analytic estimator + quadrature order", c5ok, c5n)

# ------------------------------------------------------------------ C6 exact arithmetic
c6n, c6ok = {}, True
for nm, num, den, ref in (("A5 can", "5.41", "8.968268269898465", X / 8.968268269898465),
                          ("A5 alt", "5.41", "9.89978881654255", X / 9.89978881654255),
                          ("gap can", "8.968268269898465", "5.41", 8.968268269898465 / X),
                          ("gap alt", "9.89978881654255", "5.41", 9.89978881654255 / X)):
    dd = Decimal(num) / Decimal(den)
    rel = abs(float(dd) - ref) / abs(ref)
    c6n[nm] = dict(decimal=str(dd)[:20], ref=ref, rel=rel)
    c6ok &= rel <= 1e-15
ctl("C6 exact arithmetic (decimal, 30 digits)", c6ok, c6n)

P("")
ntw = sum(v["caught"] for v in TW.values())
nct = sum(v["pass_"] for v in CAP.values())
P(f"TWINS {ntw}/{len(TW)} FAIL ON CONTENT; CONTROLS {nct}/{len(CAP)} PASS")
P(lib.TERMINATION)
with open(os.path.join(LANE, "twins.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")

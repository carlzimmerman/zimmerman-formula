#!/usr/bin/env python3
"""NED5 driver: checks, the formation runs, words, ledger (FROZEN_CRITERIA.md sections 2-6).

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A formation test of a candidate, not a construction.
Usage (from this folder): nice -n 10 python3 ned5_run.py   -> ned5.out, ned5_results.json, runs/
"""
import os
import sys
import json
import math
import time
import hashlib

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np

import ned5_shells as S
from ned5_shells import HERE, REPO

T0 = time.time()
OUT = []
FOOTS = ("canonical", "alt")
MASSES = (10.0, 10.5, 11.0)
CENTRE = {"canonical": -1.191, "alt": -1.021}
N2E = {"canonical": (-1.261, -1.121), "alt": (-1.091, -0.951)}
N1W = {"canonical": (-1.533, -1.708, -1.358), "alt": (-1.347, -1.522, -1.172)}
E1 = {"canonical": 0.722, "alt": 0.725}
E4 = {"canonical": 1.004, "alt": 1.050}


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def E_H(X):
    return (2 / 3) * X ** 1.5 * math.asinh(1 / math.sqrt(X)) - (2 / 3) * math.sqrt(X * (1 + X)) - (4 / 3) * math.asinh(math.sqrt(X))


def D_vir(X):
    return (2 / 3) * X ** 1.5 * math.asinh(1 / math.sqrt(X)) - (1 / 6) * math.sqrt(X * (1 + X)) - (5 / 6) * math.asinh(math.sqrt(X))


_FS = {}


def rfold(foot, z, lM):
    """FLD1's R_fold (z_i 10 tables), SRH1's interpolation (log in mass)."""
    MS = [6.5, 7, 8, 9, 9.4, 10, 10.45, 10.7, 10.9, 11.2, 11.5, 12]
    if foot not in _FS:
        _FS[foot] = {M: np.array(json.load(open(REPO / "fable52_push/FLD1_fold_reach/runs" / f"hubble_{foot}_M{M:g}_zi10_N2400.json"))["series"]) for M in MS}
    R = []
    for M in MS:
        s = _FS[foot][M]
        o = np.argsort(s[:, 1])
        R.append(float(np.interp(z, s[o, 1], s[o, 2])))
    return float(10 ** np.interp(lM, MS, np.log10(R)))


def configs():
    jobs = []
    for f in FOOTS:
        for lM in MASSES:
            for zi in (10.0, 30.0):
                ths = [("centre", CENTRE[f]), ("n2_lo", N2E[f][0]), ("n2_hi", N2E[f][1]),
                       ("n1_c", N1W[f][0]), ("n1_lo", N1W[f][1]), ("n1_hi", N1W[f][2])]
                if zi == 10.0:
                    ths += [("wrong_lo", CENTRE[f] - 1.0), ("wrong_hi", CENTRE[f] + 1.0)]
                for nm, x in ths:
                    jobs.append((f"{f}_M{lM:g}_zi{zi:g}_{nm}", dict(foot=f, lM=lM, zi=zi, mode="graded", lxc=x)))
                jobs.append((f"{f}_M{lM:g}_zi{zi:g}_off", dict(foot=f, lM=lM, zi=zi, mode="off")))
                if zi == 10.0:
                    jobs.append((f"{f}_M{lM:g}_zi{zi:g}_on", dict(foot=f, lM=lM, zi=zi, mode="on")))
                    jobs.append((f"{f}_M{lM:g}_zi{zi:g}_centre_half", dict(foot=f, lM=lM, zi=zi, mode="graded", lxc=CENTRE[f], half=True)))
    jobs.append(("canonical_M10.5_zi10_off_ref", dict(foot="canonical", lM=10.5, zi=10.0, mode="off")))
    return jobs


def word(f, lM, sn):
    """Frozen outcome word from the z 0.3 snapshot and, for placement, the other snapshots of the same run."""
    s = sn.get("0.3")
    if s is None:
        return "NOT EVALUABLE", ["the run did not reach z 0.3"], {}
    why, place = [], {}
    if s["R_set"] is None:
        why.append("no standing region")
    else:
        if s["rms_vr_over_vc"] > 0.2:
            why.append(f"not held: rms v_r / v_c {s['rms_vr_over_vc']:.2f} > 0.2")
        if s["flicker_fraction"] > 0.10:
            why.append(f"flicker {s['flicker_fraction']:.2f} > 0.10")
        if s["R_set"] > s["R_ta"]:
            why.append(f"R_set {s['R_set']:.0f} > R_ta {s['R_ta']:.0f} kpc")
    if why:
        return "DOES NOT FORM", why, place
    miss = []
    if s.get("max_abs_log10_Q") is None or s["max_abs_log10_Q"] > 0.1:
        miss.append(f"amount: Q(R_set) {s.get('Q_at_Rset')}, max |log10 Q| {s.get('max_abs_log10_Q')}")
    if lM == 11.0:
        x = s["R_set"] / rfold(f, 0.3, lM)
        place["KiDS z 0.3"] = x
        if x < E4[f]:
            miss.append(f"KiDS: R_set / R_fold {x:.3f} < {E4[f]}")
    if lM == 10.0:
        for z in ("2.8", "2.5", "2.2"):
            q = sn.get(z, {}).get("R_set")
            x = 0.0 if q is None else q / rfold(f, float(z), lM)
            place[f"forest z {z}"] = x
            if x > E1[f]:
                miss.append(f"forest z {z}: {x:.3f} > {E1[f]}")
        q = sn.get("2.29", {}).get("R_set")
        x = 0.0 if q is None else q / rfold(f, 2.29, lM)
        place["RC100 z 2.29"] = x
        if x < 0.391:
            miss.append(f"RC100: {x:.3f} < 0.391")
    return ("FORMS PARTLY" if miss else "FORMS"), miss, place


def main():
    from multiprocessing import Pool
    crit = hashlib.sha256(open(HERE / "FROZEN_CRITERIA.md", "rb").read()).hexdigest()
    P(f"NED5 formation test. criteria sha256 {crit} ({'equal to SEAL' if crit in open(HERE / 'SEAL.md').read() else 'DIFFERS FROM SEAL'}). "
      f"kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    RES = dict(criteria_sha256=crit)
    ka = dict(D_vir_59_5=D_vir(59.5), E_H_59_5=E_H(59.5), ok=abs(D_vir(59.5) - 27.2731) < 1e-3 and abs(E_H(59.5) + 4.0960) < 1e-3)
    P(f"KA ledger: PAY1's closed forms copied: D_vir(59.5) = {ka['D_vir_59_5']:.4f} (PAY1 27.2731), E_H(59.5) = {ka['E_H_59_5']:.4f} "
      f"(PAY1 -4.0960) -> {'PASS' if ka['ok'] else 'FAIL'}")
    RES["KA_ledger"] = ka
    # ---- C-STATIC and its twin
    st = {}
    for f in FOOTS:
        for sg, nm in ((1.0, "support"), (-1.0, "twin_wrong_sign")):
            r = S.run(f, 10.5, static=dict(n=500, xlo=1.0, xhi=30.0, tgyr=1.0), support_sign=sg)
            ok = r["max_dr_over_r"] <= 0.01 and r["max_rms_v_over_vc"] <= 0.01
            st[f"{f}_{nm}"] = dict(max_dr_over_r=r["max_dr_over_r"], max_rms=r["max_rms_v_over_vc"], steps=r["steps"], holds=bool(ok),
                                   walls=r["n_wall_reflections"])
            P(f"C-STATIC {f} {nm}: max |dr/r| {r['max_dr_over_r']:.2e}, max rms v/v_c {r['max_rms_v_over_vc']:.2e} over 1 Gyr "
              f"({r['steps']} steps, wall reflections {r['n_wall_reflections']}) -> {'holds' if ok else 'does not hold'}")
    cstat = all(st[f"{f}_support"]["holds"] and not st[f"{f}_twin_wrong_sign"]["holds"] for f in FOOTS)
    P(f"C-STATIC: {'PASS' if cstat else 'FAIL'} (the support holds the law's layout at rest; the wrong-sign twin does not)")
    RES["C_STATIC"] = dict(ok=bool(cstat), runs=st)
    # ---- the cosmological runs
    jobs = configs()
    jobs.sort(key=lambda j: (-j[1]["zi"], -j[1]["lM"], not j[1].get("half", False)))
    P(f"\n{len(jobs)} cosmological runs on 8 processes")
    with Pool(8) as pool:
        for tag, steps, w, end in pool.imap_unordered(S.job, jobs):
            print(f"  {tag}: {steps} steps, {w} s{'' if end else ' (DID NOT REACH THE END)'}", flush=True)
    R = {tag: json.load(open(HERE / "runs" / f"{tag}.json")) for tag, _ in jobs}
    # parallel equals serial
    tag0, kw0 = [j for j in jobs if j[0] == "canonical_M10_zi10_centre"][0]
    ser = S.run(**kw0)
    same = json.dumps(ser["snaps"], sort_keys=True, default=float) == json.dumps(R[tag0]["snaps"], sort_keys=True, default=float)
    P(f"parallel run reproduces a serial run ({tag0}): {same}")
    # ---- C-OFF against NED4's level-L0 N2 runs
    coff = {}
    P("\n=== C-OFF: key off against NED4's L0 N2 run (M_tot(<r) at z 0, 30-1000 kpc; R_ta at z 0) ===")
    for f in FOOTS:
        for lM in MASSES:
            fn = HERE.parent / "NED4_overdensity_reaudit" / "shells" / f"N2L0_{f}_M{lM:g}.npz"
            if not fn.exists():
                continue
            ref = np.load(fn)
            mine = R[f"{f}_M{lM:g}_zi10_off"]
            rg = np.array(mine["profile_r"])
            sel = (rg >= 30) & (rg <= 1000)
            rel = np.abs(np.array(mine["profile_Mtot"])[sel] / ref["profile_Mtot"][sel] - 1)
            rta = abs(mine["r_ta_now"] / float(ref["r_ta_now"]) - 1)
            ok = rel.max() <= 0.054 and np.median(rel) <= 0.01 and rta <= 0.01
            coff[f"{f}_{lM:g}"] = dict(max=float(rel.max()), median=float(np.median(rel)), r_ta=float(rta), ok=bool(ok))
            P(f"  {f} log M_b {lM:g}: max {rel.max() * 100:.2f} %, median {np.median(rel) * 100:.2f} %, R_ta {rta * 100:.3f} % -> {'PASS' if ok else 'FAIL'}")
    c_off = all(v["ok"] for v in coff.values())
    P(f"C-OFF: {'PASS' if c_off else 'FAIL'}")
    RES["C_OFF"] = dict(ok=bool(c_off), rows=coff)
    # ---- words
    P("\n=== outcome per footing and mass (graded: N2-window centre, start z 10) ===")
    words = {}
    for f in FOOTS:
        for lM in MASSES:
            base = R[f"{f}_M{lM:g}_zi10_centre"]
            w, why, place = word(f, lM, base["snaps"])
            if not (c_off and cstat):
                w = "NOT EVALUABLE"
                why = why + ["a check that certifies the dynamics failed"]
            br = {}
            for zi in (10.0, 30.0):
                for nm in ("centre", "n2_lo", "n2_hi", "n1_c", "n1_lo", "n1_hi"):
                    tg = f"{f}_M{lM:g}_zi{zi:g}_{nm}"
                    br[tg] = word(f, lM, R[tg]["snaps"])[0]
            robust = len(set(br.values())) == 1
            s = base["snaps"].get("0.3", {})
            words[f"{f}_{lM:g}"] = dict(word=w, why=why, placement=place, robust=robust, brackets=br, z03=s)
            P(f"{f} log M_b {lM:g}: {w} ({'ROBUST' if robust else 'FRAGILE across brackets: ' + str(sorted(set(br.values())))})")
            P(f"   reasons: {why}")
            if s:
                P(f"   z 0.3: R_set {s.get('R_set')} kpc (R_fold {rfold(f, 0.3, lM):.0f}, R_ta {s.get('R_ta'):.0f}), outermost soft {s.get('outermost_soft')}, "
                  f"soft dust fraction {s.get('soft_dust_fraction'):.3f}, rms v_r/v_c {s.get('rms_vr_over_vc')}, |A|/g {s.get('A_over_g')}, "
                  f"flicker {s.get('flicker_fraction')}, Q(R_set) {s.get('Q_at_Rset')}, max |log10 Q| {s.get('max_abs_log10_Q')}, "
                  f"Y_60 {s.get('Y60'):.2f} (W2 59.5)")
            if place:
                P(f"   placement (R_set / R_fold): {({k: round(v, 3) for k, v in place.items()})}")
    RES["words"] = words
    # ---- energy ledger (PAY1's convention)
    P("\n=== energy ledger at z 0.3 (units M_b v_f^2; PAY1's D_vir) ===")
    led = {}
    for f in FOOTS:
        for lM in MASSES:
            s = R[f"{f}_M{lM:g}_zi10_centre"]["snaps"].get("0.3", {})
            if s.get("R_set") is not None:
                d = dict(X_need=s["X_need"], D_vir_need=D_vir(s["X_need"]), X_have=s["X_have"], D_vir_have=D_vir(s["X_have"]), T_soft=s["T_soft"],
                         at="R_set")
            else:
                Xn = (-1 + math.sqrt(1 + 4 * 3600)) / 2
                d = dict(X_need=Xn, D_vir_need=D_vir(Xn), X_have=s.get("Y60"), D_vir_have=(D_vir(s["Y60"]) if s.get("Y60") else None), T_soft=None,
                         at="60 r_M (no standing region)")
            led[f"{f}_{lM:g}"] = d
            P(f"{f} log M_b {lM:g} (at {d['at']}): X_need {d['X_need']:.2f}, D_vir(X_need) {d['D_vir_need']:+.2f}; X_have {d['X_have']:.2f}, "
              f"D_vir(X_have) {d['D_vir_have'] if d['D_vir_have'] is None else format(d['D_vir_have'], '+.2f')}; kinetic energy of the soft dust "
              f"{d['T_soft'] if d['T_soft'] is None else format(d['T_soft'], '.2f')}")
    RES["ledger"] = led
    # ---- C-WRONG and C-CONV
    P("\n=== C-WRONG (constants 1 dex outside) and C-CONV (half step) ===")
    cw = {}
    for f in FOOTS:
        changed = False
        for lM in MASSES:
            b = R[f"{f}_M{lM:g}_zi10_centre"]["snaps"].get("0.3", {})
            wb = words[f"{f}_{lM:g}"]["word"]
            for nm in ("wrong_lo", "wrong_hi"):
                s = R[f"{f}_M{lM:g}_zi10_{nm}"]["snaps"].get("0.3", {})
                ww = word(f, lM, R[f"{f}_M{lM:g}_zi10_{nm}"]["snaps"])[0]
                dr = None if (s.get("R_set") is None or b.get("R_set") is None) else s["R_set"] / b["R_set"] - 1
                ch = (ww != word(f, lM, R[f"{f}_M{lM:g}_zi10_centre"]["snaps"])[0]) or (s.get("R_set") is None) != (b.get("R_set") is None) or (dr is not None and abs(dr) > 0.1)
                changed |= ch
                cw[f"{f}_{lM:g}_{nm}"] = dict(word=ww, R_set=s.get("R_set"), soft_fraction=s.get("soft_dust_fraction"), changed=bool(ch))
                P(f"  {f} {lM:g} {nm}: {ww}, R_set {s.get('R_set')}, soft dust fraction {s.get('soft_dust_fraction')} -> changed {ch}")
        cw[f"{f}_bites"] = bool(changed)
    c_wrong = all(cw[f"{f}_bites"] for f in FOOTS)
    P(f"C-WRONG: {'PASS' if c_wrong else 'FAIL'}")
    cc = {}
    for f in FOOTS:
        for lM in MASSES:
            a = R[f"{f}_M{lM:g}_zi10_centre"]["snaps"].get("0.3", {})
            h = R[f"{f}_M{lM:g}_zi10_centre_half"]["snaps"].get("0.3", {})
            wa = word(f, lM, R[f"{f}_M{lM:g}_zi10_centre"]["snaps"])[0]
            wh = word(f, lM, R[f"{f}_M{lM:g}_zi10_centre_half"]["snaps"])[0]

            def d(k):
                return None if (a.get(k) is None or h.get(k) is None) else h[k] / a[k] - 1
            cc[f"{f}_{lM:g}"] = dict(word=wa, word_half=wh, same=wa == wh, dR_set=d("R_set"), drms=d("rms_vr_over_vc"), dQ=d("Q_at_Rset"),
                                     dsoft=d("soft_dust_fraction"))
            P(f"  {f} {lM:g}: {wa} / half step {wh}; relative changes R_set {cc[f'{f}_{lM:g}']['dR_set']}, rms {cc[f'{f}_{lM:g}']['drms']}, "
              f"Q(R_set) {cc[f'{f}_{lM:g}']['dQ']}, soft fraction {cc[f'{f}_{lM:g}']['dsoft']}")
    c_conv = all(v["same"] for v in cc.values())
    P(f"C-CONV: {'PASS' if c_conv else 'FAIL'} (same word at half step everywhere)")
    RES.update(C_WRONG=dict(ok=bool(c_wrong), rows=cw), C_CONV=dict(ok=bool(c_conv), rows=cc), parallel_equals_serial=bool(same))
    # ---- reported: key on everywhere, and the snapshot history of the graded runs
    P("\n=== reported: key on everywhere (all dust soft from z 10), and the graded runs' history (canonical / alt) ===")
    for f in FOOTS:
        for lM in MASSES:
            s = R[f"{f}_M{lM:g}_zi10_on"]["snaps"].get("0.3", {})
            P(f"  on {f} {lM:g}: R_set {s.get('R_set')}, rms {s.get('rms_vr_over_vc')}, Q(R_set) {s.get('Q_at_Rset')}, Y_60 {s.get('Y60')}, R_ta {s.get('R_ta')}")
            hist = R[f"{f}_M{lM:g}_zi10_centre"]["snaps"]
            P(f"  graded {f} {lM:g} by z: " + "; ".join(f"z {z}: R_set {None if hist[z]['R_set'] is None else round(hist[z]['R_set'], 1)}, soft "
                                                         f"{hist[z]['soft_dust_fraction']:.3f}, rms {hist[z].get('rms_vr_over_vc')}" for z in hist))
    RES["runs"] = {k: dict(snaps=v["snaps"], steps=v["steps"], wall_s=v["wall_s"], reached_end=v["reached_end"], walls=v["n_wall_reflections"]) for k, v in R.items()}
    RES["wall_s"] = round(time.time() - T0, 1)
    json.dump(RES, open(HERE / "ned5_results.json", "w"), indent=1, default=float)
    P(f"\nwall {RES['wall_s']} s. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
    open(HERE / "ned5.out", "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()

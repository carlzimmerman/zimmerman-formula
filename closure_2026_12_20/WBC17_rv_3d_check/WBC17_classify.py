#!/usr/bin/env python3
"""Apply FROZEN_CRITERIA.md.  rv_invalid_reason: DR4 writes 0 for 'no invalid reason' (a bitmask); 0 or null = valid.
Usage: python3 WBC17_classify.py [--shuffle SEED]  -> WBC17_rv.csv (or a printed summary under --shuffle)"""
import sys

import numpy as np
import pandas as pd

P = "../../closure_2026_12_18/"
R = pd.read_csv("WBC17_gaia_rv.csv", dtype={"source_id": str}).set_index("source_id")
ok = R.radial_velocity.notna() & R.radial_velocity_error.notna() & (R.radial_velocity_error <= 5) \
    & (R.rv_invalid_reason.fillna(0) == 0) & (R.rv_assumed_sb2 != True)  # noqa: E712
RV = R.loc[ok, ["radial_velocity", "radial_velocity_error"]]
rows = []
for batch, f, m in (("WBC14", P + "WBC14_wbc13_verification/WBC14_new_v1_1.csv", P + "WBC14_wbc13_verification/WBC14_masses.csv"),
                    ("WBC16", P + "WBC16_wbc15_verification/WBC16_new.csv", P + "WBC16_wbc15_verification/WBC16_masses.csv")):
    T = pd.read_csv(f, dtype={"third_sid": str, "sid_A": str, "sid_B": str})
    M = pd.read_csv(m, dtype={"third_sid": str}).set_index("third_sid")
    for r in T.itertuples():
        o = dict(batch=batch, name=getattr(r, "name", ""), third_sid=r.third_sid, sid_A=r.sid_A,
                 sid_B=r.sid_B if batch == "WBC14" else "", tier=r.tier, sep_AU=r.sep_AU, v_sky=r.v_rel, v_esc=r.v_esc, v_esc_fw=r.v_esc_fw)
        c = r.third_sid
        if c not in RV.index:
            o["cls"] = "NO_RV_C"; rows.append(o); continue
        rc, ec = RV.loc[c]
        hosts = [h for h in ([r.sid_A, r.sid_B] if batch == "WBC14" else [r.sid_A]) if h in RV.index]
        if not hosts:
            o.update(rv_C=rc, err_C=ec, cls="NO_RV_HOST"); rows.append(o); continue
        vin = 0.0
        if len(hosts) == 2:
            mA, mB = M.loc[c, "M_A"], M.loc[c, "M_B"]
            (ra_, ea), (rb, eb) = RV.loc[hosts[0]], RV.loc[hosts[1]]
            rh = (mA * ra_ + mB * rb) / (mA + mB); eh = np.hypot(mA * ea, mB * eb) / (mA + mB); how = "COM"
        else:
            rh, eh = RV.loc[hosts[0]]; how = "A" if hosts[0] == r.sid_A else "B"
            if batch == "WBC14":
                A, B = R.loc[r.sid_A], R.loc[r.sid_B]
                th = np.degrees(np.arccos(np.clip(np.sin(np.radians(A.dec)) * np.sin(np.radians(B.dec)) + np.cos(np.radians(A.dec)) * np.cos(np.radians(B.dec)) * np.cos(np.radians(A.ra - B.ra)), -1, 1))) * 3600
                sAB = th * 1000 / r.plx  # AU, host parallax ~ companion parallax (agree within 3 sigma)
                vin = 29.78 * np.sqrt((M.loc[c, "M_A"] + M.loc[c, "M_B"]) / sAB)
                o["s_AB"] = sAB
        sig = np.hypot(ec, eh); dv = rc - rh
        d = max(abs(dv) - 3 * sig - 1.0 - vin, 0.0)
        roomN = np.sqrt(max(r.v_esc ** 2 - r.v_rel ** 2, 0)); roomF = np.sqrt(max(r.v_esc_fw ** 2 - r.v_rel ** 2, 0))
        cls = "COMOVING_3D" if d == 0 else "BOUND_3D_N" if d <= roomN else "BOUND_3D_A0_ONLY" if d <= roomF else "NOT_BOUND_3D"
        o.update(rv_C=rc, err_C=ec, rv_host=rh, err_host=eh, host_rv=how, v_in=vin, dRV=dv, sigma=sig, z=dv / sig, d=d,
                 room_N=roomN, room_a0=roomF, cls=cls, caveat="inner orbit not removed" if batch == "WBC16" else "")
        rows.append(o)
O = pd.DataFrame(rows)
if "--shuffle" in sys.argv:
    print(O[O.batch == "WBC14"].cls.value_counts().to_dict())
else:
    O.to_csv("WBC17_rv.csv", index=False)
    for b in ("WBC14", "WBC16"):
        print(b, O[O.batch == b].cls.value_counts().to_dict())

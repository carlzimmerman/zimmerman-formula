#!/usr/bin/env python3
"""MLS1 post hoc (information only): RAW10's own residual for AGC 748816 recomputed at the MALS HI inclination
(Cao, Gupta, Combes et al., arXiv:2611.35656: i = 29 +- 5 deg) instead of the optical i from q = 0.524 (q0 = 0.30).
Same chain as RAW10 (raw10.py delta(): V = K W50 / (2 sin i), R = 3 a_h, Mb = 0.77 L_r + 1.33 M_HI), same K central.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
  python3 -I -B mls1_posthoc.py   (from this folder; writes mls1_posthoc.out, mls1_posthoc.json)"""
import os, csv, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); C9 = os.path.dirname(HERE)
FOOTS = dict(canonical=9.3603e-11, alt=1.1312e-10); G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
row = [r for r in csv.DictReader(open(os.path.join(C9, "RAW10_g10c_raw_hi", "raw10_table.csv"))) if r["name"] == "AGC 748816"][0]
K = json.load(open(os.path.join(C9, "RAW10_g10c_raw_hi", "raw10.json")))["K1"]["K_central"]
W, q, Mb, R = float(row["W50"]), float(row["q"]), float(row["Mb"]), float(row["R_kpc"])
def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)
def i_opt(q, q0=0.30): return max(math.degrees(math.acos(math.sqrt(min(max((q*q - q0*q0) / (1 - q0*q0), 0), 1)))), 10.0)
def delta(i, a0):
    V = K * W / (2 * math.sin(math.radians(i))) * 1e3; r = R * KPC; gN = G * Mb * MSUN / r**2
    return math.log10(V * V / r / (gN * nu(gN / a0)))
out = []; res = dict(lane="MLS1", kind="post hoc, information only", K_central=K, W50=W, q=q, Mb=Mb, R_kpc=R, rows={})
io = i_opt(q); out.append(f"MLS1 post hoc: RAW10 chain for AGC 748816 (W50 {W}, q {q}, Mb {Mb:.4g}, R {R} kpc, K {K:.4f})")
for lab, i in [("optical (RAW10 as recorded)", io), ("MALS HI 29 - 5", 24.0), ("MALS HI 29", 29.0), ("MALS HI 29 + 5", 34.0), ("HIP1 grading cut 35", 35.0)]:
    d = {f: round(delta(i, a0), 4) for f, a0 in FOOTS.items()}
    res["rows"][lab] = dict(i_deg=round(i, 2), **d)
    out.append(f"  {lab:30s} i = {i:5.1f} deg  Delta canonical {d['canonical']:+.3f}  alt {d['alt']:+.3f}")
for f in FOOTS:
    tab = float(row["Delta_can" if f == "canonical" else "Delta_alt"])
    ok = abs(res["rows"]["optical (RAW10 as recorded)"][f] - tab) < 5e-4; res[f"K0_reproduces_raw10_{f}"] = ok
    out.append(f"  K0 {f}: recomputed {res['rows']['optical (RAW10 as recorded)'][f]:+.4f} vs raw10_table {tab:+.4f} -> {'OK' if ok else 'FAIL'}")
sh = {f: round(res["rows"]["MALS HI 29"][f] - res["rows"]["optical (RAW10 as recorded)"][f], 4) for f in FOOTS}
res["inclination_shift_dex"] = sh
out.append(f"  shift from optical i to 29 deg: canonical {sh['canonical']:+.3f}, alt {sh['alt']:+.3f} dex (pure 2 log sin ratio)")
out.append("Information only; RAW10's word and G10c's word unchanged.")
print("\n".join(out)); open(os.path.join(HERE, "mls1_posthoc.out"), "w").write("\n".join(out) + "\n")
json.dump(res, open(os.path.join(HERE, "mls1_posthoc.json"), "w"), indent=1)

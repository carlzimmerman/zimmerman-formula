"""FCG1 (FROZEN_CRITERIA.md 0516837f30, section 5): what each reading does to the hosted dwarf rows that currently FAIL or
PASS (rows 35, 36, 37 and Coma). HSG2's dwarf rules (closure_2026_12_05/HSG2_hosted_systems_independent_review/hsg2.py
lines 30-133, 175-215) are copied here with the readings L-RGD, L-PA, L-PB, L-ACT added; L-A / L-B are HSG2's tests A / B and
serve as the known answer (HSG2's printed class statistics, to 0.001 dex).
Run: caffeinate -i nice -n 17 python3 -B fcg1_dwarfs.py -> fcg1_dwarfs.out / fcg1_dwarfs.json
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import csv, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
G = 6.67430e-11; MSUN = 1.98892e30; KPC = 3.085677581e19; KMS = 1e3
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; VSTAR = {"canonical": 668.5, "alt": 807.9}; FOOTS = ("canonical", "alt")
NPZ = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
LMG = NPZ["LMG"]; ZG = NPZ["ZG"]; IV = list(NPZ["variants"]).index("c"); IZ = int(np.argmin(abs(ZG)))
R3TAB = {f: np.log10(NPZ["R3_kpc"][list(NPZ["foots"]).index(f), IV, :, IZ]) for f in FOOTS}
FIT = {f: np.polyfit(LMG, R3TAB[f], 1) for f in FOOTS}
def R3(f, lM):
    if LMG[0] <= lM <= LMG[-1]: return float(10 ** np.interp(lM, LMG, R3TAB[f]))
    return float(10 ** np.polyval(FIT[f], lM))
def Mb_law(f, V): return (V * KMS) ** 4 / (G * A0[f]) / MSUN
MWR3 = {f: {"R3_JDB1": R3(f, 10.825), "R3_Vc200": R3(f, math.log10(Mb_law(f, 200.0)))} for f in FOOTS}
M31R3 = {f: R3(f, math.log10(Mb_law(f, 230.0))) for f in FOOTS}; N1052R3 = {f: R3(f, 11.0) for f in FOOTS}
def boot_median(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); vals = np.asarray(vals, float); sds = np.asarray(sds, float); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5]); return dict(median=float(q[1]), lo=float(q[0]), hi=float(q[2]))
def label(st): return "B CONSISTENT" if st["lo"] <= 0 <= st["hi"] else ("B FAILS HIGH" if st["lo"] > 0 else "B FAILS LOW")
RB2 = json.load(open(os.path.join(ROOT, "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json")))
XF1 = json.load(open(os.path.join(ROOT, "closure_2026_11_08/XF1_moving_host_field/xf1.json")))
X1 = {(r["footing"], r["name"]): r for r in csv.DictReader(open(os.path.join(ROOT, "rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv")))}
GRADED = ("MW classical", "MW ultra-faint", "bright M31"); VH = {"MW": 200.0, "M31": 230.0}

def boundary(reading, own3, rJA, rJB, RA):
    """radius beyond which the body is graded Newtonian; None = keeps its boost everywhere."""
    if reading == "L-A": return None if own3 < rJA else RA
    if reading == "L-B": return None if own3 < rJB else RA
    if reading == "L-RGD": return max(RA, own3)
    if reading == "L-PA": return max(RA, min(own3, rJA))
    if reading == "L-PB": return max(RA, min(own3, rJB))
    if reading == "L-ACT": return RA
def dwarf_state(f, p, mwR3, reading, w):
    x = X1[(f, p["name"])]; host = p["host"]; d = float(x["d_host_kpc"]); Mb = 10 ** float(x["logMstar"]); r12 = p["r12_pc"] / 1e3
    hR3 = mwR3 if host == "MW" else M31R3[f]; inside = d < hR3; own3 = R3(f, math.log10(Mb))
    rJA = p["rJ_over_r12"]["prim"] * r12; Vh = VH[host] * KMS; dm = d * KPC; rJB = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
    RA = 2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC; b = boundary(reading, own3, rJA, rJB, RA)
    return dict(moving=bool(inside and b is not None and r12 > b))
def class_word(f, cls, mwR3, reading, w):
    per = [p for p in RB2["footings"][f]["per_system"] if p["cls"] == cls]; vals = []; sds = []; names = []
    for p in per:
        s = dwarf_state(f, p, mwR3, reading, w) if p["host"] in VH else None
        if s and s["moving"]:
            x = X1[(f, p["name"])]; vals.append(float(x["Delta[Newton]"])); sds.append(float(x["sdMC[Newton]"])); names.append(p["name"])
        else: vals.append(p["Delta"]["prim"]); sds.append(p["sd"]["prim"])
    st = boot_median(vals, sds); st.update(n=len(per), nmov=len(names), moved=names, label=label(st)); return st

P("FCG1 dwarfs. POST HOC, information only. Adopts nothing.")
# known answer: HSG2's printed class statistics (hsg2.out:41, :52, :54, :76)
KA = [("canonical", "MW ultra-faint", "R3_JDB1", "L-A", 50, (1.138, 0.652, 1.982)), ("canonical", "MW classical", "R3_JDB1", "L-B", 50, (0.682, -0.012, 1.759)),
      ("canonical", "bright M31", "R3_JDB1", "L-B", 50, (0.828, 0.375, 1.534)), ("canonical", "MW classical", "R3_Vc200", "L-B", 50, (1.107, 0.001, 1.759))]
dk = 0.0
for f, cls, rk, rd, w, ref in KA:
    st = class_word(f, cls, MWR3[f][rk], rd, w); dk = max(dk, abs(st["median"] - ref[0]), abs(st["lo"] - ref[1]), abs(st["hi"] - ref[2]))
    P(f"KA-H [{f}] {cls} {rk} {rd} w {w}: {st['median']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] (HSG2 {ref[0]:+.3f} [{ref[1]:+.3f}, {ref[2]:+.3f}])")
P(f"KA-H max |diff| {dk:.4f} (line 0.001) -> {'PASS' if dk <= 0.001 else 'FAIL'}")
if dk > 0.001: open(os.path.join(HERE, "fcg1_dwarfs.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
RES = {"classes": {}, "coma": {}, "row36": {}}
READ = ("L-RGD", "L-A", "L-B", "L-PA", "L-PB", "L-ACT")
P("\n=== classes (rows 35, 37) per reading; MW R_3 99.5 (JDB1) / 123.9-116.2 (V_c 200); w 50 / 300 km/s; per-row sd = RB2's ===")
for f in FOOTS:
    for cls in GRADED:
        st0 = boot_median([p["Delta"]["prim"] for p in RB2["footings"][f]["per_system"] if p["cls"] == cls], [p["sd"]["prim"] for p in RB2["footings"][f]["per_system"] if p["cls"] == cls])
        P(f"  [{f}] {cls:14s} record (static): {st0['median']:+.3f} [{st0['lo']:+.3f}, {st0['hi']:+.3f}] {label(st0)}")
        for rd in READ:
            cells = []
            for rk in ("R3_JDB1", "R3_Vc200"):
                for w in (50.0, 300.0):
                    st = class_word(f, cls, MWR3[f][rk], rd, w); cells.append(st); RES["classes"][f"{f}|{cls}|{rd}|{rk}|{w:.0f}"] = st
            labs = sorted({c["label"] for c in cells})
            P(f"  [{f}] {cls:14s} {rd:6s}: labels {labs}; movers {min(c['nmov'] for c in cells)}-{max(c['nmov'] for c in cells)}/{cells[0]['n']}; medians "
              + ", ".join(f"{c['median']:+.3f} [{c['lo']:+.3f}, {c['hi']:+.3f}]" for c in cells) + " (JDB1 w50, JDB1 w300, Vc200 w50, Vc200 w300)")
P("\n=== Coma UDGs (hot host, V_h 1400 km/s > v*): H1 untouched (record); H2 falling clock, w 1000 km/s ===")
for f in FOOTS:
    cm = RB2["footings"][f]["coma"]; recp = cm["post"]["prim"]["main"]["post"]; reg = XF1["footings"][f]["C2"]["Coma_UDGs"]["regraded"]["main"]["post"]
    labm = "B CONSISTENT" if reg["ci95"][0] <= 0 <= reg["ci95"][1] else ("B FAILS HIGH" if reg["ci95"][0] > 0 else "B FAILS LOW")
    for rd in READ:
        n = 0
        for g in cm["per_galaxy"]:
            Mb = g["Ms"]; r12 = 4.0 / 3.0 * g["Re_kpc"]; own3 = R3(f, math.log10(Mb)); rJA = g["rJ_over_r12"]["prim"] * r12
            Vh = 1400.0 * KMS; dm = g["d_mean"] * KPC; rJB = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
            RA = 2 * G * Mb * MSUN / (1000.0 * KMS) ** 2 / KPC; b = boundary(rd, own3, rJA, rJB, RA); n += int(b is not None and r12 > b)
        word = (f"record {recp['median']:+.3f} [{recp['ci95'][0]:+.3f}, {recp['ci95'][1]:+.3f}] {cm['labels']['prim']}" if n == 0 else
                (f"XF1 all moving {reg['median']:+.3f} [{reg['ci95'][0]:+.3f}, {reg['ci95'][1]:+.3f}] {labm}" if n == 9 else "NOT COMPUTED (partial moving set)"))
        RES["coma"][f"{f}|{rd}"] = dict(nmov=n, word=word); P(f"  [{f}] {rd:6s} H2: {n}/9 move -> {word}")
P("\n=== row 36 (DF2, DF4 around NGC 1052; NGC 147 around M31; IC 1613 no host) ===")
for f in FOOTS:
    df = RB2["footings"][f]["df"]; DFM = {"DF2": (2.0e8, 4 / 3 * 2.0), "DF4": (1.5e8, 4 / 3 * 1.6)}
    for rd in READ:
        parts = []
        for nm in ("DF2", "DF4"):
            Mb, r12 = DFM[nm]; d = df[nm]["d_proj_kpc"]; own3 = R3(f, math.log10(Mb)); rJA = df[nm]["rJ_over_r12"] * r12
            for w in (50.0, 300.0):
                Vh = (G * 1e11 * MSUN * A0[f]) ** 0.25; dm = d * KPC; rJB = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
                RA = 2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC; b = boundary(rd, own3, rJA, rJB, RA); mv = d < N1052R3[f] and b is not None and r12 > b
                EN = df[nm]["E_N"] / math.log(10); eN = df[nm]["e_N"] / math.log(10)
                parts.append(f"{nm} w{w:.0f} {'moves -> Newton ' + format(EN, '+.3f') + (' LOW' if EN + 2 * eN < 0 else ' not LOW') if mv else 'stays (record LOW)'}")
        x = X1[(f, "NGC 147")]; Mb = 10 ** float(x["logMstar"]); d = float(x["d_host_kpc"]); r12 = 4 / 3 * float(x["rh_pc"]) / 1e3; own3 = R3(f, math.log10(Mb))
        p147 = [p for p in RB2["footings"][f]["per_system"] if p["name"] == "NGC 147"][0]; rJA = p147["rJ_over_r12"]["prim"] * p147["r12_pc"] / 1e3
        Vh = 230 * KMS; dm = d * KPC; rJB = dm * (G * Mb * MSUN / (2 * Vh * Vh * dm)) ** (1 / 3) / KPC
        for w in (50.0, 300.0):
            RA = 2 * G * Mb * MSUN / (w * KMS) ** 2 / KPC; b = boundary(rd, own3, rJA, rJB, RA); mv = d < M31R3[f] and b is not None and r12 > b
            parts.append(f"NGC147 w{w:.0f} {'moves -> Newton ' + format(float(x['Delta[Newton]']), '+.3f') if mv else 'stays (record LOW)'}")
        RES["row36"][f"{f}|{rd}"] = parts; P(f"  [{f}] {rd:6s}: " + "; ".join(parts) + "; IC 1613 no host: stays LOW -> row 36 FAILS")
json.dump(RES, open(os.path.join(HERE, "fcg1_dwarfs.json"), "w"), indent=1, default=str)
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "fcg1_dwarfs.out"), "w").write("\n".join(OUT) + "\n")

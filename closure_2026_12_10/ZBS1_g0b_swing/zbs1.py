"""ZBS1: G0b-R on MUT2's action with the clock flow's own charge layout (criteria ZBS1_CRITERIA.md).
    nice -n 15 python3 -I -B zbs1.py            -> zbs1.out, zbs1.json
    ZBS1_MUTATE=1 nice -n 15 python3 -I -B zbs1.py -> zbs1_MUTATE.out, zbs1_MUTATE.json  (Q_flow := C_law(R_3))
"""
import glob, json, math, os, csv

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("ZBS1_MUTATE") == "1"
TAG = "zbs1_MUTATE" if MUT else "zbs1"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s)

G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
RMS = {"canonical": 0.0563, "alt": 0.0558}; LINE = 0.0660
H = {k: math.sqrt(LINE ** 2 - v ** 2) for k, v in RMS.items()}
def nu(y): return 0.5 + math.sqrt(0.25 + 1.0 / y)

bud = json.load(open(os.path.join(ROOT, "deepseek_push/AGENTS_2026_12_09/R6CONV/r6conv_budget.json")))
g2 = json.load(open(os.path.join(ROOT, "deepseek_push/AGENTS_2026_12_10/G0B_DERIVE2/g0b2_numbers.json")))
out = {"lane": "ZBS1", "mutate": MUT, "headroom": H, "controls": {}, "footings": {}}
ok_all = True

# K1 planted truth
d = math.log10(1 + 0.618034 / nu(1.0))
k1 = abs(d - math.log10(1.381966)) <= 1e-6
say("K1 planted: delta", round(d, 7), "target", round(math.log10(1.381966), 7), "PASS" if k1 else "FAIL")
out["controls"]["K1"] = {"delta": d, "pass": k1}; ok_all &= k1

# SPARC
mast = {r["name"]: r for r in csv.DictReader(open(os.path.join(ROOT, "real_research/data/sparc_master_clean.csv")))}
gals = []
for f in sorted(glob.glob(os.path.join(ROOT, "real_research/data/sparc_data/*_rotmod.dat"))):
    name = os.path.basename(f).replace("_rotmod.dat", "")
    if name not in mast: continue
    rows = [l.split() for l in open(f) if l.strip() and not l.startswith("#")]
    R, Vo, eV, Vg, Vd, Vb = [float(x) for x in rows[-1][:6]]
    V2 = Vg * abs(Vg) + 0.5 * Vd * Vd + 0.7 * Vb * Vb
    if V2 <= 0: continue
    m = mast[name]; Mb = (1.33 * float(m["MHI"]) + 0.5 * float(m["L36"])) * 1e9
    gals.append({"name": name, "R_kpc": R, "V2": V2 * 1e6, "Mb": Mb})
say("SPARC galaxies with a positive outer baryonic V^2:", len(gals))

for fp in ("canonical", "alt"):
    cells = [c for c in bud["cells"][fp] if float(c["z"]) == 0.0]
    lm = [float(c["log_Mb"]) for c in cells]
    D3all = [c["D3"] for c in bud["cells"][fp]]
    k0 = (round(min(D3all), 4), round(max(D3all), 4))
    rec = {"canonical": (0.0095, 0.0681), "alt": (0.0086, 0.0616)}[fp]
    k0p = abs(k0[0] - rec[0]) <= 1e-4 and abs(k0[1] - rec[1]) <= 1e-4
    say(f"[{fp}] K0 D_3 range {k0} record {rec}", "PASS" if k0p else "FAIL"); ok_all &= k0p
    qf = [c["D3"] * c["C_law_over_Mb"] for c in cells]
    cl = [c["C_law_over_Mb"] for c in cells]
    r3 = [c["R3_kpc"] for c in cells]
    cos_ratio = g2["checks"]["N2"]["cos"][fp][1] / g2["checks"]["N1"]["seed"][fp][1]
    say(f"[{fp}] z0 cells log M_b {lm}")
    say(f"[{fp}] q_flow = Q_flow/M_b (S-seed) {[round(x, 4) for x in qf]}; C_law/M_b {[round(x, 2) for x in cl]}; S-cos/S-seed max ratio {cos_ratio:.4f}")
    def interp(xs, ys, x):
        if x <= xs[0]: return ys[0]
        if x >= xs[-1]: return ys[-1]
        for i in range(len(xs) - 1):
            if xs[i] <= x <= xs[i + 1]:
                t = (x - xs[i]) / (xs[i + 1] - xs[i]); return ys[i] + t * (ys[i + 1] - ys[i])
    res = {}
    for seed, scale in (("S-seed", 1.0), ("S-cos", cos_ratio)):
        dA, dB, nin = [], [], 0
        for g in gals:
            x = math.log10(g["Mb"])
            q = interp(lm, cl, x) if MUT else interp(lm, qf, x) * scale
            R3 = interp(lm, r3, x)
            Rm = g["R_kpc"] * KPC
            Mbar = g["V2"] * Rm / G / MSUN
            y = g["V2"] / Rm / A0[fp]
            Mdyn = nu(y) * Mbar
            dM = q * g["Mb"]
            if g["R_kpc"] <= R3: nin += 1
            dA.append(math.log10(1 + dM / Mdyn))
            dB.append(math.log10(1 + min(dM, dM * g["R_kpc"] / R3) / Mdyn))
        rA = math.sqrt(sum(v * v for v in dA) / len(dA)); rB = math.sqrt(sum(v * v for v in dB) / len(dB))
        mA = sorted(dA)[len(dA) // 2]; mB = sorted(dB)[len(dB) // 2]
        res[seed] = {"rms_a": rA, "rms_b": rB, "median_a": mA, "median_b": mB, "max_a": max(dA), "max_b": max(dB),
                     "pass_a": rA <= H[fp], "pass_b": rB <= H[fp], "K2_inside_R3": nin, "N": len(gals)}
        say(f"[{fp}] {seed}: R1(a) rms {rA:.4f} med {mA:.4f} max {max(dA):.4f} | R1(b) rms {rB:.4f} med {mB:.4f} max {max(dB):.4f} | headroom {H[fp]:.4f} | K2 R_last<=R_3 {nin}/{len(gals)}")
    s = res["S-seed"]
    if not ok_all: word = "NOT EVALUABLE"
    elif s["pass_a"]: word = "G0b-R MEETS THE INTERIOR ROWS (EXTERIOR NOT EVALUABLE)"
    elif s["pass_b"]: word = "G0b-R INTERIOR DEPENDS ON THE DUST PROFILE"
    else: word = "G0b-R FAILS AT SPARC"
    say(f"[{fp}] WORD: {word}")
    out["footings"][fp] = {"K0": {"range": k0, "pass": k0p}, "q_flow_z0": qf, "C_law_z0": cl, "R3_z0": r3,
                           "log_Mb": lm, "cos_ratio": cos_ratio, "R1": res, "word": word}
out["ok_controls"] = ok_all
json.dump(out, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")

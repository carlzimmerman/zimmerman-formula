# EIM3: do other published X-ray mass analyses reproduce the elliptical row's observed mass at 2 / 4 / 8 Re?
# Usage: python3 -I eim3.py <repo root> [--mutate-nfw | --mutate-word]
# Own code; imports neither qx18.py nor eim1.py / eim2.py. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
import sys, math, json

REPO = sys.argv[1]
MUT_NFW = "--mutate-nfw" in sys.argv
MUT_WORD = "--mutate-word" in sys.argv
LANE = REPO + "/closure_2026_12_07/EIM3_elliptical_other_xray_masses"
TAG = "_MUTATE_nfw" if MUT_NFW else ("_MUTATE_word" if MUT_WORD else "")
G, MS, KPC, MPC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e22
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LINE = 0.10
CARRIERS = ("NGC720", "NGC4472", "NGC1407")
out = []
def P(s=""):
    out.append(s); print(s)

def m_nfw(x):
    return math.log(1 + x) if MUT_NFW else math.log(1 + x) - x / (1 + x)

def hern(r, a):
    return r * r / (r + a) ** 2

rows = [l.rstrip("\n").split("\t") for l in open(REPO + "/real_research/data/humphrey2006_ellipticals.tsv") if not l.startswith("#")]
HUM = {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}
ORDER = [r[0] for r in rows[1:]]

def M_h06(name, r, factor=1.0):
    d = HUM[name]
    LK = float(d["LK_1e11"]) * 1e11; Re = float(d["Re_kpc"]); Mv = float(d["Mvir_1e12"]) * 1e12
    Rv = float(d["Rvir_kpc"]); c = float(d["c"]); a = Re / 1.8153; rs = Rv / c
    Mfit = float(d["ups_fit"]) * LK
    return factor * ((Mv - Mfit) * m_nfw(r / rs) / m_nfw(c) + Mfit * hern(r, a))

def M_law(Mb, r_kpc, a0):
    rm = r_kpc * KPC; gN = G * Mb * MS / rm ** 2
    return (0.5 * gN + math.sqrt(0.25 * gN ** 2 + a0 * gN)) * rm ** 2 / G / MS

def Mstar_K(name, r, ups=None):
    d = HUM[name]
    u = float(d["ups_krou"]) if ups is None else ups
    return u * float(d["LK_1e11"]) * 1e11 * hern(r, float(d["Re_kpc"]) / 1.8153)

# ---------- source models (masses at the SOURCE's distance, radius in the source's kpc) ----------
def rho_crit(H0):
    h = H0 * 1e3 / MPC
    return 3 * h * h / (8 * math.pi * G) / MS * KPC ** 3          # Msun / kpc^3

def M_source(src, r):
    k = src["kind"]
    if k == "h06like":                       # planted control: H06's own formula times a factor
        return M_h06(src["galaxy"], r, src.get("factor", 1.0))
    if k == "powerlaw":                      # M(R) = M75 (R / 75 kpc)^(3 - alpha)
        return src["M75"] * (r / 75.0) ** (3.0 - src["alpha"])
    if k in ("components", "points+components"):   # sum of analytic components
        tot = 0.0
        for comp in src["components"]:
            t = comp["type"]
            if t == "nfw_rs":                # scale radius and mass inside a stated radius
                tot += comp["M_at"] * m_nfw(r / comp["rs_kpc"]) / m_nfw(comp["r_at_kpc"] / comp["rs_kpc"])
            elif t == "nfw_delta":           # M_Delta, c_Delta with overdensity Delta x rho_crit(H0)
                Rd = (3 * comp["M_delta"] / (4 * math.pi * comp["Delta"] * rho_crit(comp["H0"]))) ** (1 / 3)
                tot += comp["M_delta"] * m_nfw(r * comp["c"] / Rd) / m_nfw(comp["c"])
            elif t == "hernquist":
                tot += comp["M_total"] * hern(r, comp["a_kpc"])
            elif t == "point":
                tot += comp["M"]
            elif t == "beta_gas":            # rho0 [Msun/kpc^3] (1 + (r/rc)^2)^(-1.5 beta)
                n = 4000; s = 0.0
                for i in range(n):
                    x = (i + 0.5) * r / n
                    s += (1 + (x / comp["rc_kpc"]) ** 2) ** (-1.5 * comp["beta"]) * x * x
                tot += 4 * math.pi * comp["rho0"] * s * r / n
            else:
                raise ValueError(t)
        return tot
    raise ValueError(k)

SQ2 = math.sqrt(2.0)
BINS = {2: (SQ2, 2 * SQ2), 4: (2 * SQ2, 4 * SQ2), 8: (4 * SQ2, 8 * SQ2)}      # in Re, record's distance (departure 1)

def stated(src, name):
    """Each stated value compared where it is stated: (r_rec / Re, Delta_T, assigned grading radius or None)."""
    d = HUM[name]; Dr = float(d["D_Mpc"]); Ds = src["D_S"]; Re = float(d["Re_kpc"]); res = []
    for rT, MT in src.get("points", []):
        r_rec = rT * Dr / Ds
        dT = math.log10((Dr / Ds) * MT / M_h06(name, r_rec))
        x = r_rec / Re
        m = next((mm for mm, (lo, hi) in BINS.items() if lo <= x < hi or (mm == 8 and x == hi)), None)
        res.append((x, dT, m))
    return res

def delta(src, name, m):
    """(Delta, covered, tier) at grading radius m Re. Tier T: stated values assigned to m; tier P: model inside its data range."""
    st = [dT for (x, dT, mm) in stated(src, name) if mm == m]
    if st:
        return sum(st) / len(st), True, "T"
    if src["kind"] in ("points",):
        return float("nan"), False, "T"
    d = HUM[name]; Dr = float(d["D_Mpc"]); Ds = src["D_S"]; r = m * float(d["Re_kpc"]); rS = r * Ds / Dr
    cov = src["r_in_kpc"] <= rS <= src["r_out_kpc"]
    M = (Dr / Ds) * M_source(src, rS)
    return math.log10(M / M_h06(name, r)), cov, "P"

def word_point(dl, cov):
    if not cov:
        return "NOT COVERED"
    inside = abs(dl) <= LINE
    if MUT_WORD:
        inside = not inside
    return "REPRODUCED" if inside else ("LOWER" if dl < 0 else "HIGHER")

def lane_word(words):
    cov = [w for w in words if w != "NOT COVERED"]
    off = [w for w in cov if w != "REPRODUCED"]
    if len(cov) < 2:
        return "NOT EVALUABLE"
    if not off:
        return "REPRODUCED"
    return "NOT REPRODUCED" if len(off) >= 2 else "MIXED"

P("EIM3: other published X-ray mass analyses against the elliptical row's observed mass (Humphrey+2006)")
P("kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. G10d not changed." + ("  [MUTATE: NFW term dropped]" if MUT_NFW else "") + ("  [MUTATE: word test inverted]" if MUT_WORD else ""))
P()

# ---------- K0: EIM2's stored row K means ----------
E2 = json.load(open(REPO + "/closure_2026_12_07/EIM2_elliptical_outer_radii_data_reach/eim2.json"))
k0_max = 0.0
for f, a0 in A0.items():
    D_all = sum(sum(math.log10(M_h06(n, m * float(HUM[n]["Re_kpc"])) / M_law(Mstar_K(n, m * float(HUM[n]["Re_kpc"])), m * float(HUM[n]["Re_kpc"]), a0))
                    for m in (2, 4, 8)) / 3 for n in ORDER) / 7
    k0_max = max(k0_max, abs(D_all - E2["regrade"][f]["K|none"]["D_all"]))
    for m in (2, 4):                         # at 2 and 4 Re all seven are measured, so EIM2's stored mean is over all seven
        mine = sum(math.log10(M_h06(n, m * float(HUM[n]["Re_kpc"])) / M_law(Mstar_K(n, m * float(HUM[n]["Re_kpc"])), m * float(HUM[n]["Re_kpc"]), a0)) for n in ORDER) / 7
        k0_max = max(k0_max, abs(mine - E2["regrade"][f]["K|none"]["per_radius_B"][str(m)][0]))
    six = [n for n in ORDER if n != "NGC4649"]   # EIM2's 8 Re mean is over the six measured galaxies
    mine = sum(math.log10(M_h06(n, 8 * float(HUM[n]["Re_kpc"])) / M_law(Mstar_K(n, 8 * float(HUM[n]["Re_kpc"])), 8 * float(HUM[n]["Re_kpc"]), a0)) for n in six) / 6
    k0_max = max(k0_max, abs(mine - E2["regrade"][f]["K|none"]["per_radius_B"]["8"][0]))
K0 = k0_max <= 1e-4
P(f"K0 EIM2 row K (D_all and the 2 / 4 / 8 Re means, both footings) reproduced: max |d| = {k0_max:.2e} (<= 1e-4): {'PASS' if K0 else 'FAIL'}")

# ---------- K1: planted ----------
k1a = 0.0; k1b = 0.0; wplant = []
for n in ORDER:
    for m in (2, 4, 8):
        dl, cov, _t = delta({"kind": "h06like", "galaxy": n, "D_S": float(HUM[n]["D_Mpc"]), "r_in_kpc": 0.0, "r_out_kpc": 1e9}, n, m)
        k1a = max(k1a, abs(dl))
        dl2, cov2, _t = delta({"kind": "h06like", "galaxy": n, "factor": 10 ** 0.2, "D_S": float(HUM[n]["D_Mpc"]), "r_in_kpc": 0.0, "r_out_kpc": 1e9}, n, m)
        k1b = max(k1b, abs(dl2 - 0.2))
        if m == 8 and n in CARRIERS:
            wplant.append(word_point(dl2, cov2))
K1 = k1a <= 1e-6 and k1b <= 1e-6 and all(w == "HIGHER" for w in wplant) and lane_word(wplant) == "NOT REPRODUCED"
P(f"K1 planted: same parameters Delta max {k1a:.1e}; x 10^0.2 gives +0.200 (max dev {k1b:.1e}), carriers {wplant}, lane word {lane_word(wplant)}: {'PASS' if K1 else 'FAIL'}")
P()

res = {"controls": {"K0_max": k0_max, "K0": K0, "K1": K1}, "galaxies": {}}
try:
    INP = json.load(open(LANE + "/eim3_inputs.json"))
except FileNotFoundError:
    INP = None
    P("no eim3_inputs.json yet: controls only")

if INP is not None:
    TIER = {"T": 0, "P": 1, "F": 2}
    prim = {}
    for n in ORDER:
        srcs = [x for x in INP["sources"] if x["galaxy"] == n]
        for x in srcs:
            x["_d"] = {m: delta(x, n, m) for m in (2, 4, 8)}
        cand = [x for x in srcs if not x.get("variant") and not x.get("bound")]
        cand.sort(key=lambda x: (not x["_d"][8][1], x["team"] != "OTHER", TIER[x["_d"][8][2]], -x["year"]))
        prim[n] = cand[0] if cand else None
        Re = float(HUM[n]["Re_kpc"])
        P(f"{n}: Re {Re} kpc, D_rec {HUM[n]['D_Mpc']} Mpc, M_H06(<2/4/8 Re) = " + " / ".join(f"{M_h06(n, m*Re)/1e11:.2f}" for m in (2, 4, 8)) + " e11 Msun")
        res["galaxies"][n] = {"sources": []}
        for x in sorted(srcs, key=lambda x: (x is not prim[n], x["ref"])):
            tag = "PRIMARY" if x is prim[n] else ("variant" if x.get("variant") else ("bound  " if x.get("bound") else "beside "))
            cells = []
            for m in (2, 4, 8):
                dl, cov, t = x["_d"][m]
                if not cov:
                    cells.append(f"{m}Re not covered")
                elif x.get("bound"):
                    cells.append(f"{m}Re >= {dl:+.3f} (lower bound)")
                else:
                    cells.append(f"{m}Re {dl:+.3f} {t} {word_point(dl, cov)}")
            P(f"  {tag} {x['ref'][:44]:<44s} {x['team']:5s} team, {x['data']:5s} data: " + " | ".join(cells))
            for (xr, dT, mm) in stated(x, n):
                P(f"            stated value at {xr:5.2f} Re ({xr*Re:5.1f} kpc at the record's distance): Delta {dT:+.3f}, " + (f"assigned to {mm} Re" if mm else "not assigned"))
            res["galaxies"][n]["sources"].append({"ref": x["ref"], "role": tag.strip(), "team": x["team"], "data": x["data"],
                                                  "delta": {str(m): x["_d"][m][0] for m in (2, 4, 8)}, "covered": {str(m): x["_d"][m][1] for m in (2, 4, 8)},
                                                  "tier": {str(m): x["_d"][m][2] for m in (2, 4, 8)}, "stated": stated(x, n)})
        if not srcs:
            P("  no other X-ray source with a usable mass")
    P()
    cw = []
    for n in CARRIERS:
        x = prim[n]
        cw.append("NOT COVERED" if x is None else word_point(x["_d"][8][0], x["_d"][8][1]))
    LW = lane_word(cw)
    P("Carriers at 8 Re (primary source): " + ", ".join(f"{n} {w}" + ("" if prim[n] is None or not prim[n]['_d'][8][1] else f" ({prim[n]['_d'][8][0]:+.3f}, {prim[n]['ref'][:14]})") for n, w in zip(CARRIERS, cw)))
    P(f"LANE WORD: {LW}")
    res["carrier_words"] = dict(zip(CARRIERS, cw)); res["lane_word"] = LW
    P()
    P("All seven at 8 Re (primary source): " + ", ".join(f"{n[3:]} " + ("none" if prim[n] is None else (word_point(prim[n]['_d'][8][0], prim[n]['_d'][8][1]) + (f" {prim[n]['_d'][8][0]:+.3f}" if prim[n]['_d'][8][1] else ""))) for n in ORDER))
    P()
    P("Information: the row with M_H06 replaced by the primary source, over the galaxies covered at each radius (line 0.15).")
    P("A stated value near, not at, the grading radius moves the row by its own Delta (departure 1).")
    res["rows"] = {}
    mean = lambda v: sum(v) / len(v)
    for f, a0 in A0.items():
        P(f"[{f}]")
        res["rows"][f] = {}
        for m in (2, 4, 8):
            covd = [n for n in ORDER if prim[n] is not None and prim[n]["_d"][m][1]]
            if not covd:
                P(f"  {m} Re: no galaxy covered"); continue
            r = {n: m * float(HUM[n]["Re_kpc"]) for n in covd}
            K_h = [math.log10(M_h06(n, r[n]) / M_law(Mstar_K(n, r[n]), r[n], a0)) for n in covd]
            dl = [prim[n]["_d"][m][0] for n in covd]
            C_h = [E2["regrade"][f]["per_galaxy_C"][n]["none"][(2, 4, 8).index(m)] for n in covd]
            P(f"  {m} Re ({len(covd)} galaxies: {', '.join(x[3:] for x in covd)}): row K H06 {mean(K_h):+.3f} -> replaced {mean(K_h) + mean(dl):+.3f}; "
              f"row C H06 {mean(C_h):+.3f} -> replaced {mean(C_h) + mean(dl):+.3f}; mean Delta {mean(dl):+.3f}")
            res["rows"][f][str(m)] = {"galaxies": covd, "K_h06": mean(K_h), "K_repl": mean(K_h) + mean(dl), "C_h06": mean(C_h), "C_repl": mean(C_h) + mean(dl),
                                      "per_galaxy_C_h06": dict(zip(covd, C_h)), "per_galaxy_C_repl": {n: c + d for n, c, d in zip(covd, C_h, dl)}}
            if m == 8:
                P("      per galaxy row C: " + ", ".join(f"{n[3:]} {c:+.2f} -> {c + d:+.2f}" for n, c, d in zip(covd, C_h, dl)))
                six = [n for n in covd if n != "NGC4649"]      # EIM2: NGC 4649's 8 Re point is beyond H06's data
                if len(six) != len(covd):
                    i6 = [covd.index(n) for n in six]
                    P(f"      without NGC 4649 ({len(six)} galaxies): row K {mean([K_h[i] for i in i6]):+.3f} -> {mean([K_h[i] + dl[i] for i in i6]):+.3f}; "
                      f"row C {mean([C_h[i] for i in i6]):+.3f} -> {mean([C_h[i] + dl[i] for i in i6]):+.3f}")
                    res["rows"][f]["8_without_4649"] = {"C_h06": mean([C_h[i] for i in i6]), "C_repl": mean([C_h[i] + dl[i] for i in i6]),
                                                        "K_h06": mean([K_h[i] for i in i6]), "K_repl": mean([K_h[i] + dl[i] for i in i6])}
    res["int_table"] = {n: (None if prim[n] is None or not prim[n]["_d"][8][1] else int(round(1000 * prim[n]["_d"][8][0]))) for n in ORDER}
    P()
    P("Not graded (listed):")
    for t in INP["listed_not_graded"]:
        P("  - " + t)

ok = K0 and K1
P()
P("CONTROLS " + ("PASS" if ok else "FAIL"))
res["controls_pass"] = ok
open(LANE + f"/eim3{TAG}.out", "w").write("\n".join(out) + "\n")
json.dump(res, open(LANE + f"/eim3{TAG}.json", "w"), indent=1, default=str)
sys.exit(0 if ok else 1)

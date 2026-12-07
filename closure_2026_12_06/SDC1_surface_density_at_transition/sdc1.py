"""SDC1: dark column at the radius where enclosed g_bar = a0 (criteria SDC1_CRITERIA.md). MUTATE=1: V_obs := V_bar."""
import glob, json, math, os, random
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUTATE = os.environ.get("MUTATE") == "1"
G = 6.67430e-11; KPC = 3.0856775814913673e19; PC = KPC / 1e3; MSUN = 1.98892e30
SIG_UNIT = MSUN / PC**2                       # kg/m^2 per Msun/pc^2
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LAW = os.environ.get("LAW", "rar")   # D2: "simple" = the standing law g^2/(a0 + g) = g_N
nu = (lambda y: 0.5 + math.sqrt(0.25 + 1.0 / y)) if LAW == "simple" else (lambda y: 1.0 / (1.0 - math.exp(-math.sqrt(y))))
NU1 = nu(1.0)
sig_half = lambda a0: a0 / (2 * math.pi * G) / SIG_UNIT
sig_law = lambda a0: (NU1 - 1) * a0 / (math.pi * G) / SIG_UNIT
out = {"mutate": MUTATE, "law": LAW, "nu1": NU1, "law_over_half": 2 * (NU1 - 1)}


def sigma_at_transition(r, gbar, gobs, a0):
    """outermost downward crossing of a0; None if none inside the range."""
    for i in range(len(r) - 2, -1, -1):
        if gbar[i] >= a0 > gbar[i + 1] and gbar[i + 1] > 0:
            f = (math.log(gbar[i]) - math.log(a0)) / (math.log(gbar[i]) - math.log(gbar[i + 1]))
            rt = r[i] + f * (r[i + 1] - r[i])
            go = math.exp(math.log(gobs[i]) + f * (math.log(gobs[i + 1]) - math.log(gobs[i])))   # D-pre
            return (go - a0) / (math.pi * G) / SIG_UNIT, a0 * rt**2 / G / MSUN
    return None


# ---- controls
C = {}
C["C1_half_canonical"] = sig_half(FOOT["canonical"]); C["C1_pass"] = abs(C["C1_half_canonical"] - 106.9) < 0.1
rs = [0.25 * (i + 1) * KPC for i in range(40)]; Rd = 2 * KPC; M = 3e10 * MSUN
gb = [G * M * (1 - math.exp(-x / Rd) * (1 + x / Rd)) / x**2 for x in rs]
for f, a0 in FOOT.items():
    s = sigma_at_transition(rs, gb, [g * nu(g / a0) for g in gb], a0)[0]
    z = sigma_at_transition(rs, gb, gb, a0)[0]
    C[f"C2_{f}_rel"] = abs(s / sig_law(a0) - 1); C[f"C3_{f}"] = z
C["C2_pass"] = all(C[f"C2_{f}_rel"] < 1e-3 for f in FOOT)
C["C3_pass"] = all(abs(C[f"C3_{f}"]) < 1e-12 for f in FOOT)
out["controls"] = C
assert C["C1_pass"] and C["C2_pass"] and C["C3_pass"], C


def load(path, ups):
    r, go, gbr = [], [], []
    for ln in open(path):
        if ln.startswith("#") or not ln.strip():
            continue
        R, V, eV, Vg, Vd, Vb = map(float, ln.split()[:6])
        if R <= 0 or V <= 0:
            continue
        vb2 = Vg * abs(Vg) + ups[0] * Vd**2 + ups[1] * Vb**2
        rr = R * KPC
        gbar = vb2 * 1e6 / rr
        r.append(rr); gbr.append(gbar); go.append((vb2 if MUTATE else V * V) * 1e6 / rr)
    return r, gbr, go


def spearman(x, y):
    rk = lambda v: [sorted(v).index(a) for a in v]
    a, b = rk(x), rk(y); n = len(a); ma, mb = sum(a) / n, sum(b) / n
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    return num / math.sqrt(sum((p - ma)**2 for p in a) * sum((q - mb)**2 for q in b))


med = lambda v: sorted(v)[len(v) // 2] if len(v) % 2 else 0.5 * sum(sorted(v)[len(v) // 2 - 1:len(v) // 2 + 1])
files = sorted(glob.glob(os.path.join(ROOT, "real_research", "data", "sparc_data", "*_rotmod.dat")))
out["n_files"] = len(files)
for f, a0 in FOOT.items():
    fw = {}
    for uname, ups in (("PRIMARY", (0.5, 0.7)), ("BRACKET", (1.0, 1.0))):
        logs, logm, nonpos, nocross, few = [], [], 0, 0, 0
        for p in files:
            r, gbr, go = load(p, ups)
            if len(r) < 5:
                few += 1; continue
            s = sigma_at_transition(r, gbr, go, a0)
            if s is None:
                nocross += 1; continue
            if s[0] < 1e-9:   # D1: rounding zero counts as non-positive
                nonpos += 1; continue
            logs.append(math.log10(s[0])); logm.append(math.log10(s[1]))
        rec = {"n_used": len(logs), "n_few": few, "n_no_crossing": nocross, "n_nonpositive": nonpos}
        if len(logs) >= 10:
            m = med(logs); rnd = random.Random(1)
            boots = [med([rnd.choice(logs) for _ in logs]) for _ in range(2000)]
            mb = sum(boots) / len(boots); se = math.sqrt(sum((b - mb)**2 for b in boots) / (len(boots) - 1))
            dl, dh = m - math.log10(sig_law(a0)), m - math.log10(sig_half(a0))
            word = ("LAW PREFERRED" if abs(dl) < abs(dh) and abs(dh) > 3 * se else
                    "a0/2piG PREFERRED" if abs(dh) < abs(dl) and abs(dl) > 3 * se else "NOT DECIDED")
            rec.update(median_log10=m, se=se, log_law=math.log10(sig_law(a0)), log_half=math.log10(sig_half(a0)),
                       d_law=dl, d_half=dh, word=word, scatter_mad=1.4826 * med([abs(x - m) for x in logs]),
                       spearman_vs_logM=spearman(logm, logs), half_within_0p1dex=abs(dh) <= 0.1)
        else:
            rec["word"] = "NO WORD"
        fw[uname] = rec
    wp, wb = fw["PRIMARY"]["word"], fw["BRACKET"]["word"]
    fw["FOOTING_WORD"] = wp if wp == wb else ("NO WORD" if "NO WORD" in (wp, wb) else "NOT DECIDED (UPSILON)")
    out[f] = fw
print(json.dumps(out, indent=1))

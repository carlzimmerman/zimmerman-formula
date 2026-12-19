#!/usr/bin/env python3
"""CHER1: does gravitational Cherenkov radiation from UHE cosmic rays close CONE1's subluminal khronon window?

Charter FROZEN_CRITERIA.md, details ADDENDUM_A1.md, ADDENDUM_A2.md and ADDENDUM_A3.md. Reuses C5's machinery unedited (outputs redirected), as CONE1.
Information only; frozen v3s kappa = 1/2 FITTED; footings never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B cher1_cherenkov.py [--mutate M1|M2|M3]
"""
import json, os, sys, time
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"cher1_cherenkov{TAG}.out")
JSONF = os.path.join(HERE, f"cher1_results{TAG}.json")

src = open(C5).read()
src = src[:src.index("# ------------------------------------------------------------------ H4")]
src = src.replace('OUT = os.path.join(HERE, f"c5_health{TAG}.out")', 'OUT = os.devnull')
src = src.replace('JSON = os.path.join(HERE, f"c5_health_results{TAG}.json")', 'JSON = os.devnull')
g = {"__name__": "c5lib", "__file__": C5}
os.environ.pop("C5_MUTATE", None)
_saved = sys.stdout
sys.stdout = open(os.devnull, "w")
exec(compile(src, C5, "exec"), g)
sys.stdout = _saved
mp, bg, mats, modes, PC, c_SI = g["mp"], g["bg"], g["mats"], g["modes"], g["PC"], g["c_SI"]
FOOT = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LPC = 24
HBARC = mp.mpf("1.97327e-16")      # GeV m
MPL = mp.mpf("1.2209e19")          # GeV
GNAT = 1 / MPL ** 2
KPC = 1e3 * PC
PATHS = {"10 kpc": 10 * KPC, "100 Mpc": 1e5 * KPC}
EN = {"1e19 eV": mp.mpf("1e10"), "1e20 eV": mp.mpf("1e11")}   # GeV
JSCALE = 0 if MUT == "M1" else (1000 if MUT == "M3" else 1)

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

def a0L(foot):
    return mp.mpf(FOOT[foot]) * LPC * PC / c_SI ** 2

NPHI = 8
def jvec(ct, phi):
    st = mp.sqrt(max(0, 1 - ct * ct))
    px, py, pz = st * mp.cos(phi), st * mp.sin(phi), ct
    return [-1, px, py, pz, 1, (px * px - py * py) / 2, px * py, 0, 0, 0]

def null_vectors(Ms, r):
    A = Ms[0] + r * Ms[1] + r * r * Ms[2]
    U, Sv, V = mp.svd_c(A)
    Vh = V.transpose_conj()
    return [Vh[:, i] for i in range(10) if Sv[i] < mp.mpf(10) ** -15 * Sv[0]]

def strength(Ms, r, kk, ct_kin):
    """R = v * <sum_e |j.e|^2 / (e^dag dM e)>_phi at Cherenkov cos = ct_kin."""
    dM = Ms[1] + 2 * r * Ms[2]
    tot = mp.mpf(0)
    vs = null_vectors(Ms, r)
    for e in vs:
        nrm = mp.re((e.transpose_conj() * dM * e)[0])
        acc = mp.mpf(0)
        for jp in range(NPHI):
            j = jvec(ct_kin, 2 * mp.pi * jp / NPHI)
            acc += abs(sum(JSCALE * j[a] * e[a] for a in range(10))) ** 2
        tot += acc / NPHI / nrm
    return mp.re(r) / kk * tot, len(vs)

def ref_R(kk, vT2, ct=None, foot="canonical"):
    """slowed-tensor reference: Minkowski block, hp/hx omega^2 coefficients x 1/vT^2."""
    par = bg(a0L(foot), y=0, beta_v=mp.mpf("1e-3"), etaf=mp.mpf("1.25"), gFf=1, mu=0, theta=0)
    par["P0"] = 0; par["g"] = 0
    Ms = mats(par, kk)
    for a in (5, 6):
        Ms[2][a, a] = Ms[2][a, a] / vT2
    r = kk * mp.sqrt(vT2)
    dM = Ms[1] + 2 * r * Ms[2]
    vs = null_vectors(Ms, r)
    vs = [e for e in vs if abs(e[5]) + abs(e[6]) > mp.mpf(10) ** -20]
    c = mp.sqrt(vT2) if ct is None else ct
    tot = mp.mpf(0)
    for e in vs:
        nrm = mp.re((e.transpose_conj() * dM * e)[0])
        acc = sum(abs(sum(jvec(c, 2 * mp.pi * jp / NPHI)[a] * e[a] for a in range(10))) ** 2 for jp in range(NPHI)) / NPHI
        tot += acc / nrm
    return mp.sqrt(vT2) * tot, len(vs)

VT2 = mp.mpf("0.8")
def S_point(task):
    foot, etaf, y, ct_bg, kk = task
    th = mp.acos(ct_bg)
    par = bg(a0L(foot), y=y, beta_v=mp.mpf("1e-3"), etaf=etaf, gFf=1, mu=0, theta=th)
    try:
        mo = modes(par, kk)
    except mp.libmp.libhyper.NoConvergence:          # A3: exactly repeated roots; nudge k by 1e-6 (rel)
        kk = kk * (1 + mp.mpf("1e-6"))
        mo = modes(par, kk)
    Ms = mo["Ms"]
    Rref, _ = ref_R(kk, VT2, foot=foot)
    out, seen = [], []
    for rr in mo["roots"]:
        r = rr["w"]
        if abs(mp.im(r)) > mp.mpf(10) ** -20 * abs(r) or mp.re(r) <= 0:
            continue
        v = mp.re(r) / kk
        if any(abs(r - q) <= mp.mpf(10) ** -12 * abs(q) for q in seen):
            continue
        seen.append(r)
        if v >= 1 - mp.mpf(10) ** -30 or MUT == "M2":
            out.append({"v2": mp.nstr(v * v, 12), "S": "0", "n": 0})
            continue
        R, n = strength(Ms, mp.re(r), kk, v)
        out.append({"v2": mp.nstr(v * v, 12), "S": mp.nstr(VT2 * (1 - VT2) ** 2 * R / Rref, 15), "n": n})
    return {"foot": foot, "etaf": mp.nstr(etaf, 10), "y": mp.nstr(y, 6), "ct": mp.nstr(ct_bg, 10),
            "k": mp.nstr(kk, 4), "modes": out, "Stot": mp.nstr(sum(mp.mpf(m["S"]) for m in out), 15)}

def main():
    T0 = time.time()
    log(f"CHER1  mutate={MUT}  beta=1e-3  gamma_F=gamma_L  mu_K=0  L*={LPC} pc  v_T^2(ref)={VT2}")

    # ---------------- C1
    s_crit = mp.mpf("1.799e5")
    D33 = 2 * (c_SI ** 2 / FOOT["canonical"]) / s_crit
    c1a = abs(D33 / mp.mpf("1.067e22") - 1)
    t10 = 10 * KPC / HBARC
    mn41 = mp.sqrt(MPL ** 2 / ((mp.mpf("0.1") * mp.mpf("3e11")) ** 3 * t10))
    shape = []
    for kk in (mp.mpf(10) ** 6, mp.mpf(10) ** 12):
        a, _ = ref_R(kk, mp.mpf("0.5")); b, _ = ref_R(kk, mp.mpf("0.8"))
        shape.append(abs((a / (mp.mpf("0.5") * mp.mpf("0.25"))) / (b / (mp.mpf("0.8") * mp.mpf("0.04"))) - 1))
    log(f"  L33 control D_loss {mp.nstr(D33, 5)} m (rel dev {mp.nstr(c1a, 3)}); MN (4.1) recomputed {mp.nstr(mn41, 4)}; "
        f"sin^4 shape dev {[mp.nstr(q, 3) for q in shape]}")
    check("C1", c1a < 1e-3 and mp.mpf("1e-15") <= mn41 <= mp.mpf("4e-15") and max(shape) < 1e-9,
          f"L33 rel {mp.nstr(c1a, 3)}; MN(4.1) {mp.nstr(mn41, 3)}; sin^4 law dev {mp.nstr(max(shape), 3)}",
          "L33 to 1e-3 AND MN 2e-15 within x2 AND reference v^2 sin^4 law to 1e-9 (A2)")

    # ---------------- C2 tensors at a fixed non-Cherenkov source angle
    par = bg(a0L("canonical"), y=0, beta_v=mp.mpf("1e-3"), etaf=mp.mpf("1.25"), gFf=1, mu=0, theta=0)
    kk = mp.mpf(10) ** 6
    mo = modes(par, kk)
    c60 = mp.mpf("0.5")
    tens = None
    for rr in mo["roots"]:
        if abs(rr["w"] / kk - 1) < mp.mpf(10) ** -20:
            R, n = strength(mo["Ms"], mp.re(rr["w"]), kk, c60)
            tens = (R, n)
            break
    R1, n1 = ref_R(kk, mp.mpf(1), ct=c60)
    c2t = abs(tens[0] / R1 - 1) if (tens and JSCALE) else (0 if not JSCALE else mp.inf)
    log(f"  tensor |j.e|^2/N at 60 deg: theory {mp.nstr(tens[0], 12) if tens else None} (x{tens[1] if tens else 0}) "
        f"vs GR block {mp.nstr(R1, 12)} (x{n1})")

    # ---------------- grid
    ETAS = [mp.mpf(1) + mp.mpf("1e-6"), mp.mpf("1.01"), mp.mpf("1.1"), mp.mpf("1.25"), mp.mpf("1.5"), mp.mpf(2), mp.mpf(4)]
    YS = [0, "1e-4", "1e-3", "1e-2", "0.1", "0.3", 1, 3, 10, 100, "1e3", "1e4", "1e6"]
    KS = [mp.mpf(10) ** e for e in (6, 8, 10, 12)]
    GLx = [(1 - mp.sqrt(mp.mpf(3) / 5)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(mp.mpf(3) / 5)) / 2]
    GLw = [mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18]
    FOOTS = ["canonical", "alt"]
    if MUT:
        ETAS = [mp.mpf("1.25")]; YS = [0, 1, "1e4", "1e6"]
    tasks = [(f, e, mp.mpf(y), c, kk) for f in FOOTS for e in ETAS for y in YS for c in GLx for kk in KS]
    log(f"  grid: {len(tasks)} solves")
    with mpr.Pool(6) as pool:
        pts = pool.map(S_point, tasks, chunksize=1)
    log(f"  grid done {time.time() - T0:.0f} s")
    fin = all(mp.isfinite(mp.mpf(p["Stot"])) for p in pts)
    check("C2", (tens is not None and c2t < 1e-9 and fin) or (not JSCALE and fin),
          f"tensor/GR rel {mp.nstr(c2t, 3)}; all S finite {fin}", "tensor = GR to 1e-9 AND every S finite")

    def S_at(foot, etaf, y, ct, kk):
        for p in pts:
            if p["foot"] == foot and p["etaf"] == mp.nstr(etaf, 10) and p["y"] == mp.nstr(mp.mpf(y), 6) \
                    and p["ct"] == mp.nstr(ct, 10) and p["k"] == mp.nstr(kk, 4):
                return mp.mpf(p["Stot"])

    def S_ext(foot, etaf, y, ct, ktarget):
        a, b = S_at(foot, etaf, y, ct, KS[-2]), S_at(foot, etaf, y, ct, KS[-1])
        if a == 0 or b == 0:
            return mp.mpf(0), "zero"
        if abs(b / a - 1) < 1e-3:
            return b, "const"
        m = mp.log(b / a) / mp.log(KS[-1] / KS[-2])
        return b * (ktarget / KS[-1]) ** m, f"pow {mp.nstr(m, 4)}"

    def Sbar(foot, etaf, y, kt):
        return sum(w_ * S_ext(foot, etaf, y, c, kt)[0] for w_, c in zip(GLw, GLx))

    # ---------------- C3 / C4 / C5
    table, prem = {}, {}
    for foot in FOOTS:
        a0 = mp.mpf(FOOT[foot])
        lM = c_SI ** 2 / a0
        for etaf in ETAS:
            key = f"{foot} eta/gL={mp.nstr(etaf, 8)}"
            row = {"S_bar_y": {}, "D": {}}
            for En, E in EN.items():
                pkp = E / HBARC                                   # k = p in 1/m
                rM = mp.sqrt(6.6743e-11 * (E * mp.mpf("1.602176634e-10")) / c_SI ** 4 / a0 * c_SI ** 2)
                Lst = LPC * PC
                # linear (EMS form)
                Slin = Sbar(foot, etaf, 0, pkp * Lst)
                Dlin = (1 / (Slin * GNAT * E ** 3 * mp.mpf("0.0052")) * HBARC) if Slin > 0 else mp.inf
                # Milgrom form with this action's screening
                ys = [mp.mpf(y) for y in YS]
                Sy = [Sbar(foot, etaf, y, (Lst / rM) * mp.sqrt(y) if y > 0 else KS[-1]) for y in ys]
                integ = mp.mpf(0)
                for i in range(len(ys) - 1):
                    integ += (Sy[i] + Sy[i + 1]) / 2 * (ys[i + 1] - ys[i])
                if Sy[-2] > 0 and Sy[-1] > 0:
                    slope = mp.log(Sy[-1] / Sy[-2]) / mp.log(ys[-1] / ys[-2])
                else:
                    slope = -mp.inf
                premise = slope < -1
                if premise and mp.isfinite(slope) and Sy[-1] > 0:
                    integ += Sy[-1] * ys[-1] / (-slope - 1)
                Dmil = 2 * lM / integ if integ > 0 else mp.inf
                gov = Dmil if premise else Dlin
                row["S_bar_y"][En] = {mp.nstr(y, 4): mp.nstr(s, 6) for y, s in zip(ys, Sy)}
                row["D"][En] = {"D_linear_m": mp.nstr(Dlin, 4), "D_milgrom_m": mp.nstr(Dmil, 4), "slope_y": mp.nstr(slope, 4),
                                "premise": bool(premise), "governing_m": mp.nstr(gov, 4), "rM_m": mp.nstr(rM, 4),
                                "survives": {pn: bool(gov >= pv) for pn, pv in PATHS.items()}}
            row["survives_all"] = all(all(d["survives"].values()) for d in row["D"].values())
            table[key] = row
            d20 = row["D"]["1e20 eV"]
            log(f"  {key}: S(y=0)={row['S_bar_y']['1e20 eV']['0.0']}  S(1)={row['S_bar_y']['1e20 eV']['1.0']}  "
                f"S(1e6)={row['S_bar_y']['1e20 eV']['1.0e+6']}  slope {d20['slope_y']}  D_lin {d20['D_linear_m']} m  "
                f"D_Mil {d20['D_milgrom_m']} m  premise {d20['premise']}  survives all {row['survives_all']}")
    res["table"] = table
    prem_all = all(r_["D"][e]["premise"] for r_ in table.values() for e in EN)
    check("C3", True, "linear D reported per row (information unless the premise fails)", "reported")
    check("C4", prem_all, f"premise (S falls faster than 1/y at y 1e4..1e6) holds in all rows: {prem_all}",
          "premise holds -> Milgrom form governs; else C3 governs")
    allowed = {f: [k_ for k_, r_ in table.items() if k_.startswith(f) and r_["survives_all"]] for f in FOOTS}
    check("C5", True, f"allowed eta rows {allowed}", "reported per footing")
    cand = all(table[f"{f} eta/gL=1.25"]["survives_all"] for f in FOOTS)
    edge = all(table[f"{f} eta/gL={mp.nstr(ETAS[0], 8)}"]["survives_all"] for f in FOOTS) if not MUT else None
    grp = all(table[f"{f} eta/gL={mp.nstr(e, 8)}"]["survives_all"] for f in FOOTS for e in ETAS if e >= mp.mpf(32) / 27) if not MUT else cand
    nonempty = all(len(v) > 0 for v in allowed.values())
    check("C6", nonempty, f"window non-empty {nonempty}; candidate 1.25 survives {cand}; edge 1+1e-6 survives {edge}; "
          f"all eta >= 32/27 survive {grp}", "non-empty")
    if not nonempty:
        word = "CHER1-CLOSED"
    elif cand:
        word = "CHER1-WIDE-WINDOW-SURVIVES"
    else:
        word = "CHER1-NEAR-LUMINAL-ONLY"
    if not (checks[0]["pass"] and checks[1]["pass"]):
        word = "CHER1-NOT-EVALUABLE"
    npass = sum(c["pass"] for c in checks)
    log(f"CHER1 {npass}/{len(checks)} checks PASS   VERDICT {word}")
    res.update({"checks": checks, "verdict": word, "points": pts, "runtime_s": time.time() - T0})
    ok = npass == len(checks)
    if MUT:
        if MUT in ("M1", "M2"):
            bite = word != "CHER1-CLOSED" and all(r_["D"][e]["governing_m"] in ("+inf", "inf") for r_ in table.values() for e in EN)
            log(f"mutation {MUT}: no coupling/no channel -> D = inf everywhere and verdict not CLOSED: {bite}")
        else:
            normal = json.load(open(os.path.join(HERE, "cher1_results.json")))["table"]
            ratios = [mp.mpf(normal[k_]["D"][e]["governing_m"]) / mp.mpf(r_["D"][e]["governing_m"])
                      for k_, r_ in table.items() for e in EN]
            bite = min(ratios) >= 1e5
            log(f"mutation M3: governing D falls by >= 1e5 at the candidate: {bite} (min ratio {mp.nstr(min(ratios), 4)})")
        res["bite"] = bool(bite)
        ok = bool(bite)
    open(OUTF, "w").write("\n".join(lines) + "\n")
    json.dump(res, open(JSONF, "w"), indent=1, default=str)
    sys.exit(0 if (ok and not MUT) else (1 if MUT else 1))


if __name__ == "__main__":
    main()

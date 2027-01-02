#!/usr/bin/env python3
"""NPL1: ODF1's flattened cold shape against every counted published near-plane (z <= 0.6 kpc) total vertical
measurement of ENTRIES.md, on MPD2's 25 star-and-gas counts per footing (FROZEN_CRITERIA.md, 8a15b2a3cc; entries
de24558678).

    python3 -I -B npl1.py all                        full run -> npl1.out, npl1_results.json
    NPL1_SAB=S1|S2|S3 python3 -I -B npl1.py checks   sabotage runs (known answers only) -> npl1_checks_SABOTAGE_*.out

Units inside: kpc, km/s, Msun; columns in Msun/pc^2, potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
SAB = os.environ.get("NPL1_SAB", "")
for _k in ("MPD1_SAB", "MPD2_SAB", "MPD4_SAB", "MPD5_SAB"):
    os.environ.pop(_k, None)
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_argv = sys.argv[:]; sys.argv = [sys.argv[0], "import"]
M5 = load("mpd5_mod", os.path.join(ROOT, "closure_2027_01_01", "MPD5_round_reading_at_400_pc", "mpd5.py"))
sys.argv = _argv
P1, P2 = M5.P1, M5.P2
S = P2.S; TB = P1.TB
G = S.G; R0 = S.R0; PC2 = 1e6
TWO_PI_G = 2 * math.pi * G
FOOT = ("canonical", "alt")
LABEL = P2.LABEL; RHO = P2.RHO; CENS = P2.CENS; MASSES = P1.MASSES
HF = 2.0 if SAB == "S2" else 1.0        # S2: every entry height doubled
SGN = -1.0 if SAB == "S3" else 1.0      # S3: sign of n flipped

# ---------------------------------------------------------------- ENTRIES.md (quoted)
# id, team, kind (P, KZ, ST, SR = Sigma rule), z, value, sigma_up (model above), sigma_down, method class
ENTRIES = [
    ("WID", "Widmark", "P", 0.4, 301.8, 6.0, 6.0, "PS"),
    ("LWI", "Li & Widrow", "P", 0.5, 376.1, 4.6, 4.6, "DF"),
    ("BI35", "Bienayme", "KZ", 0.35, 44.2, 2.3, 2.9, "DF"),
]
TEAMS = ["Widmark", "Li & Widrow", "Bienayme"]
INFO = [
    ("I-BI24", "KZ", 0.5, 45.4, 0.05 * 45.4), ("I-LW22", "KZ", 0.5, 48.8, 0.4), ("I-LW22T", "ST", 0.5, 47.6, 0.4),
    ("I-GUO24-P", "P", 0.4, 303.0, 0.05 * 303.0), ("I-GUO24-K", "KZ", 0.5, 46.7, 0.05 * 46.7),
    ("I-GUO20-P", "P", 0.4, 349.0, 0.05 * 349.0), ("I-GUO20-K", "KZ", 0.4, 47.7, 0.05 * 47.7),
    ("I-XIA16-P", "P", 0.4, 332.0, 0.05 * 332.0), ("I-XIA16-K", "KZ", 0.4, 45.9, 0.05 * 45.9),
    ("I-W2B", "P", 0.4, 312.9, 11.2), ("I-KOR", "KZ", 0.35, 42.0, 6.0), ("I-MPD6", "P", 0.4, 262.0, 54.2),
]
# R2 systematic fractions (page section 4; set from RED_TEAM.md): phase spiral, equilibrium DF/Jeans
S_R2 = {"PS": 0.10, "DF": 0.50}
S_R2_SIGNED = {"PS": 0.10, "DF": 0.10}   # information: only biases documented in the direction that would help the model

# ---------------------------------------------------------------- known answers (page section 5)
K1REF = {"newton": 308.0, "canonical": 460.0, "alt": 482.9}
_m4 = json.load(open(os.path.join(ROOT, "closure_2027_01_01", "MPD4_published_vertical_force_below_1kpc", "mpd4_results.json")))
K2REF = {"newton": _m4["newton"]["mcm|C-own|-"]["KZ0.35"], "canonical": _m4["odf"]["canonical|mcm|C-own|-"]["KZ0.35"],
         "alt": _m4["odf"]["alt|mcm|C-own|-"]["KZ0.35"]}
K3REF = {"canonical": 333.7, "alt": 336.6}
K4REF = {"canonical": 12.4, "alt": 16.0}


def heights():
    hs = set()
    for e in ENTRIES:
        hs.add(round(e[3] * HF, 4))
    for i in INFO:
        hs.add(round(i[2] * HF, 4))
    return sorted(hs)


def quantities(F):
    """F(R, z) -> (g_R, g_z). P, KZ, ST at every needed height (MPD4's formulas)."""
    out = {}; dR = 0.05
    for Z in heights():
        gz = float(np.asarray(F(np.array([R0]), np.array([Z]))[1])[0])
        out[f"KZ{Z}"] = abs(gz) / TWO_PI_G / PC2
        zz = np.linspace(-Z, Z, 401)
        gRp = np.asarray(F(np.full_like(zz, R0 + dR), zz)[0]); gRm = np.asarray(F(np.full_like(zz, R0 - dR), zz)[0])
        rad = ((R0 + dR) * gRp - (R0 - dR) * gRm) / (2 * dR) / R0
        out[f"ST{Z}"] = (-2 * gz - float(np.trapz(rad, zz))) / (2 * TWO_PI_G) / PC2
        zs = np.linspace(0.0, Z, 801)
        out[f"P{Z}"] = float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))
    return out


def mval(q, kind, Z):
    Z = round(Z * HF, 4)
    return q[f"{kind}{Z}"]


def nfac(model, val, su, sd):
    return SGN * (model - val) / (su if model >= val else sd)


def score(q, extra=None, sfrac=None):
    res = {}
    for mid, team, kind, Z, v, su, sd, cls in ENTRIES:
        add = 0.0 if sfrac is None else sfrac[cls] * v
        if extra:
            add = math.hypot(add, extra.get(f"{kind}{round(Z * HF, 4)}", 0.0))
        su2, sd2 = math.hypot(su, add), math.hypot(sd, add)
        if kind == "SR":
            cands = [("KZ", mval(q, "KZ", Z)), ("ST", mval(q, "ST", Z))]
            n, used, mv = min((nfac(m, v, su2, sd2), k, m) for k, m in cands)
        else:
            mv = mval(q, kind, Z); n = nfac(mv, v, su2, sd2); used = kind
        res[mid] = dict(team=team, n=n, used=used, model=mv)
    return res


# ---------------------------------------------------------------- solves
GRIDS = {}


def grid(f):
    if f not in GRIDS:
        GRIDS[f] = S.SphGrid(f)
    return GRIDS[f]


def solve_field(f, rho, foot=None):
    gr = grid(f); M = gr.cell_mass(rho)
    a0 = None if foot is None else S.A0[foot] * (2.0 if SAB == "S1" else 1.0)
    sol = S.solve(gr, M, a0)
    return S.Field(gr, sol["P"]), sol, gr, M


def round_field(FN, Mfun):
    def fn(R, z):
        R = np.asarray(R, float); z = np.asarray(z, float)
        gR, gz = FN(R, z); gR = np.asarray(gR); gz = np.asarray(gz)
        r = np.hypot(R, z); gs = G * Mfun(r) / r ** 2
        return gR - gs * R / r, gz - gs * z / r
    return fn


def rmv_mass(gr, M, FN, foot):
    a0 = S.A0[foot]
    rm = TB.RMv(gr, M, FN, a0)
    def Mc(r):
        r = np.atleast_1d(np.asarray(r, float)); gNR = -np.asarray(FN(r, np.zeros_like(r))[0])
        v2 = r * TB.law(gNR, a0); return r * v2 / G - rm.Mb(r)
    return Mc


def counts():
    models = {}
    for tag in RHO:
        models[(tag, "C-own", "-")] = RHO[tag]
        for c in CENS:
            for way in ("glob", "loc"):
                models[(tag, c, way)] = P2.rescaled(tag, c, way)[0]
    return models


def fmt_q(q):
    return " ".join(f"{k} {v:6.1f}" for k, v in q.items() if k[0] in "PKS")


def fmt_sc(sc):
    return " ".join(f"{k} {d['n']:+6.1f}" for k, d in sc.items())


def team_excl(scores_by_count):
    """team -> number of counts on which EVERY entry of the team excludes (n >= 3)."""
    out = {}
    for t in TEAMS:
        c = 0
        for sc in scores_by_count.values():
            ns = [d["n"] for d in sc.values() if d["team"] == t]
            if ns and all(n >= 3 for n in ns):
                c += 1
        out[t] = c
    return out


def word(scores_by_count, resolving):
    ex = team_excl(scores_by_count)
    Q = sum(1 for t in TEAMS if ex[t] >= 20)
    if Q >= 3:
        w = "ODF1 EXCLUDED BY SEVERAL TEAMS"
    elif Q == 2:
        w = "ODF1 EXCLUDED BY TWO TEAMS"
    elif Q == 1:
        w = "ODF1 EXCLUDED BY ONE TEAM"
    else:
        quiet = any(all(abs(d["n"]) < 3 for d in sc.values()) for sc in scores_by_count.values())
        w = "CONSISTENT" if (sum(resolving.values()) >= 3 and quiet) else "CANNOT TELL"
    return w, Q, ex


# ---------------------------------------------------------------- known answers only
def checks_only():
    say(f"NPL1 checks; sabotage {SAB or 'none'}")
    ok = True
    for foot in ("newton",) + FOOT:
        F, sol, gr, M = solve_field(1, RHO["mcm"], None if foot == "newton" else foot)
        q = quantities(F)
        p = q[f"P{round(0.4 * HF, 4)}"]; kz = q[f"KZ{round(0.35 * HF, 4)}"]
        g1 = abs(p / K1REF[foot] - 1) <= 0.005; g2 = abs(kz / K2REF[foot] - 1) <= 0.005
        say(f"K1 {foot} McMillan own P(0.4) {p:.1f} vs {K1REF[foot]}: {'PASS' if g1 else 'FAIL'}; "
            f"K2 KZ(0.35) {kz:.2f} vs MPD4 {K2REF[foot]:.2f}: {'PASS' if g2 else 'FAIL'}")
        ok &= g1 and g2
    # K3: RM-v on McMillan's own count
    FN, solN, gr, M = solve_field(1, RHO["mcm"])
    for foot in FOOT:
        q = quantities(round_field(FN, rmv_mass(gr, M, FN, foot)))
        p = q[f"P{round(0.4 * HF, 4)}"]; g = abs(p / K3REF[foot] - 1) <= 0.01
        say(f"K3 RM-v {foot} McMillan own P(0.4) {p:.1f} vs {K3REF[foot]}: {'PASS' if g else 'FAIL'}"); ok &= g
    # K4: WID n on "high, McKee glob"
    rho = P2.rescaled("R_APO_L_Val", "C-McKee", "glob")[0]
    for foot in FOOT:
        F, sol, _, _ = solve_field(1, rho, foot); q = quantities(F); n = score(q)["WID"]["n"]
        g = abs(n - K4REF[foot]) <= 0.2
        say(f"K4 {foot} WID n on high McKee glob {n:+.2f} vs MPD2 +{K4REF[foot]}: {'PASS' if g else 'FAIL'}"); ok &= g
    say(f"checks: {'all PASS' if ok else 'SOME FAIL'}; {time.time() - T0:.0f} s")
    return ok


# ---------------------------------------------------------------- full run
def main():
    say(f"NPL1 full run; frozen page 8a15b2a3cc, entries de24558678; sabotage {SAB or 'none'}; R0 = {R0} kpc; heights {heights()}")
    P1.F = P1.EV.load_fields(ROOT)
    models = counts(); keys = ["|".join(k) for k in models]
    R = dict(newton={}, odf={}, rmv={}, halo={}, scores={}, words={}, R2={}, R2s={}, R3={}, K={}, info={}, rivals={})
    pres = {}
    say("\nBaryons alone (Newton, f = 1):")
    for key, rho in models.items():
        F, sol, gr, M = solve_field(1, rho); pres[key] = (F, gr, M)
        k = "|".join(key); q = quantities(F); R["newton"][k] = q
        say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} {fmt_q(q)}")
    for foot in FOOT:
        say(f"\n==================== ODF1, {foot}")
        for key, rho in models.items():
            F, sol, _, _ = solve_field(1, rho, foot); q = quantities(F); k = "|".join(key)
            q2 = dict(q); q2.update(it=sol["it"], change=sol["change"]); R["odf"][foot + "|" + k] = q2
            sc = score(q); R["scores"][foot + "|" + k] = sc
            say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} {fmt_q(q)} (it {sol['it']}, change {sol['change']:.1e})")
            say(f"      n: {fmt_sc(sc)}")
    # rivals (information)
    for foot in FOOT:
        for key in models:
            F, gr, M = pres[key]; k = "|".join(key)
            q = quantities(round_field(F, rmv_mass(gr, M, F, foot))); R["rmv"][foot + "|" + k] = q
            R["rivals"][f"RMv|{foot}|{k}"] = score(q)
    for m in MASSES:
        for key in models:
            F, gr, M = pres[key]; k = "|".join(key)
            q = quantities(round_field(F, M5.halo_mass(m, key[0]))); R["halo"][m + "|" + k] = q
            R["rivals"][f"{m}|{k}"] = score(q)
    for key in models:
        k = "|".join(key); R["rivals"][f"newton|{k}"] = score(R["newton"][k])
    # known answers
    o = R["odf"]; nw = R["newton"]
    R["K"]["K1"] = all(abs(x / K1REF[f] - 1) <= 0.005 for f, x in (("newton", nw["mcm|C-own|-"]["P0.4"]),
                       ("canonical", o["canonical|mcm|C-own|-"]["P0.4"]), ("alt", o["alt|mcm|C-own|-"]["P0.4"])))
    R["K"]["K2"] = all(abs(x / K2REF[f] - 1) <= 0.005 for f, x in (("newton", nw["mcm|C-own|-"]["KZ0.35"]),
                       ("canonical", o["canonical|mcm|C-own|-"]["KZ0.35"]), ("alt", o["alt|mcm|C-own|-"]["KZ0.35"])))
    R["K"]["K3"] = all(abs(R["rmv"][f + "|mcm|C-own|-"]["P0.4"] / K3REF[f] - 1) <= 0.01 for f in FOOT)
    R["K"]["K4"] = all(abs(R["scores"][f + "|R_APO_L_Val|C-McKee|glob"]["WID"]["n"] - K4REF[f]) <= 0.2 for f in FOOT)
    say(f"\nKnown answers: K1 {R['K']['K1']}, K2 {R['K']['K2']}, K3 {R['K']['K3']}, K4 {R['K']['K4']}")
    # resolving (page section 4)
    resolving = {}
    for foot in FOOT:
        res = {}
        for mid, team, kind, Z, v, su, sd, cls in ENTRIES:
            cold = min(mval(o[foot + "|" + k], kind, Z) - mval(nw[k], kind, Z) for k in keys)
            res[team] = su <= cold / 3.0
            say(f"   resolving {foot} {mid}: smallest cold share {cold:.1f}, sigma {su} -> {res[team]}")
        resolving[foot] = res
    # K5 convergence on the most generous count
    extra = {}
    say("\nK5 convergence (f = 2 on the count most generous to ODF1):")
    for foot in FOOT:
        kmin = min(keys, key=lambda k: max(d["n"] for d in R["scores"][foot + "|" + k].values()))
        tag, c, way = kmin.split("|")
        F2, sol2, _, _ = solve_field(2, models[(tag, c, way)], foot); q2 = quantities(F2); q1 = o[foot + "|" + kmin]
        rel = {kk: abs(q2[kk] / q1[kk] - 1) for kk in q2}; worst = max(rel.values())
        R["K"][f"K5_{foot}"] = dict(case=kmin, worst=worst, it=sol2["it"], change=sol2["change"])
        extra[foot] = worst > 0.03
        say(f"   {foot}: {kmin}: largest change {worst * 100:.2f} % (it {sol2['it']}, change {sol2['change']:.1e}): "
            f"{'PASS' if worst <= 0.03 else 'differences added'}")
        if extra[foot]:
            ex = {kk: abs(q2[kk] - q1[kk]) for kk in q2}
            for k in keys:
                R["scores"][foot + "|" + k] = score(o[foot + "|" + k], extra=ex)
    # words
    say("\nWords (page section 4):")
    for foot in FOOT:
        sbc = {k: R["scores"][foot + "|" + k] for k in keys}
        w, Q, ex = word(sbc, resolving[foot])
        mins = {mid: min(sbc[k][mid]["n"] for k in keys) for mid, *_ in ENTRIES}
        genk = min(keys, key=lambda k: max(d["n"] for d in sbc[k].values()))
        R["words"][foot] = dict(word=w, Q=Q, excl_counts=ex, min_n=mins, generous=genk, generous_scores=sbc[genk],
                                resolving=resolving[foot])
        say(f"   {foot}: {w}  (teams excluding on >= 20 of 25: {Q}; counts excluded per team {ex}; smallest n {', '.join(f'{a} {b:+.1f}' for a, b in mins.items())})")
        say(f"      count most generous to ODF1: {genk}: {fmt_sc(sbc[genk])}")
        # R2: part B's systematic, symmetric and signed
        for lab, sf, store in (("R2 (symmetric s: PS 10 %, DF 50 %)", S_R2, "R2"), ("R2s (help-side only: PS 10 %, DF 10 %)", S_R2_SIGNED, "R2s")):
            sb2 = {k: score(o[foot + "|" + k], sfrac=sf) for k in keys}
            w2, Q2, ex2 = word(sb2, resolving[foot])
            mins2 = {mid: min(sb2[k][mid]["n"] for k in keys) for mid, *_ in ENTRIES}
            R[store][foot] = dict(word=w2, Q=Q2, excl_counts=ex2, min_n=mins2)
            say(f"      {lab}: {w2}; teams {Q2}; {ex2}; smallest n {', '.join(f'{a} {b:+.1f}' for a, b in mins2.items())}")
        # R3: upward shift needed so that ODF1 n < 3 on >= 6 counts
        r3 = {}
        for mid, team, kind, Z, v, su, sd, cls in ENTRIES:
            ms = sorted(mval(o[foot + "|" + k], kind, Z) for k in keys)
            r3[mid] = ms[5] / (v + 3 * su) - 1
        R["R3"][foot] = r3
        say(f"      R3 shift of the measured value (and its error) needed to free 6 counts: " + ", ".join(f"{a} {b * 100:+.0f} %" for a, b in r3.items()))
        # information entries
        inf = []
        for k in (genk, "mcm|C-own|-"):
            q = o[foot + "|" + k]
            inf.append(k + ": " + "; ".join(f"{lab} model {mval(q, kind, Z):.1f} vs {v} n {(mval(q, kind, Z) - v) / s:+.1f}" for lab, kind, Z, v, s in INFO))
        R["info"][foot] = inf
        for line in inf:
            say("      info " + line)
    # rivals summary
    say("\nRivals (information; n per entry; range over the 25 counts):")
    def rng(prefix):
        out = {}
        for mid, *_ in ENTRIES:
            ns = [sc[mid]["n"] for kk, sc in R["rivals"].items() if kk.startswith(prefix)]
            out[mid] = (min(ns), max(ns))
        return out
    for lab, pre in (("baryons alone", "newton|"), ("RM-v canonical", "RMv|canonical|"), ("RM-v alt", "RMv|alt|")) + tuple((m, m + "|") for m in MASSES):
        r = rng(pre); R["rivals"]["range|" + lab] = r
        say(f"   {lab:15s} " + "  ".join(f"{a} {b[0]:+.1f} to {b[1]:+.1f}" for a, b in r.items()))
    for lab, d in (("McMillan own, baryons", R["rivals"]["newton|mcm|C-own|-"]), ("McMillan own, RM-v can", R["rivals"]["RMv|canonical|mcm|C-own|-"]),
                   ("McMillan own, RM-v alt", R["rivals"]["RMv|alt|mcm|C-own|-"]), ("McMillan own, H_M101", R["rivals"]["H_M101|mcm|C-own|-"])):
        say(f"   {lab:24s} {fmt_sc(d)}")
    sound = all(R["K"][k] for k in ("K1", "K2", "K3", "K4"))
    say(f"\nKnown answers {'all PASS' if sound else 'SOME FAIL'}; run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "npl1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "npl1.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        ok = checks_only()
        open(os.path.join(HERE, f"npl1_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
        sys.exit(0 if ok else 1)
    main()

#!/usr/bin/env python3
"""MPD4: ODF1's flattened cold shape against published total vertical force, column and potential at the Sun below
1.2 kpc, six teams besides Widmark's, on MPD2's 25 star-and-gas counts (FROZEN_CRITERIA.md, 547ac18a2d).

    python3 -I -B mpd4.py all                        full run -> mpd4.out, mpd4_results.json
    MPD4_SAB=S1|S2|S3 python3 -I -B mpd4.py checks   sabotage runs (known answers only) -> mpd4_checks_SABOTAGE_*.out

Units inside: kpc, km/s, Msun; columns printed in Msun/pc^2, potentials in km^2/s^2.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
os.environ.pop("MPD2_SAB", None); os.environ.pop("MPD1_SAB", None)
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SAB = os.environ.get("MPD4_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


_argv = sys.argv[:]; sys.argv = [sys.argv[0], "import"]
M2 = load("mpd2", os.path.join(ROOT, "closure_2027_01_01", "MPD2_potential_at_400_pc_across_censuses", "mpd2.py"))
M1 = load("mpd1", os.path.join(ROOT, "closure_2027_01_01", "MPD1_midplane_total_density", "mpd1.py"))
sys.argv = _argv
S = M2.S
G = S.G; R0 = S.R0; PC2 = 1e6
TWO_PI_G = (2.0 if SAB == "S3" else 2 * math.pi) * G            # (km/s)^2/kpc per Msun/kpc^2
FOOT = ("canonical", "alt")
ROWS = M2.ROWS; LABEL = M2.LABEL; RHO = M2.RHO
ZS = (0.35, 0.8, 1.0, 1.1)

# ---------------------------------------------------------------- page section 2 (quoted)
# id, team, quantity ("P", "KZ", "SR" = Sigma rule), Z, value, sigma_up (model above), sigma_down
MEAS = [
    ("W-A", "TW", "P", 0.4, 301.8, 6.0, 6.0),
    ("W-B", "TW", "P", 0.4, 312.9, 11.2, 11.2),
    ("KG", "T1", "KZ", 1.1, 71.0, 6.0, 6.0),
    ("HF8", "T2", "SR", 0.8, 65.0, 6.0, 6.0),
    ("HF11", "T2", "SR", 1.1, 74.0, 6.0, 6.0),
    ("ZH", "T3", "KZ", 1.0, 67.0, 6.0, 6.0),
    ("BR", "T3", "SR", 1.1, 68.0, 4.0, 4.0),
    ("BI35", "T4", "KZ", 0.35, 44.2, 2.3, 2.9),
    ("BI10", "T4", "KZ", 1.0, 68.5, 1.0, 1.0),
    ("XI", "T5", "KZ", 1.0, 78.7, 3.9, 4.7),
    ("GU", "T5", "KZ", 1.0, 74.7, 1.4, 1.4),
    ("HO", "T6", "SR", 1.1, 72.0, 6.0, 9.0),
]
TEAMS = ["T1", "T2", "T3", "T4", "T5", "T6"]
TEAMNAME = {"TW": "Widmark phase spiral", "T1": "Kuijken & Gilmore 1991", "T2": "Holmberg & Flynn 2004",
            "T3": "SEGUE: Zhang 2013, Bovy & Rix 2013", "T4": "Besancon: Bienayme 2014", "T5": "LAMOST: Xia 2016, Guo 2020",
            "T6": "Horta 2024 (torus imaging)"}
# information only (page section 2, left out): id, quantity, Z, value, nominal sigma (None = no error printed)
INFO = [("Bienayme+2024 0.5 kpc (nominal 5 %)", "KZ", 0.5, 45.4, 0.05 * 45.4), ("Bienayme+2024 1.1 kpc (nominal 5 %)", "KZ", 1.1, 63.6, 0.05 * 63.6),
        ("Widmark & Naik 2024 MG 0-1", "P", 0.4, 297.0, None), ("Widmark & Naik 2024 MG 3-4", "P", 0.4, 277.0, None),
        ("Nitschai+2021 model mass <1.1", "ST", 1.1, 55.5, math.hypot(0.5, 1.7))]


# ---------------------------------------------------------------- model quantities (page section 1)
def quantities(F):
    """F(R, z) -> (g_R, g_z) in (km/s)^2/kpc. Returns KZ, ST at ZS and P(0.4)."""
    out = {}
    dR = 0.05
    for Z in ZS + (0.5,):
        gz = float(np.asarray(F(np.array([R0]), np.array([Z]))[1])[0])
        kz = abs(gz) / TWO_PI_G / PC2
        zz = np.linspace(-Z, Z, 401)
        gRp = np.asarray(F(np.full_like(zz, R0 + dR), zz)[0]); gRm = np.asarray(F(np.full_like(zz, R0 - dR), zz)[0])
        rad = ((R0 + dR) * gRp - (R0 - dR) * gRm) / (2 * dR) / R0
        radint = 0.0 if SAB == "S2" else float(np.trapz(rad, zz))
        st = (-2 * gz - radint) / (2 * TWO_PI_G) / PC2
        out[f"KZ{Z}"] = kz; out[f"ST{Z}"] = st
    zs = np.linspace(0.0, 0.4, 801)
    out["P0.4"] = float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))
    return out


def nfac(model, val, su, sd):
    return (model - val) / (su if model >= val else sd)


def score(q):
    """n per scored measurement (Sigma rule: the smaller of KZ and ST)."""
    res = {}
    for mid, team, kind, Z, v, su, sd in MEAS:
        if kind == "P":
            n = nfac(q["P0.4"], v, su, sd); used = "P"; mv = q["P0.4"]
        elif kind == "KZ":
            mv = q[f"KZ{Z}"]; n = nfac(mv, v, su, sd); used = "KZ"
        else:
            a = nfac(q[f"KZ{Z}"], v, su, sd); b = nfac(q[f"ST{Z}"], v, su, sd)
            if a <= b:
                n, used, mv = a, "KZ", q[f"KZ{Z}"]
            else:
                n, used, mv = b, "ST", q[f"ST{Z}"]
        res[mid] = dict(team=team, n=n, used=used, model=mv)
    return res


def teams_in_tension(sc):
    out = []
    for t in TEAMS:
        ns = [d["n"] for d in sc.values() if d["team"] == t]
        if all(n > 3 for n in ns):
            out.append(t)
    return out


def info_line(q):
    parts = []
    for lab, kind, Z, v, s in INFO:
        mv = q["P0.4"] if kind == "P" else q[f"{kind}{Z}"]
        parts.append(f"{lab}: model {mv:.1f} vs {v}" + (f" n {(mv - v) / s:+.1f}" if s else " (no error)"))
    return "; ".join(parts)


def fmt_q(q):
    return (f"P0.4 {q['P0.4']:6.1f} | KZ " + " ".join(f"{z}:{q[f'KZ{z}']:5.1f}" for z in ZS) +
            " | ST " + " ".join(f"{z}:{q[f'ST{z}']:5.1f}" for z in ZS))


def fmt_sc(sc):
    return " ".join(f"{k} {d['n']:+.1f}{'*' if d['used'] == 'ST' else ''}" for k, d in sc.items())


GRIDS = {}


def grid(f):
    if f not in GRIDS:
        GRIDS[f] = S.SphGrid(f)
    return GRIDS[f]


def solve_field(f, rho, foot=None):
    gr = grid(f); M = gr.cell_mass(rho)
    a0 = None if foot is None else S.A0[foot] * (2.0 if SAB == "S1" else 1.0)
    sol = S.solve(gr, M, a0)
    return S.Field(gr, sol["P"]), sol, M


# ---------------------------------------------------------------- known answers
def k3():
    c = 2 * math.pi * G * PC2 * (2.0 / (2 * math.pi) if SAB == "S3" else 1.0)      # (km/s)^2/kpc per Msun/pc^2
    a = abs(c / 27.02 - 1) <= 1e-3; b = abs(68.5 * c / 1852.0 - 1) <= 3e-3
    say(f"K3 units: 2 pi G x 1 Msun/pc^2 = {c:.3f} (km/s)^2/kpc vs 27.02: {'PASS' if a else 'FAIL'}; "
        f"68.5 Msun/pc^2 -> {68.5 * c:.0f} vs Bienayme's 1852: {'PASS' if b else 'FAIL'}")
    return a and b


def k2(FN):
    ok = True; out = {}
    q = quantities(FN)
    for Z in (0.35, 0.8, 1.1):
        zz = np.linspace(-Z, Z, 4001)
        direct = float(np.trapz(RHO["mcm"](np.full_like(zz, R0), zz), zz)) / PC2
        g = abs(q[f"ST{Z}"] / direct - 1) <= 0.02; ok &= g; out[Z] = (q[f"ST{Z}"], direct)
        say(f"K2 Gauss, Newton on McMillan, Z = {Z}: ST {q[f'ST{Z}']:.2f} vs direct baryon column {direct:.2f} "
            f"(KZ {q[f'KZ{Z}']:.2f}): {q[f'ST{Z}'] / direct - 1:+.4f} (2 %): {'PASS' if g else 'FAIL'}")
    return ok, out


def k1_check(p, ref, lab):
    g = abs(p / ref - 1) <= 0.005
    say(f"K1 {lab}: P(0.4) {p:.1f} vs MPD2 {ref} (0.5 %): {p / ref - 1:+.4f} {'PASS' if g else 'FAIL'}")
    return g


K1REF = {"newton": 308.0, "canonical": 460.0, "alt": 482.9}


def checks_only():
    ok = k3()
    FN, _, _ = solve_field(1, RHO["mcm"])
    okk2, _ = k2(FN); ok &= okk2
    ok &= k1_check(quantities(FN)["P0.4"], K1REF["newton"], "Newton McMillan")
    for foot in FOOT:
        F, _, _ = solve_field(1, RHO["mcm"], foot)
        ok &= k1_check(quantities(F)["P0.4"], K1REF[foot], f"ODF1 {foot} McMillan")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok


# ---------------------------------------------------------------- rivals (information; MPD1's constructions)
def rivals():
    out = {}
    M1.F = M1.EV.load_fields(ROOT)
    gr = grid(1); M = gr.cell_mass(RHO["mcm"]); sN = S.solve(gr, M); FN = S.Field(gr, sN["P"])
    for foot in FOOT:
        rm = M1.TB.RMv(gr, M, FN, S.A0[foot])
        out[f"RM-v|mcm|{foot}"] = quantities(lambda R, z, rm=rm: rm(R, z))
        for tag in M1.CENSUS:
            fnN = M1.table_fn(f"N__{tag}")
            for m in M1.MASSES:
                TH, TN = M1.F[f"{m}__{tag}"], M1.F[f"N__{tag}"]
                def Mdm(r, TH=TH, TN=TN):
                    r = np.atleast_1d(np.asarray(r, float)); pts = np.stack([r, np.zeros_like(r)], -1)
                    return -(TH["iR"](pts) - TN["iR"](pts)) / M1.ACC * r * r / G
                def fn(R, z, fnN=fnN, Mdm=Mdm):
                    R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float))
                    gR, gz = fnN(R, z); r = np.hypot(R, z); gs = G * Mdm(r.ravel()).reshape(r.shape) / r ** 2
                    return gR - gs * R / r, gz - gs * z / r
                if foot == "canonical":          # predicted halos are footing-free (Newton + halo); printed once
                    out[f"{m}|{tag}|-"] = quantities(fn)
    return out


# ---------------------------------------------------------------- main
def main():
    say(f"MPD4 full run; frozen page 547ac18a2d; sabotage {SAB or 'none'}; R0 = {R0} kpc")
    R = dict(newton={}, odf={}, scores={}, teams={}, K={}, words={}, rivals={}, info={})
    R["K"]["K3"] = k3()
    say("  grid", grid(1).desc())
    models = {}
    for tag in RHO:
        models[(tag, "C-own", "-")] = RHO[tag]
        for c in M2.CENS:
            for way in ("glob", "loc"):
                models[(tag, c, way)] = M2.rescaled(tag, c, way)[0]
    say("\nBaryons alone (Newton, f = 1):")
    for key, rho in models.items():
        F, sol, _ = solve_field(1, rho); q = quantities(F); k = "|".join(key); R["newton"][k] = q
        say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} {fmt_q(q)}")
        if key == ("mcm", "C-own", "-"):
            R["K"]["K2"], R["K"]["K2_values"] = k2(F)
            R["K"]["K1_newton"] = k1_check(q["P0.4"], K1REF["newton"], "Newton McMillan")
        sc = score(q); R["scores"]["newton|" + k] = sc
        say(f"      n: {fmt_sc(sc)}")
    for foot in FOOT:
        say(f"\n==================== {foot}")
        for key, rho in models.items():
            F, sol, _ = solve_field(1, rho, foot); q = quantities(F); k = "|".join(key)
            q.update(it=sol["it"], change=sol["change"]); R["odf"][foot + "|" + k] = q
            sc = score(q); tt = teams_in_tension(sc)
            R["scores"][foot + "|" + k] = sc; R["teams"][foot + "|" + k] = tt
            say(f"   {LABEL[key[0]]:12s} {key[1]:8s} {key[2]:4s} {fmt_q(q)} (it {sol['it']}, change {sol['change']:.1e})")
            say(f"      n: {fmt_sc(sc)}  -> teams in tension {len(tt)}: {','.join(tt) or '-'}")
            if key == ("mcm", "C-own", "-"):
                R["K"][f"K1_{foot}"] = k1_check(q["P0.4"], K1REF[foot], f"ODF1 {foot} McMillan")
            R["info"][foot + "|" + k] = info_line(q)
    # most generous count per footing
    def gen_key(foot, k):
        sc = R["scores"][foot + "|" + k]
        return (len(R["teams"][foot + "|" + k]), max(min(d["n"] for d in sc.values() if d["team"] == t) for t in TEAMS))
    keys = ["|".join(k) for k in models]
    say("\nK4 convergence (f = 2 on the most generous count):")
    extra = {}
    for foot in FOOT:
        kmin = min(keys, key=lambda k: gen_key(foot, k)); R["K"][f"gen_{foot}"] = kmin
        tag, c, way = kmin.split("|"); rho = models[(tag, c, way)]
        F2, sol2, _ = solve_field(2, rho, foot); q2 = quantities(F2); q1 = R["odf"][foot + "|" + kmin]
        rel = {k: abs(q2[k] / q1[k] - 1) for k in q2}
        worst = max(rel.values())
        extra[foot] = {k: (abs(q2[k] - q1[k]) if worst > 0.03 else 0.0) for k in q2}
        R["K"][f"K4_{foot}"] = dict(case=kmin, worst=worst, f2=q2, it=sol2["it"], change=sol2["change"])
        say(f"   {foot}: {kmin}: f = 2 {fmt_q(q2)} (it {sol2['it']}, change {sol2['change']:.1e}); largest change {worst * 100:.2f} %: "
            f"{'PASS' if worst <= 0.03 else 'differences added to sigma'}")
        if worst > 0.03:
            for k in keys:
                q = R["odf"][foot + "|" + k]; sc = {}
                for mid, team, kind, Z, v, su, sd in MEAS:
                    qq = "P0.4" if kind == "P" else None
                    cands = [qq] if qq else ([f"KZ{Z}"] if kind == "KZ" else [f"KZ{Z}", f"ST{Z}"])
                    best = min(((q[c] - v) / math.hypot(su if q[c] >= v else sd, extra[foot][c]), c) for c in cands)
                    sc[mid] = dict(team=team, n=best[0], used=best[1][:2], model=q[best[1]])
                R["scores"][foot + "|" + k] = sc; R["teams"][foot + "|" + k] = teams_in_tension(sc)
    # words
    say("\nWords (page section 4):")
    for foot in FOOT:
        cnt = {k: len(R["teams"][foot + "|" + k]) for k in keys}
        if all(v >= 2 for v in cnt.values()):
            w = "FLATTENED SHAPE EXCLUDED BY INDEPENDENT TEAMS"
        elif any(v == 0 for v in cnt.values()):
            w = "CONSISTENT"
        else:
            w = "CANNOT TELL"
        kmin = min(keys, key=lambda k: gen_key(foot, k))
        R["words"][foot] = dict(word=w, teams_per_count=cnt, min_teams=min(cnt.values()), generous=kmin,
                                generous_scores=R["scores"][foot + "|" + kmin])
        say(f"   {foot}: {w}  (teams in tension per count: min {min(cnt.values())}, max {max(cnt.values())} of 6; "
            f"most generous count {kmin}: {fmt_sc(R['scores'][foot + '|' + kmin])})")
        say(f"      information at that count: {R['info'][foot + '|' + kmin]}")
    # rivals
    say("\nRivals (information; MPD1's constructions, own counts):")
    rv = rivals()
    for k, q in rv.items():
        sc = score(q); R["rivals"][k] = dict(q=q, scores=sc, teams=teams_in_tension(sc))
        say(f"   {k:28s} {fmt_q(q)}")
        say(f"      n: {fmt_sc(sc)} -> teams in tension {len(R['rivals'][k]['teams'])}")
    sound = all(R["K"][k] for k in ("K1_newton", "K1_canonical", "K1_alt", "K2", "K3"))
    say(f"\nKnown answers K1 {R['K']['K1_newton'] and R['K']['K1_canonical'] and R['K']['K1_alt']}, K2 {R['K']['K2']}, K3 {R['K']['K3']}: "
        f"{'all PASS' if sound else 'SOME FAIL'}; run time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, "mpd4_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "mpd4.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        checks_only()
        open(os.path.join(HERE, f"mpd4_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()

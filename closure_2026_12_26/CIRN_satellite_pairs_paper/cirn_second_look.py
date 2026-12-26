"""CIRN: looks made after an independent reader had gone through draft 1. No word hangs on them. Rules, lists and skies are CIR1's own.
pairs    what the new pairs are made of: whose redshifts are new, how heavy the companions are, how many galaxies lie where the SAGA survey looks
limits   how many galaxies can have a turning disc when discs are built the second program's way: every companion stays where it is and only its direction of motion is changed. For a random axis two companions whose directions from the galaxy are 180 - a degrees apart stand on different sides of it with chance 1 - a/180, so no random draw is needed
bright   the 2014 paper's own choice by brightness (hosts M_r -23 to -20, none brighter within 500 kpc and 1500 km/s, companions a magnitude fainter or more and brighter than -16, 20 to 150 kpc, its speed limits, z 0.002 to 0.05), in the DESI group list, the only one here with brightnesses. The scale is set by the galaxies of the 2014 table that are in it
old      which of the pairs that SDSS could have seen are the 2014 paper's own; and how far away the galaxies of the second claim are
python3 -B -W ignore cirn_second_look.py pairs|limits|bright|old
NOTE on limits: "motions only" there turns every companion seen, also one that only seems near, as in the second program. For discs of true satellites the limits are those of cirn_members.py, which the paper uses.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, json, csv, time; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L_ = os.path.join(H, "..", "CIR1_do_companions_circle"); sys.path.insert(0, L_)
import numpy as np, cir1, cir1_rules as RU
from cir1_lib import *
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, binom
md = sys.argv[1]; t0 = time.time(); J = {}; L = cir1.list_a(); src, old, m, cz = (L[k] for k in ("src", "old", "m", "cz")); f = lambda q: "%+.3f +- %.3f (%d)" % tuple(q)      # src: 0 DESI group list, 1 all of DESI DR1, 2 SDSS, 3 Siena atlas, 4 2MRS
def D(T, k): a, hit = T[:, 1], T[:, 2] < 0; return share(T[:, 0], T[:, 5], hit, k & (a < 15), minus=k & (a >= 60) & (a < 120))
def near(T, k, r=8): return share(T[:, 0], T[:, 5], T[:, 2] < 0, k & (T[:, 1] < r))
if md == "pairs":
    for nm, r in (("claim", 8), ("wide", 15)):
        T = cir1.table_a(nm); I = T[:, [0, 6, 7]].astype(int); new = T[:, 4] == 0; k = new & (T[:, 1] < r); ag = T[:, 2] < 0; nd = (~old[I] & np.isin(src[I], (0, 1))).any(1); alld = np.isin(src[I], (0, 1)).all(1); c = m[I[k][:, 1:]].ravel(); h = np.unique(I[:, 0])
        J[nm] = dict(new=int(k.sum()), with_desi=[int((k & nd).sum()), int((k & nd & ag).sum())], others=[int((k & ~nd).sum()), int((k & ~nd & ag).sum())], number_new=[int(((~old[I]).sum(1) == j)[k].sum()) for j in (1, 2, 3)], all_desi=[int((k & alld).sum()), int((k & alld & ag).sum())], mass_middle=float(np.nanmedian(c)), no_mass=float(np.isnan(c).mean()), hosts=len(h), hosts_saga=int((cz[h] < 2850).sum()), pairs_saga=int((k & (cz[I[:, 0]] < 2850)).sum()))
        if nm == "wide": J[nm]["D"] = D(T, new); J[nm]["D new from DESI"] = D(T, new & nd)
        print(nm, J[nm], flush=True)
    A = json.load(open(os.path.join(L_, "cir1_read_A.json"))); a, b = A["claim, new pairs"]["0-8"], A["claim, pairs SDSS could see"]["0-8"]; x, y = round(a[0] * a[2]), round(b[0] * b[2]); J["new against old"] = float(fisher_exact([[x, a[2] - x], [y, b[2] - y]])[1]); print("new %d of %d, old %d of %d: chance %.3f" % (x, a[2], y, b[2], J["new against old"]))
elif md == "limits":
    E = lambda T, k, r: (1 - T[k & (T[:, 1] < r), 1] / 180).mean(); W = lambda T, k: E(T, k, 15) - (1 - T[k & (T[:, 1] >= 60) & (T[:, 1] < 120), 1] / 180).mean(); S0 = json.load(open(os.path.join(H, "cirn_extra_table.json")))["sky"]; F = json.load(open(os.path.join(L_, "cir1_forecast.json"))); one = lambda v, s, base, full: dict(best=(v - base) / (full - base), limit=(v + 1.645 * s - base) / (full - base), quarter=.25 * full + .75 * base, away=(.25 * full + .75 * base - v) / s)
    for nm, T, b0 in (("150 kpc", cir1.table_a("wide", R=(20., 150.)), [S0["um"][0], S0["tng"][0]]), ("300 kpc", cir1.table_a("wide"), [F["wide um all"]["D"][0], F["wide tng all"]["D"][0]])):
        k = T[:, 4] == 0; v, e, n = D(T, k); s = np.hypot(e, .006); J[nm] = dict(D=[v, e, n], per_s=v / s, word=RU.word_d(v, e), full=W(T, k), rows=[one(v, s, b, W(T, k)) for b in b0]); print(nm, "D", f((v, e, n)), "= %.2f errors, by the frozen rule %s | a galaxy with a disc gives %.3f |" % (v / s, J[nm]["word"], J[nm]["full"]), " | ".join("start %+.3f: best %.1f, below %.1f in 100; one in four %.3f, %.1f errors away" % (b, 100 * r["best"], 100 * r["limit"], r["quarter"], r["away"]) for b, r in zip(b0, J[nm]["rows"])), flush=True)
    Z = json.load(open(os.path.join(H, "cirn_extra_table.json"))); v, e, n = J["150 kpc"]["D"]; s = np.hypot(e, .006); y = np.array(Z["D"]); J["whole discs, 150 kpc"] = dict(limits=[float(np.interp(v + 1.645 * s, y + d, Z["P"])) for d in (0, S0["tng"][0] - S0["um"][0])], away=[float((y[3] + d - v) / s) for d in (0, S0["tng"][0] - S0["um"][0])]); print("whole discs, 150 kpc: below %.1f in 100 from UniverseMachine's start, %.1f from TNG300's; one in four %.1f and %.1f errors away" % (*[100 * q for q in J["whole discs, 150 kpc"]["limits"]], *J["whole discs, 150 kpc"]["away"]))
    T = cir1.table_a("claim"); k = T[:, 4] == 0; v, e, n = near(T, k); b0 = [F["claim um all"]["0-8"][0], F["claim tng all"]["0-8"][0]]; J["claim's rules"] = dict(rows=[one(v, e, b, E(T, k, 8)) for b in b0], full=E(T, k, 8)); print("claim's rules within 8 degrees %.3f +- %.3f |" % (v, e), " | ".join("start %.3f: below %.1f in 100; one in four %.3f, %.1f errors away" % (b, 100 * r["limit"], r["quarter"], r["away"]) for b, r in zip(b0, J["claim's rules"]["rows"])))
    P = [0, .05, .1, .25, .5, 1.]; y = [F["claim um all"]["0-8"][0]] + [F["claim planted %g" % p]["0-8"][0] for p in P[1:]]; J["whole discs, claim"] = dict(quarter=y[3], away=(y[3] - v) / e, needed={k_: float(np.interp(q, y, P)) for k_, q in (("20 of 23", 20 / 23), ("20 of 22", 20 / 22), ("21 of 27", 21 / 27))}); print("whole discs, claim's rules: one in four gives %.3f, %.1f errors away; needed for 20 of 23, 20 of 22, 21 of 27:" % (y[3], (y[3] - v) / e), {a: round(b, 2) for a, b in J["whole discs, claim"]["needed"].items()})
elif md == "old":
    R = list(csv.DictReader(open(os.path.join(L_, "ibata2014_table1.csv")))); K = set(); miss = 0
    for q in R:
        j_ = []
        for s in ("h", "S1", "S2"): d_, j = L["T"].query(xyz(np.array([float(q["RA_" + s])]), np.array([float(q["Dec_" + s])]))[0]); j_.append(int(j) if d_ < 5 / 206265 else -1)
        K.add((j_[0], *sorted(j_[1:]))) if min(j_) >= 0 else None; miss += min(j_) < 0
    T = cir1.table_a("claim"); k = T[:, 1] < 8; own = np.array([(int(x[0]), *sorted((int(x[6]), int(x[7])))) in K for x in T]); ag, o_ = T[:, 2] < 0, T[:, 4] == 1; J = dict(table=len(R), all_three_in_list=len(K), missing=miss, old=[int((k & o_).sum()), int((k & o_ & ag).sum())], own=[int((k & o_ & own).sum()), int((k & o_ & own & ag).sum())], others=[int((k & o_ & ~own).sum()), int((k & o_ & ~own & ag).sum())], new_own=int((k & ~o_ & own).sum()))
    B = cir1.list_b(); b = cir1.table_b(B); q = (b[:, 5] == 0) & (b[:, 1] < 90); z_ = B["z"][b[q, 0].astype(int)]; J["claim B z"] = [float(x) for x in np.percentile(z_, (16, 50, 84))]; J["claim B pairs"] = int(q.sum()); print(J)
else:
    B = np.load(os.path.join(S, "bgs.npz")); d, i = cKDTree(B["u"]).query(L["u"], distance_upper_bound=3 / 206265); ok = np.isfinite(d); ok[ok] &= np.abs(B["z"][i[ok]] * C - cz[ok]) < 500; Mr = np.full(len(cz), np.nan); Mr[ok] = B["Mr"][i[ok]]; R = list(csv.DictReader(open(os.path.join(L_, "ibata2014_table1.csv")))); off = []; K = []
    for q in R:
        j_ = []
        for s in ("h", "S1", "S2"):
            d_, j = L["T"].query(xyz(np.array([float(q["RA_" + s])]), np.array([float(q["Dec_" + s])]))[0]); g = d_ < 5 / 206265 and np.isfinite(Mr[j]); j_.append(j if g else -1)
            if g: off.append(Mr[j] - float(q["Mr_" + s]))
        if min(j_) >= 0: K.append(tuple(j_))
    o = float(np.median(off)); Mr -= o; J["scale"] = [o, len(off)]; print("with a brightness: %d galaxies | scale from %d galaxies of the 2014 table: %.2f" % (ok.sum(), len(off), o)); b = np.where(Mr < -16, -.4 * Mr, np.nan); Q = {**L, "m": b}; T = cir1.table_a("claim", Q=Q, massed=True, m=(8., 9.2)); h = np.unique(T[:, 0].astype(int)); bad = []
    for h_, l in zip(h, L["T"].query_ball_point(L["u"][h], 2 * np.sin(np.minimum(.5 / L["D"][h], .6) / 2))): l = np.array(l); l = l[(l != h_) & ~ok[l] & (m[l] > (m[h_] if np.isfinite(m[h_]) else 99))]; bad += [h_] if (np.abs(cz[l] - cz[h_]) / (1 + cz[h_] / C) < 1500).any() else []
    T = T[~np.isin(T[:, 0], bad)]; new = T[:, 4] == 0; P_ = {(int(x[0]), *sorted((int(x[6]), int(x[7])))) for x in T}; J.update(hosts=int(len(np.unique(T[:, 0]))), left_out=len(bad), table=[len(K), sum((a, *sorted((b_, c_))) in P_ for a, b_, c_ in K)])
    for nm, k in (("new", new), ("old", ~new), ("all", new | True)): J[nm] = [near(T, k), near(T, k, 15), D(T, k), int((k & (T[:, 1] >= 60) & (T[:, 1] < 120)).sum())]; print("chosen by brightness, %s pairs: within 8 degrees, against %.3f +- %.3f (%d) | within 15 %.3f +- %.3f (%d)" % (nm, *J[nm][0], *J[nm][1]), "| D", f(J[nm][2]), "against", J[nm][3])
    print("galaxies with a pair %d, left out for a heavier neighbour without a brightness %d; pairs of the 2014 table with all three here %d, found %d" % (J["hosts"], len(bad), *J["table"]))
    A = cir1.table_a("claim"); s_ = {(int(x[0]), *sorted((int(x[6]), int(x[7])))) for x in A[(A[:, 4] == 0) & (A[:, 1] < 8)]}; q_ = {(int(x[0]), *sorted((int(x[6]), int(x[7])))) for x in T[new & (T[:, 1] < 8)]}; J["shared"] = [len(q_), len(q_ & s_)]; print("new pairs within 8 degrees that the choice by star mass has too: %d of %d" % (len(q_ & s_), len(q_)))
json.dump(J, open(os.path.join(H, "cirn_second_%s.json" % md), "w")); print("%s %.0fs" % (md, time.time() - t0)); print("CIRN; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")

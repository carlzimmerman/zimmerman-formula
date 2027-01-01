#!/usr/bin/env python3
"""BHZ1 harness H12 (FROZEN_CRITERIA.md section 2): gate G12 for new published Gaia DR4 Milky Way measurements.
    python3 -B bhz1_g12.py                 controls, mocks, sabotages, noisy draws   -> bhz1_g12.out / .json
    python3 -B bhz1_g12.py NEW.json ...    the same, then the word with the new files added to today's list
Rule: Carl's decision (b) of 2026-12-21 through g12_rule.py (unedited, pinned) and the density row of 2026-12-26 as
g12_density.py applies it (against, never for). Information only; a word moves only by Carl's dated decision.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import copy, hashlib, json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MGR = os.path.join(ROOT, "closure_2026_12_21", "MGR1_milky_way_gate_rescore"); sys.path.insert(0, MGR); sys.dont_write_bytecode = True
PIN = {"g12_rule.py": "", "mgr1_core.py": "", "g12_density.py": ""}
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
import numpy as np
import g12_rule as G
T0 = time.time(); LOG, BAD, O = [], [], {"checks": {}, "mocks": {}, "noisy": {}, "new": {}}
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  {'PASS' if ok else 'FAIL'}  {n}"); O["checks"][n] = bool(ok); BAD.extend([] if ok else [n])
FT = tuple(G.FT); ROW = "density near the Sun"; P3 = "P3_rho_dark_Msun_pc3"; S, H = G.S, G.H
load = lambda *p: json.load(open(os.path.join(ROOT, *p)))
BANDS = {f: [S.band(m, f, P3)[:2] for m in ("RMv", "RMphi", "PD")] for f in FT}

# ------------------------------------------------------------- arrival check of one file
def arrival(a):
    why = []
    if a.get("gaia_release") != "DR4": why.append("gaia_release is not DR4")
    if "density" in a:
        d = a["density"]
        if not (d.get("sigma_stat", 0) > 0 or d.get("sigma_sys", 0) > 0): why.append("density error not above zero")
        if not isinstance(a.get("ours"), bool): why.append("ours not a bool")
        return why
    g = a.get("g12")
    if not isinstance(g, dict) or not isinstance(g.get("ours"), bool): why.append("no g12 block with a bool 'ours'"); return why
    if "curve" in a:
        c = a["curve"]; n = len(c["R"])
        if len(c["V"]) != n or len(c["sigma_stat"]) != n or min(c["sigma_stat"]) <= 0: why.append("curve arrays do not match or an error is not above zero")
        if g.get("cov") is not None:
            C = np.asarray(g["cov"], float)
            if C.shape != (n, n): why.append("cov shape does not match R")
            elif not np.allclose(C, C.T): why.append("cov not symmetric")
            elif np.linalg.eigvalsh(C).min() <= 0: why.append("cov not positive definite")
    return why

# ------------------------------------------------------------- the word (g12_density.py's rule), per footing
def density_vote(a, f):
    d = a["density"]; e = math.hypot(d.get("sigma_stat", 0.), d.get("sigma_sys", 0.)); lab, dist = G.MW.vertical_scalar(d["value"], e, BANDS[f])
    return (None if a["ours"] else "against" if lab.startswith("EXCLUDED") else "not against"), dist
def word(A, f):
    sp = [a for a in A if "density" not in a]; de = [a for a in A if "density" in a]
    w, rows = G.word(sp, f) if sp else ("NOT DECIDED", {}); R = {r: [x[1] for x in v] for r, v in rows.items()}
    if de: R[ROW] = [density_vote(a, f)[0] for a in de]
    cast = {r: [v for v in x if v] for r, x in R.items()}
    against = sorted(r for r, v in cast.items() if v and all(x == "against" for x in v))
    wd = "FAILS" if against else "PASSES" if cast.get(G.WC) and not any("against" in v for v in cast.values()) else "NOT DECIDED"
    return wd, against, R

def today():
    K = load("deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score", "mwb1_khoperskov_2612.26826_primary.json")["scalars"][P3]
    dens = dict(id="Khoperskov et al. density", gaia_release="DR4", published="2026-12", ref="arXiv:2612.26826", ours=False, density=dict(value=K["value"], sigma_stat=K["sigma_stat"], sigma_sys=K["sigma_sys"]))
    BRO = [load("closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json") for i in (1, 2, 3)]
    return G.published() + BRO + [dens], dens

if __name__ == "__main__":
    say("BHZ1 H12: gate G12 for new published Gaia DR4 measurements. Information only. kappa = 1/2, 5.41, L* FITTED; footings never pooled.")
    say("\n== controls ==")
    for k in PIN: PIN[k] = sha(os.path.join(MGR, k))
    REF = {"g12_rule.py": "53f43eb2c353085f3dd24d3cae5607879b901f20dba972d72d83413d41cc163e", "mgr1_core.py": "c104d22b7a549b65a1fdd48a3df4bed8216d80d415e90566487af4201b10af6e", "g12_density.py": "2ce2fc5a75b5cde717307c75620a1f4165e10c1c3fbc531a06549c301326fe2d"}
    O["pins"] = PIN; say("  pinned: " + "; ".join(f"{k} {v[:16]}" for k, v in PIN.items()))
    check("K0b the three pinned files are the ones this harness was frozen with", all(REF[k] == PIN[k] for k in PIN))
    PUB, DENS = today()
    for f in FT:
        w, ag, R = word(PUB, f); O.setdefault("today", {})[f] = dict(word=w, against=ag); say(f"  [{f}] today: {w}; rows against: {ag}; density at {density_vote(DENS, f)[1]:.2f} sigma")
    check("K0 today's list reads FAILS on both footings, against ['density near the Sun'] on canonical and ['P5_V50'] on alt, density 3.61 / 2.34 sigma",
          [O["today"][f]["word"] for f in FT] == ["FAILS", "FAILS"] and O["today"]["canonical"]["against"] == [ROW] and O["today"]["alt"]["against"] == ["P5_V50"]
          and [round(density_vote(DENS, f)[1], 2) for f in FT] == [3.61, 2.34])

    # ---------------------------------------------------------- mocks
    R = np.arange(6., 27.5, 1.); K = np.exp(-np.abs(R[:, None] - R[None]) / 3.)
    def curve(V, name, nf=.005, **g):
        a = G.plant(np.asarray(V, float), R, .02, nf, name); s = .02 * np.asarray(V, float)
        a["g12"].update(correlation="covariance", cov=(np.outer(s, s) * K).tolist()); a["g12"].update(g); return a
    FB = lambda f: S.curve("RMv", f, R)[100]; HI = {"canonical": 3, "alt": 0}; HV = lambda f: H.curve(str(HI[f]), f, R)[100]
    def dmid(f, name="planted density = form B"):
        return dict(id=name, gaia_release="DR4", published="2027", ref="planted", ours=False, density=dict(value=float(np.mean(BANDS[f][0])), sigma_stat=DENS["density"]["sigma_stat"], sigma_sys=DENS["density"]["sigma_sys"]))
    say("\n== mocks (known answers) ==")
    for f in FT:
        M1, M2, M3 = curve(FB(f), "M1 form B"), curve(HV(f), "M2 halo"), curve(FB(f), "M3 weak", nf=.03)
        res = {"M1 alone": word([M1], f)[0], "M1 + today": word(PUB + [M1], f)[0], "M2 alone": word([M2], f), "M3 alone": word([M3], f)[0],
               "M4": word(PUB + [M1, dmid(f)], f)[0], "M5": word([dmid(f)], f)[0]}
        w2 = res["M2 alone"]; res["M2 alone"] = w2[0]; O["mocks"][f] = dict(res, M2_against=w2[1], M1_could_fail=G.could_fail(M1, f), M3_could_fail=G.could_fail(M3, f))
        say(f"  [{f}] " + "; ".join(f"{k}: {v}" for k, v in res.items()) + f"  (lowest gap a halo could give: M1 {O['mocks'][f]['M1_could_fail']:+.1f}, M3 {O['mocks'][f]['M3_could_fail']:+.1f}; line -9)")
        check(f"[{f}] M1 alone PASSES", res["M1 alone"] == "PASSES")
        check(f"[{f}] M1 + today FAILS", res["M1 + today"] == "FAILS")
        check(f"[{f}] M2 alone FAILS with the whole curve against", res["M2 alone"] == "FAILS" and G.WC in w2[1])
        check(f"[{f}] M3 alone NOT DECIDED (no whole-curve vote)", res["M3 alone"] == "NOT DECIDED")
        check(f"[{f}] M4 reads {'NOT DECIDED' if f == 'canonical' else 'FAILS'}", res["M4"] == ("NOT DECIDED" if f == "canonical" else "FAILS"))
        check(f"[{f}] M5 (a density that form B meets, alone) NOT DECIDED", res["M5"] == "NOT DECIDED")
        # sabotages
        s1 = copy.deepcopy(M2); s1["g12"]["ours"] = True
        s2 = copy.deepcopy(M2); s2["g12"]["correlation"] = None; s2["g12"].pop("cov")
        s3 = copy.deepcopy(M2); C = np.asarray(s3["g12"]["cov"]); w, v = np.linalg.eigh(C); w[0] = -abs(w[-1]) * 0.1; s3["g12"]["cov"] = (v @ np.diag(w) @ v.T).tolist()
        s4 = copy.deepcopy(M2); s4["gaia_release"] = "DR3"
        sab = {"S1 ours": word([s1], f)[0], "S2 no correlations": word([s2], f)[0], "S3 arrival": arrival(s3), "S4 arrival": arrival(s4)}; O["mocks"][f]["sabotage"] = sab
        say(f"  [{f}] sabotages: " + "; ".join(f"{k}: {v}" for k, v in sab.items()))
        check(f"[{f}] S1 M2 marked ours turns FAILS into NOT DECIDED", sab["S1 ours"] == "NOT DECIDED")
        check(f"[{f}] S2 M2 without correlations turns FAILS into NOT DECIDED", sab["S2 no correlations"] == "NOT DECIDED")
        check(f"[{f}] S3 a cov with a negative eigenvalue is rejected at arrival", any("positive definite" in x for x in sab["S3 arrival"]))
        check(f"[{f}] S4 gaia_release DR3 is rejected at arrival", any("DR4" in x for x in sab["S4 arrival"]))
        check(f"[{f}] every mock file passes the arrival check", all(not arrival(a) for a in (M1, M2, M3, dmid(f))))

    # ---------------------------------------------------------- noisy draws (information)
    say("\n== noisy draws from the mock covariance, seeds 2001-2020 (information: seed sensitivity) ==")
    for f in FT:
        cnt = {}
        for nm, V in (("M1 form B", FB(f)), ("M2 halo", HV(f))):
            c = {}
            for sd in range(2001, 2021):
                base = curve(V, nm); C = np.asarray(base["g12"]["cov"]) + np.outer(.005 * np.asarray(V), .005 * np.asarray(V))
                Vn = np.random.default_rng(sd).multivariate_normal(np.asarray(V, float), C); a = copy.deepcopy(base); a["curve"]["V"] = Vn.tolist()
                w = word([a], f)[0]; c[w] = c.get(w, 0) + 1
            cnt[nm] = c
        O["noisy"][f] = cnt; say(f"  [{f}] " + "; ".join(f"{k}: {v}" for k, v in cnt.items()))

    # ---------------------------------------------------------- DEPARTURES D1 (POST_HOC, information): alt with a curve that could fail there
    say("\n== DEPARTURES D1 (post hoc, information only; turns no word): the same mocks with 2 % independent bins and 0.5 % common (g12_reach.py's design) ==")
    for f in FT:
        def ci(V, name, **g):
            a = G.plant(np.asarray(V, float), R, .02, .005, name); a["g12"].update(g); return a
        I1, I2 = ci(FB(f), "M1i form B"), ci(HV(f), "M2i halo")
        r = {"M1i alone": word([I1], f)[0], "M2i alone": word([I2], f)[0], "S1 M2i ours": word([ci(HV(f), "x", ours=True)], f)[0], "S2 M2i no correlations": word([ci(HV(f), "x", correlation=None)], f)[0],
             "could fail M1i": round(G.could_fail(I1, f), 1)}
        O.setdefault("D1", {})[f] = r; say(f"  [{f}] " + "; ".join(f"{k}: {v}" for k, v in r.items()))

    # ---------------------------------------------------------- new files
    if sys.argv[1:]:
        say("\n== new files ==")
        NEW = []
        for p in sys.argv[1:]:
            a = json.load(open(p)); a.setdefault("id", os.path.basename(p)); why = arrival(a); O["new"][a["id"]] = dict(arrival=why)
            say(f"  {a['id']}: arrival {'OK' if not why else 'NOT EVALUABLE: ' + '; '.join(why)}")
            if not why: NEW.append(a)
        for f in FT:
            w, ag, Rr = word(PUB + NEW, f); wa = word(NEW, f)[0] if NEW else None
            O["new"][f] = dict(word=w, against=ag, rows=Rr, new_alone=wa)
            say(f"  [{f}] **G12 with the new files: {w}**; rows against: {ag}; the new files alone: {wa}" + ("" if not BAD else "   (a control failed: NOT EVALUABLE)"))
    O["failed"] = BAD; O["seconds"] = round(time.time() - T0, 1)
    say(f"\nfailed checks: {BAD or 'none'}; {O['seconds']} s. Information only; no gate word moves.")
    stem = "bhz1_g12_new" if sys.argv[1:] else "bhz1_g12"
    json.dump(O, open(os.path.join(HERE, stem + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, stem + ".out"), "w").write("\n".join(LOG) + "\n")
    sys.exit(1 if BAD else 0)

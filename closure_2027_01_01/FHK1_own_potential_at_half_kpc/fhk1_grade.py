#!/usr/bin/env python3
"""FHK1 words (FROZEN_CRITERIA.md, f7eedad79d, section 5): reads program P's and program J's outputs and the quoted model
values (STC1's candidate Phi(0.5), NPL1's ODF1 / RM-v / baryons P0.5), writes fhk1_grade.out and fhk1_grade.json.

    python3 -I -B fhk1_grade.py

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os, sys, re, json, math, hashlib
sys.dont_write_bytecode = True

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
STC = os.path.join(ROOT, "closure_2027_01_01", "STC1_stiffness_second_solver_and_kz11")
NPL = os.path.join(ROOT, "closure_2027_01_01", "NPL1_near_plane_measurements_and_red_team")
LW = (376.1, 4.6)
WC = 437.8
FOOT = ("canonical", "alt")
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def checked(d, name):
    sums = dict((l.split()[1], l.split()[0]) for l in open(os.path.join(d, "SHA256SUMS")) if l.strip())
    p = os.path.join(d, name); ok = sums.get(name) == sha(p)
    say(f"   hash {os.path.basename(d)}/{name}: {'OK' if ok else 'MISMATCH'}")
    return p, ok


def candidate():
    out = {}; ok = True
    for f in FOOT:
        p, g = checked(STC, f"stc1_main_{f}_none.out"); ok &= g
        txt = open(p).read()
        lay = re.findall(r"layout Rd1 ([\d.]+) s ([\d.]+) b ([\d.]+):", txt)
        val = [float(x) for x in re.findall(r"; Phi\(0\.5\) ([\d.]+)", txt)]
        assert len(lay) == 4 and len(val) == 4, (lay, val)
        out[f] = {f"({a}, {b}, {c})": v for (a, b, c), v in zip(lay, val)}
    return out, ok


def npl1():
    p, ok = checked(NPL, "npl1_results.json")
    d = json.load(open(p))
    odf = {f: {k.split("|", 1)[1]: v["P0.5"] for k, v in d["odf"].items() if k.startswith(f + "|")} for f in FOOT}
    rmv = {f: {k.split("|", 1)[1]: v["P0.5"] for k, v in d["rmv"].items() if k.startswith(f + "|")} for f in FOOT}
    bar = {k: v["P0.5"] for k, v in d["newton"].items()}
    for f in FOOT:
        assert len(odf[f]) == 25 and len(rmv[f]) == 25, (len(odf[f]), len(rmv[f]))
    assert len(bar) == 25
    return odf, rmv, bar, ok


def team_word(M, s):
    nL = (M - LW[0]) / math.hypot(s, LW[1]); nW = (WC - M) / s
    if nL <= -3:
        w = "BELOW BOTH"
    elif nW <= -3:
        w = "ABOVE BOTH"
    elif abs(nL) < 2 and nW >= 3:
        w = "SIDES WITH LI & WIDROW"
    elif -3 < nW < 2 and nL >= 3:
        w = "SIDES WITH WIDMARK-CANDIDATE"
    elif nL >= 3 and nW >= 3:
        w = "BETWEEN"
    else:
        w = "CANNOT TELL"
    return w, nL, nW


def set_word(vals, M, s):
    ns = {k: (v - M) / s for k, v in vals.items()}
    a = [abs(x) for x in ns.values()]
    w = "EXCLUDES" if min(a) >= 3 else ("ALLOWS" if min(a) < 2 else "CANNOT TELL")
    return w, ns


def headline(wp, wj):
    if wp is None or wj is None:
        return "CANNOT TELL (one program)"
    return wp if wp == wj else "CANNOT TELL (programs differ)"


def main():
    say("FHK1 grade; frozen page f7eedad79d")
    cand, okc = candidate(); odf, rmv, bar, okn = npl1()
    R = dict(models=dict(candidate=cand, odf=odf, rmv=rmv, baryons=bar), programs={}, words={})
    # ---- program P
    P = None
    try:
        G = json.load(open(os.path.join(HERE, "fhk1_psp_gate.json")))
        sab = open(os.path.join(HERE, "fhk1_psp_sab.out")).read()
        Pr = json.load(open(os.path.join(HERE, "fhk1_psp_results.json")))
        soundP = bool(G["ok"]) and "SABOTAGES: all bite" in sab
        evalP = bool(Pr.get("evaluable"))
        P = dict(M=Pr["base"]["phi500"], stat=Pr["base"]["stat"], tot=Pr["total"], sound=soundP, evaluable=evalP,
                 phi400=Pr["base"]["phi400"])
    except FileNotFoundError as e:
        say(f"   program P output missing: {os.path.basename(e.filename)} (program P NOT SOUND; data not read, addendum A1)")
    # ---- program J
    J = None
    try:
        Jr = json.load(open(os.path.join(HERE, "fhk1_nsj_results.json")))
        mk = open(os.path.join(HERE, "fhk1_nsj_mocks_SABOTAGE_none.out")).read()
        sabs = [open(os.path.join(HERE, f"fhk1_nsj_mocks_SABOTAGE_{s}.out")).read() for s in ("S1", "S2", "S3", "S5")]
        soundJ = "K1 (sabotage none): PASS" in mk and all("DOES NOT BITE" not in t and "BITES" in t for t in sabs)
        evalJ = "est" in Jr and "J1_Full" in Jr["est"]
        J = dict(sound=soundJ, evaluable=evalJ)
        if evalJ:
            for e in ("J1", "J2"):
                for q in ("Full", "Seg"):
                    x = Jr["est"][f"{e}_{q}"]; J[f"{e}_{q}"] = dict(M=x["val"], stat=x["stat"], tot=x["total"])
    except FileNotFoundError as e:
        say(f"   program J output missing: {os.path.basename(e.filename)}")
    R["programs"] = dict(P=P, J=J)
    if P:
        say(f"\nPROGRAM P (phase spiral): Phi(0.5) = {P['M']:.1f} +- {P['stat']:.1f} (stat) +- {P['tot']:.1f} (total); "
            f"sound {P['sound']}, evaluable {P['evaluable']}; Phi(0.4) of the fit {P['phi400']:.1f}")
    if J and J["evaluable"]:
        for e in ("J1", "J2"):
            for q in ("Full", "Seg"):
                x = J[f"{e}_{q}"]
                say(f"PROGRAM J {e}-{q}: {x['M']:.1f} +- {x['stat']:.1f} (stat) +- {x['tot']:.1f} (total)")
        say(f"   program J sound {J['sound']}")

    def words_for(M, s):
        w = {}
        w["teams"] = team_word(M, s)
        for f in FOOT:
            w[f"candidate_{f}"] = set_word(cand[f], M, s)
            w[f"ODF1_{f}"] = set_word(odf[f], M, s)
            w[f"RMv_{f}"] = set_word(rmv[f], M, s)
        w["baryons"] = set_word(bar, M, s)
        return w
    WP = WJ1 = WJ2 = None
    if P and P["sound"] and P["evaluable"]:
        WP = words_for(P["M"], P["tot"])
    if J and J["sound"] and J["evaluable"]:
        WJ1 = words_for(J["J1_Full"]["M"], J["J1_Full"]["tot"]); WJ2 = words_for(J["J2_Full"]["M"], J["J2_Full"]["tot"])
    keys = ["teams"] + [f"{m}_{f}" for m in ("candidate", "ODF1", "RMv") for f in FOOT]
    say("\nWORDS (page section 5)")
    for k in keys:
        wp = WP[k][0] if WP else None
        if WJ1:
            w1, w2 = WJ1[k][0], WJ2[k][0]; wj = w1 if w1 == w2 else "CANNOT TELL (split inside J)"
        else:
            w1 = w2 = wj = None
        h = headline(wp, wj)
        R["words"][k] = dict(P=wp, J=wj, J1=w1, J2=w2, headline=h)
        det = ""
        if k == "teams":
            if WP:
                det += f" P: n_LW {WP[k][1]:+.2f}, n_WC {WP[k][2]:+.2f};"
            if WJ1:
                det += f" J1: n_LW {WJ1[k][1]:+.2f}, n_WC {WJ1[k][2]:+.2f}; J2: n_LW {WJ2[k][1]:+.2f}, n_WC {WJ2[k][2]:+.2f}"
        else:
            for nm, W in (("P", WP), ("J1", WJ1), ("J2", WJ2)):
                if W:
                    ns = W[k][1]; im = min(ns, key=lambda c: abs(ns[c]))
                    heavy = sum(v >= 3 for v in ns.values()); light = sum(v <= -3 for v in ns.values())
                    allowed = sum(abs(v) < 2 for v in ns.values())
                    det += f" {nm}: most generous {im} n {ns[im]:+.2f}, allowed {allowed}, >= +3 {heavy}, <= -3 {light} of {len(ns)};"
        say(f"   {k:20s} HEADLINE {h}  (P {wp}; J {wj} [J1 {w1}, J2 {w2}]){det}")
    for nm, W in (("P", WP), ("J1", WJ1), ("J2", WJ2)):
        if W:
            ns = W["baryons"][1]
            say(f"   information, baryons alone vs {nm}: n from {min(ns.values()):+.2f} to {max(ns.values()):+.2f}; "
                f"allowed on {sum(abs(v) < 2 for v in ns.values())} of 25")
    say(f"\nmodel values: candidate {cand}; ODF1 smallest {min(odf['canonical'].values()):.1f} / {min(odf['alt'].values()):.1f}; "
        f"RM-v range {min(rmv['canonical'].values()):.1f} to {max(rmv['canonical'].values()):.1f} / "
        f"{min(rmv['alt'].values()):.1f} to {max(rmv['alt'].values()):.1f}; baryons {min(bar.values()):.1f} to {max(bar.values()):.1f}")
    say(f"quoted-file hashes: STC1 {'OK' if okc else 'MISMATCH'}, NPL1 {'OK' if okn else 'MISMATCH'}")
    json.dump(R, open(os.path.join(HERE, "fhk1_grade.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fhk1_grade.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()

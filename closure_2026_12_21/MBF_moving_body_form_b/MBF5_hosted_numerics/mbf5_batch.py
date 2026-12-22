#!/usr/bin/env python3
"""MBF5 job list (groups in priority order). Each job is a dict of mbf5_run.py arguments; env MUT=k marks a MUTATE twin.
Scaled numbers come from mbf5_systems.json (run mbf5_systems.py first)."""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
SYS = json.load(open(os.path.join(HERE, "mbf5_systems.json")))["systems"]
FOOT = ("canonical", "alt")
PLUM = ("Pal3", "Pal4", "Pal14", "Crater", "Pyxis", "Draco", "Segue1")


def hc1_params():
    """MBF3's 1e11 Msun canonical, 230 km/s case in scaled units (MBF3's constants, mbf3_core.py lines 23-32)."""
    G = 4.498502151469554e-06
    MS2 = (3.15576e16) ** 2 / 3.0856775814913673e19
    a0 = 9.3603e-11 * MS2
    KMS = 1.0227121650537077
    KG = (3.0856775814913673e19) ** 3 / 1.98847e30
    rho_bar = 5.41 * 0.0224 * 1.87847e-26 * KG
    M = 1e11
    rM = math.sqrt(G * M / a0)
    vM = (G * M * a0) ** 0.25
    tM = rM / vM
    return dict(rM=rM, vM=vM, tM=tM, W=230 * KMS / vM, rho=rho_bar * rM ** 3 / M, rin=3.5 / rM, rout=20000 / rM,
                rgr=[10 / rM, 30 / rM, 100 / rM], tend=10.0 / tM, dtf=0.0010823261815196767 / tM, req=300 / rM)


def point_cases():
    """(footing, label, x_e, W, rhoG, graded radii) for the Sun and the wide binary."""
    out = []
    for fo in FOOT:
        s, b = SYS[f"Sun|{fo}"], SYS[f"WB|{fo}"]
        for k, lab in ((0, "g1778"), (1, "g232")):
            out.append(dict(fo=fo, lab=lab, xe=s["xe_list"][k], sun=s, wb=b))
    return out


def base(name, fo, **kw):
    d = dict(name=name, footing=fo, res="xlo")
    if kw.get("kind", "point") == "point":
        d["rin"] = 0.3
    d.update(kw)
    return d


def jobs():
    J = {}
    # ---------------- controls
    h = hc1_params()
    J["HC1"] = [base("HC1_M1e11", "canonical", res="lo", effect="hc1", reading=rd, xe=0.0, W=h["W"], rhoG=h["rho"], rin=h["rin"],
                     rout=h["rout"], rgr=h["rgr"], tend=h["tend"], dtout=0.5 / h["tM"], dtf=h["dtf"],
                     req_override=(h["req"] if rd == "SS" else 0.0), wallcap=2400) for rd in ("MS", "SS")]
    J["HC1"].append(dict(J["HC1"][0], MUT="1", tend=0.05 / h["tM"]))
    hc2 = []
    for fo in FOOT:
        s = SYS[f"Sun|{fo}"]
        p = SYS[f"Pal4|{fo}"]
        for rd in ("MS", "SS"):
            for st in ("efe", "iso"):
                hc2.append(base("Sun", fo, res="lo", effect="hc2", reading=rd, start=st, xe=s["xe_list"][0], rhoG=s["rhoG_scaled"],
                                rgr=s["rgr_scaled"], tend=30, dtout=1.0))
                hc2.append(base("Pal4", fo, res="lo", effect="hc2", reading=rd, start=st, kind="plummer", plummer_a=p["a_scaled"],
                                xe=p["xe"], rhoG=p["rhoG_scaled"], rgr=p["rgr_scaled"], rin=0.05 * p["a_scaled"],
                                tend=60, dtout=2.0))
    hc2.append(dict(hc2[0], MUT="1", tend=5))
    hc2.append(dict(hc2[1], MUT="1", tend=10))
    J["HC2"] = hc2
    # ---------------- effect (ii) alone = H-C2b, every system
    ii = []
    for c in point_cases():
        rg = sorted(set([round(x, 5) for x in c["sun"]["rgr_scaled"] + c["wb"]["rgr_scaled"]]))
        for rd in ("MS", "SS"):
            for st in ("efe", "iso"):
                ii.append(base("pt_" + c["lab"], c["fo"], effect="ii", reading=rd, start=st, xe=c["xe"],
                               rhoG=c["sun"]["rhoG_scaled"], rgr=rg, tend=30, dtout=1.0))
    for n in PLUM:
        for fo in FOOT:
            p = SYS[f"{n}|{fo}"]
            for rd in ("MS", "SS"):
                for st in ("efe", "iso"):
                    ii.append(base(n, fo, effect="ii", reading=rd, start=st, kind="plummer", plummer_a=p["a_scaled"],
                                   xe=p["xe"], rhoG=p["rhoG_scaled"], rgr=p["rgr_scaled"], rin=0.05 * p["a_scaled"],
                                   tend=60, dtout=2.0))
    ii.append(dict(ii[0], MUT="2", tend=10))        # pseudo-force dropped: must keep f = 1
    ii.append(dict(ii[0], MUT="1", tend=5))
    J["II"] = ii
    # ---------------- both effects and effect (i) alone, single-stream (front sweeps fast), every system
    SSSET = (("SS", "i", +1), ("SS", "both", +1), ("SS", "both", -1), ("SSm", "both", +1))
    ss = []
    for c in point_cases():
        if c["lab"] != "g1778":
            continue
        for who in ("sun", "wb"):
            q = c[who]
            for rd, eff, sg in SSSET:
                ss.append(base("Sun" if who == "sun" else "WB", c["fo"], effect=eff, reading=rd, sign=sg, xe=c["xe"],
                               W=q["W"], rhoG=q["rhoG_scaled"], rgr=q["rgr_scaled"], tend=1.5, dtout=0.05,
                               dtf_cap=0.5 / q["W"], wallcap=3000))
    for n in PLUM:
        for fo in FOOT:
            p = SYS[f"{n}|{fo}"]
            for rd, eff, sg in SSSET:
                ss.append(base(n, fo, effect=eff, reading=rd, sign=sg, kind="plummer", plummer_a=p["a_scaled"],
                               xe=p["xe"], W=p["W"], rhoG=p["rhoG_scaled"], rgr=p["rgr_scaled"],
                               rin=0.05 * p["a_scaled"], tend=12, dtout=0.5, dtf_cap=0.5 / p["W"], wallcap=3000))
    J["SS"] = ss
    # the graded single-stream continuation with the stream: the swept charge that reaches the rigid core passes
    # through it (absorbed and discarded); the reflecting-core runs above pile charge on the core and lose the hold
    # solution there (kept as a variant)
    J["SSP"] = [dict(d, core="pass") for d in ss if d["effect"] in ("i", "both")
                and ((d["reading"] == "SS" and (d["effect"] == "both" or d["name"] in ("Sun", "WB", "Pal3", "Pal4",
                                                                                          "Pal14")))
                     or (d["reading"] == "SSm" and d["name"] in ("Sun", "Pal4")))]
    # ---------------- multi-stream with the stream: identity check at the record's W (short) and full time where cheap
    ms = []
    for n in ("Pal4",):
        for fo in FOOT:
            p = SYS[f"{n}|{fo}"]
            for eff, sgs in (("both", (+1, -1)), ("i", (+1,) if n == "Pal4" else ())):
                for sg in sgs:
                    ms.append(base(n, fo, effect=eff, reading="MS", sign=sg, kind="plummer", plummer_a=p["a_scaled"],
                                   xe=p["xe"], W=p["W"], rhoG=p["rhoG_scaled"], rgr=p["rgr_scaled"],
                                   rin=0.05 * p["a_scaled"], tend=60, dtout=2.0, wallcap=3000))
    for c in point_cases():
        if c["lab"] != "g1778":
            continue
        for who in (("sun",) if c["fo"] == "canonical" else ()):
            q = c[who]
            for eff, sgs in (("both", (+1,)), ("i", (+1,))):
                for sg in sgs:
                    ms.append(base("Sun" if who == "sun" else "WB", c["fo"], effect=eff, reading="MS", sign=sg,
                                   xe=c["xe"], W=q["W"], rhoG=q["rhoG_scaled"], rgr=q["rgr_scaled"], tend=3.0,
                                   dtout=0.25, wallcap=3000))
        # wide binary sensitivity w = 30 km/s (canonical; both readings, sign +1)
        q = c["wb"]
        for rd in (("MS", "SS") if c["fo"] == "canonical" else ()):
            for sg in (+1,):
                ms.append(base("WB30", c["fo"], effect="both", reading=rd, sign=sg, xe=c["xe"], W=q["W_sens"],
                               rhoG=q["rhoG_scaled"], rgr=q["rgr_scaled"], tend=30, dtout=1.0,
                               dtf_cap=(0.05 if rd == "MS" else 0.2 / q["W_sens"]), wallcap=3000))
    J["MS"] = ms
    # ---------------- convergence, core size, self acceleration, mu_K, pericentre bracket, H-C2 checks (cut for load)
    ex = []
    s = SYS["Sun|canonical"]
    p = SYS["Pal4|canonical"]
    pt = base("pt_g1778", "canonical", effect="ii", reading="MS", start="efe", xe=s["xe_list"][0], rhoG=s["rhoG_scaled"],
              rgr=s["rgr_scaled"], tend=30, dtout=1.0)
    pl = base("Pal4", "canonical", effect="ii", reading="MS", start="efe", kind="plummer", plummer_a=p["a_scaled"],
              xe=p["xe"], rhoG=p["rhoG_scaled"], rgr=p["rgr_scaled"], rin=0.05 * p["a_scaled"], tend=60, dtout=2.0)
    ex += [dict(pt, res="lo"), dict(pt, res="hi"), dict(pt, rout=4000.0), dict(pl, res="lo"), dict(pl, res="hi")]
    ex += [dict(pt, rin=0.15, tend=8, tagx="rin015"), dict(pt, rin=0.45, tend=8, tagx="rin045"),
           dict(pt, amode="self", tend=8), dict(pl, amode="self"), dict(pl, rout=4000.0),
           dict(pt, rin=0.1, tend=6, tagx="rin010"), dict(pl, rin=0.02 * p["a_scaled"], tagx="rin002a"),
           dict(pl, rin=0.15 * p["a_scaled"], tagx="rin015a"),
           dict(pt, muK=0.1 * s["r_M_pc"] * 1e-6, tend=8, tagx="muK01"),
           dict(pl, muK=0.1 * p["r_M_pc"] * 1e-6, tagx="muK01")]
    for n in ("Pal3", "Pal4", "Pal14", "Crater", "Pyxis"):
        for fo in FOOT:
            q = SYS[f"{n}|{fo}"]
            ex.append(base(n, fo, effect="ii", reading="MS", start="efe", kind="plummer", plummer_a=q["a_scaled"],
                           xe=q["xe_peri"], rhoG=q["rhoG_peri_scaled"], rgr=q["rgr_scaled"], rin=0.05 * q["a_scaled"],
                           tend=60, dtout=2.0, tagx="peri"))
    J["EX"] = ex
    # priority split for load (the machine ran at load 70-80 from other sessions)
    J["EXA"] = [d for d in ex if d.get("tagx") in ("rin015", "rin045", "rin010") or d.get("amode") == "self"
                or d.get("rout") == 4000.0 or d.get("res") in ("lo", "hi")]
    J["EXB"] = [d for d in ex if d not in J["EXA"]]
    J["SSP1"] = [d for d in J["SSP"] if d["reading"] == "SS" and d["effect"] == "both" and d["sign"] == 1]
    J["SSP2"] = [d for d in J["SSP"] if d["reading"] == "SS" and d["effect"] == "both" and d["sign"] == -1]
    J["SSP3"] = [d for d in J["SSP"] if d not in J["SSP1"] and d not in J["SSP2"]]
    # added after the first SS numbers (fast runs): the sign -1 bracket run longer, effect (i) alone and the sticky
    # bracket for the remaining systems (pass-through core)
    late = []
    for d in ss:
        q = dict(d, core="pass")
        if d["reading"] == "SS" and d["effect"] == "both" and d["sign"] == -1:
            late.append(dict(q, tend=(4.0 if d["name"] in ("Sun", "WB") else 60.0), tagx="long"))
        elif d["reading"] == "SS" and d["effect"] == "i" and d["name"] in ("Crater", "Pyxis", "Draco", "Segue1"):
            late.append(q)
        elif d["reading"] == "SSm" and d["name"] not in ("Sun", "Pal4"):
            late.append(q)
    J["LATE"] = sorted(late, key=lambda d: d["name"] in ("Sun", "WB"))      # fast cluster runs first
    # Solar-System reach (H5b): the smallest core that fits the budget, 0.02 r_M (159 AU canonical), short time
    J["SOL"] = [dict(pt, rin=0.02, tend=1.5, dtout=0.05, rgr=[0.025, 0.05, 0.1, 0.25, 0.5, 1.0], tagx="rin002"),
                dict(pt, rin=0.05, tend=3.0, dtout=0.1, rgr=[0.06, 0.1, 0.25, 0.5, 1.0], tagx="rin005")]
    # back-reaction on the baryons' centre of mass (added after the "self" check moved Pal 4; DEPARTURES 21)
    J["SELFB"] = [dict(pl, amode="selfb"), dict(pt, amode="selfb", tend=8)]
    for n in ("Pal3", "Draco", "Segue1"):
        q = SYS[f"{n}|canonical"]
        J["SELFB"].append(base(n, "canonical", effect="ii", reading="MS", start="efe", kind="plummer",
                               plummer_a=q["a_scaled"], xe=q["xe"], rhoG=q["rhoG_scaled"], rgr=q["rgr_scaled"],
                               rin=0.05 * q["a_scaled"], tend=60, dtout=2.0, amode="selfb"))
    # H-C2 checks of the S-ISO start (resolution, box, longer time), cut to three for load
    s2 = [d for d in hc2 if d["name"] == "Sun" and d["footing"] == "canonical" and d["reading"] == "MS"
          and d["start"] == "iso" and "MUT" not in d][0]
    p2 = [d for d in hc2 if d["name"] == "Pal4" and d["footing"] == "canonical" and d["reading"] == "MS"
          and d["start"] == "iso" and "MUT" not in d][0]
    J["HC2X"] = [dict(s2, rout=4000.0), dict(p2, res="hi"), dict(p2, tend=180, dtout=4.0, tagx="long")]
    # the box-4000 S-ISO start of the Sun failed to start (hold solve); resolution instead (added after)
    J["HC2Y"] = [dict(s2, res="hi"), dict(s2, res="xlo")]
    return J


ORDER = ["HC1", "HC2", "II", "SS", "SOL", "EXA", "SELFB", "SSP1", "MS", "SSP2", "HC2X", "EXB", "SSP3", "HC2Y", "LATE"]


def tag_args(d):
    args = []
    for k, v in d.items():
        if k == "MUT":
            continue
        if isinstance(v, list):
            args += [f"--{k}"] + [repr(float(x)) for x in v]
        else:
            args += [f"--{k}", str(v)]
    return args


if __name__ == "__main__":
    J = jobs()
    for g in ORDER:
        print(g, len(J[g]))
    print("total", sum(len(J[g]) for g in ORDER))

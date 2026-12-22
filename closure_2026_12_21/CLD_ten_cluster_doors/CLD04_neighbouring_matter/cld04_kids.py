#!/usr/bin/env python3
"""CLD04 KiDS keys (PLAN.md, e072bfd09f): the record's grader, driven as LSC1 drives it (same text, calibrated shear), with the neighbours' term put in at the grader's own bin centres.
    python3 cld04_kids.py JOB [JOB ...]       JOB = <inputs>.<treatment>
  inputs: base (measured stars, catalogue gas), M1 (the same with GLC3's measured outskirts gas), gateA4 (stars 0.034, A4 gas), gateG0 (stars 0.034, catalogue gas)
  treatment: off, sum, excl, both (the grader grades without the term; both terms are stored per cluster and summed by cld04_read.py), sumx5, sums8 (sigma8 0.826), sumpb (DR6's bias), sumavg (bin average), exclx5
Output kids_<JOB>.json here; temporary files and per-cluster profiles in the scratch folder. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys
_H = os.path.dirname(os.path.abspath(__file__)); _R = os.path.dirname(os.path.dirname(os.path.dirname(_H))); _L = os.path.join(_R, "closure_2026_12_21", "LSC1_one_lensing_scale"); _S = os.environ.get("CLD04_SCRATCH", "/tmp/cld04")
_u = open(os.path.join(_L, "lsc1_kids.py")).read(); _u = _u[:_u.index('CD = os.path.join(_H, "cache")')]
def _q(a, b):
    global _u
    assert _u.count(a) == 1, a; _u = _u.replace(a, b)
_q('_R = os.path.dirname(os.path.dirname(_H))', f'_R = {_R!r}')
_q("""_p("REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))", f"REPO = {_R!r}")""", """_p("REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))", f"REPO = {_R!r}"); _p('TMPD = os.path.join(HERE, "tmp")', f'TMPD = {_S!r} + "/tmp"'); _p('CJ = os.path.join(HERE, "cache_grade")', f'CJ = {_S!r} + "/cache_grade"')""")
exec(compile(_u, "lsc1_kids_ro", "exec"))            # with --worker this runs the record's worker and exits
GDEF = 'def grade_clusters(foot, rule=True, tag="A_c2b_refit"):'
CODE = r'''
import sys as _sy; _sy.path.insert(0, C4["lane"]); import cld04_term as _CT; _sy.path.pop(0)
_T4 = {hk_: _CT.Term({"h0672": .672, "h0686": .686}[hk_], **C4["kw"]) for hk_ in HK}; _RC4 = NX["NS2"]["RC"]; _ED4 = NX["NS2"].get("EDGES", np.logspace(np.log10(0.15), np.log10(3.0), 9)); _D4 = {}; _B4 = {}
def cld4_vec(i, foot, hk, pp, Mh):
    M_ = pp["Mb"] + Mh
    if C4["treat"] == "off" or not (SHAPE["s"] == "S" and ETA_USE["v"] == ETA): return dvecN(i, foot, hk, M_)
    z = float(NX["CL"][i]["z"]); T = _T4[hk]; r = RM / MPCE; M2, R2m = T.m200m(r, M_ / MSUNE, z); b = T.b(M2, z); R2 = zn1_m200_fs(pp["Mb"], z)[1]; R2 = (R2 if R2 is not None else R2m * MPCE * .6) / MPCE
    rho = np.gradient(M_, RM) / (4 * np.pi * RM ** 2); So = O_(P_(rho), pp["dmpc"]); Pp = A_(DS_(So)) / KG; fr, _ = RF(hk, i, SB(So))
    if C4["treat"] == "sum": add = T.ds(_RC4, z, b) if not C4["avg"] else np.array([(lambda q: (T.ds(q, z, b) * q).sum() / q.sum())(np.linspace(_ED4[k], _ED4[k + 1], 9)) for k in range(8)])
    else: Mt = M_ + T.madd(r, M_ / MSUNE, z, b, R2, pp["rta"] / MPCE) * MSUNE; add = A_(DS_(O_(P_(np.gradient(Mt, RM) / (4 * np.pi * RM ** 2)), pp["dmpc"]))) / KG - Pp
    if C4["treat"] == "both":
        if foot == "canonical":
            _B4[(hk, i)] = (Pp, T.ds(_RC4, z, b), add, np.asarray(fr) * np.ones(8), DAT[hk]["W"][i], np.log10(M2), b)
            if hk == "h0686" and i == N - 1: g = lambda n: np.array([[_B4[(h_, j)][n] for j in range(N)] for h_ in ("h0672", "h0686")]); np.savez(C4["npz"], T3M=T3M, I=I, TID=TID, Pp=g(0), sum=g(1), excl=g(2), fr=g(3), W=g(4), lgM200m=g(5), b=g(6), C=np.array([DC_[("canonical", h_)] for h_ in ("h0672", "h0686")]))
        return dvecN(i, foot, hk, M_)
    if foot == "canonical": _D4[(hk, i)] = (z, np.log10(M2), b, R2, pp["rta"] / MPCE, Pp, add, np.asarray(fr) * np.ones(8), DAT[hk]["W"][i], (M_ / MSUNE).astype(np.float32) if C4["dump"] else np.zeros(1))
    if foot == "canonical" and hk == "h0686" and i == N - 1:
        ks = [(h_, j) for h_ in ("h0672", "h0686") for j in range(N)]; np.savez(C4["npz"], r=r, RC=_RC4, T3M=T3M, z=np.array([_D4[k][0] for k in ks]).reshape(2, N), lgM200m=np.array([_D4[k][1] for k in ks]).reshape(2, N), b=np.array([_D4[k][2] for k in ks]).reshape(2, N), R200=np.array([_D4[k][3] for k in ks]).reshape(2, N), rta=np.array([_D4[k][4] for k in ks]).reshape(2, N), Pp=np.array([_D4[k][5] for k in ks]).reshape(2, N, 8), add=np.array([_D4[k][6] for k in ks]).reshape(2, N, 8), fr=np.array([_D4[k][7] for k in ks]).reshape(2, N, 8), W=np.array([_D4[k][8] for k in ks]).reshape(2, N, 8), M=np.array([_D4[k][9] for k in ks]).reshape(2, N, -1), C=np.array([DC_[("canonical", h_)] for h_ in ("h0672", "h0686")]))
    return DAT[hk]["W"][i] * ((Pp + add) * fr)
'''
sys.path.insert(0, os.path.join(_R, "closure_2026_11_19", "GLC3_where_the_gas_went")); import glc3_gas as GG; sys.path.pop(0)
AN = json.load(open(os.path.join(_R, "closure_2026_11_19", "GLC3_where_the_gas_went", "glc3_anchors.json")))["anchors"]
INP = {"base": ("G0", "S1"), "M1": ("G0", "S1"), "gateA4": ("G1", "S0"), "gateG0": ("G0", "S0")}; TRE = {"off": ("off", {}), "sum": ("sum", {}), "excl": ("excl", {}), "both": ("both", {}), "sumx5": ("sum", dict(mult=5.0)), "exclx5": ("excl", dict(mult=5.0)), "sums8": ("sum", dict(sigma8=.826)), "sumpb": ("sum", dict(bias="pbs")), "sumavg": ("sum", {})}
def go4(tag):
    f = os.path.join(_H, f"kids_{tag}.json"); inp, tr = tag.split(".")
    if os.path.exists(f): return json.load(open(f))
    gas, star = INP[inp]; lgF, s = I.GAS[gas]; S0 = star == "S0"; fsj = "0.034" if S0 else FSJ
    Fc = {n: 10 ** lgF[t] * (1 if S0 else (1 + I.fstar(m, M, z, "S1", lgF[t])) / (1 + float(FSJ))) for n, m, M, z, t in zip(NAME, MG, M5, ZC, T3I)}
    fac = os.path.join(TMPD, f"factor_{tag}.json"); json.dump(Fc, open(fac, "w")); os.environ["RAW13_SLOPE"] = repr(float(s)); os.environ["KLC1_REDIRECT"] = json.dumps({k: os.path.join(_L, "tmp", "set_LEG_bin", os.path.basename(k)) for k in RED}); os.environ["KLC1_HITS"] = os.path.join(TMPD, f"hits_{tag}.json")
    x = xfile(fac, [1.0] * 13, None, 1)
    if inp == "M1": x += "sub(" + repr(GDEF) + ", " + repr(f"NX['NAT_h'] = NAT_h; NX['NAT_OM'] = NAT_OM; NX['GLC3_STAT'] = []\nNX['GLC3_CFG'] = {dict(mode='M1', anch=AN['primary'])!r}\nexec({GG.GLC3_SRC!r}, NX)\nPREP.clear()\n") + " + " + repr(GDEF) + ")\n"
    treat, kw = TRE[tr]; cfg = dict(lane=_H, treat=treat, kw=kw, avg=tr == "sumavg", dump=tag == "base.sum", npz=os.path.join(_S, f"kids_{tag}.npz"))
    x += "sub(" + repr(GDEF) + ", " + repr(f"C4 = {cfg!r}\n" + CODE) + " + " + repr(GDEF) + ")\n" + """sub('V[i] = dvecN(int(i), foot, hk, pp["Mb"] + Mh)', 'V[i] = cld4_vec(int(i), foot, hk, pp, Mh)')\n"""
    R = run(fsj, "fs", x, SH); O = dict(tag=tag, cells={ft: cellsf(R, ft) for ft in FEET2}, xcop={ft: R["footings"][ft]["mean"] for ft in FEET2}); json.dump(O, open(f + ".tmp", "w"), default=float); os.replace(f + ".tmp", f); return O
if __name__ == "__main__":
    for j in sys.argv[1:]:
        t0 = time.time(); O = go4(j); c = O["cells"]["canonical"]; print(f"{j:14s} " + "  ".join(f"{k} pred {c['h0672'][k]['pred']:.4f}/{c['h0686'][k]['pred']:.4f} Z {c['h0672'][k]['Z']:+.2f}/{c['h0686'][k]['Z']:+.2f}" for k in ("G-OUT-M1", "G-OUT-M2", "G-OUT-M3")) + f" [{time.time() - t0:.0f} s]", flush=True)

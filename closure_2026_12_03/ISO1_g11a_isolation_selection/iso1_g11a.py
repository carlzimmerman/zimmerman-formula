#!/usr/bin/env python3
"""ISO1 step 5 (FROZEN_CRITERIA.md, committed alone first): G11a regraded with the model's inputs conditioned on B21's
isolation selection. A copy of FBR1 A2's fbr1_g11a_audit.py machinery (KRR1's harness exec'd to its first graded run,
rule 6's layout, the counted-once fix: neighbours inside r_ta carry their baryons only). Only two inputs change:
  (i)  the lens mass bins are built over the isolated lenses only (a mask applied to lr_lenses.npz, patched into KRR1's
       line 148);
  (ii) the neighbour excess counts are iso1_nb.py's recount around the isolated lenses (KRR1's line 161 patched).
  (iii) the two-halo term is unchanged (a favourable-corner option only, as in KRR1) and reported.
Reproduction first: with the old inputs this copy must reproduce fbr1_g11a_audit.json's R6cX CENTRAL chi^2 exactly.
  nice -n 17 python3 -I -B iso1_g11a.py main        -> iso1_g11a.json / .out
  nice -n 17 python3 -I -B iso1_g11a.py info f20    -> iso1_g11a_info_f20.json / .out (information only; not B21's rule)
Cold dark energy is a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41
FITTED. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import contextlib, importlib.util, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
KRR = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread", "krr1.py")
RGK = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
FBR = os.path.join(REPO, "closure_2026_12_03", "FBR1_form_b_rows_at_p9")
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
MODE = sys.argv[1] if len(sys.argv) > 1 else "main"; INFO = sys.argv[2] if MODE == "info" else None
STEM = "iso1_g11a" if MODE == "main" else f"iso1_g11a_info_{INFO}"
T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="ISO1", section="G11a regrade, isolation-conditioned inputs", mode=MODE, info=INFO, checks={}, regrade={}, before={}, words={}, two_halo={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)

spec = importlib.util.spec_from_file_location("rgk1_layout_eval", os.path.join(RGK, "rgk1_layout_eval.py"))
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load(os.path.join(RGK, "rgk1_layout.npz")); FOOTL = list(L["foots"]); VARS = list(L["variants"]); LMG = L["LMG"]; ZG = L["ZG"]
ZI = int(np.argmin(np.abs(ZG - 0.3)))
def node(f, v, lg):
    i = int(np.argmin(np.abs(LMG - lg))); fi, vi = FOOTL.index(f), VARS.index(v)
    return {k: float(L[k][fi, vi, i, ZI]) for k in E.KEYS}

# ---------------- KRR1's harness, as fbr1_g11a_audit.py (one patched a1 line), plus the two input lines of ISO1
SRC = open(KRR).read(); CUT = SRC.index('for f in FOOTS:\n    for k in (2, 3): run("B", f, k)')
A1_OLD = 'a1 = nb_esd(NCNT[BINS.index(b)], nb_M3list(model, f, k, b["z"], dnb, sup, mult))'
A1_NEW = 'a1 = nb_esd_ex(NCNT[BINS.index(b)], model, f, k, b, dall, dimf, dnb, sup, mult)'
LN_OLD = 'LN = np.load(os.path.join(DATA, "lr_lenses.npz")); lmS = LN["logM"]; lmG = np.log10(LN["Mgal"]); typ = LN["typ"]; zl = LN["z"]'
LN_NEW = ('LN = np.load(os.path.join(DATA, "lr_lenses.npz")); _MK = ISO_MASK if ISO_MASK is not None else np.ones(len(LN["logM"]), bool); '
          'lmS = LN["logM"][_MK]; lmG = np.log10(LN["Mgal"][_MK]); typ = LN["typ"][_MK]; zl = LN["z"][_MK]')
NB_OLD = 'NB = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))'
NB_NEW = 'NB = np.load(ISO_NB)'
for a in (A1_OLD, LN_OLD, NB_OLD): assert SRC.count(a) == 1, a
SRC_P = SRC[:CUT].replace(A1_OLD, A1_NEW).replace(LN_OLD, LN_NEW).replace(NB_OLD, NB_NEW)
def build(nb_path, mask):
    NS = {"__file__": KRR, "__name__": "krr1_lib", "ISO_NB": nb_path, "ISO_MASK": mask}
    A0, rM_Mpc = None, None
    def r_ta(f, lg, v="c"):
        p = node(f, v, lg); return p["xta"] * NS["rM_Mpc"](10 ** lg, NS["A0"][f])
    def nb_esd_ex(n, model, f, k, b, dall, dimf, dnb, sup, mult):             # fbr1_g11a_audit.py verbatim (EXF = 1)
        full = NS["nb_M3list"](model, f, k, b["z"], dnb, sup, mult)
        if not (model == "B" and str(sup).startswith("R6") and str(sup).endswith("X")):
            return NS["nb_esd"](n, full)
        rta = r_ta(f, b["lmG_med"] + dall + b["fe"] * dimf, sup[2])
        inside = (NS["SC"] < rta).astype(float)[:, None]
        pts = [(lambda r, m=m * 10 ** dnb: m * np.ones_like(np.asarray(r, float))) for m in NS["MJ"]]
        return NS["nb_esd"](n * (1 - inside), full) + NS["nb_esd"](n * inside, pts)
    NS["nb_esd_ex"] = nb_esd_ex
    _a = sys.argv; sys.argv = [KRR]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(SRC_P, KRR, "exec"), NS)
    sys.argv = _a
    M3_orig = NS["M3_formB"]
    def M3_rule6(f, Mb, z, k, sup="S1", mult=1.0, t1=False):                   # fbr1_g11a_audit.py verbatim
        if not str(sup).startswith("R6"):
            return M3_orig(f, Mb, z, k, sup, mult, t1)
        p = node(f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f])
        return lambda r: Mb * (1.0 + E.M3(p, np.asarray(r, float) / rM))
    NS["M3_formB"] = M3_rule6; NS["r_ta"] = r_ta
    return NS
def show(tag, g, GROUPS):
    P(f"  {tag}: " + " ".join(f"{gg} {g[gg]['logA']:+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
def word_of(r):
    if r["CENTRAL"]["pass_"]: return "PASSES"
    if r["FAVOURABLE"]["pass_"]: return "NOT DECIDED"
    return "FAILS"
OLD_NB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
AJ = json.load(open(os.path.join(FBR, "fbr1_g11a_audit.json")))
FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz")); NJ = json.load(open(os.path.join(HERE, "iso1_nb.json")))
if not (NJ["checks"]["flag"]["reproduces_lr_lenses"] and NJ["checks"]["known_answer"]["pass_"]):
    P("iso1_nb.py's flag check or known answer did not pass: NO VERDICT."); RES["words"] = {"canonical": "NO VERDICT", "alt": "NO VERDICT"}; finish(1)

# ---------------- reproduction with the old inputs (main mode only)
if MODE == "main":
    NSo = build(OLD_NB, None)
    P(f"ISO1 G11a. KRR1 harness loaded with the OLD inputs (a1 line + two input lines patched, each asserted once); KRR1 KA1-KA5 pass: {NSo['KA_OK']}  [{time.time() - T0:.0f} s]")
    if not NSo["KA_OK"]:
        P("KRR1's known answers failed: NO VERDICT."); RES["words"] = {f: "NO VERDICT" for f in NSo["FOOTS"]}; finish(1)
    ok0 = True; RES["checks"]["reproduction"] = {}
    for f in NSo["FOOTS"]:
        outs, _ = NSo["corner_set"]("B", f, 3, "R6cX"); g = NSo["grade"](outs["CENTRAL"]); c2r = AJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]
        rel = abs(g["chi2"] / c2r - 1); okf = rel <= 1e-12; ok0 &= okf
        RES["checks"]["reproduction"][f] = dict(chi2=g["chi2"], fbr1_g11a_audit=c2r, rel=rel, pass_=bool(okf))
        P(f"Reproduction [{f}] old inputs: R6cX CENTRAL chi2 {g['chi2']:.10f} vs fbr1_g11a_audit.json {c2r:.10f} (rel {rel:.1e}) -> {'PASS' if okf else 'FAIL'}")
    BINS_OLD = [dict(N=b["N"], z=b["z"], fe=b["fe"], lmG_med=b["lmG_med"], wgM=b["wgM"]) for b in NSo["BINS"]]
    del NSo
    if not ok0:
        P("Reproduction failed: NO VERDICT."); RES["words"] = {"canonical": "NO VERDICT", "alt": "NO VERDICT"}; finish(1)

# ---------------- the new inputs
if MODE == "main":
    mask = np.ones(181477, bool)   # B21's rule as the record implements it (W10): iso1_nb.py recomputed it and it reproduces every lens of lr_lenses.npz
    nbp = os.path.join(HERE, "iso1_nb_iso.npz"); label = "isolated W10 (B21's rule as implemented)"
else:
    mask = FL[INFO].astype(bool); nbp = os.path.join(HERE, f"iso1_nb_{INFO}.npz"); label = f"INFORMATION ONLY: CFG96 stricter window {INFO} (not B21's rule)"
NS = build(nbp, mask)
GROUPS, FOOTS, BINS = NS["GROUPS"], NS["FOOTS"], NS["BINS"]
P(f"[{label}] harness rebuilt: lenses {int(mask.sum()):,}; KA1-KA5 pass {NS['KA_OK']}; neighbour counts {os.path.basename(nbp)}  [{time.time() - T0:.0f} s]")
P("  bins: " + "; ".join(f"{i + 1}: N {b['N']} z {b['z']:.3f} f_e {b['fe']:.2f} med log Mgal {b['lmG_med']:.3f}" for i, b in enumerate(BINS)))
RES["bins"] = [dict(N=b["N"], z=b["z"], fe=b["fe"], lmG_med=b["lmG_med"]) for b in BINS]
if MODE == "main":
    same = all(o["N"] == b["N"] and o["z"] == b["z"] and o["fe"] == b["fe"] and o["lmG_med"] == b["lmG_med"] and np.array_equal(o["wgM"], b["wgM"]) for o, b in zip(BINS_OLD, BINS))
    RES["checks"]["bins_unchanged"] = bool(same)
    P(f"  (i) mass bins over the isolated lenses equal the old bins exactly: {same} (every lens of lr_lenses.npz is isolated by the record's B21 rule)")
# second route: per-bin isolated counts by direct numpy counting vs the harness's N
LN = np.load(os.path.join(DATA, "lr_lenses.npz")); EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
d = np.histogram(LN["logM"][mask], EDG)[0]; okb = [int(x) for x in d] == [b["N"] for b in BINS]
RES["checks"]["second_route_bins"] = dict(direct=d.tolist(), harness=[b["N"] for b in BINS], equal=bool(okb))
P(f"  second route: isolated lenses per bin by direct numpy counting {d.tolist()} vs harness {[b['N'] for b in BINS]} -> {'EQUAL' if okb else 'DIFFER'}")
P("  (ii) neighbour excess per lens (Msun of M_b, all s), per bin: " + ", ".join(f"{(n * NS['MJ'][None, :]).sum():.3e}" for n in NS["NCNT"]))
RES["ncnt_Mb_per_lens"] = [float((n * NS["MJ"][None, :]).sum()) for n in NS["NCNT"]]

# inside r_ta (FBR1 A2 checks 2/3 on the new counts; CENTRAL inputs), with the direct-summation second route
SC, MJ, NCNT, FIMF = NS["SC"], NS["MJ"], NS["NCNT"], NS["FIMF"]; A0, rM_Mpc = NS["A0"], NS["rM_Mpc"]
dall, dimf = 0.095, FIMF["central"]; dnb = dall + 0.5 * dimf; RES["checks"]["inside_rta"] = {}
for f in FOOTS:
    rows = []
    for ib, b in enumerate(BINS):
        lg = b["lmG_med"] + dall + b["fe"] * dimf; Mb = 10 ** lg; pL = node(f, "c", lg); rta = NS["r_ta"](f, lg); ins = SC < rta; n = NCNT[ib]
        Mb_in = float((n[ins] * MJ[None, :] * 10 ** dnb).sum()); Mb_out = float((n[~ins] * MJ[None, :] * 10 ** dnb).sum())
        NB = NS["NB"]; ex = NB["ex230"].astype(np.float64); Ng = NB["Ng"]; gM = (np.arange(len(Ng)) // 16) % 15; nn = np.zeros_like(n)
        for j in range(15):
            sel = gM == j; nl = Ng[sel].sum()
            if nl > 0 and b["wgM"][j] > 0: nn += b["wgM"][j] * ex[sel].sum(0) / nl
        Mb_in2 = float((nn[ins] * MJ[None, :] * 10 ** dnb).sum()); r2 = abs(Mb_in2 / Mb_in - 1) if Mb_in else 0.0
        rows.append(dict(bin=ib + 1, log_Mb=lg, r_ta_Mpc=rta, Mb_nb_inside=Mb_in, Mb_nb_outside=Mb_out, ratio_inside=Mb_in / Mb, ratio_outside=Mb_out / Mb, route2_rel=r2))
        P(f"  [{f}] bin {ib + 1}: r_ta {rta:.3f} Mpc; excess neighbour M_b inside r_ta {Mb_in:+.3e} ({Mb_in / Mb:+.3f} of the lens), outside (to R_h) {Mb_out:+.3e} "
          f"({Mb_out / Mb:+.3f}); direct-summation route rel {r2:.1e}")
    RES["checks"]["inside_rta"][f] = rows

# ---------------- regrade (variants c, m, p), words per footing
for f in FOOTS:
    ws = {}
    for v in ("c", "m", "p"):
        tag = f"R6{v}X|{f}"; P(f"[{tag}] {label}; neighbours inside r_ta as baryons only"); outs, cc = NS["corner_set"]("B", f, 3, f"R6{v}X"); r = {}
        for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE"):
            g = NS["grade"](outs[nm]); r[nm] = g; show(nm, g, GROUPS)
        r["fav_choice"] = outs["_fav_choice"]; P(f"  favourable choice {outs['_fav_choice']}")
        RES["regrade"][tag] = r; ws[v] = word_of(r)
        if v == "c":
            RES["two_halo"][f] = dict(bias=[c["bias"] for c in cc["central"]], r_ex_Mpc=[c["rex"] for c in cc["central"]], fav_choice=outs["_fav_choice"])
            P(f"  (iii) two-halo term unchanged: Tinker bias per bin {[round(c['bias'], 3) for c in cc['central']]}, r_ex {[round(c['rex'], 3) for c in cc['central']]} Mpc")
        bt = AJ["regrade"][tag]
        RES["before"][tag] = {nm: {gg: bt[nm][gg]["logA"] for gg in GROUPS} | {"chi2": bt[nm]["chi2"]} for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE")}
        P("  before (fbr1_g11a_audit.json) -> after, CENTRAL: " + " ".join(f"{gg} {bt['CENTRAL'][gg]['logA']:+.3f}->{r['CENTRAL'][gg]['logA']:+.3f}" for gg in GROUPS)
          + f" | chi2 {bt['CENTRAL']['chi2']:.1f}->{r['CENTRAL']['chi2']:.1f}")
    w = ws["c"] + ("" if len(set(ws.values())) == 1 else " (FRAGILE: m / p read " + " / ".join(ws[v] for v in ("m", "p")) + ")")
    RES["words"][f] = w; P(f"WORD G11a with isolation-conditioned inputs [{f}] ({label}): {w}")
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)

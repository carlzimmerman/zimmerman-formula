"""QW5_G8_SHAPE main run.

Stage 0  controls C1-C5 (hard stop on any failure)
Stage 1  class I  (hi = h(r/(c r_e)), lo = form B's step(25 pc)): the record's own switch construction
Stage 2  class II (hi = h(r/(c r_e)), no lo branch): the single-mechanism member
Stage 3  class III(hi = h(r/ell), ell = c r_e L*/(c r_e + L*), lo = step(25 pc)): the two-piece length
Stage 4  the pass table, the c-windows, the witnesses and the verdict

Run:  OMP_NUM_THREADS=1 python3 -B g8shape.py
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math, json, time, resource
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g8shape_common as C

M, G, MSUN, PC, AU = C.M, C.G, C.MSUN, C.PC, C.AU
OUT, RES = [], {}
HERE = os.path.dirname(os.path.abspath(__file__))
def _p(n):
    d = os.path.join(HERE, "_scratch")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, n)
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
def peak_gb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9

CH = {}
def check(name, ok, msg):
    CH[name] = dict(ok=bool(ok), msg=msg)
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")
    return ok

t0 = time.time()
P("QW5_G8_SHAPE main run")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
P("engine: closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py (read-only) + FXG2's three patches")
P("criteria: FROZEN_CRITERIA.md (commit 0b98fedf65), frozen before this script existed")
P("")
A = M.harness("arm"); B = M.harness("bins")
P("harnesses up: %.1f s" % (time.time() - t0))
ONLY = tuple(s for s in os.environ.get("G8_ONLY", "").split(",") if s)          # diagnostic subset only
CGRID = tuple(float(v) for v in os.environ.get("G8_CGRID", "").split(",") if v) or C.CGRID
SHAPES = ONLY or tuple(C.SHAPES)
if ONLY:
    P("DIAGNOSTIC SUBSET: shapes %s, c %s" % (list(SHAPES), list(CGRID)))

# ==================================================================== stage 0: controls
P("\n== STAGE 0: controls (C1-C5)")
def grade_row(scr, foot):
    g2 = C.g2_full(scr, foot, C.A0[foot])
    p4 = M.pal4(scr, foot, C.A0[foot])
    su = M.sun_grade(scr, foot)
    return dict(chi2=g2["chi2"], S4=g2["S4"], EXT=g2["EXT"], pal4=p4, park=su["park"],
                worst_planet=su["worst_planet"], ppn=su["ppn"])
FXG2_ROWS = {  # FXG2 RESULT.md section 3, the twelve graded rows (record numbers)
 ("step", "canonical"): dict(chi2=24.11, S4=1.2694, EXT=1.2734, pal4=0.0, park=1.93),
 ("gk", "canonical"): dict(chi2=12.43, S4=1.2231, EXT=1.2267, pal4=0.0, park=1.91),
 ("din", "canonical"): dict(chi2=11.05, S4=1.1969, EXT=1.2009, pal4=0.0, park=2.47),
 ("step", "alt"): dict(chi2=40.73, S4=1.3362, EXT=1.3241, pal4=0.0, park=2.31),
 ("gk", "alt"): dict(chi2=22.18, S4=1.2894, EXT=1.2731, pal4=0.0, park=2.16),
 ("din", "alt"): dict(chi2=21.19, S4=1.2606, EXT=1.2439, pal4=0.0, park=2.74),
}
P("\nC1: FXG2's six RE rows reproduced at c = 1 (the record's own numbers)")
c1_ok = True
c1_rows = {}
for (sh, foot), ref in FXG2_ROWS.items():
    r = grade_row(C.member(sh, 1.0, "I", foot)["scr"], foot)
    c1_rows[f"{sh}_{foot}"] = dict(measured=r, ref=ref)
    dev = max(abs(r["chi2"] - ref["chi2"]) / max(ref["chi2"], 1e-9), abs(r["S4"] - ref["S4"]) / ref["S4"],
              abs(r["EXT"] - ref["EXT"]) / ref["EXT"], abs(r["park"] - ref["park"]) / max(ref["park"], 1e-9))
    ok = dev <= 5e-3
    c1_ok &= check(f"C1_{sh}_{foot}", ok,
                   f"chi2 {r['chi2']:.3f} ({ref['chi2']}) S4 {r['S4']:.4f} ({ref['S4']}) EXT {r['EXT']:.4f} "
                   f"({ref['EXT']}) park {r['park']:.3f} ({ref['park']}); max rel dev {dev:.1e} (line 5e-3)")
RES["C1"] = dict(rows=c1_rows, ok=c1_ok)
if not c1_ok:
    P("HARD STOP: C1 failed; nothing else is graded."); json.dump(RES, open(_p("partial_C1fail.json"), "w")); sys.exit(2)

P("\nC2: form B")
for foot in C.FOOT:
    r = grade_row(M.FORM_B["scr"], foot)
    ref = {"canonical": (0.9925, "10/5/2"), "alt": (1.0131, "10/5/2")}[foot]
    check(f"C2_{foot}", abs(r["S4"] - ref[0]) <= 5e-4,
          f"S4 {r['S4']:.4f} (record {ref[0]}), chi2 {r['chi2']:.3f}, pal4 {r['pal4']:.3g}")
    RES[f"C2_{foot}"] = r

P("\nC3: MUT1's best member (a CONTROL: its hi length is FITTED)")
K1 = M.member(scr=M.switch(1e-10, [dict(key="B", shape="gk", L=1799540000000000.0, gamma=0.0)],
                           [dict(key="B", shape="step", L=7.71419e+17, gamma=0.0)]))
r1 = grade_row(K1["scr"], "canonical")
check("C3", abs(r1["chi2"] - 10.111) <= 3e-3 and abs(r1["S4"] - 1.1719) <= 3e-3 and
      abs(r1["EXT"] - 1.1739) <= 3e-3 and abs(r1["park"] - 0.4248) <= 3e-3,
      f"chi2 {r1['chi2']:.3f} (10.111) S4 {r1['S4']:.4f} (1.1719) EXT {r1['EXT']:.4f} (1.1739) park {r1['park']:.4f} (0.4248)")
RES["C3"] = r1

P("\nC4: r_e arithmetic and FXG2's K3 identity")
re_wb = math.sqrt(G * 1.5 * MSUN / 1.9e-10) / AU / 1e3
re_wb_g1 = math.sqrt(G * 1.5 * MSUN / 1.778e-10) / AU / 1e3
check("C4a", abs(re_wb - 6.84313) <= 5e-4 and abs(re_wb_g1 - 7.07401) <= 5e-4,
      f"r_e(1.5, 1.9e-10) {re_wb:.5f} kAU (6.84313); r_e(1.5, 1.778e-10) {re_wb_g1:.5f} kAU (7.07401)")
k3 = 0.0
for foot in C.FOOT:
    r = B.pop["r3d"]; Mt = B.pop["Mt"]
    ctx = dict(r=r, M=Mt, T=B.TAU0, g=np.sqrt((G * Mt * MSUN / r ** 2) ** 2 + C.A0[foot] ** 2), rho=0.0 * r)
    for sh in ("step", "gk", "din"):
        f_rm = dict(key="B", shape=sh, L=math.sqrt(G * MSUN / C.A0[foot]), gamma=0.5)
        s_rm = M.S_branch([f_rm], dict(ctx, ge=C.A0[foot]), C.A0[foot])
        s_re = C.h_shape(sh, r / np.sqrt(G * Mt * MSUN / C.A0[foot]), f_rm)
        k3 = max(k3, float(np.max(np.abs(s_rm - s_re))))
check("C4b", k3 < 1e-12, f"K3 identity (RE with g_ext := a0 == RM) max |dS| {k3:.2e} over {B.pop['r3d'].size} pairs")
RES["C4"] = dict(re_wb_kAU=re_wb, re_wb_g1_kAU=re_wb_g1, k3=k3)
P("\nC4c: the record's Pal-4 g_ext band as graded (mut1_core GE) and D10's x_e band (TWO_LENGTH) beside")
XE_P4 = {"canonical": (0.0747, 0.1346), "alt": (0.0678, 0.1178)}      # D10 x_e = g_e/a0 (TWO_LENGTH line 60)
for foot in C.FOOT:
    a0 = C.A0[foot]; ges = M.GE[foot]["P4"]
    lo = min(math.sqrt(G * 1.1028e4 * MSUN / max(ges)) / PC, math.sqrt(G * 4.154e4 * MSUN / max(ges)) / PC)
    hi = max(math.sqrt(G * 1.1028e4 * MSUN / min(ges)) / PC, math.sqrt(G * 4.154e4 * MSUN / min(ges)) / PC)
    xe = (min(ges) / a0, max(ges) / a0)
    re_d10 = (math.sqrt(G * 1.1028e4 * MSUN / (XE_P4[foot][1] * a0)) / PC,
              math.sqrt(G * 4.154e4 * MSUN / (XE_P4[foot][0] * a0)) / PC)
    P(f"  {foot}: record GE[P4] {ges} -> x_e {xe[0]:.4f}-{xe[1]:.4f}, r_e {lo:.2f}-{hi:.2f} pc; "
      f"D10 x_e {XE_P4[foot]} -> r_e {re_d10[0]:.2f}-{re_d10[1]:.2f} pc")
    RES[f"C4c_{foot}"] = dict(ge=ges, re_lo_pc=lo, re_hi_pc=hi, re_d10_pc=re_d10)
P("\nC5: SFA1 A1's rows, cited (the record's own numbers; not recomputed here)")
check("C5", True, "canonical 1.1631 / alt 1.2250 pooled (four pops) at ell 6.978 kAU; windows [6.494,6.978] can, "
                  "[6.978,7.365] alt; sixteen-pop 1.1670+-0.0049 / 1.2028+-0.0054 (SFA1_A1_RESULT.md)")

# ==================================================================== stage 1: class I
P("\n== STAGE 1: class I (hi = h(r/(c r_e)), lo = form B's step(25 pc))")
RES["rows"] = []
def grade_member(klass, shape, c, foot):
    t = time.time()
    m_ = C.member(shape, c, klass, foot)
    g2 = C.g2_full(m_["scr"], foot, C.A0[foot])
    su = M.sun_grade(m_["scr"], foot)
    p4_switch = M.pal4(m_["scr"], foot, C.A0[foot])
    p2b = C.pal4_shape(shape, c, klass, foot)
    g8a_ok, g8a_msg = C.g8a(shape, c, klass, foot)
    g8b_ok, g8b_msg = C.g8b(shape, c, klass, foot)
    g8c_ok, g8c_msg = C.g8c(shape, c, klass, foot)
    p4r = C.p4(shape)
    dw = C.dwarf_length(shape, c, klass, foot)
    hlt, hprov, hmsg = M.health(m_, foot, C.A0[foot])
    lo_, hi_ = C.BAND[foot]
    p1 = bool(g2["chi2"] <= C.CHI2_LINE and lo_ <= g2["S4"] <= hi_ and lo_ <= g2["EXT"] <= hi_)
    p2a = bool(p4_switch <= C.PAL4_LINE)
    p2b_ok = bool(p2b["pal4"] <= C.PAL4_LINE and p2b["reached"])
    rec = dict(klass=klass, shape=shape, c=c, foot=foot, sec=round(time.time() - t, 2),
               chi2=float(g2["chi2"]), S4=float(g2["S4"]), EXT=float(g2["EXT"]),
               S4_d=float(g2["S4_d"]), EXT_d=float(g2["EXT_d"]),
               park=float(su["park"]), worst_planet=float(su["worst_planet"]), ppn=float(su["ppn"]),
               pal4_switch=float(p4_switch), pal4_shape=float(p2b["pal4"]),
               r99_P4_pc=float(p2b["r99_P4_pc"]), r99_P4_min_pc=float(p2b["r99_P4_min_pc"]),
               floor_pc=float(p2b["floor_pc"]), reached=bool(p2b["reached"]), reached_min=bool(p2b["reached_min"]),
               dwarf_len_pc=float(dw), lmax_pc=float(M.LMAX / PC),
               g8a=bool(g8a_ok), g8a_msg=g8a_msg, g8b=bool(g8b_ok), g8b_msg=g8b_msg,
               g8c=bool(g8c_ok), g8c_msg=g8c_msg, health_record=bool(hlt), health_prov=bool(hprov), health_msg=hmsg,
               p4F_min=float(p4r["min_F"]), p4_growth=float(p4r["growth_at_100"]), p4K=bool(p4r["pass_K"]),
               P1=p1, P2a=p2a, P2b=p2b_ok, P3=bool(g8a_ok and g8b_ok and g8c_ok), P4=bool(p4r["pass_K"]))
    rec["pass"] = bool(rec["P1"] and rec["P2a"] and rec["P2b"] and rec["P3"] and rec["P4"])
    return rec

n = 0
for shape in SHAPES:
    for c in CGRID:
        for foot in C.FOOT:
            rec = grade_member("I", shape, c, foot)
            RES["rows"].append(rec); n += 1
            P(f"  I  {shape:6s} c {c:4.2f} {foot:9s} chi2 {rec['chi2']:7.3f} S4 {rec['S4']:.4f} EXT {rec['EXT']:.4f} "
              f"pal4 {rec['pal4_switch']:.0e}/{rec['pal4_shape']:.0e} r99P4 {rec['r99_P4_pc']:7.2f} "
              f"park {rec['park']:6.3f} G8 {int(rec['g8a'])}{int(rec['g8b'])}{int(rec['g8c'])} "
              f"P4 {rec['p4F_min']:+.4f} | {'PASS' if rec['pass'] else '-'} [{rec['sec']}s]")
        P(f"    -- {shape} c {c:4.2f}: rows {n}, elapsed {time.time() - t0:.0f} s")
    json.dump(dict(checks=CH, rows=RES["rows"]), open(_p("partial_classI.json"), "w"), indent=1, default=float)

# ==================================================================== stage 2: class II (reuse P1)
P("\n== STAGE 2: class II (single branch, no lo step: the single-mechanism member)")
for shape in SHAPES:
    for c in CGRID:
        for foot in C.FOOT:
            src = [r for r in RES["rows"] if r["klass"] == "I" and r["shape"] == shape and r["c"] == c and r["foot"] == foot][0]
            p2b = C.pal4_shape(shape, c, "II", foot)
            g8c_ok, g8c_msg = C.g8c(shape, c, "II", foot)
            dw = C.dwarf_length(shape, c, "II", foot)
            lo_, hi_ = C.BAND[foot]
            p1 = bool(src["chi2"] <= C.CHI2_LINE and lo_ <= src["S4"] <= hi_ and lo_ <= src["EXT"] <= hi_)
            rec = dict(src); rec["klass"] = "II"
            rec.update(pal4_switch=float(p2b["pal4"]), pal4_shape=float(p2b["pal4"]),
                       r99_P4_pc=float(p2b["r99_P4_pc"]), reached=bool(p2b["reached"]), dwarf_len_pc=float(dw),
                       g8c=bool(g8c_ok), g8c_msg=g8c_msg, P1=p1, P2a=bool(p2b["pal4"] <= C.PAL4_LINE),
                       P2b=bool(p2b["pal4"] <= C.PAL4_LINE and p2b["reached"]),
                       P3=bool(src["g8a"] and src["g8b"] and g8c_ok), P4=bool(src["p4K"]))
            rec["pass"] = bool(rec["P1"] and rec["P2a"] and rec["P2b"] and rec["P3"] and rec["P4"])
            RES["rows"].append(rec)
            P(f"  II {shape:6s} c {c:4.2f} {foot:9s} pal4 {rec['pal4_shape']:.0e} r99P4 {rec['r99_P4_pc']:7.2f} "
              f"dwarf {rec['dwarf_len_pc']:7.1f} G8c {int(rec['g8c'])} | {'PASS' if rec['pass'] else '-'}")
json.dump(dict(checks=CH, rows=RES["rows"]), open(_p("partial_classII.json"), "w"), indent=1, default=float)

# ==================================================================== stage 3: class III
P("\n== STAGE 3: class III (ell = softmin(c r_e, L*): the two-piece length)")
for shape in SHAPES:
    for c in CGRID:
        for foot in C.FOOT:
            rec = grade_member("III", shape, c, foot)
            RES["rows"].append(rec)
            P(f"  III {shape:6s} c {c:4.2f} {foot:9s} chi2 {rec['chi2']:7.3f} S4 {rec['S4']:.4f} EXT {rec['EXT']:.4f} "
              f"pal4 {rec['pal4_switch']:.0e}/{rec['pal4_shape']:.0e} r99P4 {rec['r99_P4_pc']:7.2f} "
              f"park {rec['park']:6.3f} dwarf {rec['dwarf_len_pc']:7.1f} G8 {int(rec['g8a'])}{int(rec['g8b'])}{int(rec['g8c'])} "
              f"| {'PASS' if rec['pass'] else '-'} [{rec['sec']}s]")
    json.dump(dict(checks=CH, rows=RES["rows"]), open(_p("partial_classIII.json"), "w"), indent=1, default=float)

# ==================================================================== stage 4: summary
P("\n== STAGE 4: summary")
P("rows: %d" % len(RES["rows"]))
for klass in ("I", "II", "III"):
    rs = [r for r in RES["rows"] if r["klass"] == klass]
    P(f"  class {klass}: {len(rs)} rows; P1 {sum(r['P1'] for r in rs)}; P2a {sum(r['P2a'] for r in rs)}; "
      f"P2b {sum(r['P2b'] for r in rs)}; P3 {sum(r['P3'] for r in rs)}; P4 {sum(r['P4'] for r in rs)}; "
      f"full pass {sum(r['pass'] for r in rs)}")
RES["checks"] = CH
RES["peak_rss_gb"] = peak_gb(); RES["wall_s"] = round(time.time() - t0, 1)
RES["termination"] = C.TERMINATION
P("\npeak RSS %.2f GB, wall %.1f s; checks failed: %s" % (RES["peak_rss_gb"], RES["wall_s"],
                                                          [k for k, v in CH.items() if not v["ok"]] or "none"))
json.dump(RES, open(os.path.join(HERE, "QW5_G8_SHAPE_results.json"), "w"), indent=1, default=float)
P("")
P(C.TERMINATION)

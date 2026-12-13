"""QW8_G2_SCREEN Stage A: the exact interval analysis in the (|Phi|/c^2, g_amb/a0) plane.

Before any record-grader call this stage answers the geometric question: does each family contain,
in the hard-edge limit w -> 0, a screen that puts every class in its required state?  It prints

  (1) the class boxes (y = |Phi|/c^2, x = g_amb/a0) from the record's own cell quantities, per footing,
  (2) item 31's own numbers recomputed from record objects (no fabrication, no adoption),
  (3) the record-object ambient densities of the F7 family and the ratio item 31 quotes,
  (4) the monotone-separability test for every ON/OFF class pair, in all four orientations,
  (5) the family-by-family feasible windows, or the exact conflict with its gap in dex,
  (6) the one window that survives (F9) and the like-for-like reading that closes it.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json
import math

import numpy as np

import qw8_common as Q

OUT = []
RES = {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


P("QW8_G2_SCREEN Stage A -- exact interval analysis in the (y = |Phi|/c^2, x = g_amb/a0) plane")
P("")

# ------------------------------------------------------------------ (1) the class boxes
P("== 1. The class boxes (record objects only; y = G M MSUN/(r c^2), x = g_amb/a0)")
P("%-5s %-22s %-22s %-12s %s" % ("class", "log10 y range", "log10 x range", "need", "source"))
BOX = {}
for foot in Q.FOOT:
    BOX[foot] = {}
    for k in ("WB", "SUN", "P4", "SP", "MW"):
        c = Q.CLASSES[foot][k]
        BOX[foot][k] = (float(c["y"][0]), float(c["y"][1]), float(c["x"][0]), float(c["x"][1]), c["need"])
SRC = dict(WB="BinsHarness pop r3d/Mt; GE[WB]",
           SUN="solver r in [0.39, 30] AU; GE[Sun]",
           P4="pal4 grid [r_lo, L95], M = 3e4; GE[P4]",
           SP="r99 grid, M 1e7..1e11, r <= LMAX; GE[SP]",
           MW="Hernquist M_b 6e10, a = 3 kpc, 8/20 kpc; GE[WB]")
for k in ("WB", "SUN", "P4", "SP", "MW"):
    y0, y1, x0, x1, need = BOX["canonical"][k]
    P("%-5s [%+8.3f, %+8.3f]   [%+8.3f, %+8.3f]   %-14s %s" % (k, y0, y1, x0, x1, need, SRC[k]))
RES["boxes"] = {f: {k: list(v) for k, v in BOX[f].items()} for f in BOX}
P("")
P("   log10 y = -12 is a SHALLOWER potential than log10 y = -9.  'partial' = the screen's transition must")
P("   fall INSIDE the wide-binary box (a fully-on wide binary is the bare law, S4 = 1.146875 < the floor")
P("   1.1614 canonical, so 'fully on' is NOT a G2 pass).")
P("")

# ------------------------------------------------------------------ (2) item 31's numbers
P("== 2. Item 31's numbers recomputed from record objects (the suggestion's figures in brackets)")
chk31 = {}
for tag, Ms, r, claim in (("wide binary 1 Msun, 10 kAU", 1.0, 10e3 * Q.AU, 1.0e-12),
                          ("outer GC 1e5 Msun, 25 pc", 1e5, 25 * Q.PC, 2.0e-10),
                          ("Solar System 1 Msun, 10 AU", 1.0, 10 * Q.AU, 1.0e-9)):
    val = float(Q.phi_depth(Ms, r))
    chk31[tag] = val
    P("  %-30s |Phi|/c^2 = %.3e   (item 31: %.1e)   ratio %.3f" % (tag, val, claim, val / claim))
g_ss = Q.G * Q.MSUN / (10 * Q.AU) ** 2
P("  Solar System g at 10 AU: g/a0 = %.3e   (item 31: 6e5)" % (g_ss / Q.A0["canonical"]))
P("  outer-GC / wide-binary depth ratio: %.1f   (item 31: 200)"
  % (chk31["outer GC 1e5 Msun, 25 pc"] / chk31["wide binary 1 Msun, 10 kAU"]))
RES["item31"] = chk31
RES["item31_g_ss"] = float(g_ss / Q.A0["canonical"])
P("")

# ------------------------------------------------------------------ (3) the F7 densities
P("== 3. Ambient densities of the F7 family from the record's own Hernquist MW model (M_b 6e10, a = 3 kpc)")
rho8 = float(Q.mw_rho(np.array([8 * Q.KPC]))[0])
P("  rho(8 kpc) = %.4e kg/m^3" % rho8)
dens = {}
for tag, ge in (("MW disc (GE[WB] 1.9e-10)", Q.GE_WB),
                ("Pal 4 field 1.277e-12", Q.GE["canonical"]["P4"][0]),
                ("Pal 4 field 6.902e-11", Q.GE["canonical"]["P4"][1]),
                ("SPARC field 1.310e-12", Q.GE["canonical"]["SP"][1])):
    R = float(Q.R_of_g(np.array([ge]))[0])
    rho = float(Q.mw_rho(np.array([R]))[0])
    dens[tag] = dict(ge=ge, R_kpc=R / Q.KPC, rho=rho, ratio=rho8 / rho)
    P("  %-24s ge %.3e -> R_GC %7.1f kpc  rho %.3e kg/m^3  rho8/rho = %.3e"
      % (tag, ge, R / Q.KPC, rho, rho8 / rho))
ratio_p4 = dens["Pal 4 field 1.277e-12"]["ratio"]
P("  item 31 quotes 'MW disc rho_c ~ 120x higher than outer GCs at 87 kpc'.  The record's own model gives")
P("  rho8/rho(R_GC = %.0f kpc) = %.3e, i.e. %.0fx LARGER than the suggestion's figure."
  % (dens["Pal 4 field 1.277e-12"]["R_kpc"], ratio_p4, ratio_p4 / 120.0))
P("  SPARC's ge = 0 cell has no finite R_GC and no ambient density on record -> L_eff = inf -> S = 0 there.")
RES["densities"] = dens
RES["rho8"] = rho8

# ------------------------------------------------------------------ (4) monotone separability
P("")
P("== 4. Monotone separability of every ON/OFF class pair (exact on the box corners)")


def corners(box):
    y0, y1, x0, x1, _ = box
    return [(y0, x0), (y0, x1), (y1, x0), (y1, x1)]


def mono_sep(A, B):
    ca, cb = corners(A), corners(B)
    ok = []
    if all(not (xa <= xb) or (ya > yb) for ya, xa in ca for yb, xb in cb):
        ok.append("ON-above/nondecreasing")
    if all(not (xa >= xb) or (ya > yb) for ya, xa in ca for yb, xb in cb):
        ok.append("ON-above/nonincreasing")
    if all(not (xa <= xb) or (ya < yb) for ya, xa in ca for yb, xb in cb):
        ok.append("ON-below/nondecreasing")
    if all(not (xa >= xb) or (ya < yb) for ya, xa in ca for yb, xb in cb):
        ok.append("ON-below/nonincreasing")
    return ok


REQ = [("SP", "P4"), ("SP", "SUN"), ("MW", "SUN"), ("MW", "P4"), ("SP", "MW")]
sep = {}
for foot in Q.FOOT:
    P("  -- %s" % foot)
    for a, b in REQ:
        ok = mono_sep(BOX[foot][a], BOX[foot][b])
        sep["%s|%s|%s" % (foot, a, b)] = ok
        P("     %-3s ON / %-3s OFF : %s" % (a, b, ("SEPARABLE (" + "; ".join(ok) + ")") if ok
                                           else "NOT SEPARABLE by any monotone boundary"))
RES["mono_sep"] = sep
P("")

# ------------------------------------------------------------------ (5) family feasibility
P("== 5. Family-by-family feasibility in the hard-edge limit (w -> 0)")
P("    'on'  = S = 1 at every sampled point of the class box;  'off' = S = 0 everywhere;")
P("    'part'= the wide-binary box is split (the transition is inside it).")


def S_hard(fam, p, u, v):
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    if fam == "F1":
        return u < p["u0"]
    if fam == "F2":
        return v > p["v0"]
    if fam == "F3":
        return (u < p["u0"]) & (v > p["v0"])
    if fam == "F4":
        return (u < p["u0"]) | (v > p["v0"])
    if fam == "F5":
        return (u > p["u1"]) & (u < p["u0"])
    if fam == "F6":
        return (v > p["v0"]) & ((u < p["u1"]) | (u > p["u2"]))
    if fam == "F8":
        return (v < p["v0"]) & (u > p["u2"])
    if fam == "F9":
        return ((v < p["v0"]) & (u > p["u2"])) | (u < p["u1"])
    raise KeyError(fam)


def test_points():
    pts = {}
    for foot in Q.FOOT:
        rows = []
        for k, want in (("P4", "off"), ("SUN", "off"), ("SP", "on"), ("MW", "on"), ("WB", "part")):
            y0, y1, x0, x1, _ = BOX[foot][k]
            ys = np.linspace(y0, y1, 7)
            xs = np.linspace(x0, x1, 5) if k != "WB" else np.array([x0])
            U, V = np.meshgrid(ys, xs, indexing="ij")
            rows.append((k, U.ravel(), V.ravel(), want))
        pts[foot] = rows
    return pts


TP = test_points()


def feasible(fam, p):
    for foot in Q.FOOT:
        for k, U, V, want in TP[foot]:
            s = S_hard(fam, p, U, V)
            if want == "off" and s.any():
                return False
            if want == "on" and not s.all():
                return False
            if want == "part" and (s.all() or not s.any()):
                return False
    return True


GR = dict(u=np.round(np.arange(-13.0, -4.0 + 1e-9, 0.05), 3),
          v=np.round(np.arange(-3.0, 1.0 + 1e-9, 0.05), 3))
res5 = {}
for fam in ("F1", "F2", "F3", "F4", "F5", "F6", "F8", "F9"):
    pars = Q.FAMILIES[fam]["par"]
    feas = []
    if fam == "F1":
        cand = [dict(u0=u) for u in GR["u"]]
    elif fam == "F2":
        cand = [dict(v0=v) for v in GR["v"]] + [dict(v0=-99.0)]
    elif fam in ("F3", "F4"):
        cand = [dict(u0=u, v0=v) for u in GR["u"][::2] for v in GR["v"]] + \
               [dict(u0=u, v0=-99.0) for u in GR["u"][::2]]
    elif fam == "F5":
        cand = [dict(u1=a, u0=b) for a in GR["u"] for b in GR["u"] if a < b]
    elif fam == "F6":
        cand = [dict(v0=v, u1=a, u2=b) for v in GR["v"] for a in GR["u"][::2] for b in GR["u"][::2] if a < b] + \
               [dict(v0=-99.0, u1=a, u2=b) for a in GR["u"][::2] for b in GR["u"][::2] if a < b]
    elif fam == "F8":
        cand = [dict(v0=v, u2=u) for v in GR["v"] for u in GR["u"]]
    else:
        cand = [dict(v0=v, u1=a, u2=b) for v in GR["v"] for a in GR["u"][::2] for b in GR["u"][::2] if a < b]
    for p in cand:
        if feasible(fam, p):
            feas.append(p)
    res5[fam] = feas
    if feas:
        P("  %s %-22s: FEASIBLE -- %d points; windows %s" % (fam, pars, len(feas),
          {k: (min(x[k] for x in feas), max(x[k] for x in feas)) for k in pars}))
    else:
        P("  %s %-22s: EMPTY -- %d hard-edge members scanned" % (fam, pars, len(cand)))
RES["feasible"] = {k: v[:100] for k, v in res5.items()}

# the F7 hard-edge feasibility in its own parameters
P("")
P("== 5b. F7 (ambient density) windows")
f7 = []
for L0 in (0.01, 0.02, 0.05, 0.1, 0.25, 0.5):
    for alpha in (0.5, 1.0, 1.5, 2.0):
        Lsp = float(Q.L_eff_density(dict(L0=L0, alpha=alpha), np.array([Q.GE["canonical"]["SP"][1]]))[0]) / Q.PC
        Lp4 = float(Q.L_eff_density(dict(L0=L0, alpha=alpha), np.array([Q.GE["canonical"]["P4"][0]]))[0]) / Q.PC
        f7.append(dict(L0=L0, alpha=alpha, L_sp_pc=Lsp, L_p4_pc=Lp4, ok=False))
P("   every (L0, alpha) is EMPTY at the record's ge = 0 SPARC cell (L_eff = inf -> S = 0 -> r99 = inf).")
P("   beside, the L_eff these rows give at the two bracketing fields:")
P("   %-6s %-6s %-18s %-18s %s" % ("L0 pc", "alpha", "L_eff@SP 1.31e-12", "L_eff@P4 1.28e-12", "SP r99 <= 272.6 pc?"))
for r in f7:
    P("   %-6.2f %-6.1f %-18.4g %-18.4g %s" % (r["L0"], r["alpha"], r["L_sp_pc"], r["L_p4_pc"],
      "yes" if r["L_sp_pc"] <= 272.6 else "NO"))
RES["F7"] = f7
RES["feasible"]["F7"] = []

# ------------------------------------------------------------------ (6) the exact conflicts
P("")
P("== 6. The exact conflicts (pairs of record requirements no member of the family can meet)")
lo = {k: BOX["canonical"][k] for k in BOX["canonical"]}
y_Sp, y_P4 = lo["SP"][0], lo["P4"][1]
y_WB, y_SUN, y_MW = lo["WB"], lo["SUN"], lo["MW"]
CONF = [
    ("F1/F5 (potential depth only)",
     "G10a ON at u = %.3f (SPARC 1e7 Msun at LMAX) vs G1/G3 OFF at u = %.3f (Sun at 30 AU): the Sun's"
     " innermost point (u = %.3f) is DEEPER than SPARC's outermost, so one u-threshold cannot separate them"
     % (y_Sp, y_SUN[0], y_SUN[1]), y_SUN[1] - y_Sp),
    ("F1 (potential depth only)",
     "G2 transition inside the wide-binary box [%.3f, %.3f] vs G10a ON at u = %.3f" % (y_WB[0], y_WB[1], y_Sp),
     y_Sp - y_WB[1]),
    ("F2/F3/F6 (ON at HIGH ambient field)",
     "G10a at the record's ge = 0 SPARC cell (x = 0, no threshold crossable) vs G6 OFF at x >= %.3f"
     % lo["P4"][2], None),
    ("F4 (OR)",
     "G10a ON at u = %.3f forces the y-branch on, so Pal 4 at u <= %.3f is ON too" % (y_Sp, y_P4),
     y_Sp - y_P4),
    ("F5 (band)", "G10a ON at u = %.3f and G1/G3 OFF at u = %.3f are in the same window" % (y_Sp, y_SUN[0]),
     y_SUN[1] - y_Sp),
    ("F6 (anti-EFE notch)",
     "G10a ON for u >= %.3f vs G1/G3 OFF on [%.3f, %.3f]: the notch's upper edge must be <= %.3f and >= %.3f"
     % (y_Sp, y_SUN[0], y_SUN[1], y_Sp, y_SUN[0]), y_SUN[0] - y_Sp),
    ("F8 (EFE-AND)",
     "G10a ON for u >= %.3f vs G1/G3 OFF on [%.3f, %.3f] at a HIGHER ambient field: with the gate open at"
     " the Sun the u-threshold must exceed %.3f and fall below %.3f" % (y_Sp, y_SUN[0], y_SUN[1], y_SUN[0], y_Sp),
     y_SUN[0] - y_Sp),
    ("F7 (ambient density)", "G10a at the ge = 0 cell: rho_amb = 0 -> L_eff = inf -> S = 0, r99 = inf", None),
]
for tag, txt, gap in CONF:
    P("  [%s]" % tag)
    P("      %s" % txt)
    if gap is not None:
        P("      gap = %.2f dex" % gap)
RES["conflicts"] = [dict(family=a, text=b, gap_dex=g) for a, b, g in CONF]

# ------------------------------------------------------------------ (7) the one surviving window
P("")
P("== 7. F9 (the EFE-direction notch) -- the only family with a non-empty hard-edge window")
v_MW = (lo["MW"][2], lo["MW"][3])
v_SUN = (lo["SUN"][2], lo["SUN"][3])
P("    v_MW  = [%+.3f, %+.3f]   (log10 GE[WB]/a0)" % v_MW)
P("    v_SUN = [%+.3f, %+.3f]   (log10 GE[Sun]/a0)" % v_SUN)
P("    the deep branch must be ON in the Milky Way disc and OFF at the Sun, so v0 must satisfy")
P("        v0 > max(v_MW) = %+.3f  and  v0 < min(v_SUN) = %+.3f   ->  width %.3f dex (%.1f %%)"
  % (v_MW[1], v_SUN[0], v_SUN[0] - v_MW[1], 100 * (10 ** (v_SUN[0] - v_MW[1]) - 1)))
P("    u1 (the shallow branch) must cut the wide binary: u1 in (%.3f, %.3f)" % (y_WB[0], y_WB[1]))
P("    u2 (the deep branch) must be below SPARC's shallowest point: u2 < %.3f" % y_Sp)
P("    P4 and the Sun then read OFF through the u-branch, SPARC ON through the gate, the MW ON through the gate.")
P("")
P("    LIKE-FOR-LIKE READING: GE[WB] = 1.9e-10 and GE[Sun] = 2.32e-10 are two brackets of the SAME local")
P("    Galactic field (the wide binaries and the Sun sit in the same disc field).  Read with one value")
P("    (GE[Sun]) for both cells, the window becomes v0 > %+.3f and v0 < %+.3f: width %.3f dex, i.e. EMPTY."
  % (math.log10(Q.GE_SUN / Q.A0["canonical"]), math.log10(Q.GE_SUN / Q.A0["canonical"]), 0.0))
RES["F9_window"] = dict(v_MW=list(v_MW), v_SUN=list(v_SUN), width_dex=v_SUN[0] - v_MW[1],
                        width_frac=10 ** (v_SUN[0] - v_MW[1]) - 1, u1=list(y_WB), u2_lt=y_Sp,
                        like_for_like_width_dex=0.0)
P("")
P("QW8_G2_SCREEN STAGE A COMPLETE: %d hard-edge families, %d feasible (F7 counted separately; F9 only inside"
  " the bracket window printed above)." % (8, sum(1 for k in res5 if res5[k])))
json.dump(RES, open("qw8_stageA.json", "w"), indent=1, default=str)
